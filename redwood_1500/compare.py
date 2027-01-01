# redwood_1500/compare.py
"""Compare every matching one-sided beam sample BEFORE taking maxima."""

import argparse
import os
import sys
if __package__:
    from . import coverage_checks, integration, qoi_reporting
else:
    import coverage_checks, integration, qoi_reporting
import json
from hashlib import sha256
from pathlib import Path
from itertools import product
import numpy as np
if __package__:
    from . import tensor_audit as tensor
else:
    import tensor_audit as tensor
from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext
from time import perf_counter
from threadpoolctl import threadpool_limits
if __package__:
    from .mesh import parents, require, RESULTS, CORNERS
else:
    from mesh import parents, require, RESULTS, CORNERS

# Explicit opt-in; default uniform validation remains unchanged.
if os.environ.get('HEX64_NESTED') == '1':
    if __package__:
        from . import nested_refinement
    else:
        import nested_refinement
    parents = nested_refinement.parents
if __package__:
    from .solve import load, checks
else:
    from solve import load, checks
if __package__:
    from .hex64 import shapes, D
else:
    from hex64 import shapes, D


def samples():
    grid = list(product(np.linspace(0, 1, 11), repeat=3))
    extra = [
        v for v in product(np.arange(4) / 3, repeat=3) if any(0 < t < 1 for t in v)
    ]
    return np.array(grid + extra)


POINTS = samples()
FIELDS = ("tension", "compression", "shear")
FLOOR = 3.0
LIMIT = 2.0
# Audit observers wrap only the primary evaluation, once per batch.
_reference_recheck = checks.resolve_thresholds


def components(stress):
    zz, yz = stress[..., 0], stress[..., 1]
    return np.stack((zz.clip(0), (-zz).clip(0), abs(yz)), axis=-1)


def screen(a, b):
    """Zero to eligible is unbounded. Never discard a threshold crossing."""
    require(
        a.shape == b.shape and np.isfinite(a).all() and np.isfinite(b).all(),
        "Missing or invalid stress",
    )
    eligible = np.maximum(a, b) >= FLOOR
    delta = abs(b - a)
    pct = np.divide(100 * delta, a, out=np.full(a.shape, np.inf), where=a > 0)
    pct[~eligible] = 0
    return eligible, pct


def operator(points, h, full=False):
    """Map local 8 x 8 x 8 x 3 coefficients to signed ZZ and YZ stress."""
    factors = [np.array([shapes(t, w) for t in x]) for x, w in zip(points.T, h)]
    dx, dy, dz = [
        np.einsum(
            "ni,nj,nk->nijk", *(f[:, int(i == j)] for j, f in enumerate(factors))
        ).reshape(len(points), 512)
        for i in range(3)
    ]
    if full:
        # Stress order XX, YY, ZZ, XY, YZ, XZ in the material axes.
        op = np.zeros((512, 3, len(points), 6))
        for axis, g in enumerate((dx, dy, dz)):
            for j in range(3):
                op[:, axis, :, j] = D[j, axis] * g.T
        for j, (r, t) in enumerate(((0, 1), (1, 2), (0, 2)), 3):
            op[:, r, :, j] = D[j, j] * (dx, dy, dz)[t].T
            op[:, t, :, j] = D[j, j] * (dx, dy, dz)[r].T
        return op.reshape(1536, -1)
    op = np.zeros((512, 3, len(points), 2))
    for i, g in enumerate((dx, dy, dz)):
        op[:, i, :, 0] = D[2, i] * g.T
    op[:, 1, :, 1] = D[4, 4] * dz.T
    op[:, 2, :, 1] = D[4, 4] * dy.T
    return op.reshape(1536, -1).copy()


def local(m, v, ids, *, centered=True):
    starts = [6 * np.searchsorted(a, x) for a, x in zip(m.axes, m.lo[ids].T)]
    i, j, k = [a[:, None] + np.arange(8) for a in starts]
    # Advanced indexing yields a private copy. Preserve every physical slope.
    jets = v[i[:, :, None, None], j[:, None, :, None], k[:, None, None, :]]
    if centered:
        jets[:, ::2, ::2, ::2, :] -= jets[:, 0, 0, 0, :].copy()[:, None, None, None, :]
    return jets.reshape(len(ids), 1536)


def sample(m, v, ids, op):
    return (local(m, v, ids) @ op).reshape(len(ids), len(POINTS), 2)


def verify_coverage(m, ids, seen, expected=1):
    require(
        np.array_equal(np.sort(ids), np.flatnonzero(m.beam))
        and len(seen) == len(ids)
        and np.all(seen == expected) and np.all(seen > 0)
        and np.array_equal(np.unique(m.cells[ids]), np.flatnonzero(m.xyz[:, 2] >= 0)),
        "Missing or repeated beam cell",
    )
    require(
        POINTS.shape == (1387, 3)
        and len(np.unique(POINTS, axis=0)) == 1387
        and np.array_equal(
            POINTS[:1331], np.indices((11, 11, 11)).reshape(3, -1).T * 0.1
        )
        and set(product(np.arange(4) / 3, repeat=3)).issubset(map(tuple, POINTS))
        and all(np.any(np.all(POINTS == c, axis=1)) for c in CORNERS),
        "Incomplete sample grid",
    )


_SOURCES = tuple(Path(mod) for mod in (__file__, tensor.__file__, checks.__file__,
                                      coverage_checks.__file__, integration.__file__, qoi_reporting.__file__))
if os.environ.get('HEX64_NESTED') == '1':
    _SOURCES += (Path(nested_refinement.__file__),)
_IMPORTED = tuple(path.read_bytes() for path in _SOURCES)


def pair_stamp(level):
    require(_IMPORTED == tuple(path.read_bytes() for path in _SOURCES),
            "Comparison source changed. Restart Python.")
    d = sha256(b"".join(_IMPORTED))
    for i in (level - 1, level):
        with np.load(RESULTS / f"D{i}.npz") as data:
            d.update(data["model"].tobytes() + data["digest"].tobytes())
    return d.hexdigest()


REFERENCES = dict(
    tension_zz=625.0,
    compression_zz=1100.0,
    shear_parallel=160.0,
    compression_transverse=425.0,
)


def material_values(stress):
    xx, yy, zz, xy, yz, xz = np.moveaxis(stress, -1, 0)
    # Resolve transverse principal compression, including in-plane shear.
    radius = np.hypot((xx - yy) / 2, xy)
    center = (xx + yy) / 2
    return dict(tension_zz=zz, compression_zz=-zz,
                      shear_parallel=np.hypot(yz, xz),
                      compression_transverse=radius-center,
                      tension_transverse_unrated=radius+center)


def evaluate(mesh, field, ids, op, peaks, reference, geometry=None):
    jets = local(mesh, field, ids)
    stress = (tensor.primary(jets, op) if isinstance(op, list) else
              (jets @ op).reshape(len(ids), len(POINTS), 6))
    if isinstance(op, list):
        names = ("tension_zz","compression_zz","shear_parallel","compression_transverse",
                 "tension_transverse_unrated")
        require(stress.shape == reference.shape == (len(ids),1387,6)
                and set(REFERENCES) == set(names[:4]), "Invalid material inputs")
        near_limit, maxima, values = tensor.inspect_stress(
            stress, reference, tuple(float(REFERENCES[k]) for k in names[:4]))
        if not near_limit:
            for name, value in zip(names,maxima):
                peaks[name] = max(peaks.get(name,0.),float(value))
            return values
    require(np.isfinite(stress).all(), "Invalid material stress")
    require(reference.shape == stress.shape and
            np.allclose(stress, reference, atol=1e-7, rtol=1e-9),
            "Stress mismatch in material components")
    return collect_peaks(mesh, field, ids, stress, peaks, reference, geometry)


def collect_peaks(mesh, field, ids, stress, peaks, reference, geometry):
    magnitudes = material_values(stress)
    require(magnitudes.keys() == set(REFERENCES) | {"tension_transverse_unrated"},
            "Unrecognized material screen")
    # Re-evaluate all near-limit samples, including ties and both cell sides.
    # Use the same mapped points as the operator, including child offsets.
    near = np.zeros(stress.shape[:2], bool)
    for key, limit in REFERENCES.items():
        near |= abs(magnitudes[key] - limit) <= 1e-7 + 1e-9*limit
    if near.any():
        exact = {}
        jets = local(mesh, field, ids, centered=False).reshape(-1,8,8,8,3)
        for row in np.flatnonzero(near.any(axis=1)):
            if geometry is None:
                origin = mesh.lo[ids[row]]
                width = np.array([axis[np.searchsorted(axis,x)+1]-x
                                  for axis,x in zip(mesh.axes,origin)])
                offset, size = np.zeros(3), width
            else:
                width, offset, size = geometry
            affine = checks._affine_gradient(jets[row], width)
            indices = np.flatnonzero(near[row])
            if affine is not None:
                s = checks.precise_stress(
                    jets[row], width, offset, size, POINTS[indices[0]], D, affine, rational=True)
                stress[row, indices] = s
                for index in indices:
                    exact[row,index] = s
            else:
                for index in indices:
                    stress[row,index] = exact[row,index] = checks.precise_stress(
                        jets[row], width, offset, size, POINTS[index], D, None, rational=True)
        require(np.isfinite(stress).all() and np.allclose(stress, reference,
                atol=1e-7, rtol=1e-9), "Inconsistent material precision recheck")
        magnitudes = material_values(stress)
        for (i,j),s in exact.items():
            coverage_checks.exact_material(magnitudes,i,j,s,REFERENCES)
    for key, values in magnitudes.items():
        peaks[key] = max(peaks.get(key, 0.0), float(values.max()))
    return components(stress[:, :, [2, 4]])


def verify_decisions(old_ref, new_ref, old, new, eligible, pct, recheck, decisions=None):
    """Recompute every decision from the independent six-stress evaluation."""
    def magnitudes(ref):
        zz = ref[..., 2]
        return np.stack([np.maximum(zz, 0), np.maximum(-zz, 0), np.abs(ref[..., 4])], -1)
    a, b = magnitudes(old_ref), magnitudes(new_ref)
    reference_decisions = {}
    recheck(a, b, reference_decisions)
    expected = (a >= 3.) | (b >= 3.)
    ratio = np.full_like(a, np.inf)
    np.divide(100 * np.abs(b-a), a, where=a > 0, out=ratio)
    ratio[~expected] = 0.
    checks.apply_decisions(expected, ratio, reference_decisions)
    require(eligible.dtype == bool and np.array_equal(eligible, expected)
            and np.array_equal(pct > 2., ratio > 2.),
            "Independent point eligibility or failure mismatch")
    # Check the exact reported percentage against the primary readings too.
    raw = np.full_like(old, np.inf)
    np.divide(100 * abs(new-old), old, where=old > 0, out=raw)
    raw[~expected] = 0.
    checks.apply_decisions(expected.copy(), raw, decisions or {})
    require(np.array_equal(pct, raw), "Incorrect point percentage")
    return np.packbits(expected.transpose(0, 2, 1), axis=2)


def validate_pair(root, level, report, mesh, stamp, points, references):
    passed = checks.validate_pair(root, level, report, mesh, stamp, points, references)
    extra = report["interior"]
    limits = dict(REFERENCES, change_pct=LIMIT)
    require(set(extra["peaks"]) == set(limits), "Missing interior screen")
    for key, item in extra["peaks"].items():
        maximum = item["maximum"]
        unbounded = key == "change_pct" and maximum == "infinite"
        require((unbounded or (isinstance(maximum, (int,float)) and np.isfinite(maximum) and maximum >= 0))
                and item["failed"] is (unbounded or maximum > limits[key])
                and 0 <= item["element"] < len(mesh.beam) and mesh.beam[item["element"]]
                and len(item["local"]) == 3 and all(0 <= t <= 1 for t in item["local"]),
                "Invalid interior peak")
    require(extra["passed"] is (not any(v["failed"] for v in extra["peaks"].values())),
            "Contradictory interior decision")
    with np.load(root / f"D{level-1}_D{level}.npz") as data:
        require("eligible_bits" in data, "Missing point eligibility evidence")
        flags, failures = data["eligible_bits"], data["failed_bits"]
        counts, where, worst = data["counts"], data["where"], data["worst"]
        require(flags.dtype == np.uint8 and flags.shape == failures.shape
                and not (flags[..., -1] & 31).any(), "Invalid eligibility mask")
        require(report.get("eligibility_sha256") == sha256(flags).hexdigest(),
                "Eligibility locations changed")
        for start in range(0, len(flags), 4096):
            sl = slice(start, start+4096)
            both = flags[sl, 0] & flags[sl, 1]
            require(not (both & ~(failures[sl, 0] & failures[sl, 1])).any(),
                    "Contradictory axial eligibility")
            pos = where[sl].astype(np.int64)
            def marked(bits):
                byte = np.take_along_axis(bits[sl], (pos//8)[...,None], axis=2)[...,0]
                return (byte & (128 >> (pos % 8))) != 0
            require(np.array_equal(np.bitwise_count(flags[sl]).sum(2), counts[0, sl])
                    and not (failures[sl] & ~flags[sl]).any()
                    and np.all((worst[sl] == 0) | marked(flags))
                    and np.array_equal(worst[sl] > 2, marked(failures)),
                    "Point eligibility, failure or maximum evidence mismatch")
        if "qoi_pass" in report:
            require(report["qoi_pass"] is (passed and pair_status(report) != "INSUFFICIENT_DATA") and report.get("used_patch_average") is False
                    and report.get("outside_shear_failures") ==
                    int(((counts[1,:,2] > 0) & ~in_patch(mesh, data["ids"])).sum()),
                    "Contradictory pointwise decision")
    qoi_reporting.validate_fields(report, qoi_reporting.pair_fields(report))
    return passed


def in_patch(m, ids):
    y, z = m.lo[ids, 1:].T
    dy, dz = m.h[ids, 1:].T
    return (z >= 0) & (z + dz <= 0.5) & ((y + dy <= 0.25) | (y >= 7.75))


def shear_diagnostics(left, right, yz_eligible):
    """Supplemental double-precision screens at the same one-sided locations."""
    y, x = left[..., 4], left[..., 5]
    v, u = right[..., 4], right[..., 5]
    eligible_x, pct_x = screen(abs(x), abs(u))
    eligible_r, pct_r = screen(np.hypot(x,y), np.hypot(u,v))
    signed = np.zeros_like(y)
    signed[yz_eligible & (y == 0)] = np.inf
    np.divide(100 * abs(v-y), abs(y), out=signed, where=yz_eligible & (y != 0))
    reversed_y = yz_eligible & (((y < 0) & (v > 0)) | ((y > 0) & (v < 0)))
    return dict(signed_yz=(yz_eligible, signed), absolute_xz=(eligible_x, pct_x),
                resultant=(eligible_r, pct_r)), int(reversed_y.sum())


def summarize_shear(left, right, yz_eligible):
    fields, reversals = shear_diagnostics(left, right, yz_eligible)
    totals = {name: (int(mask.sum()), int((pct > LIMIT).sum()), float(pct.max()))
              for name, (mask, pct) in fields.items()}
    return totals, reversals


def pair_status(report):
    if (report.get("failed_cells", 0) or not report["within_references"]
            or not report.get("interior", {}).get("passed", True)):
        return "FAIL"
    if any(report[name]["eligible"] == 0 for name in FIELDS):
        return "INSUFFICIENT_DATA"
    return "PASS" if report["passed"] else "FAIL"


def diagnostic_root():
    root = RESULTS / "diagnostics"
    root.mkdir(exist_ok=True)
    return root


def compare(level, output=None, *, workers=0, refine=False):
    require(0 <= workers <= 22, "Choose 0 (dense) or 1-22 tensor workers")
    if output is None:
        with checks.result_lock(RESULTS):
            pair_stamp(level)
            with checks.publication(diagnostic_root(), [level]) as stage:
                return compare(level, stage, workers=workers, refine=refine)

    stamp = pair_stamp(level)
    a, u = load(level - 1)
    b, v = load(level)
    ids, p = parents(a, b)
    parent_ids = np.flatnonzero(a.beam)
    parent_visits = np.zeros(len(a.cells), dtype=np.int64)
    # Count the nested intervals on each axis independently of the grouping loop.
    expected = np.ones(len(parent_ids), dtype=np.int64)
    for axis, coords in enumerate(b.axes):
        lo = a.xyz[a.cells[parent_ids, 0], axis]
        hi = a.xyz[a.cells[parent_ids, 6], axis]
        expected *= np.searchsorted(coords, hi) - np.searchsorted(coords, lo)
    require(np.array_equal(b.lo[ids], b.xyz[b.cells[ids, 0]])
            and np.array_equal(a.lo[p], a.xyz[a.cells[p, 0]])
            and np.all(a.lo[p] <= b.lo[ids])
            and np.all(b.xyz[b.cells[ids, 6]] <= a.xyz[a.cells[p, 6]]),
            "Wrong physical parent or cell side")
    pattern = np.c_[a.h[p], b.h[ids], b.lo[ids] - a.lo[p]]
    groups, index = np.unique(pattern, axis=0, return_inverse=True)
    xz_counts = np.zeros(len(ids), dtype=np.int64) if refine else None
    seen = np.zeros(len(ids), int)
    worst = np.zeros((len(ids), 3))
    extremes = np.zeros((2, len(ids), 3))
    where = np.zeros_like(worst, dtype=int)
    counts = np.zeros((2, len(ids), 3), dtype=np.int64)
    masks = np.empty((len(ids), 3, (len(POINTS) + 7) // 8), np.uint8)
    eligibility = np.empty_like(masks)
    peaks = [{}, {}]
    supplemental = {}
    reversals = 0
    started = perf_counter()
    done = 0
    cached_width = None
    for g, row in enumerate(groups):
        h, k, d = row.reshape(3, 3)
        require(np.all(d >= 0) and np.all(d + k <= h), "Fine cell crosses parent")
        left = operator((d + POINTS * k) / h, h, full=True)
        left_ref = checks.reference(POINTS, left, h, d, k, D, full=True)
        if cached_width != tuple(k):
            right = operator(POINTS, k, full=True)
            right_ref = checks.reference(POINTS, right, k, np.zeros(3), k, D, full=True)
            cached_width = tuple(k)
        selected = np.flatnonzero(index.ravel() == g)
        if workers:
            lhs = tensor.factors(h,d,k)
            rhs = tensor.factors(k,np.zeros(3),k)
            lr = tensor.factors(h,d,k,checks._line)
            rr = tensor.factors(k,np.zeros(3),k,checks._line)
        def process(ix):
            batch = [{}, {}]
            if workers:
                old_ref = tensor.reference(a,u,p[ix],lr)
                new_ref = tensor.reference(b,v,ids[ix],rr)
                # Cross-check both sides against dense operators at every geometry change.
                if ix[0] == selected[0]:
                    for m, field, cells, dense, ref in (
                            (a,u,p[ix[:1]],left_ref,old_ref),
                            (b,v,ids[ix[:1]],right_ref,new_ref)):
                        require(np.allclose(checks.reference_stress(m,field,cells,dense),
                                            ref[:1], atol=1e-7, rtol=1e-9),
                                "Tensor/dense geometry mismatch")
            else:
                old_ref = checks.reference_stress(a, u, p[ix], left_ref)
                new_ref = checks.reference_stress(b, v, ids[ix], right_ref)
            old = evaluate(a, u, p[ix], lhs if workers else left, batch[0], old_ref, (h, d, k))
            new = evaluate(b, v, ids[ix], rhs if workers else right, batch[1], new_ref, (k, np.zeros(3), k))
            require(
                old.shape == (len(ix), len(POINTS), 3), "Missing point or component"
            )
            checks.verify_values(a, u, p[ix], old_ref, old)
            checks.verify_values(b, v, ids[ix], new_ref, new)
            decisions = {}
            checks.resolve_thresholds(
                old, new, lambda: local(a, u, p[ix], centered=False),
                lambda: local(b, v, ids[ix], centered=False),
                h, k, d, POINTS, D, decisions)
            eligible, pct = screen(old, new)
            checks.apply_decisions(eligible, pct, decisions)
            eligibility[ix] = verify_decisions(
                old_ref, new_ref, old, new, eligible, pct,
                lambda x, y, overrides: _reference_recheck(
                    x, y, lambda: local(a, u, p[ix], centered=False),
                    lambda: local(b, v, ids[ix], centered=False),
                    h, k, d, POINTS, D, overrides), decisions)
            if refine:
                _, lateral = screen(abs(old_ref[..., 5]), abs(new_ref[..., 5]))
                xz_counts[ix] = (lateral > LIMIT).sum(axis=1)
            failed = pct > LIMIT
            counts[0, ix] = eligible.sum(axis=1)
            counts[1, ix] = failed.sum(axis=1)
            worst[ix] = pct.max(axis=1)
            # For a zero maximum prefer a real eligible sample over a skipped zero.
            where[ix] = np.where(eligible, pct, -1.).argmax(axis=1)
            for side, values in enumerate((old, new)):
                extremes[side, ix] = np.take_along_axis(
                    values, where[ix, None, :], axis=1)[:, 0, :]
            masks[ix] = np.packbits(failed.transpose(0, 2, 1), axis=2)
            return ix, batch, summarize_shear(old_ref, new_ref, eligible[...,2])

        # Workers own disjoint fine rows. Only the coordinator updates shared parents.
        size = 64 if workers else 256
        chunks = (selected[i:i+size] for i in range(0,len(selected),size))
        with (threadpool_limits(1, user_api="blas") if workers else nullcontext()), (
                ThreadPoolExecutor(workers) if workers else nullcontext()) as pool:
            for ix, batch, (extra, flips) in (pool.map(process,chunks) if workers else map(process,chunks)):
                reversals += flips
                for key, (n, failures, peak) in extra.items():
                    item = supplemental.setdefault(key, dict(eligible=0, failed=0, max_pct=0.))
                    item["eligible"] += n
                    item["failed"] += failures
                    item["max_pct"] = max(peak, item["max_pct"])
                for target, current in zip(peaks,batch):
                    for key,value in current.items():
                        target[key] = max(target.get(key,0.),value)
                np.add.at(seen, ix, 1)
                np.add.at(parent_visits, p[ix], 1)
                done += len(ix)
                if done % 8192 < len(ix) or done == len(ids):
                    rate = done/(perf_counter()-started)
                    print(f"D{level-1} to D{level}: {done:,}/{len(ids):,} cells, "
                          f"{rate:.0f} cells/s, estimated {(len(ids)-done)/rate/60:.1f} min left in stress loop",
                          flush=True)
    verify_coverage(b, ids, seen)
    require(np.array_equal(parent_visits[parent_ids], expected)
            and not parent_visits[~a.beam].any(), "Incorrect parent visit count")
    verify_coverage(a, parent_ids, parent_visits[parent_ids], expected)
    require(stamp == pair_stamp(level), "Inputs changed during comparison")
    require(
        np.array_equal(np.bitwise_count(masks).sum(axis=2), counts[1])
        and np.array_equal(worst > LIMIT, counts[1] > 0)
        and (counts[1] <= counts[0]).all(),
        "Inconsistent point failure counts",
    )
    prefix = output / f"D{level - 1}_D{level}"
    bad = np.any(worst > LIMIT, axis=1)
    np.savetxt(
        prefix.with_suffix(".csv"),
        np.c_[ids[bad], worst[bad], counts[1,bad] > 0],
        delimiter=",",
        header="element_id,tension_pct,compression_pct,shear_pct,tension_failed,compression_failed,shear_failed",
        comments="",
        fmt=["%d"] + ["%.17g"] * 3 + ["%d"] * 3,
    )
    for item in supplemental.values():
        if not np.isfinite(item["max_pct"]):
            item["max_pct"] = "infinite"
        item["status"] = ("FAIL" if item["failed"] else
                          "PASS" if item["eligible"] else "INSUFFICIENT_DATA")
    supplemental["signed_yz"]["reversals"] = reversals
    interior = coverage_checks.interior(sys.modules[__name__], (a,u), (b,v), workers=workers)
    report = dict(
        interior=interior,
        supplemental_shear=supplemental,
        pair=prefix.name,
        tensor_workers=workers,
        sampled_psi=peaks,
        references_psi=REFERENCES,
        within_references=all(
            row[k] <= limit for row in peaks for k, limit in REFERENCES.items()
        ),
        stamp=stamp,
        beam_cells=len(ids),
        beam_nodes=len(np.unique(b.cells[ids])),
        floor_psi=FLOOR,
        limit_pct=LIMIT,
        samples_per_component=len(ids) * len(POINTS),
        eligibility_sha256=sha256(eligibility).hexdigest(),
        failed_cells=int(bad.sum()),
        passed=not bad.any() and bool(counts[0].any(axis=0).all()),
    )
    for j, name in enumerate(FIELDS):
        i = worst[:, j].argmax()
        value = worst[i, j]
        coordinate = b.lo[ids[i]] + b.h[ids[i]] * POINTS[where[i, j]]

        report[name] = dict(
            coarse_psi=float(extremes[0, i, j]),
            fine_psi=float(extremes[1, i, j]),
            passed=not counts[1, :, j].any() and bool(counts[0, :, j].any()),
            below_floor=int(len(ids) * len(POINTS) - counts[0, :, j].sum()),
            eligible=int(counts[0, :, j].sum()),
            failed=int(counts[1, :, j].sum()),
            failed_cells=int((worst[:, j] > LIMIT).sum()),
            max_pct=float(value) if np.isfinite(value) else "infinite",
            element=int(ids[i]),
            xyz=coordinate.tolist(),
        )
    report.update(qoi_reporting.pair_fields(report))
    np.savez_compressed(
        prefix.with_suffix(".npz"),
        summary=json.dumps(report, allow_nan=False),
        stamp=stamp,
        ids=ids,
        worst=worst,
        where=where,
        failed_bits=masks,
        eligible_bits=eligibility,
        counts=counts,
    )
    report["sha256"] = {ext: checks.file_hash(prefix.with_suffix(ext))
                        for ext in (".npz", ".csv")}
    validate_pair(output, level, report, b, pair_stamp(level), POINTS, REFERENCES)
    if refine:
        if __package__:
            from .shear_refine import export
        else:
            from shear_refine import export
        require(xz_counts.sum() == supplemental["absolute_xz"]["failed"],
                "Lateral failure count mismatch")
        export(prefix, b, ids, p, xz_counts, counts[1, :, 2], CORNERS)
    report["status"] = pair_status(report)
    prefix.with_suffix(".json").write_text(json.dumps(report, indent=2, allow_nan=False))
    print(json.dumps(report, indent=2), flush=True)
    qoi_reporting.print_pair(report)
    return report


def study_status(reports, common=None):
    """Combine validated pointwise decisions with both material screens."""
    require([r["pair"] for r in reports] == ["D1_D2", "D2_D3"], "Missing density pair")
    states = [pair_status(r) for r in reports]
    require(isinstance(common,dict) and common.get("status") in
            ("PASS","FAIL","INSUFFICIENT_DATA"), "Missing or unknown common status")
    states.append(common["status"])
    return "FAIL" if "FAIL" in states else (
        "INSUFFICIENT_DATA" if "INSUFFICIENT_DATA" in states else "PASS")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--pair",
        type=int,
        choices=[2, 3],
        help="Only compare this fine level with its predecessor",
    )
    parser.add_argument("--refine", action="store_true", help="Write local shear subdivision previews")
    parser.add_argument("--workers", type=int, default=0)
    args = parser.parse_args()
    levels = [args.pair] if args.pair else [2, 3]
    with checks.result_lock(RESULTS), checks.publication(diagnostic_root(), levels) as output, threadpool_limits(2):
        reports = [compare(i, output, workers=args.workers, refine=args.refine) for i in levels]
        if not args.pair:
            if __package__:
                from .mesh import read
            else:
                from mesh import read
            for i, r in enumerate(reports, 2):
                validate_pair(output, i, r, read(i), pair_stamp(i), POINTS, REFERENCES)
            common = coverage_checks.common(sys.modules[__name__], [load(i) for i in (1,2,3)], output)
            status = study_status(reports, common)
            result = dict(status=status, pairs=reports, common_d3=common,
                          **qoi_reporting.study_fields(reports, common))
            (output / "report.json").write_text(json.dumps(result, indent=2, allow_nan=False))
            qoi_reporting.print_study(result)
        require(all(r["stamp"] == pair_stamp(i) for i, r in zip(levels, reports)),
                "Inputs changed before publication")
    if args.pair:
        status = pair_status(reports[0])
    print("Diagnostic screen", status, diagnostic_root())
    if status != "PASS":
        raise SystemExit(2)
