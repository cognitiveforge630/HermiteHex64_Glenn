# tapered/compare.py
"""Compare every matching one-sided beam sample BEFORE taking maxima."""

import argparse
import json
from hashlib import sha256
from pathlib import Path
from itertools import product
import numpy as np
from threadpoolctl import threadpool_limits
from mesh import parents, require, RESULTS, CORNERS
from solve import load, checks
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


def operator(points, h):
    """Map local 8 x 8 x 8 x 3 coefficients to signed ZZ and YZ stress."""
    factors = [np.array([shapes(t, w) for t in x]) for x, w in zip(points.T, h)]
    dx, dy, dz = [
        np.einsum(
            "ni,nj,nk->nijk", *(f[:, int(i == j)] for j, f in enumerate(factors))
        ).reshape(len(points), 512)
        for i in range(3)
    ]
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


def pair_stamp(level):
    d = sha256(Path(__file__).read_bytes())
    d.update(Path(checks.__file__).read_bytes())
    for i in (level - 1, level):
        with np.load(RESULTS / f"D{i}.npz") as data:
            d.update(data["model"].tobytes() + data["digest"].tobytes())
    return d.hexdigest()


def compare(level, output=None):
    if output is None:
        with checks.publication(RESULTS, [level]) as stage:
            return compare(level, stage)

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
    seen = np.zeros(len(ids), int)
    worst = np.zeros((len(ids), 3))
    extremes = np.zeros((2, len(ids), 3))
    where = np.zeros_like(worst, dtype=int)
    counts = np.zeros((2, len(ids), 3), dtype=np.int64)
    masks = np.empty((len(ids), 3, (len(POINTS) + 7) // 8), np.uint8)
    for g, row in enumerate(groups):
        h, k, d = row.reshape(3, 3)
        require(np.all(d >= 0) and np.all(d + k <= h), "Fine cell crosses parent")
        left = operator((d + POINTS * k) / h, h)
        right = operator(POINTS, k)
        left_ref = checks.reference(POINTS, left, h, d, k, D, full=False)
        right_ref = checks.reference(POINTS, right, k, np.zeros(3), k, D, full=False)
        selected = np.flatnonzero(index.ravel() == g)
        for start in range(0, len(selected), 256):
            if start % 8192 == 0:
                print(f"D{level-1} to D{level} stress check: {seen.sum():,}/{len(ids):,} cells, 2% limit", flush=True)
            ix = selected[start : start + 256]
            old = components(sample(a, u, p[ix], left))
            new = components(sample(b, v, ids[ix], right))
            require(
                old.shape == (len(ix), len(POINTS), 3), "Missing point or component"
            )
            checks.verify_values(a, u, p[ix], left_ref, old)
            checks.verify_values(b, v, ids[ix], right_ref, new)
            checks.resolve_thresholds(
                old, new, lambda: local(a, u, p[ix], centered=False),
                lambda: local(b, v, ids[ix], centered=False),
                h, k, d, POINTS, D)
            eligible, pct = screen(old, new)
            failed = pct > LIMIT
            counts[0, ix] = eligible.sum(axis=1)
            counts[1, ix] = failed.sum(axis=1)
            worst[ix] = pct.max(axis=1)
            where[ix] = pct.argmax(axis=1)
            for side, values in enumerate((old, new)):
                extremes[side, ix] = np.take_along_axis(
                    values, where[ix, None, :], axis=1)[:, 0, :]
            masks[ix] = np.packbits(failed.transpose(0, 2, 1), axis=2)
            np.add.at(seen, ix, 1)
            np.add.at(parent_visits, p[ix], 1)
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
        np.c_[ids[bad], worst[bad]],
        delimiter=",",
        header="element_id,tension_pct,compression_pct,shear_pct",
        comments="",
        fmt=["%d", "%.12g", "%.12g", "%.12g"],
    )
    report = dict(
        pair=prefix.name,
        stamp=stamp,
        beam_cells=len(ids),
        beam_nodes=len(np.unique(b.cells[ids])),
        floor_psi=FLOOR,
        limit_pct=LIMIT,
        samples_per_component=len(ids) * len(POINTS),
        failed_cells=int(bad.sum()),
        passed=not bad.any(),
    )
    for j, name in enumerate(FIELDS):
        i = worst[:, j].argmax()
        value = worst[i, j]
        coordinate = b.lo[ids[i]] + b.h[ids[i]] * POINTS[where[i, j]]

        report[name] = dict(
            coarse_psi=float(extremes[0, i, j]),
            fine_psi=float(extremes[1, i, j]),
            passed=not counts[1, :, j].any(),
            below_floor=int(len(ids) * len(POINTS) - counts[0, :, j].sum()),
            eligible=int(counts[0, :, j].sum()),
            failed=int(counts[1, :, j].sum()),
            failed_cells=int((worst[:, j] > LIMIT).sum()),
            max_pct=float(value) if np.isfinite(value) else "infinite",
            element=int(ids[i]),
            xyz=coordinate.tolist(),
        )
    np.savez_compressed(
        prefix.with_suffix(".npz"),
        summary=json.dumps(report, allow_nan=False),
        stamp=stamp,
        ids=ids,
        worst=worst,
        where=where,
        failed_bits=masks,
        counts=counts,
    )
    report["sha256"] = {ext: checks.file_hash(prefix.with_suffix(ext))
                        for ext in (".npz", ".csv")}
    checks.validate_pair(output, level, report, b, pair_stamp(level), POINTS, None)
    print(json.dumps(report, indent=2), flush=True)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--pair",
        type=int,
        choices=[2, 3],
        help="Only compare this fine level with its predecessor",
    )
    args = parser.parse_args()
    levels = [args.pair] if args.pair else [2, 3]
    with checks.publication(RESULTS, levels) as output, threadpool_limits(2):
        reports = [compare(i, output) for i in levels]
        if not args.pair:
            from mesh import read
            for i, r in enumerate(reports, 2):
                checks.validate_pair(output, i, r, read(i), pair_stamp(i), POINTS, None)
            status = "PASS" if all(r["passed"] for r in reports) else "FAIL"
            (output / "report.json").write_text(
                json.dumps(dict(status=status, pairs=reports), indent=2)
            )
        require(all(r["stamp"] == pair_stamp(i) for i, r in zip(levels, reports)),
                "Inputs changed before publication")
    if not args.pair:
        print("Three-level project screen", status)
