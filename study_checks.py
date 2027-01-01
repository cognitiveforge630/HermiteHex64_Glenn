"""Shared checks for the five independently launched Hex64 studies."""

from contextlib import contextmanager
from fractions import Fraction
from functools import lru_cache
from tempfile import TemporaryDirectory
import shutil
from pathlib import Path
import json
from hashlib import sha256
import numpy as np


def source_id(folder):
    """Bind the loaded solver to its on-disk sources before starting work."""
    h = sha256()
    for name in ("basis", "mesh", "hex64", "fast", "solve"):
        h.update((folder / (name + ".py")).read_bytes())
    return h.hexdigest()


def physics(model, trace):
    if hasattr(model, "K_MAX"):
        support = dict(kind="bilateral tapered Y bearing", pad_in=model.PAD_IN,
                       k_max_lbf_in3=model.K_MAX, interval_in=[-1, 0])
        if hasattr(model, "TAPER_PROFILE"):
            support["profile"] = model.TAPER_PROFILE
    elif hasattr(model, "THICKNESS"):
        support = dict(kind="Y face trace plus Z0 interface springs", interval_in=[-1, 0],
                       upper_inclusive=False, thickness_in=model.THICKNESS,
                       k_lbf_in3=0.089 * model.E / model.THICKNESS)
    else:
        support = dict(kind="Y face trace" if trace
                       else "nodal Y", interval_in=[-1, 0], upper_inclusive=True)
    support.update(deep_fixed_z_below_in=-1, faces_y_in=[0, 8])
    return json.dumps(dict(load_lbf=model.LOAD, weight_lbf_in3=model.WEIGHT,
                           E_psi=model.E, D_psi=model.D.tolist(), support=support,
                           traction="parabolic -Y on Z=12"), sort_keys=True, allow_nan=False)


def field_digest(v, model, parameters, level, residual, steps):
    header = json.dumps([2, model, parameters, level, residual, steps, v.dtype.str,
                         v.shape, "C"], allow_nan=False)
    h = sha256(header.encode())
    h.update(v)
    return h.hexdigest()


def check_field(v, shape):
    if (v.shape != shape or v.dtype.str != "<f8" or not v.flags.c_contiguous
            or not np.isfinite(v).all()):
        raise ValueError("Invalid displacement shape, dtype, layout or values")


def check_checkpoint(data, v, current, parameters, level, *, previous=None):
    residual, steps = data["residual"].item(), data["steps"].item()
    if not (type(residual) is float and 0 <= residual <= 1e-8
            and type(steps) is int and 1 <= steps <= 20000):
        raise ValueError("Invalid solver metadata")
    prior = previous if isinstance(previous, tuple) else (previous,)
    allowed = [current] + [key for key in prior if key is not None]
    saved, digest = data["model"].item(), data["digest"].item()
    if "version" in data:
        if (data["version"].item() != 2 or saved not in allowed
                or data["parameters"].item() != parameters or data["level"].item() != level
                or digest != field_digest(v, saved, parameters, level, residual, steps)):
            raise ValueError("Invalid or stale state")
    else:
        # Only the exact eleven audited fields are eligible for legacy reuse.
        records = json.loads(Path(__file__).with_name("checkpoint_compatibility.json").read_text())
        if ([saved, digest, level, residual, steps] not in
                [records.get(key) for key in allowed]
                or digest != sha256(v).hexdigest()):
            raise ValueError("Unverified legacy state")


def check_constraints(v, axes, model, parity):
    """Validate actual solver constraints, including symmetry-plane odd DOFs."""
    free = model.free_mask(axes)
    if free.shape != v.shape:
        raise ValueError("Invalid constraint mask shape")
    # Slice to avoid a second full-size displacement allocation.
    for i in range(v.shape[0]):
        if np.any(v[i][~free[i]] != 0):
            raise ValueError("Nonzero prescribed displacement or derivative")
    del free
    for axis, signs in enumerate(parity):
        a = np.moveaxis(v, axis, 0)
        for i in range(0, len(a)//2 + 1, 2):
            j = len(a)-2-i
            if i > j:
                break
            for slope in (0, 1):
                if not np.array_equal(a[i+slope], a[j+slope] * (-signs if slope else signs)):
                    raise ValueError("Invalid reflection symmetry or center-plane constraint")


def prior_source_id(current):
    # Exact source-pair allowlist; no wildcard or digest bypass.
    return _ROUND6_SOURCE_PAIRS.get(current)


_ROUND6_SOURCE_PAIRS = {'87e4b74f3b1d93418c4e2f3d62bf96e8437df0a208b7a15d10b975d858cfea44': '688e33c0e70e59096fb7e512d720f05d004a3bfebe2b8b6fed38f69faa5797ec', '45638ef9cb39371def32e3eb199eb6c51bc0dfdc0902910983608358c84f3c78': 'de062a7ce58eb992ab65ba2d28bccdfb1940f4625ed157a5308c69cb00d24c3c', 'b00510f6131f10bf979a2bb1e44eec7412a4e0f23f9d78f7021652d744eb7aa4': '6045c13778374c76c6608325f0ebc72dbcb5836a96d87221d3f11c8e5419477d', '5171053181b31c1d2eeb70dba527e8d69edbdae15a95e086df3704eaed98e1a0': '784768e2c3ad969952cb9a9a6c5d4a5590f3b0ebbe1a822a81d7e28718e073b2', '820abacf77a2263ca44c78f6bc9318ce6eabb22b222e17cbcf1f8c26304bad3f': 'cee30fdbdb4ec9efc6c3218441b47d0fa8db11d36949495f1d9a29a9eba2c0b3'}


# Redwood guards and axis identity changed. Prior states still require exact
# model, field and parameter checks, including equilibrium for version 2.
_ROUND6_SOURCE_PAIRS["40c0f1adcbccada0c779664de37d5bfa52f7b31efaafd68cf4e3bd9ef0e37ccd"] = "820abacf77a2263ca44c78f6bc9318ce6eabb22b222e17cbcf1f8c26304bad3f"


_ROUND6_SOURCE_PAIRS["71a196c9739768677ef5065449946013cd3e6b92e222ce23706321ba9392e00e"] = "40c0f1adcbccada0c779664de37d5bfa52f7b31efaafd68cf4e3bd9ef0e37ccd"


def check_scaled_residual(system, imbalance):
    """Redwood provisional energy-norm screen, pending production calibration."""
    load = system.b
    denominator = float(load @ system.precondition(load))
    numerator = float(imbalance @ system.precondition(imbalance))
    if not (np.isfinite(denominator) and denominator > 0
            and np.isfinite(numerator) and numerator >= 0):
        raise ValueError("Invalid preconditioned residual norm")
    if numerator == 0 and np.any(imbalance):
        raise ValueError("Degenerate preconditioned residual norm")
    scaled = np.sqrt(numerator / denominator)
    if scaled > 1e-8:
        raise ValueError(f"Preconditioned relative residual {scaled} exceeds 1e-8")
    return scaled


def verify_equilibrium(v, system, *, scaled=False):
    """Recompute the quarter-system residual; a self-reported digest is not proof."""
    nx, ny, nz, nc = system.free.shape
    q = v[:nx, :ny, :nz, :nc]
    if q.shape != system.free.shape:
        raise ValueError("Invalid quarter field shape")
    u = q[system.free]
    norm = np.linalg.norm(system.b)
    if not np.isfinite(norm) or norm <= 0:
        raise ValueError("Invalid load norm")
    imbalance = system.action(u) - system.b
    residual = np.linalg.norm(imbalance) / norm
    if not np.isfinite(residual) or residual > 1e-8:
        raise ValueError(f"Checkpoint equilibrium residual {residual} exceeds tolerance")
    if scaled:
        check_scaled_residual(system, imbalance)
    return residual


def pair_names(level):
    pair = f"D{level-1}_D{level}"
    names = ["study.json", "common_d3.gz", "common_gauss.gz", "report.json", pair + ".json", pair + ".npz",
             pair + ".csv", pair + "_shear_average.csv", pair + "_splits.csv", pair + "_preview.vtu"]
    names.extend(f"{pair}_{field}.png" for field in ("tension", "compression", "shear"))
    if level == 2:
        names.append("before_after.csv")
    return names


def invalidate_pair(root, level):
    for name in pair_names(level):
        (root / name).unlink(missing_ok=True)


def invalidate_checkpoint(root, level):
    """Invalidate before publishing a checkpoint. Abort replacement on cleanup error."""
    for pair in (2, 3):
        if level in (pair - 1, pair):
            invalidate_pair(root, pair)
    # Both shear diagnostics use D1 physical volumes.
    if level == 1:
        for suffix in (".json", "_shear_average.csv"):
            (root / ("D2_D3" + suffix)).unlink(missing_ok=True)
    for field in ("von_mises", "compression", "tension", "shear", "shear_yz", "shear_xz"):
        (root / f"D{level}_{field}_psi.png").unlink(missing_ok=True)


def _line(t, width):
    """Cardinal Hermite basis from Lagrange products, independent of basis.py."""
    nodes = np.arange(4) / 3
    u = t[:, None] - nodes
    L = np.ones_like(u)
    dL = np.zeros_like(u)
    slope = np.zeros(4)
    for i in range(4):
        for j in range(4):
            if i == j:
                continue
            w = 1 / (nodes[i] - nodes[j])
            slope[i] += w
            dL[:, i] = w * (L[:, i] + u[:, j] * dL[:, i])
            L[:, i] *= u[:, j] * w
    v = np.stack(((1 - 2*slope*u)*L**2, width*u*L**2), -1)
    g = np.stack(((-2*slope*L**2 + 2*(1-2*slope*u)*L*dL)/width,
                  L**2 + 2*u*L*dL), -1)
    return v.reshape(len(t), 8), g.reshape(len(t), 8)


def reference(points, op, width, offset, size, D, full):
    """Check every stress column, even when the solved field is constant."""
    grid = np.indices((11,)*3).reshape(3, -1).T * 0.1
    nodes = np.indices((4,)*3).reshape(3, -1).T
    extra = nodes[((nodes == 1) | (nodes == 2)).any(axis=1)] / 3
    canonical = np.vstack((grid, extra))
    if not np.array_equal(points, canonical):
        raise ValueError("Unexpected sample positions or ordering")
    t = (offset + canonical * size) / width
    factors = [_line(x, w) for x, w in zip(t.T, width)]
    n = 6 if full else 2
    if op.shape != (1536, 1387*n) or not np.isfinite(op).all():
        raise ValueError("Invalid stress operator")
    actual = op.reshape(512, 3, 1387, n)
    expected = np.zeros((512, 3, 1387, n))
    for axis in range(3):
        a, b, c = [f[int(i == axis)] for i, f in enumerate(factors)]
        grad = (a[:, :, None, None] * b[:, None, :, None] *
                c[:, None, None, :]).reshape(1387, 512).T
        if full:
            for normal in range(3):
                expected[:, axis, :, normal] = grad * D[normal, axis]
            # Engineering shear sums the two transverse derivatives.
            for col, (i, j) in enumerate(((0, 1), (1, 2), (0, 2)), 3):
                if axis in (i, j):
                    expected[:, i+j-axis, :, col] = grad * D[col, col]
        else:
            expected[:, axis, :, 0] = grad * D[2, axis]
            if axis:
                expected[:, 3-axis, :, 1] = grad * D[4, 4]
    for j in range(n):
        if not np.allclose(actual[..., j], expected[..., j], atol=1e-5, rtol=1e-9):
            raise ValueError(f"Incorrect stress sample or component {j} in operator")
    return expected.reshape(1536, -1)


def reference_stress(mesh, field, ids, ref):
    """Gather independently from the original VTK corner of each cell."""
    origins = mesh.xyz[mesh.cells[ids, 0]]
    starts = [6*np.searchsorted(axis, x) for axis, x in zip(mesh.axes, origins.T)]
    i, j, k = (s[:, None] + np.arange(8) for s in starts)
    local = field[i[:, :, None, None], j[:, None, :, None], k[:, None, None, :]]
    # Use the opposite corner from the production gather. A constant field has
    # zero derivatives. Only value entries carry a rigid translation.
    local[:, ::2, ::2, ::2, :] -= local[:, -2, -2, -2, :].copy()[:, None, None, None, :]
    return (local.reshape(len(ids), 1536) @ ref).reshape(len(ids), 1387, -1)


def verify_values(mesh, field, ids, ref, values):
    if values.shape != (len(ids), 1387, 3) or not np.isfinite(values).all():
        raise ValueError("Missing or invalid point or component")
    if ref.ndim == 3:
        stress = ref[..., [2, 4]]
    else:
        stress = reference_stress(mesh, field, ids, ref)
    zz, yz = stress.transpose(2, 0, 1)
    for j, expected in enumerate((np.maximum(zz, 0), np.maximum(-zz, 0), np.abs(yz))):
        # Cross-check only. Original unrounded readings decide eligibility and failure.
        if not np.allclose(values[..., j], expected, atol=1e-7, rtol=1e-9):
            raise ValueError("Stress mismatch at a beam point or component")


def file_hash(path):
    with path.open("rb") as stream:
        h = sha256()
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
        return h.hexdigest()


def validate_pair(root, level, report, mesh, stamp, points, references=None):
    """Reconcile both saved evidence files before granting a pair decision."""
    def check(ok):
        if not ok:
            raise ValueError(f"Inconsistent or incomplete D{level-1}/D{level} evidence")

    prefix = root / f"D{level-1}_D{level}"
    check(report["pair"] == prefix.name and report["stamp"] == stamp)
    for ext in (".csv", ".npz"):
        path = prefix.with_suffix(ext)
        check(path.is_file() and report["sha256"][ext] == file_hash(path))
    ids = np.flatnonzero(mesh.beam)
    n = len(ids)
    total = n * 1387
    check(n > 0 and report["beam_cells"] == n and report["samples_per_component"] == total
          and report["beam_nodes"] == len(np.unique(mesh.cells[ids]))
          and report["limit_pct"] == 2 and report["floor_psi"] == 3)
    with np.load(prefix.with_suffix(".npz")) as data:
        check(data["stamp"].item() == stamp and np.array_equal(data["ids"], ids))
        snapshot = json.loads(data["summary"].item())
        check(all(report[k] == value for k, value in snapshot.items()))
        counts, worst, where = data["counts"], data["worst"], data["where"]
        bits = data["failed_bits"]
        check(counts.shape == (2, n, 3) and counts.dtype.kind in "iu"
              and bits.shape == (n, 3, 174) and bits.dtype == np.uint8
              and worst.shape == where.shape == (n, 3) and where.dtype.kind in "iu"
              and (where >= 0).all() and (where < 1387).all() and (worst >= 0).all()
              and (counts >= 0).all() and (counts[1] <= counts[0]).all()
              and (counts[0] <= 1387).all() and not (bits[..., -1] & 31).any()
              and np.array_equal(worst > 2, counts[1] > 0))
        for start in range(0, n, 4096):
            batch = slice(start, start+4096)
            check(np.array_equal(np.bitwise_count(bits[batch]).sum(2), counts[1, batch]))
        bad = (worst > 2).any(axis=1)
        passed = not bad.any() and (references is None or bool(counts[0].any(axis=0).all()))
        check(report["failed_cells"] == int(bad.sum()) and report["passed"] is passed)
        for j, name in enumerate(("tension", "compression", "shear")):
            item = report[name]
            eligible, failed = map(int, counts[:, :, j].sum(axis=1))
            i = worst[:, j].argmax()
            value = worst[i, j]
            xyz = mesh.lo[ids[i]] + mesh.h[ids[i]] * points[where[i, j]]
            check(item["eligible"] == eligible and item["below_floor"] == total - eligible
                  and item["failed"] == failed and item["passed"] is (failed == 0 and (references is None or eligible > 0))
                  and item["failed_cells"] == int((worst[:, j] > 2).sum())
                  and item["max_pct"] == (float(value) if np.isfinite(value) else "infinite")
                  and item["element"] == ids[i] and np.array_equal(item["xyz"], xyz))

    with prefix.with_suffix(".csv").open() as stream:
        header = "element_id,tension_pct,compression_pct,shear_pct"
        if references is not None:
            header += ",tension_failed,compression_failed,shear_failed"
        check(stream.readline().strip() == header)
        for i in np.flatnonzero(bad):
            if references is None:
                expected = "%d,%.12g,%.12g,%.12g" % (ids[i], *worst[i])
            else:
                expected = "%d,%.17g,%.17g,%.17g,%d,%d,%d" % (
                    ids[i], *worst[i], *(counts[1,i] > 0))
            check(stream.readline().strip() == expected)
        check(not stream.read())
    if references is not None:
        rows = report["sampled_psi"]
        check(report["references_psi"] == references and len(rows) == 2)
        for row in rows:
            check(set(row) == set(references) | {"tension_transverse_unrated"}
                  and all(np.isfinite(x) and x >= 0 for x in row.values()))
        within = all(row[k] <= limit for row in rows for k, limit in references.items())
        check(report["within_references"] is within)
    return passed


@contextmanager
def result_lock(root):
    """Serialize writers across processes, releasing automatically on process exit."""
    import os
    with (root.parent / ("." + root.name + ".lock")).open("a+b") as stream:
        if os.name == "nt":
            import msvcrt
            stream.seek(0)
            msvcrt.locking(stream.fileno(), msvcrt.LK_NBLCK, 1)
        else:
            import fcntl
            fcntl.flock(stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
        yield


@contextmanager
def publication(root, levels, *, checkpoint=None):
    """Stage on the same volume. Restore all previous artifacts on commit error."""
    with result_lock(root), TemporaryDirectory(dir=root, prefix=".compare-") as tmp:
        stage = Path(tmp)
        yield stage
        ready = sorted(stage.iterdir(), key=lambda p: p.name in ("report.json", "study.json"))
        names = set()
        if checkpoint is not None:
            levels = [i for i in (2, 3) if checkpoint in (i-1, i)]
            if checkpoint == 1:
                names.update(("D2_D3.json", "D2_D3_shear_average.csv"))
            names.update(f"D{checkpoint}_{field}_psi.png"
                         for field in ("von_mises", "compression", "tension", "shear", "shear_yz", "shear_xz"))
        for level in levels:
            names.update(pair_names(level))
        names.update(p.name for p in ready)
        # Keep the backup outside the temporary tree if rollback itself fails.
        backup = root / (stage.name + "-rollback")
        backup.mkdir()
        moved, installed = [], []
        try:
            for name in sorted(names):
                path = root / name
                if path.exists():
                    path.replace(backup / name)
                    moved.append(name)
            for src in ready:
                src.replace(root / src.name)
                installed.append(src.name)
        except BaseException:
            for name in reversed(installed):
                (root / name).unlink(missing_ok=True)
            for name in moved:
                (backup / name).replace(root / name)
            backup.rmdir()
            raise
        shutil.rmtree(backup)


@lru_cache(maxsize=512)
def _exact_line(t, width):
    """Rational cubic Lagrange products give degree-seven Hermite functions."""
    v, g = [], []
    nodes = [Fraction(i, 3) for i in range(4)]
    for x in nodes:
        L, derivative, slope = 1, 0, 0
        for y in nodes:
            if y != x:
                derivative = (L + derivative*(t-y))/(x-y)
                L *= (t-y)/(x-y)
                slope += 1/(x-y)
        u = t-x
        v.extend(((1-2*slope*u)*L*L, width*u*L*L))
        g.extend((2*L*((1-2*slope*u)*derivative-slope*L)/width,
                  L*L+2*u*L*derivative))
    return v, g


def _affine_gradient(jets, width):
    """Compatibility hook: never replace stored Hermite DOFs with an affine fit."""
    return None


@lru_cache(maxsize=8192)
def _line_derivative(data, t, width, values_only):
    slopes = tuple(Fraction(x) for x in data[1::2])
    origin = Fraction(data[0])
    differences = [Fraction(x) - origin for x in data[::2]]
    if not any(differences) and not any(slopes):
        return Fraction(0)
    # At a support the physical slope is already an independent DOF.
    if (3*t).denominator == 1:
        return slopes[int(3*t)]
    # Retain the full seventh-degree Hermite field for general displacements
    # and for every line involving a transverse derivative.
    g = _exact_line(t, width)[1]
    return sum(d*a + s*b for d,s,a,b in zip(differences, slopes, g[::2], g[1::2]))


def precise_stress(jets, width, offset, size, point, D, affine, *, rational=False, scheduled=True):
    """Recover all signed stresses at the original one-sided physical point."""
    widths = [Fraction(float(x)) for x in width]
    coords = [(Fraction(float(d)) + Fraction(float(k)) *
               (Fraction(float(t)).limit_denominator(10) if scheduled else Fraction(float(t))))/w
              for w,d,k,t in zip(widths, offset, size, point)]
    shapes = [_exact_line(t,w)[0] for t,w in zip(coords,widths)]

    def derivative(axis, component):
        field = np.moveaxis(jets[..., component], axis, 0)
        first, second = [v for i,v in enumerate(shapes) if i != axis]
        value = Fraction(0)
        for j, a in enumerate(first):
            if not a:
                continue
            for k, b in enumerate(second):
                if b:
                    line = tuple(field[:,j,k].tolist())
                    value += a*b*_line_derivative(line, coords[axis], widths[axis],
                                                   j % 2 == k % 2 == 0)
        return value

    strain = [derivative(i,i) for i in range(3)]
    strain.extend(derivative(i,j)+derivative(j,i) for i,j in ((0,1),(1,2),(0,2)))
    result = [sum(Fraction(float(w))*x for w,x in zip(row,strain) if w) for row in D]
    return result if rational else np.asarray(result, dtype=float)


def _precise_qoi(jets, width, offset, size, point, D, affine):
    stress = precise_stress(jets, width, offset, size, point, D, affine)
    zz, yz = stress[2], stress[4]
    return max(zz, 0.), max(-zz, 0.), abs(yz)


def threshold_candidates(old, new):
    peak = np.maximum(old, new)
    guard = 1e-7 + 1e-9*peak
    # Select tiny positive denominators for recomputation, never for clipping.
    return ((abs(peak-3.) <= guard) |
            ((peak >= 3.) & (abs(abs(new-old)-.02*old) <= 3*guard)) |
            ((old > 0.) & (old <= 1e-8) & (new >= 3.)))


def resolve_thresholds(old, new, coarse, fine, h, k, d, points, D, decisions=None):
    """Re-evaluate borderline points. The trigger never changes the acceptance limits."""
    near = threshold_candidates(old, new)
    rows, samples = np.nonzero(near.any(axis=2))
    if not len(rows):
        return 0
    left = coarse().reshape(-1,8,8,8,3)
    right = fine().reshape(-1,8,8,8,3)
    for row, sample in zip(rows, samples):
        def exact(jets, width, offset):
            stress = precise_stress(jets[row], width, offset, k, points[sample], D,
                                    None, rational=True)
            return max(stress[2], 0), max(-stress[2], 0), abs(stress[4])
        a, b = exact(left, h, d), exact(right, k, np.zeros(3))
        for j in np.flatnonzero(near[row, sample]):
            pos = row, sample, j
            old[pos], new[pos] = float(a[j]), float(b[j])
            if decisions is not None:
                eligible = max(a[j], b[j]) >= 3
                pct = 0.
                if eligible:
                    ratio = 100 * abs(b[j]-a[j]) / a[j] if a[j] else np.inf
                    pct = float(ratio)
                    # Preserve the decision if a strict exceedance rounds to 2.
                    if ratio > 2 and pct == 2.:
                        pct = np.nextafter(2., np.inf)
                decisions[pos] = eligible, pct
    return len(rows)


def apply_decisions(eligible, pct, decisions):
    for pos, (keep, change) in decisions.items():
        eligible[pos], pct[pos] = keep, change
