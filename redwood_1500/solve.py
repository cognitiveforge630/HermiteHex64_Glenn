# redwood_1500/solve.py
"""Default to planning. Solves require the explicit --solve flag."""

import argparse, time, psutil, numba
from hashlib import sha256
import numpy as np
from scipy.sparse.linalg import cg, LinearOperator
from threadpoolctl import threadpool_limits
if __package__:
    from .mesh import read, RESULTS, HERE, require
else:
    from mesh import read, RESULTS, HERE, require
if __package__:
    from . import hex64
else:
    import hex64
if __package__:
    from .hex64 import System, support
else:
    from hex64 import System, support


# Load the shared checks without changing imports for this variant's solver.
from importlib.util import module_from_spec, spec_from_file_location
_spec = spec_from_file_location("study_checks", HERE.parent / "study_checks.py")
checks = module_from_spec(_spec)
_spec.loader.exec_module(checks)


_SOURCE = checks.source_id(HERE)
_PARAMETERS = checks.physics(hex64, trace=False)


def fingerprint(m, *, previous=False):
    require(checks.source_id(HERE) == _SOURCE and
            checks.physics(hex64, trace=False) == _PARAMETERS,
            "Solver source or parameters changed. Restart Python.")
    require(len(m.axes) == 3 and all(
        np.array_equal(axis, np.unique(column)) for axis, column in zip(m.axes, m.xyz.T)
    ), "Solver axes disagree with mesh coordinates")
    def identity(source, include_axes):
        d = sha256((source + _PARAMETERS).encode())
        for a in (m.xyz, m.cells, m.free):
            d.update(a.tobytes())
        if include_axes:
            for axis in m.axes:
                d.update(axis.tobytes())
        return d.hexdigest()

    if not previous:
        return identity(_SOURCE, True)
    # Only the last revision and newer include the axes in their digest.
    keys = []
    source = checks.prior_source_id(_SOURCE)
    while source is not None:
        keys.append(identity(source, not keys))
        source = checks.prior_source_id(source)
    return tuple(keys)


def field_shape(m):
    return tuple(2 * len(support(a)) for a in m.axes) + (3,)


def plan(m):
    x, y, z = map(support, m.axes)
    n = len(x) * len(y) * len(z)
    free = n * 24 - 24 * len(x) * len(y) * (z < -1).sum()
    print(
        f"{len(m.cells):,} Hex64 | {n:,} supports | {free:,} free DOFs | one full vector {24 * n * 8 / 2**30:.2f} GiB",
        flush=True,
    )
    return free


def save(m, i, interval):
    # Check nested output creation and write access before spending time on PCG.
    from tempfile import TemporaryFile, NamedTemporaryFile
    from pathlib import Path
    model = fingerprint(m)

    RESULTS.mkdir(parents=True, exist_ok=True)
    with TemporaryFile(dir=RESULTS) as probe:
        probe.write(b"ok")
        probe.flush()
    started = time.perf_counter()
    needed = 7 * 24 * 8 * np.prod([len(support(a)) for a in m.axes])
    available = psutil.virtual_memory().available
    print(
        f"Estimated RAM budget {needed / 2**30:.1f} GiB, available {available / 2**30:.1f} GiB. Building quarter operator...",
        flush=True,
    )
    require(
        available > needed,
        "Insufficient available memory for the estimated working set",
    )
    system = System(m.axes, quarter=True)
    b = system.b
    norm = np.linalg.norm(b)
    print(
        f"D{i}: {len(b):,} symmetry-reduced unknowns. PCG target 1e-10, initial relative residual 1.0",
        flush=True,
    )
    A = LinearOperator((len(b),) * 2, matvec=system.action, dtype=float)
    P = LinearOperator(A.shape, matvec=system.precondition, dtype=float)
    steps = 0

    def progress(x):
        nonlocal steps
        steps += 1
        if steps == 1 or steps % interval == 0:
            current = np.linalg.norm(A @ x - b) / norm
            t = time.perf_counter() - started
            print(
                f"D{i}  iter {steps}/20000  relative residual {current:.4e}  target 1e-10  elapsed {t / 60:.1f} min  {t / steps:.2f} s/iter",
                flush=True,
            )

    u, info = cg(A, b, M=P, rtol=1e-10, maxiter=20000, callback=progress)
    imbalance = A @ u - b
    residual = np.linalg.norm(imbalance) / norm
    scaled = checks.check_scaled_residual(system, imbalance)
    del imbalance
    print("Preconditioned relative residual", scaled, flush=True)
    require(info == 0 and residual <= 1e-8, f"CG stopped {info}, residual {residual}")
    if __package__:
        from .fast import reconstruct
    else:
        from fast import reconstruct

    print(f"Converged after {steps} iterations. Restoring full field...", flush=True)
    v = reconstruct(system.expand(u))
    checks.check_field(v, field_shape(m))
    if __package__:
        from .fast import PARITY
    else:
        from fast import PARITY
    checks.check_constraints(v, m.axes, hex64, PARITY)
    require(steps > 0, "Invalid solver iteration count")
    require(model == fingerprint(m), "Model changed during solve")
    digest = checks.field_digest(v, model, _PARAMETERS, i, float(residual), steps)
    with NamedTemporaryFile(dir=RESULTS, suffix=".tmp.npz", delete=False) as handle:
        tmp = Path(handle.name)
    try:
        np.savez(tmp, v=v, model=model, parameters=_PARAMETERS, version=2,
                 level=i, digest=digest, residual=residual, steps=steps)
        require(model == fingerprint(m), "Model changed during checkpoint write")
        with checks.publication(RESULTS, [], checkpoint=i) as stage:
            require(model == fingerprint(read(i)), "Mesh changed during solve")
            tmp.replace(stage / f"D{i}.npz")
    finally:
        tmp.unlink(missing_ok=True)
    print("Saved", RESULTS / f"D{i}.npz", flush=True)
    print("Quarter-system true relative residual", residual, flush=True)


def load(i):
    m = read(i)
    with np.load(RESULTS / f"D{i}.npz") as data:
        v = data["v"]
        checks.check_field(v, field_shape(m))
        checks.check_checkpoint(data, v, fingerprint(m), _PARAMETERS, i,
                                previous=fingerprint(m, previous=True))
        if __package__:
            from .fast import PARITY
        else:
            from fast import PARITY
        checks.check_constraints(v, m.axes, hex64, PARITY)
        # Apply both residual checks even to allowlisted historical fields.
        checks.verify_equilibrium(v, System(m.axes, quarter=True), scaled=True)
    return m, v


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--solve", action="store_true")
    p.add_argument(
        "--levels", type=int, nargs="+", choices=(1, 2, 3), default=[1, 2, 3]
    )
    p.add_argument("--threads", type=int, default=12)
    p.add_argument("--every", type=int, default=10)
    p.add_argument("--resume", action="store_true")
    args = p.parse_args()
    require(
        args.every > 0 and args.threads > 0, "Positive interval and threads required"
    )
    threads = min(args.threads, numba.config.NUMBA_NUM_THREADS)
    numba.set_num_threads(threads)
    print(RESULTS, "threads", threads)
    with threadpool_limits(threads, user_api="blas"):
        for i in args.levels:
            m = read(i)
            print("D", i)
            plan(m)
            if args.solve:
                if args.resume and (RESULTS / f"D{i}.npz").exists():
                    load(i)
                    print("Verified and reused D", i)
                    continue
                save(m, i, args.every)
