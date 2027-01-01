# redwood_1500/shear_average.py
"""Supplementary D1-volume mean absolute shear. Never changes pointwise status."""

from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext
from time import perf_counter
import numpy as np
if __package__:
    from .stage_progress import timed
else:
    from stage_progress import timed
if __package__:
    from .compare import load, local, operator, screen, LIMIT, compare
else:
    from compare import load, local, operator, screen, LIMIT, compare
if __package__:
    from .mesh import RESULTS, parents, require, read
else:
    from mesh import RESULTS, parents, require, read
from threadpoolctl import threadpool_limits


if __package__:
    from . import compare as model
else:
    import compare as model


parents = model.parents


def means(mesh, field, order, *, details=False, workers=0, label="Shear integration"):
    # Integrate the magnitude before averaging so opposite signs cannot cancel.
    x, w = np.polynomial.legendre.leggauss(order)
    pts = np.indices((order,) * 3).reshape(3, -1).T
    weights = w[pts].prod(axis=1) / 8
    out = np.full(len(mesh.cells), np.nan)
    resolved = np.zeros(len(mesh.cells),bool)
    require(type(workers) is int and 0 <= workers <= 22, "Invalid shear worker count")
    total = int(mesh.beam.sum())
    done = 0
    started = perf_counter()
    print(f"{label} | {total:,} beam cells, {workers or 1} batch workers", flush=True)
    with (threadpool_limits(1, user_api="blas") if workers else nullcontext()), (
            ThreadPoolExecutor(workers) if workers else nullcontext()) as pool:
        for h, group in mesh.groups:
            ids = group[mesh.beam[group]]
            if not len(ids):
                continue
            op = operator((x[pts] + 1) / 2, h)[:, 1::2].copy()
            plan = model.tensor.factors(h,np.zeros(3),h,nodes=model.integration.NODES)

            def process(batch):
                jets = local(mesh,field,batch)
                low = abs(jets @ op) @ weights
                high = model.tensor.primary(jets,plan)[...,4]
                return batch, model.integration.integrate(low,high)

            batches = (ids[start:start+128] for start in range(0,len(ids),128))
            for batch, result in model.coverage_checks._ordered(pool,process,batches,max(1,2*workers)):
                out[batch], resolved[batch] = result
                done += len(batch)
                if done % 8192 < len(batch) or done == total:
                    rate = done / max(perf_counter()-started,1.e-9)
                    print(f"{label} | {done:,}/{total:,} cells ({100*done/total:.1f}%), "
                          f"{rate:.0f} cells/s, {(total-done)/rate/60:.1f} min left in integration", flush=True)
    require(done == total, "Incorrect shear integration visit count")
    require(np.isfinite(out[mesh.beam]).all(), "Incomplete integration")
    if details:
        return out,resolved
    require(resolved[mesh.beam].all(), "Unresolved shear integration")
    return out


import json
import argparse
if __package__:
    from .compare import pair_stamp, checks, POINTS, REFERENCES, study_status, validate_pair, in_patch, pair_status
else:
    from compare import pair_stamp, checks, POINTS, REFERENCES, study_status, validate_pair, in_patch, pair_status
if __package__:
    from .hex64 import LOAD
else:
    from hex64 import LOAD


def volume_means(base, level, *, details=False, workers=0):
    with timed(f"D{level} shear diagnostic | loading checkpoint and verifying equilibrium"):
        m, v = load(level)
    ids = np.flatnonzero(m.beam)
    parent = ids if level == 1 else parents(base, m, ratio=2**(level-1))[1]
    volume = m.h[ids].prod(axis=1)
    patch = in_patch(m, ids)
    require(
        np.array_equal(patch, in_patch(base, parent)), "Patch crosses parent boundary"
    )
    cells = np.flatnonzero(base.beam)
    weights = np.bincount(parent, volume, minlength=len(base.cells))[cells]
    np.testing.assert_allclose(weights, base.h[cells].prod(axis=1), rtol=1e-12, atol=0)
    label = f"D{level} mean absolute YZ shear"
    with timed(label):
        values, resolved = means(m,v,6,details=True,workers=workers,label=label)
    valid = np.bincount(parent[~resolved[ids]],minlength=len(base.cells))[cells] == 0
    result = (
        np.bincount(parent, volume * values[ids], minlength=len(base.cells))[
            cells
        ]
        / weights
    )
    if details:
        return result,valid
    require(valid.all(), "Unresolved shear integration")
    return result


def strict_pass(report):
    return (report["passed"] is True and report["failed_cells"] == 0
            and all(report[key]["passed"] is True and report[key]["failed"] == 0
                    for key in ("tension", "compression", "shear")))


def assess(level, output=None, *, workers=0):
    if output is None:
        with checks.publication(RESULTS, [level]) as stage:
            return assess(level, stage, workers=workers)
    report = compare(level, output, workers=workers) if workers else compare(level, output)
    prefix = output / report["pair"]
    with timed(f"{prefix.name} | checking mesh, failure locations and evidence stamp"):
        base = read(1)
        m = read(level)
        with np.load(prefix.with_suffix(".npz")) as data:
            require(data["stamp"] == pair_stamp(level), "Comparison changed")
            ids = data["ids"]
            failures = data["worst"][:, 2] > LIMIT
            outside = int((failures & ~in_patch(m, ids)).sum())
    del m
    cells = np.flatnonzero(base.beam)
    region = in_patch(base, cells)
    (a,ok_a), (b,ok_b) = [volume_means(base,i,details=True,workers=workers) for i in (level-1,level)]
    resolved = ok_a & ok_b
    eligible, pct = screen(a, b)
    eligible &= resolved
    pct[~resolved] = np.nan
    print(f"{prefix.name} | writing shear CSV and final pair JSON", flush=True)
    np.savetxt(
        str(prefix) + "_shear_average.csv",
        np.c_[cells, base.lo[cells], region, a, b, eligible, pct, ok_a, ok_b],
        delimiter=",",
        fmt="%.14g",
        header="D1_id,x,y,z,patch,old_mean_abs_psi,new_mean_abs_psi,eligible,pct,old_resolved,new_resolved",
        comments="",
    )
    passed = strict_pass(report) and pair_status(report) != "INSUFFICIENT_DATA"
    maximum = float(pct[region].max()) if region.any() and resolved[region].all() else None
    report.update(
        load_lbf=LOAD,
        outside_shear_failures=outside,
        used_patch_average=False,
        unresolved_volumes=int((~resolved).sum()),
        patch_eligible=int(eligible[region].sum()),
        patch_max_pct="infinite" if maximum == np.inf else maximum,
        qoi_pass=passed,
    )
    require(report["stamp"] == pair_stamp(level), "State changed")
    prefix.with_suffix(".json").write_text(
        json.dumps(report, indent=2, allow_nan=False)
    )
    print(
        report["pair"],
        "Legacy primary scheduled QoI pass",
        passed,
        "outside shear failures",
        outside,
        "patch max %",
        report["patch_max_pct"],
        "within stress references",
        report["within_references"],
    )


    return pair_status(report)


def checked_pair(source, i):
    r = json.loads((source / f"D{i-1}_D{i}.json").read_text())
    require(r["stamp"] == pair_stamp(i) and r["load_lbf"] == LOAD, "Stale results")
    require("qoi_pass" in r and r["status"] == pair_status(r), "Missing or stale decision")
    validate_pair(source, i, r, read(i), pair_stamp(i), POINTS, REFERENCES)
    return r


def retire_study():
    from uuid import uuid4
    prior = RESULTS / "study.json"
    if prior.exists():
        prior.replace(RESULTS / f"study.invalid-{uuid4().hex}.json")


def require_checkpoints():
    for level in (1,2,3):
        path = RESULTS / f"D{level}.npz"
        if not path.is_file():
            retire_study()
            raise FileNotFoundError(path)


def finish(output=None, *, workers=0):
    if output is None:
        with checks.publication(RESULTS, []) as stage:
            status = finish(stage, workers=workers)
        if status != "PASS":
            raise SystemExit(2)
        return status
    # Revalidate the fields themselves, including the first pair on a D3-only run.
    require_checkpoints()
    try:
        states = []
        for level in (1,2,3):
            with timed(f"Common | checking D{level} mesh, checkpoint and equilibrium"):
                states.append(load(level))
    except (ValueError, KeyError, EOFError, FileNotFoundError):
        retire_study()
        raise
    pairs = []
    for i in (2, 3):
        name = f"D{i - 1}_D{i}.json"
        source = output if (output / name).exists() else RESULTS
        try:
            with timed(f"Common | validating {name} and packed evidence"):
                pairs.append(checked_pair(source, i))
        except (ValueError, KeyError, FileNotFoundError, TypeError):
            # Only invalid live evidence disproves a prior published decision.
            if source == RESULTS:
                retire_study()
            raise
    common = model.coverage_checks.common(model,states,output,workers=workers)
    require(all(r["stamp"] == pair_stamp(i) for i, r in enumerate(pairs, 2)),
            "Inputs changed during final verification")
    status = study_status(pairs,common)
    result = dict(status=status, common_d3=common, verification="PENDING",
                  verified_pass=False, pairs=pairs, **model.qoi_reporting.study_fields(pairs, common))
    (output / "study.json").write_text(json.dumps(result, indent=2, allow_nan=False))
    model.qoi_reporting.print_study(result)
    return status


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--pair", type=int, choices=[2, 3])
    mode.add_argument("--refresh", action="store_true",
                      help="Recompute and publish both pairs together from verified checkpoints")
    mode.add_argument("--finalize", action="store_true", help="Validate already-published pairs and compute common grids")
    parser.add_argument("--pairs-only", action="store_true", help="Publish each pair independently; do not publish a study")
    parser.add_argument("--workers", type=int, choices=range(23), default=0)
    args = parser.parse_args()
    if args.finalize and args.pairs_only:
        parser.error("--pairs-only cannot be used with --finalize")
    levels = [] if args.finalize else [2, 3] if args.refresh else [args.pair]
    with threadpool_limits(6):
        if args.pairs_only:
            # Each complete pair is published atomically; the normal pair
            # invalidation removes any old study/common evidence. No partial PASS.
            if args.refresh:
                require_checkpoints()
            statuses = []
            for level in levels:
                with checks.publication(RESULTS, [level]) as output:
                    statuses.append(assess(level, output, workers=args.workers))
                    print(f"D{level-1}_D{level} | publishing completed pair files", flush=True)
            status = model.qoi_reporting.combine(*statuses)
            print("Pair evidence published; common validation and full replay remain pending", flush=True)
        else:
            with checks.publication(RESULTS, levels) as output:
                if args.refresh:
                    require_checkpoints()
                for level in levels:
                    status = assess(level, output, workers=args.workers)
                if args.finalize or 3 in levels:
                    status = finish(output, workers=args.workers)
    if status != "PASS":
        raise SystemExit(2)
