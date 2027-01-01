"""Stored-field diagnostics. Full replay records verification in study.json."""
import argparse
from contextlib import contextmanager
import json
import os
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits
if __package__:
    from .stage_progress import timed
else:
    from stage_progress import timed


@contextmanager
def stored_field(checks):
    """Retain all displacement and slope DOFs in the rational recheck."""
    line, affine = checks._line_derivative, checks._affine_gradient
    try:
        checks._line_derivative = lambda data,t,w,values_only: line(data,t,w,False)
        checks._affine_gradient = lambda jets,width: None
        yield
    finally:
        checks._line_derivative, checks._affine_gradient = line, affine


def probe(c):
    k = np.full(3,.125)
    q = np.nextafter(3./c.D[4,4],0.)
    v = np.zeros((8,8,8,3))
    z = .001 + np.arange(4)/3*k[2]*q
    z[1] = np.nextafter(z[1],np.inf)
    v[::2,::2,::2,1] = z
    v[::2,::2,1::2,1] = q
    centered = v.copy()
    centered[::2,::2,::2] -= v[0,0,0]
    raw = (centered.ravel() @ c.operator(c.POINTS,k)).reshape(1,1387,2)
    def evaluate(label):
        b = c.components(raw)
        a = np.zeros_like(b)
        n = c.checks.resolve_thresholds(a,b,lambda:np.zeros_like(v),lambda:v,
                                        2*k,k,np.zeros(3),c.POINTS,c.D)
        eligible,pct = c.screen(a,b)
        print(label,"rechecked",n,"shear at t=0.1",b[0,1,2],
              "eligible",eligible[...,2].sum(),"failed",(pct[...,2]>2).sum())
    evaluate("Synthetic current (patched)")
    with stored_field(c.checks):
        evaluate("Synthetic stored field")


def constraints(m,v,level):
    if __package__:
        from .fast import PARITY
    else:
        from fast import PARITY
    raw = m.grid.cells_dict[12]
    if (raw.dtype.kind not in "iu" or raw.min() < 0 or raw.max() >= len(m.xyz)
            or not np.array_equal(raw,m.cells)):
        raise ValueError(f"D{level} invalid or narrowed VTK connectivity")
    start = 6*np.searchsorted(m.axes[2],-1)
    if np.count_nonzero(v[:,:,:start]):
        raise ValueError(f"D{level} nonzero deep clamp")
    for axis,signs in enumerate(PARITY):
        values = np.moveaxis(v,axis,0)
        for i in range(0,len(values)//2,2):
            for slope in (0,1):
                other = values[len(values)-2-i+slope]
                if not np.array_equal(values[i+slope],other*(-signs if slope else signs)):
                    raise ValueError(f"D{level} symmetry mismatch at axis {axis}, index {i+slope}")
    print(f"D{level} original connectivity, deep clamp and reflection checks passed")


def replay(c, root, *, workers=0):
    from tempfile import NamedTemporaryFile
    summary = root / "study.json"
    with c.checks.result_lock(root):
        study = json.loads(summary.read_bytes())

        def record(state):
            study.update(verification=state,
                         verified_pass=state == "VERIFIED" and study["status"] == "PASS")
            with NamedTemporaryFile(dir=root, delete=False, mode="w") as stream:
                json.dump(study, stream, indent=2, allow_nan=False)
            Path(stream.name).replace(summary)

        record("RUNNING")
        try:
            if workers:
                _verify(c, root, workers=workers)
            else:
                _verify(c, root)
        except BaseException:
            record("FAILED")
            raise
        record("VERIFIED")


def _verify(c,root,*,workers=0):
    if __package__:
        from . import audit_round5 as r5
    else:
        import audit_round5 as r5
    summary = root / "study.json"
    snapshot = summary.read_bytes()
    study = json.loads(snapshot)
    stamps = [c.pair_stamp(i) for i in (2,3)]
    checked = set()
    load = c.load
    def verified(level):
        with timed(f"Audit | checking D{level} mesh, checkpoint and equilibrium"):
            m,v = load(level)
        if level not in checked:
            constraints(m,v,level)
            checked.add(level)
        return m,v
    errors = 0
    c.load = verified
    try:
        with stored_field(c.checks):
            for i in (2,3):
                name = f"D{i-1}_D{i}"
                report = json.loads((root/(name+".json")).read_text())
                if (report != study["pairs"][i-2] or report["stamp"] != stamps[i-2]
                        or report["qoi_pass"] is not report["passed"]
                        or report["used_patch_average"] is not False
                        or report["load_lbf"] != 1500):
                    raise ValueError("Inconsistent study metadata: "+name)
                errors += r5.replay(c,root,i,False)
        common = c.coverage_checks.common(c,[verified(i) for i in (1,2,3)],root,replay=True,workers=workers)
        if common != study["common_d3"]:
            raise ValueError("Three-density summary mismatch")
    finally:
        c.load = load
    if (snapshot != summary.read_bytes() or stamps != [c.pair_stamp(i) for i in (2,3)]
            or study["status"] != c.study_status(study["pairs"],common)):
        raise ValueError("Changed or contradictory study")
    if errors:
        raise SystemExit(f"Review {errors} cell-component discrepancies")
    c.qoi_reporting.validate_fields(study, c.qoi_reporting.study_fields(study["pairs"], common))
    c.qoi_reporting.print_study(study)
    print("Stored-field QoI replay agrees with legacy project screen",study["status"])


def select_results(compare, mesh, solve):
    external = os.environ.get("FEM_HEX64_OUTPUT_ROOT")
    if external:
        folder = Path(external) / "redwood_1500" / ("yz_refined" if mesh.REFINED else "original")
        if not folder.is_absolute() or not folder.is_dir():
            raise ValueError(f"Missing or invalid audit results directory: {folder}")
        compare.RESULTS = solve.RESULTS = mesh.RESULTS = folder
    return compare.RESULTS


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--workers", type=int, choices=range(23), default=0, help="Common-grid batch workers; dense pair replay stays independent")
    args = parser.parse_args()
    os.environ["HEX64_MESH"] = "refined"
    if __package__:
        from . import compare, mesh, solve
    else:
        import compare, mesh, solve
    root = select_results(compare, mesh, solve)
    print("Audit results directory", root, flush=True)
    with threadpool_limits(4,user_api="blas"):
        probe(compare)
        if args.full:
            replay(compare,root,workers=args.workers)
