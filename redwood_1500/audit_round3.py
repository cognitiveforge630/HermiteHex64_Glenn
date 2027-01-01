"""Read-only Round 3 audit of saved refined Redwood states. Never starts CG."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import traceback

HERE = Path(__file__).resolve().parent


def watch(c):
    """Observe primary and reference decisions without changing the study arrays."""
    import numpy as np
    evaluate, screen = c.evaluate, c.screen
    resolve = c.checks.resolve_thresholds
    refs = []
    counts = dict(samples_per_component=0, raw_eligibility_disagreements=0,
                  raw_failure_disagreements=0, precision_rechecks=0,
                  eligibility_changes=0, failure_changes=0, capped_failures=0)

    def collect(mesh, field, ids, op, peaks, reference, geometry=None):
        result = evaluate(mesh, field, ids, op, peaks, reference, geometry)
        refs.append(c.components(reference[..., [2, 4]]))
        return result

    def observe(a, b, *args):
        if len(refs) != 2:
            raise ValueError("Expected exactly two reference fields")
        eligible, pct = screen(a, b)
        other, other_pct = screen(*refs)
        refs.clear()
        counts["samples_per_component"] += a.shape[0] * a.shape[1]
        counts["raw_eligibility_disagreements"] += int(np.count_nonzero(eligible != other))
        counts["raw_failure_disagreements"] += int(np.count_nonzero(
            (pct > c.LIMIT) != (other_pct > c.LIMIT)))
        checked = resolve(a, b, *args)
        counts["precision_rechecks"] += checked
        if checked:
            final, final_pct = screen(a, b)
            counts["eligibility_changes"] += int(np.count_nonzero(eligible != final))
            counts["failure_changes"] += int(np.count_nonzero(
                (pct > c.LIMIT) != (final_pct > c.LIMIT)))
            eligible, pct = final, final_pct
        raw = np.divide(100 * abs(b - a), a, out=np.full_like(a, np.inf), where=a > 0)
        counts["capped_failures"] += int(np.count_nonzero(
            eligible & (raw > c.LIMIT) & (pct <= c.LIMIT)))
        return checked

    c.evaluate, c.checks.resolve_thresholds = collect, observe
    return counts


def smoke():
    import numpy as np
    import compare as c
    from types import SimpleNamespace
    # One affine cell at a physical discontinuity in the screening rule.
    h = np.array([.25, .125, .25])
    m = SimpleNamespace(axes=[np.array([0., w]) for w in h], lo=np.zeros((1, 3)),
                        cells=np.arange(8)[None, :], xyz=c.CORNERS*h)
    op = c.operator(c.POINTS, h, full=True)
    ref = c.checks.reference(c.POINTS, op, h, np.zeros(3), h, c.D, True)
    counts = watch(c)
    for target in (0., 3.000001, 100., 101.999999):
        v = np.zeros((8, 8, 8, 3))
        slope = target/c.D[4, 4]
        v[::2, ::2, ::2, 1] = np.arange(4)/3*h[2]*slope
        v[::2, ::2, 1::2, 1] = slope
        r = c.checks.reference_stress(m, v, [0], ref)
        q = c.evaluate(m, v, [0], op, {}, r)
        c.checks.verify_values(m, v, [0], r, q)
        if target in (0., 100.):
            old, previous = q, v
        else:
            c.checks.resolve_thresholds(old, q, lambda: previous, lambda: v,
                                        h, h, np.zeros(3), c.POINTS, c.D)
            mask, pct = c.screen(old, q)
            if not mask[..., 2].all() or not np.all((pct[..., 2] > 2) == (target == 3.000001)):
                raise ValueError("Affine threshold regression")
            print("Synthetic target", target, "shear skipped", int((~mask[..., 2]).sum()),
                  "shear failed", int((pct[..., 2] > 2).sum()))
    print("Synthetic only", counts)


def run():
    os.environ["HEX64_MESH"] = "refined"
    import compare as c
    import shear_average as sa
    import solve
    from threadpoolctl import threadpool_limits

    source = solve.RESULTS.resolve()
    folder = Path(tempfile.mkdtemp(prefix="round3-", dir=source.parent)).resolve()
    print("Isolated audit folder", folder, flush=True)
    log = folder / "summary.txt"

    def note(message):
        print(message, flush=True)
        with log.open("a", encoding="utf-8") as stream:
            print(message, file=stream)

    try:
        for args in (["-m", "pytest", "-q"], ["solve.py"]):
            cmd = [sys.executable, *args]
            with (folder / "preflight.log").open("ab") as stream:
                note("Running python " + " ".join(args))
                status = subprocess.run(cmd, cwd=HERE.parent, stdout=stream,
                                        stderr=subprocess.STDOUT).returncode
            if status:
                raise RuntimeError("Preflight failed. See preflight.log")
            note("Preflight OK")
        paths = [source / f"D{i}.npz" for i in (1, 2, 3)]
        if shutil.disk_usage(folder).free < sum(p.stat().st_size for p in paths) + 2**30:
            raise RuntimeError("Need space for three checkpoint copies plus 1 GiB")
        # Only call compare after redirecting every writer to a new, private folder.
        c.RESULTS = sa.RESULTS = solve.RESULTS = folder
        staged = []
        try:
            for path in paths:
                staged.append(folder / path.name)
                shutil.copyfile(path, staged[-1])
            counts = watch(c)
            with threadpool_limits(6, user_api="blas"):
                for i in (2, 3):
                    counts.update(dict.fromkeys(counts, 0))
                    sa.assess(i)
                    r = json.loads((folder / f"D{i-1}_D{i}.json").read_text())
                    if counts["samples_per_component"] != r["samples_per_component"]:
                        raise ValueError("Observer sample count mismatch")
                    note(f"D{i-1}->D{i} {counts}")
                    note(str({key: r[key]["max_pct"] for key in c.FIELDS}))
                    note(f"Failed cells {r['failed_cells']}, material {r['within_references']}")
                try:
                    sa.finish()
                except SystemExit as exc:
                    if exc.code != 2:
                        raise
                note("Study " + json.loads((folder / "study.json").read_text())["status"])
        finally:
            for path in staged:
                path.unlink(missing_ok=True)
    except Exception:
        note(traceback.format_exc())
        raise
    finally:
        print("Share", log, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--smoke", action="store_true", help="One synthetic cell only")
    args = parser.parse_args()
    smoke() if args.smoke else run()
