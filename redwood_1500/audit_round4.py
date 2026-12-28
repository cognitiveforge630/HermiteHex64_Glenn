"""Round 4 local stress audit. Default is synthetic. --full uses isolated saved fields."""
import argparse
from types import SimpleNamespace
import numpy as np

SHIFT_IN = 0.001


def shifted(gather):
    def copy():
        jets = gather().copy().reshape(-1, 8, 8, 8, 3)
        jets[:, ::2, ::2, ::2, 1] += SHIFT_IN
        return jets
    return copy


def watch(c):
    """Keep the original study decisions. Probe only candidate points on copies."""
    evaluate, resolve = c.evaluate, c.checks.resolve_thresholds
    stats = dict(samples_per_component=0, rechecked_locations=0,
                 shifted_eligibility_changes=0, shifted_failure_changes=0,
                 tiny_positive_coarse_to_eligible=0, exact_zero_to_eligible=0,
                 material_peaks_near_limit=0)
    refs = []

    def collect(mesh, field, ids, op, peaks, reference, geometry=None):
        # Inspect each batch once, without counting a running peak repeatedly.
        batch = {}
        values = evaluate(mesh, field, ids, op, batch, reference, geometry)
        for key, value in batch.items():
            peaks[key] = max(peaks.get(key, 0.0), value)
        refs.append(batch)
        return values

    def observe(a, b, coarse, fine, h, k, d, points, D, decisions=None):
        if len(refs) != 2:
            raise ValueError("Expected two sets of material peaks")
        stats["material_peaks_near_limit"] += sum(
            abs(row[name] - limit) <= 1e-7 + 1e-9 * limit
            for row in refs for name, limit in c.REFERENCES.items())
        refs.clear()
        stats["samples_per_component"] += a.shape[0] * a.shape[1]
        # Save only the readings selected by the current precision trigger.
        near = c.checks.threshold_candidates(a, b)
        rows, cols = np.nonzero(near.any(axis=2))
        if len(rows):
            x, y = a.copy(), b.copy()
        checked = resolve(a, b, coarse, fine, h, k, d, points, D, decisions)
        if checked != len(rows):
            raise ValueError("Precision trigger changed. Update the audit.")
        stats["rechecked_locations"] += checked
        if checked:
            resolve(x, y, shifted(coarse), shifted(fine), h, k, d, points, D)
            e, p = c.screen(a[rows, cols], b[rows, cols])
            f, q = c.screen(x[rows, cols], y[rows, cols])
            stats["shifted_eligibility_changes"] += int(np.count_nonzero(e != f))
            stats["shifted_failure_changes"] += int(np.count_nonzero((p > 2) != (q > 2)))
        stats["tiny_positive_coarse_to_eligible"] += int(
            np.count_nonzero((a > 0) & (a <= 1e-8) & (b >= 3)))
        stats["exact_zero_to_eligible"] += int(np.count_nonzero((a == 0) & (b >= 3)))
        return checked

    c.evaluate = collect
    c.checks.resolve_thresholds = observe
    return stats


def quick():
    import compare as c
    h = np.array([.25, .125, .25])
    m = SimpleNamespace(axes=[np.array([0.,w]) for w in h], lo=np.zeros((1,3)),
                        cells=np.arange(8)[None,:], xyz=c.CORNERS*h)
    op = c.operator(c.POINTS, h, full=True)
    ref = c.checks.reference(c.POINTS, op, h, np.zeros(3), h, c.D, True)
    z = np.arange(4)/3*h[2]
    G = c.D[4,4]
    stats = watch(c)

    def field(target, shift):
        jets = np.zeros((8,8,8,3))
        if target == "peak":
            jets[::2,::2,::2,1] = (3.00000001*z-(z-.125)**3)/G+shift
            jets[::2,::2,1::2,1] = (3.00000001-3*(z-.125)**2)/G
        else:
            jets[::2,::2,::2,1] = z*(target/G)+shift
            jets[::2,::2,1::2,1] = target/G
        other = c.checks.reference_stress(m, jets, [0], ref)
        peaks = {}
        values = c.evaluate(m, jets, [0], op, peaks, other)
        c.checks.verify_values(m, jets, [0], other, values)
        return jets, values, peaks

    results = []
    for target, shift in (("peak",0.), ("peak",SHIFT_IN), (10.,SHIFT_IN), (160.,0.),
                          (160.00000001, 0.), (159.99999999, 0.)):
        v, a, _ = field(0., shift)
        w, b, peaks = field(target, shift)
        c.checks.resolve_thresholds(a,b,lambda:v,lambda:w,h,h,np.zeros(3),c.POINTS,c.D)
        mask, pct = c.screen(a,b)
        results.append((int(mask[...,2].sum()), int((pct[...,2]>2).sum()),
                        int(np.isinf(pct[...,2]).sum()), peaks["shear_parallel"]))
        print(target, "shift", shift, "eligible", int(mask[...,2].sum()),
              "failed", int((pct[...,2]>2).sum()), "infinite", int(np.isinf(pct[...,2]).sum()),
              "material shear", peaks["shear_parallel"])
    print("Synthetic diagnostics", stats)
    return results, stats


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    if parser.parse_args().full:
        import audit_round3 as runner
        # Reuse the existing isolated checkpoint-copy and preflight workflow.
        runner.watch = watch
        runner.run()
    else:
        quick()
