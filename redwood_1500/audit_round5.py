"""Read-only replay of Round 4 evidence. No solve, checkpoint copy or publication."""
import argparse
import json
import os
from pathlib import Path
from time import perf_counter
if __package__:
    from .stage_progress import timed
else:
    from stage_progress import timed

import numpy as np
from threadpoolctl import threadpool_limits


def tally(a, b, decisions=None, *, details=False):
    if a.shape != b.shape or a.shape[1:] != (1387, 3):
        raise ValueError("Incomplete sample array")
    if not all(np.isfinite(x).all() and (x >= 0).all() for x in (a, b)):
        raise ValueError("Invalid magnitudes")
    eligible = (a >= 3) | (b >= 3)
    pct = np.zeros_like(a)
    pct[eligible & (a == 0)] = np.inf
    np.divide(100 * np.abs(b-a), a, out=pct, where=eligible & (a > 0))
    for pos, (keep, change) in (decisions or {}).items():
        eligible[pos], pct[pos] = keep, change
    if details:
        return eligible, pct
    return eligible.sum(1), pct > 2, pct.max(1)


def accumulate_shear(totals, left, right, yz_mask):
    """Independent reduction from reference stresses, including signed reversals."""
    y,x = left[...,4],left[...,5]
    v,u = right[...,4],right[...,5]
    for key,a,b in (("signed_yz",y,v), ("absolute_xz",abs(x),abs(u)),
                    ("resultant",np.hypot(y,x),np.hypot(v,u))):
        mask = yz_mask if key == "signed_yz" else (a >= 3) | (b >= 3)
        item = totals.setdefault(key, dict(eligible=0,failed=0,max_pct=0.))
        if key == "signed_yz":
            item["reversals"] = item.get("reversals",0) + int(
                (mask & (((a<0)&(b>0)) | ((a>0)&(b<0)))).sum())
        denom = abs(a[mask])
        pct = np.divide(100*abs(b[mask]-a[mask]),denom,
                        out=np.full_like(denom,np.inf),where=denom!=0)
        item["eligible"] += int(mask.sum())
        item["failed"] += int((pct>2).sum())
        item["max_pct"] = max(item["max_pct"],float(pct.max(initial=0.)))


def verify_shear(totals, saved):
    if not isinstance(saved,dict) or saved.keys() != totals.keys():
        raise ValueError("Missing supplemental shear")
    for name,item in totals.items():
        peak = item["max_pct"]
        expected = dict(item,status="FAIL" if item["failed"] else
                        "PASS" if item["eligible"] else "INSUFFICIENT_DATA")
        actual = saved[name]
        if not isinstance(actual,dict):
            raise ValueError("Invalid supplemental shear")
        observed = actual.get("max_pct")
        if np.isfinite(peak):
            if (type(observed) not in (int,float) or observed < 0 or
                    not np.isclose(observed,peak,atol=1e-7,rtol=1e-9)
                    or (observed > 2) != (peak > 2)):
                raise ValueError("Supplemental shear maximum mismatch: "+name)
            expected["max_pct"] = observed
        else:
            expected["max_pct"] = "infinite"
        if actual != expected or any(type(actual[k]) is not type(v) for k,v in expected.items()):
            raise ValueError("Supplemental shear mismatch: "+name)


def replay(c, folder, level, quick):
    key = f"D{level-1}_D{level}"
    report = json.loads((folder / (key + ".json")).read_text())
    stamp = c.pair_stamp(level)
    if report["stamp"] != stamp:
        raise ValueError(f"{key} evidence does not match current code and checkpoints")
    coarse, u = c.load(level-1)
    fine, v = c.load(level)
    validator = getattr(c, "validate_pair", c.checks.validate_pair)
    with timed(f"Audit | validating {key} and reading packed evidence"):
        validator(folder, level, report, fine, stamp, c.POINTS, c.REFERENCES)
        with np.load(folder / (key + ".npz")) as data:
            ids, counts, bits, worst = (data[k] for k in ("ids", "counts", "failed_bits", "worst"))
            where = data["where"]
            flags = data["eligible_bits"] if "eligible_bits" in data else None
    # Locate by interior midpoint, independently of the production lower-corner search.
    mid = fine.lo[ids] + fine.h[ids]/2
    parents = coarse.lookup[tuple(np.searchsorted(x, t)-1 for x,t in zip(coarse.axes,mid.T))]
    if not np.array_equal(np.unique(parents), np.flatnonzero(coarse.beam)):
        raise ValueError("Incomplete parent coverage")
    for m, cells in ((coarse, parents), (fine, ids)):
        if not np.array_equal(np.unique(m.cells[cells]), np.flatnonzero(m.xyz[:,2] >= 0)):
            raise ValueError("Incomplete beam node coverage")
    widths = np.c_[coarse.h[parents], fine.h[ids], fine.lo[ids]-coarse.lo[parents]]
    groups, inverse = np.unique(widths, axis=0, return_inverse=True)
    peaks = [{}, {}]
    supplemental = {}
    winners = worst.argmax(axis=0)
    visits = np.zeros(len(ids), np.int32)
    checked = rechecks = mismatches = 0
    started = perf_counter()
    print(key, "independent dense replay", f"{len(ids):,} cells", flush=True)
    for g, row in enumerate(groups):
        h, k, d = row.reshape(3,3)
        if (d < 0).any() or (d+k > h).any():
            raise ValueError("Crossed parent boundary")
        def reference(width, offset):
            op = c.operator((offset + c.POINTS*k)/width, width, full=True)
            return c.checks.reference(c.POINTS, op, width, offset, k, c.D, True)
        left, right = reference(h,d), reference(k,np.zeros(3))
        selection = np.flatnonzero(inverse.ravel() == g)
        if quick:
            selection = selection[:16]
        for start in range(0, len(selection), 256):
            ix = selection[start:start+256]
            p, f = parents[ix], ids[ix]
            stresses = []
            def values(m, field, cells, ref, side, geometry):
                stress = c.checks.reference_stress(m, field, cells, ref)
                stresses.append(stress)
                return c.collect_peaks(m, field, cells, stress.copy(), peaks[side], stress, geometry)
            a = values(coarse, u, p, left, 0, (h,d,k))
            b = values(fine, v, f, right, 1, (k,np.zeros(3),k))
            decisions = {}
            rechecks += c.checks.resolve_thresholds(
                a,b,lambda: c.local(coarse,u,p,centered=False),
                lambda: c.local(fine,v,f,centered=False),h,k,d,c.POINTS,c.D,decisions)
            mask, pct = tally(a,b,decisions,details=True)
            if not quick:
                accumulate_shear(supplemental, *stresses, mask[...,2])
            eligible, failed, maximum = mask.sum(1), pct > 2, pct.max(1)
            rows, cols = np.arange(len(ix))[:,None], np.arange(3)
            chosen = (rows, where[ix], cols)
            located = np.isclose(pct[chosen], maximum, atol=1e-7, rtol=1e-9)
            located &= mask[chosen] | (eligible == 0)
            for j, name in enumerate(c.FIELDS):
                for row in np.flatnonzero(ix == winners[j]):
                    for field, side in ((a,"coarse_psi"), (b,"fine_psi")):
                        located[row,j] &= np.isclose(field[row,where[ix[row],j],j],
                                                     report[name][side], atol=1e-7, rtol=1e-9)
            saved = np.unpackbits(bits[ix], axis=2, count=1387).transpose(0,2,1)
            bad = (~located | (eligible != counts[0,ix]) | (failed != saved).any(1)
                   | (failed.sum(1) != counts[1,ix])
                   | ~np.isclose(maximum, worst[ix], atol=1e-7, rtol=1e-9))
            if flags is not None:
                expected = np.packbits(mask.transpose(0,2,1), axis=2)
                bad |= (expected != flags[ix]).any(2)
            if bad.any() and not mismatches:
                i,j = np.argwhere(bad)[0]
                print(key, "first discrepancy", int(f[i]), c.FIELDS[j],
                      "eligible replay/saved", eligible[i,j], counts[0,ix[i],j],
                      "max % replay/saved", maximum[i,j], worst[ix[i],j],
                      "differing failure indices", np.flatnonzero(failed[i,:,j] != saved[i,:,j])[:10])
            mismatches += int(bad.sum())
            np.add.at(visits, ix, 1)
            checked += len(ix)
            if checked % 8192 < len(ix) or checked == len(ids):
                rate = checked/max(perf_counter()-started,1e-9)
                print(f"{key} replay: {checked:,}/{len(ids):,} cells, {rate:.0f} cells/s, "
                      f"estimated {(len(ids)-checked)/rate/60:.1f} min left in dense loop", flush=True)
        if quick:
            break
    if not quick and not (visits == 1).all():
        raise ValueError("Missing or repeated cell")
    if not quick:
        verify_shear(supplemental, report.get("supplemental_shear"))
        extra = c.coverage_checks.interior(c,(coarse,u),(fine,v))
        if extra != report["interior"]:
            raise ValueError("Interior screen mismatch")
        for actual, saved in zip(peaks, report["sampled_psi"]):
            for name, peak in actual.items():
                limit = c.REFERENCES.get(name, np.inf)
                if (not np.isclose(peak, saved[name], atol=1e-7, rtol=1e-9)
                        or (peak <= limit) != (saved[name] <= limit)):
                    raise ValueError(f"{key} replay disagrees on material peak {name}")
    if stamp != c.pair_stamp(level):
        raise ValueError("Inputs changed")
    print(key, "SMOKE ONLY" if quick else "FULL", "samples/component", checked*1387,
          "precision rechecks", rechecks, "cell-component discrepancies", mismatches,
          "legacy primary pointwise pass", report["passed"])
    if not quick and not mismatches:
        c.qoi_reporting.print_pair(report)
    return mismatches


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="Round 4 folder containing pair JSON/NPZ/CSV")
    parser.add_argument("--full", action="store_true", help="Replay both complete pairs")
    args = parser.parse_args()
    os.environ["HEX64_MESH"] = "refined"
    root = Path(os.environ["FEM_HEX64_OUTPUT_ROOT"])
    if not root.is_absolute() or not (root / "redwood_1500" / "yz_refined").is_dir():
        raise ValueError("Set FEM_HEX64_OUTPUT_ROOT to the existing absolute output root")
    if __package__:
        from . import compare
    else:
        import compare
    with threadpool_limits(4, user_api="blas"):
        errors = sum(replay(compare, args.folder, i, not args.full)
                     for i in ((2,3) if args.full else (2,)))
    if errors:
        raise SystemExit("Discrepancies require review")
