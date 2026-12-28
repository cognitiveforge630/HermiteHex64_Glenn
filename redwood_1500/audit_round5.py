"""Read-only replay of Round 4 evidence. No solve, checkpoint copy or publication."""
import argparse
import json
import os
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits


def tally(a, b):
    if a.shape != b.shape or a.shape[1:] != (1387, 3):
        raise ValueError("Incomplete sample array")
    if not all(np.isfinite(x).all() and (x >= 0).all() for x in (a, b)):
        raise ValueError("Invalid magnitudes")
    eligible = (a >= 3) | (b >= 3)
    pct = np.zeros_like(a)
    pct[eligible & (a == 0)] = np.inf
    np.divide(100 * np.abs(b-a), a, out=pct, where=eligible & (a > 0))
    return eligible.sum(1), pct > 2, pct.max(1)


def replay(c, folder, level, quick):
    key = f"D{level-1}_D{level}"
    report = json.loads((folder / (key + ".json")).read_text())
    stamp = c.pair_stamp(level)
    if report["stamp"] != stamp:
        raise ValueError(f"{key} evidence does not match current code and checkpoints")
    coarse, u = c.load(level-1)
    fine, v = c.load(level)
    validator = getattr(c, "validate_pair", c.checks.validate_pair)
    validator(folder, level, report, fine, stamp, c.POINTS, c.REFERENCES)
    with np.load(folder / (key + ".npz")) as data:
        ids, counts, bits, worst = (data[k] for k in ("ids", "counts", "failed_bits", "worst"))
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
    visits = np.zeros(len(ids), np.int32)
    checked = rechecks = mismatches = 0
    for g, row in enumerate(groups):
        h, k, d = row.reshape(3,3)
        if (d < 0).any() or (d+k > h).any():
            raise ValueError("Crossed parent boundary")
        def reference(width, offset):
            op = c.operator((offset + c.POINTS*k)/width, width)
            return c.checks.reference(c.POINTS, op, width, offset, k, c.D, False)
        left, right = reference(h,d), reference(k,np.zeros(3))
        selection = np.flatnonzero(inverse.ravel() == g)
        if quick:
            selection = selection[:16]
        for start in range(0, len(selection), 256):
            ix = selection[start:start+256]
            p, f = parents[ix], ids[ix]
            def values(m, field, cells, ref):
                zz, yz = c.checks.reference_stress(m, field, cells, ref).transpose(2,0,1)
                return np.stack([np.maximum(zz,0), np.maximum(-zz,0), np.abs(yz)], -1)
            a, b = values(coarse,u,p,left), values(fine,v,f,right)
            rechecks += c.checks.resolve_thresholds(
                a,b,lambda: c.local(coarse,u,p,centered=False),
                lambda: c.local(fine,v,f,centered=False),h,k,d,c.POINTS,c.D)
            eligible, failed, maximum = tally(a,b)
            saved = np.unpackbits(bits[ix], axis=2, count=1387).transpose(0,2,1)
            bad = ((eligible != counts[0,ix]) | (failed != saved).any(1)
                   | (failed.sum(1) != counts[1,ix])
                   | ~np.isclose(maximum, worst[ix], atol=1e-7, rtol=1e-9))
            if flags is not None:
                expected = np.packbits(((a >= 3) | (b >= 3)).transpose(0,2,1), axis=2)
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
            if checked % 32768 == 0:
                print(key, checked, "/", len(ids))
        if quick:
            break
    if not quick and not (visits == 1).all():
        raise ValueError("Missing or repeated cell")
    if stamp != c.pair_stamp(level):
        raise ValueError("Inputs changed")
    print(key, "SMOKE ONLY" if quick else "FULL", "samples/component", checked*1387,
          "precision rechecks", rechecks, "cell-component discrepancies", mismatches,
          "reported pointwise pass", report["passed"])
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
    import compare
    with threadpool_limits(4, user_api="blas"):
        errors = sum(replay(compare, args.folder, i, not args.full)
                     for i in ((2,3) if args.full else (2,)))
    if errors:
        raise SystemExit("Discrepancies require review")
