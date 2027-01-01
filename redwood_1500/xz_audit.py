"""Independent XZ screen from saved Redwood fields. No solve or study rewrite.

--grid 2 screens D1/D2 cheaply. --grid 3 compares both pairs on D3.
Open each VTU in PyVista or ParaView. Cell maxima may occur at different
points. JSON peak records always give simultaneous values at one point.
Double precision, scheduled beam samples only. No continuous-domain claim.
"""
import argparse
import json
import os
from pathlib import Path
from datetime import datetime
import numpy as np


def stresses(s):
    xx, yy, zz, xy, yz, xz = np.moveaxis(s, -1, 0)
    base = ((xx-yy)**2 + (yy-zz)**2 + (zz-xx)**2)/2 + 3*(xy**2 + yz**2)
    return xz, np.sqrt(base + 3*xz**2), np.sqrt(base)


def metrics(left, right, screen):
    x, v, w = stresses(left)
    y, u, t = stresses(right)
    active, pct = screen(abs(x), abs(y))
    # Signed change also detects reversals hidden by magnitude comparisons.
    signed = np.full_like(pct, np.inf)
    np.divide(100*abs(y-x), abs(x), out=signed, where=x != 0)
    signed[~active] = 0
    vm_active, vm_pct = screen(v, u)
    return active, vm_active, dict(
        XZ_magnitude_pct=pct, XZ_signed_pct=signed, XZ_delta_psi=abs(y-x),
        coarse_XZ_abs_psi=abs(x), fine_XZ_abs_psi=abs(y),
        VM_change_pct=vm_pct, VM_delta_psi=abs(u-v),
        coarse_VM_XZ_effect_psi=v-w, fine_VM_XZ_effect_psi=u-t)


def number(x):
    return float(x) if np.isfinite(x) else "unbounded"


def scan(c, states, grid, level, out):
    fine = states[grid][0]
    ids = np.flatnonzero(fine.beam)
    levels = (level-1, level)
    cells, geometry = [], []
    for i in levels:
        m = states[i][0]
        if i == grid:
            parent = ids
        else:
            child, parent = c.parents(m, fine, ratio=2**(grid-i))
            c.require(np.array_equal(child, ids), "Incomplete or reordered child IDs")
        cells.append(parent)
        geometry.extend([m.h[parent], fine.lo[ids]-m.lo[parent]])
    groups, index = np.unique(np.column_stack(geometry+[fine.h[ids]]),
                              axis=0, return_inverse=True)
    name = f"D{level-1}_D{level}"
    print(name, "on D", grid, flush=True)
    seen = np.zeros(len(ids), bool)
    maps, peaks = {}, {}
    eligible = failed = signed_failed = flips = vm_count = vm_failed = done = 0
    for g, row in enumerate(groups):
        h, d, H, D, k = row.reshape(5, 3)
        plans = [c.tensor.factors(a, b, k, c.checks._line) for a,b in ((h,d),(H,D))]
        sel = np.flatnonzero(index.ravel() == g)
        for start in range(0, len(sel), 64):
            ix = sel[start:start+64]
            values = [c.tensor.reference(*states[i], p[ix], plan)
                      for i,p,plan in zip(levels,cells,plans)]
            for s in values:
                c.require(s.shape == (len(ix), len(c.POINTS), 6)
                          and np.isfinite(s).all(), "Invalid tensor samples")
            active, vm_active, data = metrics(*values, c.screen)
            eligible += int(active.sum())
            failed += int((data["XZ_magnitude_pct"] > c.LIMIT).sum())
            signed_failed += int((data["XZ_signed_pct"] > c.LIMIT).sum())
            flips += int((active & ((values[0][...,5] < 0) != (values[1][...,5] < 0))
                          & (values[0][...,5] != 0) & (values[1][...,5] != 0)).sum())
            vm_count += int(vm_active.sum())
            vm_failed += int((data["VM_change_pct"] > c.LIMIT).sum())
            for key, field in data.items():
                if key not in maps:
                    maps[key] = np.empty(len(ids))
                maps[key][ix] = field.max(axis=1)
                if key.endswith("_pct"):
                    mask = vm_active if key.startswith("VM") else active
                    if not mask.any():
                        continue
                    field = np.where(mask, field, -1.)
                j, q = np.unravel_index(field.argmax(), field.shape)
                peak = float(field[j,q])
                if key in peaks and peak <= peaks[key]["value"]:
                    continue
                r = ix[j]
                cell = ids[r]
                a, b = [s[j,q] for s in values]
                peaks[key] = dict(value=peak, grid_cell=int(cell), sample=int(q),
                    pair_cells=[int(p[r]) for p in cells],
                    xyz_in=(fine.lo[cell]+fine.h[cell]*c.POINTS[q]).tolist(),
                    XZ_psi=[float(a[5]),float(b[5])],
                    VM_psi=[float(stresses(s)[1]) for s in (a,b)])
            seen[ix] = True
            done += len(ix)
            if done % 16384 < len(ix) or done == len(ids):
                print(f"{done:,}/{len(ids):,} beam cells", flush=True)
    c.require(done == len(ids) and seen.all(), "Incomplete grid")
    for record in peaks.values():
        record["value"] = number(record["value"])
    beam = fine.grid.extract_cells(ids)
    c.require(np.array_equal(beam.cell_data["vtkOriginalCellIds"], ids), "VTK ordering")
    beam.clear_data()
    beam.cell_data["grid_cell"] = ids
    for i,p in zip(levels,cells):
        beam.cell_data[f"D{i}_cell"] = p
    for key, field in maps.items():
        beam.cell_data[key] = field
    beam.save(out / (name+".vtu"))
    bad = maps["XZ_signed_pct"] > c.LIMIT
    summary = dict(pair=name, grid=grid, beam_cells=len(ids), samples=len(ids)*len(c.POINTS),
        XZ_eligible=eligible, XZ_magnitude_failed=failed, XZ_signed_failed=signed_failed,
        XZ_reversals=flips, XZ_signed_failed_grid_cells=int(bad.sum()),
        XZ_signed_failed_parent_cells=len(np.unique(cells[0][bad])),
        XZ_sample_screen=("FAIL" if signed_failed else "PASS" if eligible else "INSUFFICIENT_DATA"),
        VM_eligible=vm_count, VM_failed=vm_failed, peaks=peaks)
    print(json.dumps(summary, allow_nan=False), flush=True)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grid", type=int, choices=(2,3), required=True)
    grid = parser.parse_args().grid
    from threadpoolctl import threadpool_limits
    if __package__:
        from . import compare as c
    else:
        import compare as c
    # Some copies of mesh.py default to an in-tree results folder.
    # Keep this standalone process on the explicitly selected external run.
    if os.environ.get("FEM_HEX64_OUTPUT_ROOT"):
        if __package__:
            from . import mesh, solve
        else:
            import mesh, solve
        root = Path(os.environ["FEM_HEX64_OUTPUT_ROOT"])
        c.require(root.is_absolute(), "Use an absolute output root")
        directory = root / "redwood_1500" / ("yz_refined" if mesh.REFINED else "original")
        c.require(directory.is_dir(), f"Missing results directory {directory}")
        c.RESULTS = solve.RESULTS = mesh.RESULTS = directory
    print("Reading", c.RESULTS, flush=True)
    with c.checks.result_lock(c.RESULTS), threadpool_limits(1, user_api="blas"):
        stamps = [c.pair_stamp(i) for i in range(2,grid+1)]
        states = {}
        for i in range(1,grid+1):
            print(f"Validating stored D{i}", flush=True)
            states[i] = c.load(i)
        out = c.RESULTS / "diagnostics" / datetime.now().strftime("xz-%Y%m%d-%H%M%S-%f")
        out.mkdir(parents=True)
        rows = [scan(c,states,grid,i,out) for i in range(2,grid+1)]
        c.require(stamps == [c.pair_stamp(i) for i in range(2,grid+1)], "Changed fields")
        result = dict(scope="Diagnostic scheduled beam samples only", stamps=stamps,
                      floor_psi=c.FLOOR, limit_pct=c.LIMIT, pairs=rows)
        (out/"summary.json").write_text(json.dumps(result,indent=2,allow_nan=False))
        print(out)


if __name__ == "__main__":
    main()
