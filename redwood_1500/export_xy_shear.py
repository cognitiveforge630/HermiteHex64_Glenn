"""Read-only Redwood 1500 lbf XY shear export from a compatible saved field.

Run through run_regularized.py xy after a successful solve.
No solve, change to convergence rules, or overwrite of existing outputs.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import islice
import json
import os
from pathlib import Path
from tempfile import mkdtemp
from time import perf_counter

import numpy as np

N = 1387
XY = 3  # stress order XX, YY, ZZ, XY, YZ, XZ


def extrema(stress, count):
    """Return min/max signed XY and their scheduled sample indices."""
    if stress.shape != (count, N, 6) or not np.isfinite(stress).all():
        raise ValueError("Incomplete or nonfinite six-component stress batch")
    xy = stress[..., XY]
    row = np.arange(count)
    i, j = xy.argmin(axis=1), xy.argmax(axis=1)
    return xy[row, i], xy[row, j], i, j


def dominant(lo, hi):
    """Select the actual extremum with greatest |XY|; positive wins exact ties."""
    return np.where(np.abs(lo) > np.abs(hi), lo, hi)


def scan(c, mesh, field, workers, batch):
    ids = np.flatnonzero(mesh.beam)
    if not ids.size:
        raise ValueError("No beam cells")
    points = np.asarray(c.POINTS)
    if points.shape != (N, 3) or len(np.unique(points, axis=0)) != N:
        raise ValueError("Expected the original 1,387 unique scheduled locations")
    lo = np.empty(len(ids))
    hi = np.empty_like(lo)
    imin = np.empty(len(ids), dtype=np.int32)
    imax = np.empty_like(imin)
    seen = np.zeros(len(ids), dtype=np.int8)
    widths, groups = np.unique(mesh.h[ids], axis=0, return_inverse=True)
    groups = groups.ravel()

    def jobs():
        for group, h in enumerate(widths):
            if not (np.isfinite(h).all() and np.all(h > 0)):
                raise ValueError("Invalid cell widths")
            plan = c.tensor.factors(h, np.zeros(3), h)
            rows = np.flatnonzero(groups == group)
            for start in range(0, len(rows), batch):
                yield rows[start:start+batch], plan

    def evaluate(job):
        rows, plan = job
        stress = c.tensor.primary(c.local(mesh, field, ids[rows]), plan)
        return rows, extrema(stress, len(rows))

    done = 0
    start = perf_counter()
    iterator = jobs()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        while block := list(islice(iterator, 2 * workers)):
            for rows, (a, b, i, j) in pool.map(evaluate, block):
                if np.any(seen[rows]) or len(np.unique(rows)) != len(rows):
                    raise ValueError("Repeated beam cell")
                lo[rows], hi[rows], imin[rows], imax[rows] = a, b, i, j
                seen[rows] = 1
                done += len(rows)
                if done == len(ids) or done % 4096 < len(rows):
                    eta = (len(ids)-done) * (perf_counter()-start) / done / 60
                    print(f"XY recovery {done:,}/{len(ids):,} cells | ETA {eta:.1f} min", flush=True)
    c.verify_coverage(mesh, ids, seen)
    if not np.all(seen == 1) or not np.all(lo <= hi):
        raise ValueError("Incomplete or contradictory XY extrema")
    return ids, lo, hi, imin, imax


def render(mesh, ids, lo, hi, level, out, interactive=False):
    import pyvista as pv

    # Cell data represents the peak over a cell's 1,387 samples, not the
    # stress exactly on the surface face or a nodally averaged field.
    beam = mesh.grid.extract_cells(ids)
    # Extracted cells are mapped by original ID, not assumed ordered.
    original = np.array(beam.cell_data["vtkOriginalCellIds"], copy=True)
    if not np.array_equal(np.sort(original), ids):
        raise ValueError("Beam extraction lost or duplicated original cell IDs")
    rows = np.searchsorted(ids, original)
    beam.clear_data()
    beam.cell_data["original_cell_id"] = original
    signed = dominant(lo, hi)
    peak = float(np.max(np.abs(signed)))
    clim_max = peak if peak > 0 else 1.0
    beam.cell_data["tau_xy_signed_peak_psi"] = signed[rows]
    beam.cell_data["tau_xy_abs_peak_psi"] = np.abs(signed[rows])
    beam.cell_data["tau_xy_min_psi"] = lo[rows]
    beam.cell_data["tau_xy_max_psi"] = hi[rows]
    skin = beam.extract_surface()
    stub = mesh.grid.extract_cells(~mesh.beam).extract_surface()
    stub.clear_data()

    def plot(key, label, cmap, clim, name):
        p = pv.Plotter(off_screen=not (interactive and key == "tau_xy_signed_peak_psi"), window_size=(1920,1080))
        try:
            p.set_background("#091321")
            p.add_mesh(skin, scalars=key, preference="cell", lighting=False, opacity=0.5,
                       cmap=cmap, clim=clim,
                       scalar_bar_args=dict(title="PSI", vertical=True,
                           position_x=.86, position_y=.21, height=.6, width=.11,
                           color="white", label_font_size=20, title_font_size=24,
                           fmt="%.3g"))
            p.add_mesh(stub, style="wireframe", color="#a5b7ce", opacity=.5)
            p.add_text(f"Hex64 1500 lbf   /   D{level}   /   {label}", font_size=20, color="white")
            p.add_text(f"1,387 samples/cell | min {lo.min():.4g}, max {hi.max():.4g} psi"
                       f" | |XY| peak {peak:.4g} psi | stub excluded",
                       position="lower_right", font_size=14, color="white")
            p.add_text("Surface display of sampled cell extrema (not face stress)",
                       position="lower_left", font_size=12, color="white")
            p.add_axes()
            p.camera_position = [(-15,14,-6),(2,4,5),(0,1,0)]
            p.reset_camera()
            p.show(screenshot=str(out / name), auto_close=False)
        finally:
            p.close()
        if not (out / name).is_file() or (out / name).stat().st_size == 0:
            raise RuntimeError("Missing screenshot: " + name)
        print(out / name, flush=True)

    plot("tau_xy_signed_peak_psi", "Signed shear XY (dominant peak)", "coolwarm",
         (-clim_max, clim_max), f"D{level}_shear_xy_signed_psi.png")
    plot("tau_xy_abs_peak_psi", "Shear |XY| (peak)", "turbo",
         (0, clim_max), f"D{level}_shear_xy_psi.png")
    return peak


def self_test():
    # Synthetic stress input only, not a Redwood result.
    s = np.zeros((3,N,6))
    s[0,4,XY], s[0,10,XY] = -7,3
    s[1,6,XY], s[1,9,XY] = -4,4
    s[2,8,XY] = 2
    s[...,4] = 999
    a,b,i,j = extrema(s,3)
    assert np.array_equal(a,[-7,-4,0]) and np.array_equal(b,[3,4,2])
    assert np.array_equal(dominant(a,b),[-7,4,2])
    assert i[0]==4 and j[0]==10 and j[2]==8
    for bad in (s[:,:-1], s.copy()):
        if bad.shape == s.shape:
            bad[1,0,0] = np.nan
        try:
            extrema(bad,3)
        except ValueError:
            pass
        else:
            raise AssertionError("Invalid stress was accepted")
    print("Synthetic XY extrema tests PASS (not a production field or render).")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--level", type=int, choices=(1,2,3), default=3)
    p.add_argument("--workers", type=int, default=8, choices=range(1,23))
    p.add_argument("--batch", type=int, default=64, choices=range(1,257))
    p.add_argument("--interactive", action="store_true")
    p.add_argument("--self-test", action="store_true")
    args = p.parse_args()
    if args.self_test:
        self_test()
        return

    for name in ("FEM_HEX64_OUTPUT_ROOT", "FEM_MICROMESH_ROOT"):
        value = os.environ.get(name)
        if not value or not Path(value).is_absolute() or not Path(value).is_dir():
            p.error(f"Set {name} to an existing absolute directory")
    os.environ.setdefault("HEX64_MESH", "refined")
    os.environ.setdefault("HEX64_NESTED", "1")
    # Use the already installed and fingerprinted solver/compare implementation.
    if __package__:
        from . import compare as c, mesh, solve, audit_round6 as audit
    else:
        import compare as c
        import mesh, solve, audit_round6 as audit
    import numba
    from threadpoolctl import threadpool_limits
    numba.set_num_threads(min(args.workers,numba.config.NUMBA_NUM_THREADS))
    root = audit.select_results(c,mesh,solve)
    level = args.level
    checkpoint = root / f"D{level}.npz"
    suffix = "_yz_refined" if mesh.REFINED else ""
    mesh_path = mesh.ROOT / f"micromesh_density{level}{suffix}_bc.vtk"
    for path in (checkpoint,mesh_path):
        if not path.is_file():
            raise FileNotFoundError(path)
    if not (solve.hex64.LOAD == 1500 and solve.hex64.PAD_IN == 1
            and solve.hex64.K_MAX == .089 * solve.hex64.E):
        raise ValueError("Not the expected Redwood 1500 lbf bearing model")
    t = np.array([.25,.5,.75])
    ramp = np.asarray(solve.hex64.taper(-t),dtype=float)/solve.hex64.K_MAX
    taper = ("quintic smoothstep" if np.allclose(ramp,t**3*(10-15*t+6*t*t),rtol=1e-12,atol=1e-12)
             else "cubic smoothstep" if np.allclose(ramp,t*t*(3-2*t),rtol=1e-12,atol=1e-12)
             else "other")
    print("Checkpoint:",checkpoint,"\nTagged mesh:",mesh_path,"\nBearing taper:",taper,flush=True)
    with c.checks.result_lock(root):
        initial = {str(path):c.checks.file_hash(path) for path in (checkpoint, mesh_path)}
        print("Validating stored displacement field (no CG solve)...",flush=True)
        with threadpool_limits(args.workers, user_api="blas"):
            m,v = c.load(level)
            audit.constraints(m,v,level)
        # BLAS single-threaded inside each concurrent recovery task.
        with threadpool_limits(1, user_api="blas"):
            ids,lo,hi,imin,imax = scan(c,m,v,args.workers,args.batch)
        if initial != {str(path):c.checks.file_hash(path) for path in (checkpoint,mesh_path)}:
            raise ValueError("Input changed during stress recovery")
        def witness(row,index,value):
            cell = int(ids[row])
            return dict(cell_id=cell,sample_index=int(index),
                        xyz_in=(m.lo[cell]+m.h[cell]*c.POINTS[index]).tolist(),
                        psi=float(value))
        a,b = int(lo.argmin()),int(hi.argmax())
        metadata = dict(level=level, component="tau_xy = tau_yx",
            units="psi", load_lbf=1500, bearing_taper=taper,
            normalized_taper_at_depth_in_0p25_0p5_0p75=ramp.tolist(), beam_cells=int(len(ids)),
            samples_per_cell=N, sampled_values=int(len(ids)*N),
            definition="Sampled element minima, maxima, and signed maximum-absolute extremum; no screening or averaging.",
            limitation="Surface visualization of cell extrema; not actual face stress or certified continuous extrema.",
            input_sha256=initial,
            solver_source_id=c.checks.source_id(solve.HERE),
            script_sha256=c.checks.file_hash(Path(__file__)),
            tensor_source_sha256=c.checks.file_hash(Path(c.tensor.__file__)),
            compare_source_sha256=c.checks.file_hash(Path(c.__file__)),
            minimum=witness(a,imin[a],lo[a]),maximum=witness(b,imax[b],hi[b]),
            max_abs_psi=float(np.abs(dominant(lo,hi)).max()))
        diag=root/"diagnostics"
        diag.mkdir(exist_ok=True)
        out=Path(mkdtemp(prefix=f"xy-shear-D{level}-",dir=diag))
        print("Writing",out,flush=True)
        render(m,ids,lo,hi,level,out,args.interactive)
        np.savez_compressed(out/f"D{level}_shear_xy_cell_peaks.npz",
            original_cell_id=ids,minimum_psi=lo,maximum_psi=hi,
            min_sample_index=imin,max_sample_index=imax,
            signed_peak_psi=dominant(lo,hi),absolute_peak_psi=np.abs(dominant(lo,hi)))
        (out/f"D{level}_shear_xy_summary.json").write_text(
            json.dumps(metadata,indent=2,allow_nan=False),encoding="utf-8")
        print(json.dumps(metadata,indent=2),flush=True)
        print("COMPLETE:",out,flush=True)


if __name__ == "__main__":
    main()
