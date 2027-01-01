"""Locate failed Redwood stress samples from saved evidence; never solve or publish."""
import argparse
import csv
import gzip
import json
from datetime import datetime
from collections import Counter
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits

if __package__:
    from . import compare as c
    from .mesh import REFINED
else:
    import compare as c
    from mesh import REFINED

N = len(c.POINTS)
BYTES = (N + 7) // 8
RECORD = 8 + 9 * BYTES
MAX_ROWS = 200_000


def failure_rows(bits, ids, count=N):
    """Expand only cells with failure flags, preserving original cell and sample IDs."""
    selected = np.flatnonzero(bits.any(axis=(1, 2)))
    for start in range(0, len(selected), 256):
        rows = selected[start:start+256]
        i, k, j = np.nonzero(np.unpackbits(bits[rows], axis=-1, count=count))
        yield from zip(ids[rows[i]].tolist(), j.tolist(), k.tolist())


def common_failures(path, mesh, report, *, gauss=False):
    """Validate record identity, padding, counts and digest without replaying stress."""
    c.require(c.checks.file_hash(path) == report["sha256"], "Common evidence digest mismatch")
    c.require(report["components"] == list(c.FIELDS), "Wrong common components")
    n = len(c.coverage_checks.GAUSS) if gauss else N
    width = (n+7)//8
    size = 8 + 9*width
    padding = (1 << (8*width-n))-1
    seen = np.zeros(len(mesh.beam), bool)
    eligible = np.zeros(3, np.int64)
    failed = np.zeros((2, 3), np.int64)
    rows = []
    with gzip.open(path, "rb") as stream:
        while raw := stream.read(size * 4096):
            c.require(len(raw) % size == 0, "Incomplete common record")
            data = np.frombuffer(raw, np.uint8).reshape(-1, size)
            ids = data[:, :8].copy().view("<i8").ravel()
            c.require((ids >= 0).all() and (ids < len(seen)).all()
                      and len(np.unique(ids)) == len(ids), "Invalid common cell IDs")
            c.require(mesh.beam[ids].all() and not seen[ids].any(), "Duplicate or stub common ID")
            seen[ids] = True
            masks = data[:, 8:].reshape(-1, 3, 3, width)
            c.require(not (masks[..., -1] & padding).any()
                      and not (masks[:, 1:] & ~masks[:, :1]).any(), "Invalid common masks")
            counts = np.bitwise_count(masks).sum(axis=(0, 3), dtype=np.int64)
            eligible += counts[0]
            failed += counts[1:]
            c.require(int(failed.sum()) <= MAX_ROWS, "Too many failures for a point diagnostic")
            for p in range(2):
                rows.extend((p, cell, j, k) for cell, j, k in failure_rows(masks[:, p+1], ids, n))
    c.require(np.array_equal(seen, mesh.beam)
              and eligible.tolist() == report["eligible"]
              and failed.tolist() == report["failed"], "Common coverage/count mismatch")
    status = "FAIL" if failed.any() or not report["within_references"] else ("PASS" if eligible.all() else "INSUFFICIENT_DATA")
    c.require(report["status" if gauss else "scheduled_status"] == status, "Invalid common status")
    return rows


def parent_map(coarse, fine, ratio):
    ids, parents = c.parents(coarse, fine, ratio=ratio)
    result = np.full(len(fine.beam), -1, dtype=np.int64)
    result[ids] = parents
    return result


def readings(states, cells, local, *, scheduled):
    """Re-evaluate selected same-position, one-sided stresses and exact cutoff decisions."""
    cells = [np.array([i]) for i in cells]
    fine = states[-1][0]
    size = fine.h[cells[-1][0]]
    origin = fine.lo[cells[-1][0]]
    points = np.array(local, dtype=float).reshape(-1, 3)
    widths, stress = [], []
    for (mesh, v), ids in zip(states, cells):
        h = mesh.h[ids[0]]
        d = origin - mesh.lo[ids[0]]
        c.require((d >= 0).all() and (d + size <= h).all(), "Invalid sample parent")
        pos = (d + points * size) / h
        op = c.operator(pos, h, full=True)
        s = (c.local(mesh, v, ids) @ op).reshape(1, -1, 6)
        # Independent line polynomials and opposite-corner centering.
        jets = c.local(mesh, v, ids, centered=False).reshape(8, 8, 8, 3)
        jets[::2, ::2, ::2] -= jets[-2, -2, -2].copy()
        factors = [c.checks._line(t, w) for t, w in zip(pos.T, h)]
        grad = np.stack([np.einsum("ni,nj,nk,ijkc->nc",
                         *(f[int(i == a)] for i, f in enumerate(factors)), jets)
                         for a in range(3)], axis=1)
        strains = np.column_stack((grad[:, 0, 0], grad[:, 1, 1], grad[:, 2, 2],
                                  grad[:, 0, 1]+grad[:, 1, 0],
                                  grad[:, 1, 2]+grad[:, 2, 1],
                                  grad[:, 0, 2]+grad[:, 2, 0]))
        c.require(np.allclose(s[0], strains @ c.D.T, atol=1e-7, rtol=1e-9),
                  "Diagnostic stress cross-check failed")
        widths.append((h, d))
        stress.append(s)
    eligible, pct = c.coverage_checks.changes(c, states, cells, np.array(widths), stress,
                                              points, scheduled=scheduled)
    return np.stack(stress)[:, 0], eligible[0], np.stack(pct)[:, 0], origin + points * size


def candidate(mesh, fine, ids, halo=1):
    """Estimate conforming D1 axis-slab refinement, using only existing D2 coordinates."""
    axes, intervals = [], []
    for axis, (old, new) in enumerate(zip(mesh.axes, fine.axes)):
        marked = set()
        for i in np.unique(np.searchsorted(old, mesh.lo[ids, axis])):
            marked.update(range(max(0, i-halo), min(len(old)-1, i+halo+1)))
        if axis < 2:
            marked |= {len(old)-2-i for i in marked}
        # Do not introduce any new axial stub subdivisions or change BUG-014.
        marked = sorted(i for i in marked if axis != 2 or old[i] >= 0)
        additions = [x for i in marked for x in new[(new > old[i]) & (new < old[i+1])]]
        axes.append(np.sort(np.r_[old, additions]))
        intervals.append([[float(old[i]), float(old[i+1])] for i in marked])
    shape = [len(a)-1 for a in axes]
    return dict(halo=halo, intervals_in=dict(zip("XYZ", intervals)),
                axes_in={key: a.tolist() for key, a in zip("XYZ", axes)},
                old_cells=int(len(mesh.beam)), proposed_cells=int(np.prod(shape)),
                proposed_beam_cells=int(shape[0]*shape[1]*(len(axes[2])-1-np.searchsorted(axes[2],0))),
                note="Planning only; existing uniform 2x nested-mesh checks do not accept this candidate.")


def explain(states, study, common, pair_rows, gauss=()):
    d1, d2, d3 = [s[0] for s in states]
    p12, p13, p23 = parent_map(d1,d2,2), parent_map(d1,d3,4), parent_map(d2,d3,2)
    # Group sample IDs by fine cell so that dense point operators stay small.
    requests = {}
    for pair, cell, j, k in common:
        requests.setdefault(("common", 3, cell), []).append((pair, j, k))
    for pair, cell, j, k in gauss:
        requests.setdefault(("gauss", 3, cell), []).append((pair, j, k))
    for level, cell, j, k in pair_rows:
        requests.setdefault(("scheduled", level, cell), []).append((level-2, j, k))
    records = []
    def append_record(kind, level, cells, pair, sample, component, t, xyz, s, pct, selected):
        row = dict(kind=kind, pair=f"D{pair+1}->D{pair+2}", component=c.FIELDS[component],
                   fine_level=level, fine_cell=cells[-1], sample=sample, d1_cell=cells[0],
                   x_in=xyz[0], y_in=xyz[1], z_in=xyz[2],
                   local_x=t[0], local_y=t[1], local_z=t[2], change_pct=float(pct))
        for density, tensor in zip(selected, s):
            zz, yz, xz = tensor[[2,4,5]]
            row.update({f"D{density}_ZZ_psi": zz, f"D{density}_YZ_psi": yz,
                        f"D{density}_XZ_psi": xz, f"D{density}_resultant_psi": np.hypot(yz,xz)})
        records.append(row)

    for (kind, level, cell), jobs in requests.items():
        if level == 2:
            cells, levels = [int(p12[cell]), cell], [1,2]
        elif kind in ("common","gauss"):
            cells, levels = [int(p13[cell]), int(p23[cell]), cell], [1,2,3]
        else:
            cells, levels = [int(p23[cell]), cell], [2,3]
        indices = sorted({j for _,j,_ in jobs})
        points = (c.coverage_checks.GAUSS if kind == "gauss" else c.POINTS)[indices]
        s, eligible, pct, xyz = readings([states[i-1] for i in levels], cells, points, scheduled=kind != "gauss")
        lookup = {j:i for i,j in enumerate(indices)}
        for pair,j,k in jobs:
            i = lookup[j]
            p = pair if kind in ("common","gauss") else 0
            c.require(eligible[i,k] and pct[p,i,k] > c.LIMIT, "Stored failure did not reproduce")
            append_record(kind, level, cells, pair, j, k, points[i], xyz[i], s[:,i], pct[p,i,k], levels)
            if levels == [2,3]:
                records[-1]["d1_cell"] = int(p13[cell])

    for pair, report in enumerate(study["pairs"]):
        peak = report["interior"]["peaks"]["change_pct"]
        cell = peak["element"]
        cells = [int((p12 if pair == 0 else p23)[cell]), cell]
        levels = [pair+1,pair+2]
        t = np.array(peak["local"])
        s, eligible, pct, xyz = readings(states[pair:pair+2], cells, t, scheduled=False)
        k = int(pct[0,0].argmax())
        value = pct[0,0,k]
        expected = float("inf") if peak["maximum"] == "infinite" else peak["maximum"]
        c.require(np.isclose(value, expected, rtol=1e-7, atol=1e-7)
                  and (value > c.LIMIT) == peak["failed"], "Interior peak did not reproduce")
        append_record("interior_peak", pair+2, cells, pair, "", k, t, xyz[0], s[:,0], value, levels)
        if pair == 1:
            records[-1]["d1_cell"] = int(p13[cell])
    return records


def run(out):
    root = c.RESULTS
    c.require(REFINED, "Use the refined Redwood study")
    with c.checks.result_lock(root):
        snapshot = (root / "study.json").read_bytes()
        study = json.loads(snapshot)
        stamps = [c.pair_stamp(i) for i in (2,3)]
        states = []
        for i in (1,2,3):
            print(f"Checking stored D{i} field and equilibrium (no solve)", flush=True)
            states.append(c.load(i))
        pair_rows = []
        for i, report in enumerate(study["pairs"], 2):
            name = f"D{i-1}_D{i}"
            c.require(report == json.loads((root / (name+".json")).read_text())
                      and report["stamp"] == stamps[i-2] and report["load_lbf"] == 1500
                      and report["status"] == c.pair_status(report), "Stale pair evidence")
            c.validate_pair(root, i, report, states[i-1][0], stamps[i-2], c.POINTS, c.REFERENCES)
            with np.load(root / (name+".npz")) as data:
                c.require(int(data["counts"][1].sum()) <= MAX_ROWS, "Too many pair failures")
                pair_rows.extend((i, cell, j, k) for cell,j,k in failure_rows(
                    data["failed_bits"], data["ids"]))
        print("Locating common-grid failures", flush=True)
        common = common_failures(root / "common_d3.gz", states[-1][0], study["common_d3"])
        c.require(study["status"] == c.study_status(study["pairs"], study["common_d3"]),
                  "Contradictory study decision")
        gauss = common_failures(root/"common_gauss.gz",states[-1][0],
                                study["common_d3"]["gauss"],gauss=True)
        records = explain(states, study, common, pair_rows, gauss)
        c.require(snapshot == (root / "study.json").read_bytes()
                  and stamps == [c.pair_stamp(i) for i in (2,3)], "Study changed during inspection")
        failed = [r for r in records if r["change_pct"] > c.LIMIT]
        ids = np.array(sorted({r["d1_cell"] for r in failed}), dtype=int)
        summary = dict(study_status=study["status"], study_verification=study["verification"],
                       located_failures=len(failed), unique_d1_cells=len(ids),
                       interior_peaks=[r for r in records if r["kind"] == "interior_peak"],
                       refinement_candidate=candidate(states[0][0], states[1][0], ids) if len(ids) else None,
                       note="Diagnostic only; full replay and convergence acceptance are separate.")
        if failed:
            xyz = np.array([[r[f"{a}_in"] for a in "xyz"] for r in failed])
            summary["failure_bounds_in"] = dict(min=xyz.min(0).tolist(), max=xyz.max(0).tolist())
        # JSON has no infinity. Preserve this explicitly rather than emit invalid JSON.
        def finite(row):
            return {k: ("infinite" if isinstance(v, (float,np.floating)) and np.isinf(v) else v)
                    for k,v in row.items()}
        summary["interior_peaks"] = [finite(r) for r in summary["interior_peaks"]]
        summary["failure_counts"] = dict(Counter(
            f"{r['kind']} {r['pair']} {r['component']}" for r in failed))
        summary["worst_failed_sample"] = finite(max(failed, key=lambda r: r["change_pct"])) if failed else None
        out.mkdir(parents=True, exist_ok=False)
        with (out / "points.csv").open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(dict.fromkeys(k for r in records for k in r)))
            writer.writeheader()
            writer.writerows(records)
        (out / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False))
        print(f"Located {len(failed)} failure records in {len(ids)} D1 cells.")
        print(json.dumps({k:v for k,v in summary.items() if k != "refinement_candidate"}, indent=2))
        if summary["refinement_candidate"]:
            proposal = summary["refinement_candidate"]
            print("Planning-only candidate:", proposal["old_cells"], "->", proposal["proposed_cells"],
                  "total cells; no meshes created.")
        print("Diagnostic output:", out, flush=True)
        return states[0][0], failed, ids


def view(mesh, failed, ids):
    import pyvista as pv
    plot = pv.Plotter(window_size=(1400,900))
    plot.add_mesh(pv.Box(bounds=(0,4,0,8,0,12)), style="wireframe", color="white", opacity=.35)
    plot.add_mesh(pv.Box(bounds=(0,4,0,8,-3,0)), style="wireframe", color="gray")
    if len(ids):
        plot.add_mesh(mesh.grid.extract_cells(ids), style="wireframe", color="yellow", line_width=2)
        xyz = np.array([[r[f"{a}_in"] for a in "xyz"] for r in failed])
        points = pv.PolyData(xyz)
        points["change (%)"] = np.array([min(r["change_pct"], 100.) for r in failed])
        plot.add_mesh(points, scalars="change (%)", cmap="plasma", point_size=9,
                      render_points_as_spheres=True, scalar_bar_args={"title": "Change (%) (display capped at 100)"})
    plot.add_text("Redwood: failed samples / yellow D1 parents / gray stub", font_size=12)
    plot.show_axes()
    plot.show()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="New diagnostic directory (must not exist)")
    parser.add_argument("--view", action="store_true", help="Open PyVista after reporting")
    args = parser.parse_args()
    out = args.output or c.RESULTS / "diagnostics" / datetime.now().strftime("locations-%Y%m%d-%H%M%S-%f")
    with threadpool_limits(4, user_api="blas"):
        mesh, failed, ids = run(out)
    if args.view:
        view(mesh, failed, ids)
