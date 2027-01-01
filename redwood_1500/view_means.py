"""Display saved volume-mean changes. Run via reproduce.py view_means."""
import argparse
import json
from pathlib import Path
import numpy as np
import pyvista as pv
import compare as c
import mesh
import solve
from neighborhood_means import boxes, NAMES, ORDERS


def changes(raw, means, i, j):
    a,b = means[i:i+2,-1,:,j]
    active,pct = c.screen(a,b)
    fixed = j==1 and not active.any()
    if fixed:
        active = raw[i:i+2,-1,:,j].max(axis=0)>=c.FLOOR
        pct = np.divide(100*abs(b-a),a,out=np.full_like(a,np.inf),where=a>0)
        pct[(a==0)&(b==0)] = 0
    return active,pct,fixed


def show(base,ids,active,pct,fixed,title,path,save):
    p = pv.Plotter(off_screen=save,window_size=(1920,1080))
    p.set_background("#091321")
    failed = active & (pct>c.LIMIT)
    for mask,color,opacity in ((~active,"#8593a8",.2),(failed,"yellow",1.),
                               (active & ~failed,None,.8)):
        if not mask.any():
            continue
        part = base.grid.extract_cells(ids[mask])
        mesh.require(np.array_equal(part.cell_data["vtkOriginalCellIds"],ids[mask]),
                     "Unexpected cell order")
        part.clear_data()
        if color:
            p.add_mesh(part,color=color,opacity=opacity,lighting=False)
        else:
            part.cell_data["Change (%)"] = pct[mask]
            p.add_mesh(part,scalars="Change (%)",preference="cell",lighting=False,
                       cmap="viridis",clim=(0,c.LIMIT),opacity=opacity,
                       scalar_bar_args=dict(vertical=True,position_x=.85,position_y=.2,
                                            height=.56,width=.11,color="white"))
    stub = base.grid.extract_cells(~base.beam).extract_surface(algorithm="dataset_surface")
    stub.clear_data()
    p.add_mesh(stub,style="wireframe",color="white",opacity=.12)
    note = ("NO DATA at 3 psi after averaging | showing fixed ring-0 set"
            if fixed else "3 psi screen on volume means")
    peak = f"{pct[active].max():.4f}%" if active.any() else "no data"
    p.add_text(title+"\n"+note,position="upper_left",font_size=16,color="white")
    p.add_text(f"Peak {peak} | Yellow > 2%  {failed.sum()} / {active.sum()} selected | Gray outside set",
               position="lower_right",font_size=13,color="white")
    p.add_axes()
    p.camera_position = [(-15,14,-6),(2,4,5),(0,1,0)]
    p.reset_camera()
    if save:
        p.show(screenshot=str(path))
        print(path,flush=True)
    else:
        p.show(full_screen=True)


def check_archive(folder,report,base):
    mesh.require(report.get("mesh_id") == solve.fingerprint(base)
                 and report.get("archive_sha256") == c.checks.file_hash(folder/"means.npz"),
                 "Wrong mesh or altered neighborhood archive. Regenerate neighborhood_means.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory",type=Path)
    parser.add_argument("--ring",type=int,choices=(0,1,2),default=1)
    parser.add_argument("--save",action="store_true")
    args = parser.parse_args()
    folder = args.directory
    report = json.loads((folder/"summary.json").read_text())
    base = mesh.read(1)
    ids = np.flatnonzero(base.beam)
    with c.checks.result_lock(c.RESULTS):
        mesh.require(report["stamps"]==[c.pair_stamp(i) for i in (2,3)] and
                     report["floor_psi"]==c.FLOOR and report["limit_pct"]==c.LIMIT,
                     "Stale neighborhood report")
        check_archive(folder,report,base)
        with np.load(folder/"means.npz",allow_pickle=False) as data:
            raw = data["means"]
            mesh.require(np.array_equal(ids,data["ids"]) and tuple(data["fields"])==NAMES
                         and tuple(data["orders"])==ORDERS and raw.shape==(3,2,len(ids),3)
                         and np.isfinite(raw).all() and (raw>=0).all(),"Invalid mean archive")
    means,_ = boxes(base,raw,args.ring)
    for i in (0,1):
        pair = f"D{i+1}-D{i+2}"
        for j,name in enumerate(NAMES):
            active,pct,fixed = changes(raw,means,i,j)
            row, = [r for r in report["rows"] if r["rings"]==args.ring
                    and r["pair"]==pair and r["field"]==name]
            key = "fixed_ring0_" if fixed else ""
            count = row["fixed_ring0_count" if fixed else "eligible"]
            peak = row.get(key+"max_pct")
            mesh.require(active.sum()==count and (not count or
                         np.isclose(pct[active].max(),np.inf if peak=="unbounded" else peak)),
                         "Mean data disagree with summary")
            title = f"Redwood 1500 lbf | {pair} | {name} | D1 volume means | rings {args.ring}"
            if row["screen"]=="RECHECK":
                title += " | RECHECK | estimated values only"
            show(base,ids,active,pct,fixed,title,
                 folder/f"{pair}_{name}_ring{args.ring}.png",args.save)


if __name__=="__main__":
    main()
