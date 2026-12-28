"""Create isolated D1-YZ mesh and copy unchanged D2/D3 evidence; never solve."""
import argparse
from pathlib import Path
import shutil
import numpy as np
import pyvista as pv
if __package__:
    from .mesh import Mesh, CORNERS
    from .nested_refinement import parents
else:
    from mesh import Mesh, CORNERS
    from nested_refinement import parents

def build(old):
    axes = [a.copy() for a in old.axes]
    for axis, ranges in [(1, [(0,.5),(7.5,8)]), (2, [(0,.5)])]:
        a = axes[axis]
        mid = (a[:-1]+a[1:])/2
        keep = np.zeros(len(mid),bool)
        for lo,hi in ranges:
            keep |= (a[:-1]>=lo)&(a[1:]<=hi)
        axes[axis] = np.sort(np.r_[a,mid[keep]])
    shape = tuple(map(len,axes))
    xyz = np.stack(np.meshgrid(*axes,indexing="ij"),axis=-1).reshape(-1,3)
    origin = np.indices(tuple(n-1 for n in shape)).reshape(3,-1).T
    cells = np.column_stack([np.ravel_multi_index((origin+c).T,shape) for c in CORNERS])
    g = pv.UnstructuredGrid(np.c_[np.full(len(cells),8),cells].ravel(),
                            np.full(len(cells),12,np.uint8),xyz)
    g.field_data["length_units"] = ["inches"]
    g.cell_data["region"] = (xyz[cells[:,0],2]<0).astype(np.int32)
    fixed = np.repeat((xyz[:,2]<-1)[:,None],6,axis=1)
    fixed[:,1] |= (xyz[:,2]<=0)&np.isin(xyz[:,1],[0,8])
    g.point_data["fixed_dofs"] = fixed.astype(np.uint8)
    g.point_data["dirichlet_values"] = np.zeros(fixed.shape)
    m = Mesh(g)
    if len(m.cells)!=17856 or m.beam.sum()!=14400:
        raise ValueError("Unexpected D1-YZ cell counts")
    if (m.h.max(axis=1)/m.h.min(axis=1)).max()>10:
        raise ValueError("Aspect ratio exceeds 10")
    return m

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("mesh-source","output-source","mesh-target","output-target"):
        p.add_argument("--"+name,type=Path,required=True)
    a=p.parse_args()
    src, out, dst, target = [x.resolve() for x in (a.mesh_source,a.output_source,a.mesh_target,a.output_target)]
    if dst.exists() or target.exists() or dst==target:
        raise ValueError("Both target directories must be new and distinct")
    names=[f"micromesh_density{i}_yz_refined_bc.vtk" for i in (1,2,3)]
    old, d2, d3=[Mesh(pv.read(src/n)) for n in names]
    m=build(old)
    parents(m,d2)
    parents(m,d3,ratio=4)
    parents(d2,d3)
    for i in (2,3):
        if not (out/"redwood_1500"/"yz_refined"/f"D{i}.npz").is_file():
            raise ValueError("Missing source checkpoint")
    dst.mkdir(parents=True)
    results=target/"redwood_1500"/"yz_refined"
    results.mkdir(parents=True)
    m.grid.save(dst/names[0],binary=True)
    Mesh(pv.read(dst/names[0]))
    for i in (2,3):
        shutil.copy2(src/names[i-1],dst/names[i-1])
        shutil.copy2(out/"redwood_1500"/"yz_refined"/f"D{i}.npz",results/f"D{i}.npz")
    print("Prepared",dst,results,flush=True)
    print("D1 cells",len(m.cells),"beam",int(m.beam.sum()),flush=True)

if __name__=="__main__":
    main()
