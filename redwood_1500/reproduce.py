"""Fresh D1-YZ meshes and one external result path for the Redwood study."""
import os
from pathlib import Path
import runpy
import sys
import numpy as np
import pyvista as pv

os.environ["HEX64_MESH"] = "refined"
os.environ["HEX64_NESTED"] = "1"
import mesh
from nested_refinement import parents
from prepare_yz import build


def uniform(f):
    axes = [np.linspace(0,4,8*f+1), np.linspace(0,8,32*f+1),
            np.linspace(-3,12,60*f+1)]
    shape = tuple(map(len, axes))
    xyz = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1).reshape(-1,3)
    origin = np.indices(tuple(n-1 for n in shape)).reshape(3,-1).T
    cells = np.column_stack([np.ravel_multi_index((origin+c).T, shape)
                             for c in mesh.CORNERS])
    grid = pv.UnstructuredGrid(np.c_[np.full(len(cells),8),cells].ravel(),
                               np.full(len(cells),12,np.uint8), xyz)
    grid.field_data["length_units"] = ["inches"]
    grid.cell_data["region"] = (xyz[cells[:,0],2]<0).astype(np.int32)
    fixed = np.repeat((xyz[:,2]<-1)[:,None],6,axis=1)
    fixed[:,1] |= (xyz[:,2]<=0) & np.isin(xyz[:,1],[0,8])
    grid.point_data["fixed_dofs"] = fixed.astype(np.uint8)
    grid.point_data["dirichlet_values"] = np.zeros(fixed.shape)
    return mesh.Mesh(grid)


def generate():
    root = mesh.ROOT
    # Importing the mesh package creates an empty results directory.
    for folder in (mesh.RESULTS, root):
        if folder.exists() and any(folder.iterdir()):
            raise FileExistsError(f"Nonempty folder: {folder}. To resume, skip meshes.")
    root.mkdir(parents=True,exist_ok=True)
    for i in (1,2,3):
        m = build(uniform(1)) if i == 1 else uniform(2**(i-1))
        m.grid.save(root/f"micromesh_density{i}_yz_refined_bc.vtk",binary=True)
        del m
        current = mesh.read(i)
        print(f"D{i} | {current.beam.sum():,} beam | {len(current.cells):,} total",flush=True)
        if i==1:
            base = current
        else:
            parents(previous,current)
        if i==3:
            parents(base,current,ratio=4)
        previous = current


def view_mesh():
    import argparse
    parser = argparse.ArgumentParser(description="Inspect a tagged beam and stub")
    parser.add_argument("--level",choices=(1,2,3),type=int,required=True)
    args = parser.parse_args()
    m = mesh.read(args.level)
    p = pv.Plotter()
    p.set_background("white")
    for mask,color,label in ((m.beam,"steelblue","Cantilever"),(~m.beam,"orange","Stub")):
        part = m.grid.extract_cells(mask).extract_surface(algorithm="dataset_surface")
        part.clear_data()
        p.add_mesh(part,color=color,show_edges=True,edge_opacity=.55,label=label)
    p.add_legend(bcolor="#172332")
    p.add_text(f"D{args.level} | {m.beam.sum():,} beam elements",color="black")
    p.add_axes()
    p.camera_position = [(-15,14,-6),(2,4,5),(0,1,0)]
    p.reset_camera()
    p.show(full_screen=True)


def main():
    stages = ("solve","shear_average","xz_audit","neighborhood_means",
              "view_psi_all","view_qoi","view_means","view_mesh")
    if len(sys.argv)<2 or sys.argv[1] not in ("meshes",*stages):
        raise SystemExit("Choose meshes or " + ", ".join(stages))
    for var in ("FEM_MICROMESH_ROOT","FEM_HEX64_OUTPUT_ROOT"):
        if not Path(os.environ.get(var,"")).is_absolute():
            raise ValueError(f"Set {var} to an absolute path")
    mesh.RESULTS = Path(os.environ["FEM_HEX64_OUTPUT_ROOT"])/"redwood_1500"/"yz_refined"
    print("Meshes",mesh.ROOT,"Results",mesh.RESULTS,flush=True)
    stage = sys.argv.pop(1)
    if stage=="meshes":
        if len(sys.argv)!=1:
            raise SystemExit("meshes takes no options")
        generate()
    elif stage=="view_mesh":
        view_mesh()
    elif stage=="neighborhood_means" and len(sys.argv)>1:
        import argparse
        argparse.ArgumentParser(description="Integrate all three saved fields for rings 0, 1 and 2").parse_args()
    else:
        runpy.run_module(stage,run_name="__main__",alter_sys=True)


if __name__=="__main__":
    main()
