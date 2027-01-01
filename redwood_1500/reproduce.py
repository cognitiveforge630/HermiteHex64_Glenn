"""Fresh D1-YZ meshes and one external result path for the Redwood study."""
import os
from pathlib import Path
import runpy
import subprocess
import sys
import numpy as np
import pyvista as pv

os.environ["HEX64_MESH"] = "refined"
os.environ["HEX64_NESTED"] = "1"
import mesh
from nested_refinement import parents


def generator_command(module, *arguments):
    """Run the companion generator, never construct production meshes here."""
    sibling = Path(__file__).resolve().parents[2] / "FEMPyVistaUnstructuredGrid"
    generator = Path(os.environ.get("FEM_MICROMESH_GENERATOR_ROOT", str(sibling))).resolve()
    if not (generator / "tools" / (module + ".py")).is_file():
        raise FileNotFoundError(f"Companion generator not found: {generator}; see README")
    subprocess.run([sys.executable, "-m", "tools." + module, *map(str, arguments)],
                   cwd=generator, check=True,
                   env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"))


def select_refinement(source, axis, destination):
    """Write original zero-based IDs for complete conforming interval cuts."""
    m = mesh.Mesh(pv.read(source))
    lo, hi = m.lo[:, axis], m.lo[:, axis] + m.h[:, axis]
    if axis == 1:
        selected = (hi <= 0.5) | (lo >= 7.5)
    elif axis == 2:
        selected = (lo >= 0.0) & (hi <= 0.5)
    else:
        raise ValueError("Expected Y or Z refinement")
    ids = np.flatnonzero(selected)
    if not len(ids):
        raise ValueError("Empty refinement selection")
    np.savetxt(destination, ids, fmt="%d", header="element_id", comments="")


def generate_level(i, uniform=False):
    root = mesh.ROOT
    f = 2**(i-1)
    stem = f"micromesh_density{i}"
    raw = root / (stem + "_raw.vtk")
    target = root / (stem + "_yz_refined_bc.vtk")
    refine = i == 1 and not uniform
    tagged = root / (stem + "_bc.vtk") if refine else target
    generator_command("micromesh_gen", "--dimensions", 4, 8, 12,
                      "--divisions", 8*f, 32*f, 48*f, "--stub-length", 3,
                      "--stub-divisions", 8*f, 32*f, 12*f, "--output", raw)
    generator_command("micromesh_dirichlet", raw, "--release-depth", 1,
                      "--output", tagged)
    if refine:
        ygrid = root / (stem + "_y_bc.vtk")
        for axis, source, dest in ((1, tagged, ygrid), (2, ygrid, target)):
            selection = root / (stem + f"_axis{axis}_selection.csv")
            select_refinement(source, axis, selection)
            generator_command("micromesh_subdivide", source, "--csv", selection,
                              "--axis", "yz"[axis-1], 2, "--output", dest)
    current = mesh.read(i)
    expected = (14400, 17856) if refine else (12288*f**3, 15360*f**3)
    if (int(current.beam.sum()), len(current.cells)) != expected:
        raise ValueError(f"Unexpected D{i} beam or total count")
    print(f"D{i} | {current.beam.sum():,} beam | {len(current.cells):,} total", flush=True)
    return current


def generate(uniform=False):
    root = mesh.ROOT
    # Importing the mesh package creates an empty results directory.
    for folder in (mesh.RESULTS, root):
        if folder.exists() and any(folder.iterdir()):
            raise FileExistsError(f"Nonempty folder: {folder}. To resume, skip meshes.")
    root.mkdir(parents=True, exist_ok=True)
    for i in (1, 2, 3):
        current = generate_level(i, uniform=uniform)
        if i == 1:
            base = current
        else:
            parents(previous, current)
        if i == 3:
            parents(base, current, ratio=4)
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
        if sys.argv[1:] not in ([], ["--uniform"]):
            raise SystemExit("meshes accepts only --uniform (for baseline verification)")
        generate(uniform="--uniform" in sys.argv)
    elif stage=="view_mesh":
        view_mesh()
    elif stage=="neighborhood_means" and len(sys.argv)>1:
        import argparse
        argparse.ArgumentParser(description="Integrate all three saved fields for rings 0, 1 and 2").parse_args()
    else:
        runpy.run_module(stage,run_name="__main__",alter_sys=True)


if __name__=="__main__":
    main()
