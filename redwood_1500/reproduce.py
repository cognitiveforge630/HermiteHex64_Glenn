"""Fresh D1-YZ meshes and one external result path for the Redwood study."""
import os
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile
import shutil
from stage_progress import timed
from mesh_completion import reusable, publish
import numpy as np
import pyvista as pv

os.environ["HEX64_MESH"] = "refined"
os.environ["HEX64_NESTED"] = "1"
import mesh
from nested_refinement import parents


def generator_root():
    sibling = Path(__file__).resolve().parents[2] / "FEMPyVistaUnstructuredGrid"
    return Path(os.environ.get("FEM_MICROMESH_GENERATOR_ROOT", str(sibling))).resolve()

def generator_revision():
    root = generator_root()
    def git(*args):
        return subprocess.check_output(["git", "-C", str(root), *args], text=True).strip()
    if git("status", "--porcelain"):
        raise ValueError("Mesh generator must be a clean Git checkout")
    return git("rev-parse", "HEAD")

def generator_command(module, *arguments):
    """Run the companion generator, never construct production meshes here."""
    generator = generator_root()
    if not (generator / "tools" / (module + ".py")).is_file():
        raise FileNotFoundError(f"Companion generator not found: {generator}; see README")
    with timed(f"Companion {module}", interval=5):
        subprocess.run([sys.executable, "-u", "-m", "tools." + module, *map(str, arguments)],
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


def generate_level(i, uniform=False, *, root=None):
    root = mesh.ROOT if root is None else root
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
            with timed(f"D{i} axis {axis} selection", interval=5):
                select_refinement(source, axis, selection)
            generator_command("micromesh_subdivide", source, "--csv", selection,
                              "--axis", "yz"[axis-1], 2, "--output", dest)
    with timed(f"D{i} tagged mesh import and validation", interval=5):
        current = mesh.Mesh(pv.read(target))
    check_counts(current, i, uniform)
    return current

def check_counts(current, i, uniform):
    f = 2**(i-1)
    refine = i == 1 and not uniform
    expected = (14400, 17856) if refine else (12288*f**3, 15360*f**3)
    if (int(current.beam.sum()), len(current.cells)) != expected:
        raise ValueError(f"Unexpected D{i} beam or total count")
    print(f"D{i} | {current.beam.sum():,} beam | {len(current.cells):,} total", flush=True)
    return current


def generate(uniform=False, through=3):
    root = mesh.ROOT
    root.mkdir(parents=True, exist_ok=True)
    allowed = {f"micromesh_density{i}_yz_refined_bc.vtk{ext}" for i in (1,2,3) for ext in ("", ".verified.json")}
    for entry in root.iterdir():
        if entry.name not in allowed and not (entry.is_dir() and entry.name.startswith(".mesh-build-D")):
            raise FileExistsError(f"Unrecognized existing mesh artifact: {entry}; choose a fresh root")
    revision = generator_revision()
    for i in range(1, through+1):
        target = root / f"micromesh_density{i}_yz_refined_bc.vtk"
        config = dict(generator=revision, level=i, uniform=uniform,
                      dimensions=[4,8,12], stub_length=3, release_depth=1,
                      recipe="redwood-yz-v1", numpy=np.__version__,
                      pyvista=pv.__version__, vtk=str(pv.vtk_version_info))
        with timed(f"D{i} check completion record", interval=5):
            reuse = reusable(target, config)
        if reuse:
            print(f"D{i}: verified file identity; reusing {target}", flush=True)
            with timed(f"D{i} tagged mesh import and validation", interval=5):
                current = mesh.read(i)
                check_counts(current,i,uniform)
        else:
            if mesh.RESULTS.exists() and any(mesh.RESULTS.iterdir()):
                raise FileExistsError(f"Existing results: {mesh.RESULTS}; refusing to generate missing mesh")
            staging = Path(tempfile.mkdtemp(prefix=f".mesh-build-D{i}-", dir=root))
            print(f"D{i}: building in {staging}", flush=True)
            current = generate_level(i, uniform, root=staging)
        with timed(f"D{i} nested geometry validation", interval=5):
            if i == 1:
                base = current
            else:
                parents(previous,current)
            if i == 3:
                parents(base,current,ratio=4)
        if not reuse:
            with timed(f"D{i} publish verified mesh", interval=5):
                publish(staging / target.name, target, config)
            shutil.rmtree(staging)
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
        import argparse
        parser = argparse.ArgumentParser(description="Generate verified meshes only")
        parser.add_argument("--uniform", action="store_true")
        parser.add_argument("--through", type=int, choices=(1,2,3), default=3)
        args = parser.parse_args()
        generate(uniform=args.uniform, through=args.through)
    elif stage=="view_mesh":
        view_mesh()
    elif stage=="neighborhood_means" and len(sys.argv)>1:
        import argparse
        argparse.ArgumentParser(description="Integrate all three saved fields for rings 0, 1 and 2").parse_args()
    else:
        runpy.run_module(stage,run_name="__main__",alter_sys=True)


if __name__=="__main__":
    main()
