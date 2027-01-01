"""Locate a complete tagged mesh set, then run tests and planning only."""
import argparse
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
FILES = tuple(f"micromesh_density{i}_yz_refined_bc.vtk" for i in (1, 2, 3))


def missing(folder):
    return [name for name in FILES if not (folder / name).is_file()]


def locate(explicit, parent):
    if explicit is not None:
        folder = Path(explicit)
        if not folder.is_absolute():
            raise ValueError("Provide an absolute mesh directory")
        absent = missing(folder)
        if absent:
            raise ValueError(f"Missing in {folder}: {', '.join(absent)}")
        return folder
    # Support standalone clones beside the original project and sibling layouts.
    name = "FEMPyVistaUnstructuredGrid_Outputs"
    candidates = [parent / name, *parent.glob("*/" + name)]
    matches = sorted({p.resolve() for p in candidates if not missing(p)})
    if len(matches) == 1:
        return matches[0]
    if matches:
        raise ValueError("Multiple complete sets. Select one with --mesh-root:\n"
                         + "\n".join(map(str, matches)))
    raise ValueError(f"No complete D1-D3 tagged set under {parent} in {name} "
                     f"or */{name}. Use --mesh-root with the directory containing "
                     f"{', '.join(FILES)}. See README.md for mesh generation.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mesh-root", type=Path, help="Absolute directory of refined tagged VTK files")
    parser.add_argument("--locate-only", action="store_true", help="Print only the selected directory")
    args = parser.parse_args()
    try:
        folder = locate(args.mesh_root or os.environ.get("FEM_MICROMESH_ROOT"), HERE.parent)
    except (ValueError, OSError) as error:
        parser.error(str(error))
    print(folder, flush=True)
    if args.locate_only:
        return 0
    env = dict(os.environ, FEM_MICROMESH_ROOT=str(folder), HEX64_MESH="refined")
    for command in (["-m", "pytest", "-v", "--tb=short", "--durations=15"],
                    ["solve.py"], ["-m", "redwood_1500.solve"]):
        print("Running python", *command, flush=True)
        result = subprocess.run([sys.executable, "-u", *command], cwd=HERE, env=env)
        if result.returncode:
            return result.returncode
    return 0


if __name__ == "__main__":
    sys.exit(main())
