"""Rebuild the quintic Redwood study from a fresh clone or extracted ZIP."""
import argparse
import json
import math
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
STUDY = ROOT / "redwood_1500"
GENERATOR = "ecf9242107489ae5ee72fb08c0f7cc43a738ef90"
REFERENCE = ROOT / "docs/evidence/regularization_17psi_zero_floor_compact.json"
CELLS = {"D1_D2": 98304, "D2_D3": 786432}
POINTS = {"scheduled": 1387, "gauss": 512}


def verify(data, reference):
    """Check full coverage separately from agreement with recorded peak values."""
    if (data["floors"] != [0] or data["scales"] != [0, 17] or data["limit_pct"] != 2
            or set(data["pairs"]) != set(CELLS)):
        raise ValueError("Unexpected diagnostic settings or missing mesh pair")
    peaks = {(r["pair"], r["qoi"]): r for r in reference["results"]}
    names = set(data["components"])
    if len(names) != 16 or set(peaks) != {(p, n) for p in CELLS for n in names}:
        raise ValueError("Incomplete stress quantities")
    max_difference = 0.
    failures = []
    for pair, cells in CELLS.items():
        grids = data["pairs"][pair]
        if set(grids) != set(POINTS):
            raise ValueError(f"Missing grid in {pair}")
        worst = []
        for grid, points in POINTS.items():
            entry = grids[grid]
            fields = entry["floors"]["0"]
            if (entry["cells"], entry["points_per_cell"], set(fields)) != (cells, points, names):
                raise ValueError(f"Invalid coverage in {pair} {grid}")
            for name, field in fields.items():
                row = field["scales"]["17"]
                value = row["peak_pct"]
                if (field["samples"] != cells * points or field["eligible"] != cells * points
                        or not math.isfinite(value) or value < 0):
                    raise ValueError(f"Invalid samples in {pair} {grid} {name}")
                if row["failed"] != 0 or row["status"] != "WITHIN" or value > 2:
                    failures.append((pair, grid, name, value))
                max_difference = max(max_difference, abs(value - peaks[pair, name][grid]))
                worst.append((value, grid, name))
        print("%s worst %.8f%% (%s, %s)" % (pair, *max(worst)))
    print("Largest peak difference from reference (percentage points):", max_difference)
    if failures:
        raise ValueError(f"Regularized FAIL: {failures}")
    print("Regularized pairwise PASS: all 64 checks within 2%")


def generator(path):
    if not path.exists():
        subprocess.run(["git", "clone", "--no-checkout",
                        "https://github.com/cognitiveforge630/FEMPyVistaUnstructuredGrid.git",
                        str(path)], check=True)
        subprocess.run(["git", "-C", str(path), "checkout", "--detach", GENERATOR], check=True)
    def git(*args):
        return subprocess.check_output(["git", "-C", str(path), *args], text=True).strip()
    if git("rev-parse", "HEAD") != GENERATOR or git("status", "--porcelain"):
        raise ValueError(f"Expected clean generator at {GENERATOR} in {path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["meshes", "plan", "run", "resume", "replay", "maps", "xy"])
    parser.add_argument("--workers", type=int, choices=range(1, 23), default=6)
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--through", type=int, choices=(1,2,3), default=3, help="meshes only: final density")
    parser.add_argument("--mesh-numba", action="store_true", help="opt in to parallel winding indices")
    parser.add_argument("--root", type=Path, default=ROOT / "outputs/regularized_mesh_perf")
    args = parser.parse_args()
    if args.through != 3 and args.stage != "meshes":
        parser.error("--through is only supported with meshes")
    if args.threads < 1:
        parser.error("Positive thread count required")
    root = args.root.resolve()
    meshes = root / "meshes"
    output = root / "outputs"
    companion = root / "FEMPyVistaUnstructuredGrid"
    os.environ.update(FEM_MICROMESH_ROOT=str(meshes), FEM_HEX64_OUTPUT_ROOT=str(output),
                      FEM_MICROMESH_GENERATOR_ROOT=str(companion), HEX64_MESH="refined",
                      HEX64_NESTED="1")
    os.environ["FEM_MESH_NUMBA"] = "1" if args.mesh_numba else "0"
    if args.mesh_numba:
        os.environ["NUMBA_NUM_THREADS"] = str(args.threads)
    sys.path[:0] = [str(STUDY), str(ROOT / "experiments/quintic_regularization")]
    import hex64
    import regularization_expanded as diagnostic
    if hex64.TAPER_PROFILE != "quintic smoothstep" or hex64.LOAD != 1500:
        raise ValueError("Unexpected support or load")
    print(root, hex64.TAPER_PROFILE, flush=True)

    def driver(*args):
        subprocess.run([sys.executable, "-u", str(STUDY / "reproduce.py"), *args],
                       cwd=ROOT, check=True)
    if args.stage == "maps":
        for level in (1, 2, 3):
            subprocess.run([sys.executable, "-u", str(STUDY / "view_psi_all.py"),
                            "--level", str(level), "--save"], cwd=ROOT, check=True)
        return
    if args.stage == "xy":
        subprocess.run([sys.executable, "-u", str(STUDY / "export_xy_shear.py"),
                        "--interactive", "--level", "3", "--workers", str(args.workers)], check=True)
        return
    if args.stage in ("meshes", "plan", "run"):
        generator(companion)
        driver("meshes", "--through", str(args.through))
    if args.stage == "meshes":
        return
    if args.stage == "plan":
        driver("solve")
        return
    if args.stage != "replay":
        driver("solve", "--solve", "--resume", "--levels", "1", "2", "3",
               "--threads", str(args.threads), "--every", "10")
    sys.argv = ["regularization_expanded.py", "--epsilon", "17", "--workers", str(args.workers)]
    report = diagnostic.main()
    verify(json.loads(report.read_text()), json.loads(REFERENCE.read_text(encoding="utf-8")))


if __name__ == "__main__":
    main()
