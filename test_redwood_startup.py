"""Regression tests for the fresh-clone Redwood launcher."""
import os
from pathlib import Path
import subprocess
import sys

import pytest


@pytest.mark.parametrize("occupied", [None, "meshes", "results"])
def test_mesh_startup(tmp_path, occupied):
    meshes = tmp_path / "meshes"
    output = tmp_path / "outputs"
    results = output / "redwood_1500" / "yz_refined"
    if occupied:
        folder = meshes if occupied == "meshes" else results
        folder.mkdir(parents=True)
        marker = folder / "existing"
        marker.write_text("keep")

    # Import the real mesh package in a fresh process. Stop at the first
    # allocation so the regression test never builds a production mesh.
    script = """
import sys
import reproduce
assert reproduce.mesh.RESULTS.is_dir()
reproduce.generator_revision = lambda: "test-generator"
def reached_generation(i, uniform=False, *, root=None):
    raise SystemExit(0)
reproduce.generate_level = reached_generation
sys.argv = ["reproduce.py", "meshes"]
reproduce.main()
raise AssertionError("Expected mesh generation to begin or refuse existing data")
"""
    run = subprocess.run(
        [sys.executable, "-c", script],
        cwd=Path(__file__).resolve().parent / "redwood_1500",
        env=dict(os.environ, FEM_MICROMESH_ROOT=str(meshes),
                 FEM_HEX64_OUTPUT_ROOT=str(output)),
        capture_output=True, text=True,
    )
    if occupied:
        assert run.returncode != 0 and "FileExistsError:" in run.stderr, run.stderr
        assert marker.read_text() == "keep"
    else:
        assert run.returncode == 0, run.stderr
        assert meshes.is_dir()
