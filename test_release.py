from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest
import study_checks as checks
from compare import POINTS, operator, D


@pytest.mark.parametrize("variant", ["continuous", "spring_z0", "tapered", "redwood_1500"])
def test_variant(variant):
    tests = ["test_hex64.py"]
    if variant == "redwood_1500":
        tests.extend(["test_repairs.py", "test_coverage.py", "test_locations.py", "test_nested_refinement.py", "test_followup.py"])
    result = subprocess.run(
        [sys.executable, "-m", "pytest", "-q", "-s", *tests],
        cwd=Path(__file__).parent / variant, capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr


@pytest.mark.parametrize("level", [1, 2, 3])
def test_checkpoint_dependencies(tmp_path, level):
    keep = {"D1.npz", "D2.npz", "D3.npz", "notes.csv"}
    remove = {"study.json", "report.json"}
    for i in (1, 2, 3):
        (remove if level == i else keep).add(f"D{i}_tension_psi.png")
    for i in (2, 3):
        for suffix in (".npz", ".csv", "_shear.png", ".json", "_shear_average.csv"):
            affected = level in (i-1, i) or (level == 1 and suffix in (".json", "_shear_average.csv"))
            (remove if affected else keep).add(f"D{i-1}_D{i}" + suffix)
    for name in keep | remove:
        (tmp_path / name).touch()
    checks.invalidate_checkpoint(tmp_path, level)
    assert {p.name for p in tmp_path.iterdir()} == keep


def test_wrong_component_and_duplicate_sample():
    h = np.array([0.5, 0.125, 0.25])
    op = operator(POINTS, h)
    checks.reference(POINTS, op, h, np.zeros(3), h, D, False)
    op[:, 1] = op[:, 3]
    with pytest.raises(ValueError, match="operator"):
        checks.reference(POINTS, op, h, np.zeros(3), h, D, False)



def test_checkpoint_format_and_model_drift(tmp_path, monkeypatch):
    import shutil
    import solve
    from test_hex64 import test_first_run_checkpoint as setup

    setup(tmp_path, monkeypatch)
    path = solve.RESULTS / "D1.npz"
    original = path.read_bytes()
    with np.load(path) as data:
        state = dict(data)
    assert state["version"] == 2
    for key, invalid in (("v", state["v"].view(np.int64)),
                         ("v", state["v"].astype(">f8")),
                         ("v", np.asfortranarray(state["v"])),
                         ("parameters", "{}"), ("level", 2), ("steps", 99)):
        np.savez(path, **{**state, key: invalid})
        with pytest.raises(ValueError):
            solve.load(1)
    path.write_bytes(original)
    for name in ("basis", "mesh", "hex64", "fast", "solve"):
        shutil.copyfile(solve.HERE / (name + ".py"), tmp_path / (name + ".py"))
    monkeypatch.setattr(solve, "HERE", tmp_path)
    m, _ = solve.load(1)
    cg = solve.cg

    def change_load(*args, **kwargs):
        source = tmp_path / "hex64.py"
        source.write_text(source.read_text().replace("LOAD = 7000.0", "LOAD = 1500.0"))
        return cg(*args, **kwargs)

    monkeypatch.setattr(solve, "cg", change_load)
    with pytest.raises(ValueError, match="changed"):
        solve.save(m, 1, 10)
    assert path.read_bytes() == original
    with pytest.raises(ValueError, match="changed"):
        solve.load(1)


def test_output_root(tmp_path, monkeypatch):
    from output_paths import PROJECT, VARIABLE, VARIANTS, results_for
    monkeypatch.delenv(VARIABLE, raising=False)
    assert results_for("baseline") == PROJECT / "outputs" / "baseline" / "yz_refined"
    external = tmp_path / "external study outputs"
    monkeypatch.setenv(VARIABLE, str(external))
    for variant in VARIANTS:
        folder = results_for(variant, create=True)
        assert folder == external / variant / "yz_refined"
        assert folder.is_dir()
        assert results_for(variant, refined=False) == external / variant / "original"
    monkeypatch.setenv(VARIABLE, "relative")
    with pytest.raises(ValueError, match="absolute"):
        results_for("baseline")
