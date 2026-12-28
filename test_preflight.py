import pytest
from preflight import FILES, locate


def test_find_complete_mesh_set(tmp_path):
    folder = tmp_path / "old project" / "FEMPyVistaUnstructuredGrid_Outputs"
    folder.mkdir(parents=True)
    for name in FILES:
        (folder / name).touch()
    assert locate(None, tmp_path) == folder.resolve()
    other = tmp_path / folder.name
    other.mkdir()
    for name in FILES[:2]:
        (other / name).touch()
    with pytest.raises(ValueError, match="density3"):
        locate(other, tmp_path)
    assert locate(None, tmp_path) == folder.resolve()
    (other / FILES[2]).touch()
    with pytest.raises(ValueError, match="Multiple"):
        locate(None, tmp_path)
    assert locate(folder, tmp_path) == folder


def test_mesh_sets_cannot_be_combined(tmp_path):
    for i, name in enumerate(FILES):
        folder = tmp_path / str(i) / "FEMPyVistaUnstructuredGrid_Outputs"
        folder.mkdir(parents=True)
        (folder / name).touch()
    with pytest.raises(ValueError, match="No complete"):
        locate(None, tmp_path)
