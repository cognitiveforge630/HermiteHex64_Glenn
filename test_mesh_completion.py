"""Restart integrity, without production allocation or solver execution."""
import sys
from pathlib import Path
import pytest
sys.path.insert(0,str(Path(__file__).parent/"redwood_1500"))
from mesh_completion import publish, reusable, record_path

def test_completion(tmp_path):
    src=tmp_path/"stage.vtk"
    dst=tmp_path/"mesh.vtk"
    cfg={"level":1,"generator":"abc"}
    src.write_bytes(b"verified mesh")
    assert not reusable(dst,cfg)
    publish(src,dst,cfg)
    assert reusable(dst,cfg)
    with pytest.raises(ValueError):
        reusable(dst,{"level":2})
    with pytest.raises(FileExistsError):
        publish(src,dst,cfg)
    dst.write_bytes(b"changed mesh")
    with pytest.raises(ValueError):
        reusable(dst,cfg)

def test_unmarked(tmp_path):
    dst=tmp_path/"mesh.vtk"
    dst.write_bytes(b"partial")
    with pytest.raises(ValueError):
        reusable(dst,{})
    dst.unlink()
    record_path(dst).write_text("{}")
    with pytest.raises(ValueError):
        reusable(dst,{})
