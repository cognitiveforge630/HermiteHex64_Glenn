"""Small saved-mask and same-position diagnostic regressions."""
import gzip
import numpy as np
import pytest
from numpy.polynomial import Polynomial

import compare as c
import locate_failures as loc
from test_coverage import cube, P


def test_locate_common_and_interior(tmp_path):
    states = [cube(1,Polynomial([50.])),cube(2,50+.95*P,2),cube(4,50+.95*P,2)]
    summary = c.coverage_checks.common(c, states, tmp_path)
    path = tmp_path / "common_d3.gz"
    failures = loc.common_failures(path, states[2][0], summary)
    assert len(failures) == sum(map(sum,summary["failed"]))
    assert all(pair == 0 and k == 2 for pair,_,_,k in failures)
    study = {"pairs":[{"interior":c.coverage_checks.interior(c,*states[:2])},
                      {"interior":c.coverage_checks.interior(c,*states[1:])}]}
    result = loc.explain(states,study,failures,[])
    assert len(result) == len(failures)+2
    assert all(r["change_pct"]>2 for r in result[:-2])
    assert result[-2]["component"] == "shear"
    assert result[-2]["change_pct"] == pytest.approx(3.518388096,abs=1e-6)
    assert result[-1]["change_pct"] < 2
    assert all(r["d1_cell"] == 0 for r in result)
    # A valid digest alone cannot authorize an erroneous record.
    raw = gzip.decompress(path.read_bytes())
    path.write_bytes(gzip.compress(raw+raw[:loc.RECORD]))
    summary["sha256"] = c.checks.file_hash(path)
    with pytest.raises(ValueError, match="IDs|Duplicate"):
        loc.common_failures(path,states[-1][0],summary)


def test_refinement_candidate():
    a,_ = cube(4,Polynomial([50.]))
    b,_ = cube(8,Polynomial([50.]))
    result = loc.candidate(a,b,np.array([0]),halo=0)
    assert result["old_cells"] == 64
    assert result["proposed_cells"] == 6*6*5
    assert result["axes_in"]["X"] == [0,.125,.25,.5,.75,.875,1]
    assert result["axes_in"]["Y"] == result["axes_in"]["X"]
    assert result["axes_in"]["Z"] == [0,.125,.25,.5,.75,1]
