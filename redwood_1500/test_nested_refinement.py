"""Synthetic Cartesian tests for the experimental mapping."""
import numpy as np
import pytest
from types import SimpleNamespace
from nested_refinement import parents

def grid(axes):
    axes = [np.asarray(x, float) for x in axes]
    shape = tuple(len(x)-1 for x in axes)
    ijk = np.indices(shape).reshape(3,-1).T
    lo = np.column_stack([a[i] for a,i in zip(axes,ijk.T)])
    h = np.column_stack([np.diff(a)[i] for a,i in zip(axes,ijk.T)])
    return SimpleNamespace(axes=axes,lo=lo,h=h,beam=np.ones(len(lo),bool),
                           lookup=np.arange(len(lo)).reshape(shape))

def test_anisotropic():
    a = grid([[0,1],[0,.5,1],[0,.5,1]])
    b = grid([[0,.5,1],[0,.5,.75,1],[0,.25,.5,1]])
    ids,p = parents(a,b)
    assert len(ids)==18
    assert set(p)==set(range(4))
    assert np.all(a.h[p,0] == 2*b.h[ids,0])

def test_identical_rejected():
    a = grid([[0,1]]*3)
    with pytest.raises(ValueError,match="density separation"):
        parents(a,a)

def test_non_nested_rejected():
    a = grid([[0,.5,1]]*3)
    b = grid([[0,.25,.75,1]]*3)
    with pytest.raises(ValueError,match="Non-nested"):
        parents(a,b)
