"""Short regressions: no production files or third-party VTK installation needed."""
from fractions import Fraction
from pathlib import Path
from types import SimpleNamespace
import importlib.util
import sys
import numpy as np
import pytest
import study_checks as c

ROOT = Path(__file__).resolve().parent


def test_stored_field_threshold():
    # Original Round 6 reproduction, independently evaluate the 11x11x11 grid
    # and 56 additional supports. The field varies only along Z.
    G = 1100000.0 * .077
    q = np.nextafter(3./G, 0.)
    h = np.full(3,.125)
    v = np.zeros((8,8,8,3))
    z = .001 + np.arange(4)/3*h[2]*q
    z[1] = np.nextafter(z[1],np.inf)
    v[::2,::2,::2,1] = z
    v[::2,::2,1::2,1] = q
    from itertools import product
    pts = np.array(list(product(np.linspace(0,1,11),repeat=3)) +
                   [p for p in product(np.arange(4)/3,repeat=3) if any(0<t<1 for t in p)])
    # Independent 1D exact polynomial derivative, no affine substitution.
    from numpy.polynomial import Polynomial
    # Rational Hermite weights from cardinal conditions, directly via products.
    def oracle(t):
        t=Fraction(float(t)).limit_denominator(10)
        w=Fraction(float(h[2])); result=Fraction(0)
        for i in range(4):
            x=Fraction(i,3); others=[Fraction(j,3) for j in range(4) if j!=i]
            L=np.prod([(t-y)/(x-y) for y in others]); Lp=sum(np.prod([(t-y)/(x-y) for y in others if y!=a])/(x-a) for a in others)
            S=sum(1/(x-y) for y in others)
            result += (Fraction(float(z[i]))-Fraction(float(z[0])))* (2*L*Lp*(1-2*S*(t-x))-2*S*L*L)/w
            result += Fraction(float(q))*(L*L+2*(t-x)*L*Lp)
        return float(result*Fraction(G))
    D=np.zeros((6,6)); D[4,4]=G
    old=np.zeros((1,len(pts),3)); new=old.copy(); new[...,2]=3.
    assert c.resolve_thresholds(old,new,lambda:np.zeros_like(v),lambda:v,h,h,np.zeros(3),pts,D)==1387
    expected=np.array([abs(oracle(t)) for t in pts[:,2]])
    np.testing.assert_array_equal(new[0,:,2],expected)
    assert np.count_nonzero(expected>=3)==605


def test_checkpoint_constraints_and_metadata():
    shape=(8,8,8,3); free=np.ones(shape,bool); free[:,:,:2]=False
    model=SimpleNamespace(free_mask=lambda axes:free)
    parity=np.array([[-1,1,1],[-1,1,-1]])
    v=np.zeros(shape); v[::2,::2,2,1]=1
    c.check_constraints(v,None,model,parity)
    def record(v,steps):
        return {k:np.array(x) for k,x in dict(version=2,model='model',parameters='params',level=1,residual=0.,steps=steps,digest=c.field_digest(v,'model','params',1,0.,steps)).items()}
    c.check_checkpoint(record(v,1),v,'model','params',1)
    with pytest.raises(ValueError,match='metadata'):
        c.check_checkpoint(record(v,0),v,'model','params',1)
    bad=v.copy(); bad[0,0,0,1]=1
    c.check_checkpoint(record(bad,1),bad,'model','params',1) # digest alone is not physical validation
    with pytest.raises(ValueError,match='prescribed'):
        c.check_constraints(bad,None,model,parity)
    bad=v.copy(); bad[0,0,2,1]=2
    with pytest.raises(ValueError,match='symmetry'):
        c.check_constraints(bad,None,model,parity)


@pytest.mark.parametrize('folder',['.','continuous','spring_z0','tapered','redwood_1500'])
@pytest.mark.parametrize('invalid',[4294969309,-1,18117,1.5])
def test_mesh_rejects_before_narrowing(folder,invalid,monkeypatch):
    # Stub only the VTK carrier, exercise actual reader constructor up to rejection.
    class Grid: pass
    monkeypatch.setitem(sys.modules,'pyvista',SimpleNamespace(UnstructuredGrid=Grid))
    spec=importlib.util.spec_from_file_location('reader',ROOT/folder/'mesh.py')
    m=importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    g=Grid(); g.celltypes=np.array([12]); g.field_data={'length_units':['inches']}
    g.points=np.zeros((18117,3)); g.bounds=(0,4,0,8,-3,12); g.n_cells=1
    g.cells_dict={12:np.array([[invalid,1,2,3,4,5,6,7]])}
    with pytest.raises(ValueError,match='original Hex8 connectivity'):
        m.Mesh(g)


def test_exact_source_compatibility():
    # Changing the bearing law invalidates every prior cubic checkpoint.
    assert c.prior_source_id(c.source_id(ROOT/'redwood_1500')) is None
    for folder in ['.','continuous','spring_z0','tapered']:
        assert c.prior_source_id(c.source_id(ROOT/folder)) is not None
    assert c.prior_source_id('unknown') is None


def test_equilibrium_not_self_reported():
    v=np.zeros((8,8,8,3)); free=np.zeros((4,4,8,3),bool); free[0,0,2,1]=True
    system=SimpleNamespace(free=free,b=np.array([2.]),action=lambda u:2*u)
    v[0,0,2,1]=1
    assert c.verify_equilibrium(v,system)==0
    v[0,0,2,1]=.5
    with pytest.raises(ValueError,match='equilibrium'):
        c.verify_equilibrium(v,system)
