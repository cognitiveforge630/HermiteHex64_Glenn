"""Small counterexamples from the follow-up register, no production inputs."""
from types import SimpleNamespace
import numpy as np
from numpy.polynomial import Chebyshev, Legendre, Polynomial
import pytest

import compare as c
import coverage_checks as coverage
from hex64 import support
from mesh import CORNERS
import shear_average as sa


P = Chebyshev([.25405093,-.42708333,.55923446,-.35590278,.24594907,-.21701389,-1.05923446],
              domain=[0,1])


def cube(n, shear, scale=1):
    axis = np.linspace(0.,1.,n+1)
    xyz = np.stack(np.meshgrid(axis,axis,axis,indexing="ij"),axis=-1).reshape(-1,3)
    origins = np.indices((n,)*3).reshape(3,-1).T
    cells = np.ravel_multi_index((origins[:,None]+CORNERS).transpose(2,0,1),(n+1,)*3)
    h = np.full((n**3,3),1./n)
    m = SimpleNamespace(axes=[axis]*3,xyz=xyz,lo=xyz[cells[:,0]],cells=cells,
                        h=h,beam=np.ones(n**3,bool),lookup=np.arange(n**3).reshape((n,)*3),
                        groups=[(h[0],np.arange(n**3))])
    v = np.zeros((6*n+2,)*3+(3,))
    z = support(axis)
    t = np.minimum(z*scale,1.)
    v[::2,::2,::2,1] = (shear.integ()(t)/scale + shear(1.)*np.maximum(z-1./scale,0))/c.D[4,4]
    v[::2,::2,1::2,1] = shear(t)/c.D[4,4]
    # Nonzero tension and compression away from the neutral plane.
    x = z[:,None,None]-.5
    v[::2,::2,::2,2] = .0001*x*z
    v[1::2,::2,::2,2] = .0001*z
    v[::2,::2,1::2,2] = .0001*x
    v[1::2,::2,1::2,2] = .0001
    return m,v


def test_interior_peak():
    a = cube(1,Polynomial([157.]))
    b = cube(2,157+2.95*P,2)
    result = coverage.interior(c,a,b)
    assert not result["passed"]
    assert result["peaks"]["shear_parallel"]["maximum"] == pytest.approx(162.463,abs=.002)
    assert result["peaks"]["change_pct"]["maximum"] > 3.47


def test_common_locations(tmp_path):
    states = [cube(1,Polynomial([50.])),cube(2,50+.95*P,2),cube(4,50+.95*P,2)]
    report = coverage.common(c,states,tmp_path)
    assert report["status"] == "FAIL"
    assert report["max_pct"][0][2] == pytest.approx(3.473904,abs=.00001)
    assert report["failed"][1] == [0,0,0]
    assert coverage.common(c,states,tmp_path,replay=True) == report
    with (tmp_path/"common_d3.gz").open("wb") as stream:
        stream.write(b"")
    with pytest.raises(ValueError):
        coverage.common(c,states,tmp_path,replay=True)


def test_common_eligibility(tmp_path):
    states = [cube(1,Polynomial([3.01,.039])),cube(2,Polynomial([2.99,.039])),
              cube(4,Polynomial([2.99,.039]))]
    z = support(states[2][0].axes[2])
    v = states[2][1]
    t = np.minimum(z,.25)
    v[::2,::2,::2,1] -= 2.99*(t-2*t*t)/c.D[4,4]
    v[::2,::2,1::2,1] -= 2.99*(1-4*t)/c.D[4,4]
    report = coverage.common(c,states,tmp_path)
    assert report["status"] == "FAIL" and report["max_pct"][1][2] == pytest.approx(100.)
    for value,status in [(2.5,"INSUFFICIENT_DATA"), (10.,"PASS")]:
        states = [cube(n,Polynomial([value])) for n in (1,2,4)]
        report = coverage.common(c,states,tmp_path)
        assert report["status"] == status
        assert report["eligible"][2] == (0 if value < 3 else 64*1387)


@pytest.mark.parametrize("offset",[0.,5.])
def test_mean_absolute_shear(offset):
    shear = offset+50*Legendre.basis(6,domain=[0,1])
    exact = abs(np.diff(shear.integ()(np.r_[0.,shear.roots(),1.]))).sum()
    for n in (1,2,4):
        m,v = cube(n,shear)
        assert sa.means(m,v,6).mean() == pytest.approx(exact,abs=1.e-4)
    assert not c.integration.adaptive_mean(np.linspace(-1,1,512).reshape(8,8,8),budget=0)[1]


def test_corner_stress_and_scaled_residual():
    from scipy.sparse.linalg import LinearOperator, cg
    from hex64 import System
    from threadpoolctl import threadpool_limits

    axes = [np.array(a,float) for a in ([0,.125,2,3.875,4], [0,.0625,4,7.9375,8],
                                        [-3,-1,0,11.9375,12])]
    system = System(axes,quarter=True)
    b = system.b
    A = LinearOperator((len(b),)*2,matvec=system.action,dtype=float)
    M = LinearOperator(A.shape,matvec=system.precondition,dtype=float)
    op = c.operator(np.array([[0.,0.,1.]]),np.array([.125,.0625,.0625]))

    def corner(u):
        return system.expand(u)[:8,:8,-8:,:].ravel() @ op

    fields = []
    with threadpool_limits(1, user_api="blas"):
        for tol in (1.e-10,1.e-12):
            u,info = cg(A,b,M=M,rtol=tol,maxiter=250)
            assert info == 0
            assert c.checks.check_scaled_residual(system,A@u-b) < 1.e-8
            fields.append(u)
        np.testing.assert_allclose(corner(fields[0]),corner(fields[1]),atol=1.e-5)
        # Only the corner brick touches these columns. Other rows vanish.
        selected = np.zeros_like(system.free)
        selected[:6,:6,-6:,:] = True
        cols = np.flatnonzero(selected[system.free])
        selected[:8,:8,-8:,:] = True
        rows = selected[system.free]
        local = np.empty((rows.sum(),len(cols)))
        v = np.zeros_like(b)
        for i,j in enumerate(cols):
            v[j] = 1
            local[:,i] = (A@v)[rows]
            v[j] = 0
        g = op[:,0].reshape(8,8,8,3)[:6,:6,2:,:].ravel()
        # The mixed-derivative columns have very different physical scales.
        # Equilibrate before QR and solve R.T R in two triangular steps.
        # This preserves the original force budget without squaring tiny
        # singular values from the unscaled system.
        from scipy.linalg import solve_triangular
        scale = np.linalg.norm(local,axis=0)
        assert np.all(scale > 0)
        r = np.linalg.qr(local/scale,mode="r")
        dual = solve_triangular(r,g/scale,trans="T")
        v[cols] = solve_triangular(r,dual)/scale
        for factor,limit in [(9.e-11,3.),(9.e-9,625.)]:
            disturbed = fields[0]+v*factor*4.3216420831/np.linalg.norm(A@v)
            imbalance = A@disturbed-b
            assert np.linalg.norm(imbalance)/np.linalg.norm(b) < 1.e-8
            assert corner(disturbed)[0] > limit
            with pytest.raises(ValueError,match="Preconditioned"):
                c.checks.check_scaled_residual(system,imbalance)


def test_parallel_common_preserves_evidence(tmp_path):
    from gzip import open as gzopen
    from copy import deepcopy
    states = [cube(1,Polynomial([50.])),cube(2,50+.95*P,2),cube(4,50+.95*P,2)]
    serial, parallel = tmp_path/'serial', tmp_path/'parallel'
    serial.mkdir(); parallel.mkdir()
    a = coverage.common(c,states,serial)
    b = coverage.common(c,states,parallel,workers=2)
    assert coverage.common(c,states,parallel,replay=True,workers=2) == b
    for name in ('common_d3.gz','common_gauss.gz'):
        with gzopen(serial/name,'rb') as x, gzopen(parallel/name,'rb') as y:
            assert x.read() == y.read()
    def without_hashes(row):
        row = deepcopy(row)
        row.pop('sha256'); row['gauss'].pop('sha256')
        return row
    assert without_hashes(a) == without_hashes(b)
    assert coverage.interior(c,*states[:2]) == coverage.interior(c,*states[:2],workers=2)


def test_ordered_batches_and_failure_propagation():
    from concurrent.futures import ThreadPoolExecutor
    from threading import Event
    later = Event()
    def work(i):
        if i == 0:
            assert later.wait(3)
        elif i == 1:
            later.set()
        elif i == 3:
            raise ValueError('injected worker mismatch')
        return i
    with ThreadPoolExecutor(2) as pool:
        items = coverage._ordered(pool,work,range(5),4)
        assert [next(items) for _ in range(3)] == [0,1,2]
        with pytest.raises(ValueError,match='injected worker mismatch'):
            next(items)


def test_separate_pair_transactions_survive_common_interrupt(tmp_path):
    # The production launcher uses the existing atomic publication primitive for
    # each stage; no study or common evidence may survive a new pair publication.
    for file in ('study.json','common_d3.gz','common_gauss.gz'):
        (tmp_path/file).write_text('old')
    for level in (2,3):
        name = f'D{level-1}_D{level}.json'
        with c.checks.publication(tmp_path,[level]) as stage:
            (stage/name).write_text(name)
    with pytest.raises(KeyboardInterrupt):
        with c.checks.publication(tmp_path,[]) as stage:
            (stage/'common_d3.gz').write_text('partial')
            raise KeyboardInterrupt()
    assert sorted(p.name for p in tmp_path.iterdir()) == ['D1_D2.json','D2_D3.json']


def test_parallel_multiple_batches_same_geometry():
    state = cube(4,Polynomial([50.]))
    serial = list(coverage.blocks(c,[state],workers=0))
    parallel = list(coverage.blocks(c,[state],workers=2))
    assert len(serial) == len(parallel) == 2
    for (ids,widths,stress),(other_ids,other_widths,other_stress) in zip(serial,parallel):
        np.testing.assert_array_equal(ids,other_ids)
        np.testing.assert_array_equal(widths,other_widths)
        np.testing.assert_array_equal(stress,other_stress)


def test_parallel_shear_progress_and_values(capsys):
    m,v = cube(6,Polynomial([20.,-43.]))
    serial = sa.means(m,v,6,details=True)
    threaded = sa.means(m,v,6,details=True,workers=2,label="D3 diagnostic")
    np.testing.assert_allclose(serial[0],threaded[0],atol=1e-12,rtol=1e-12)
    np.testing.assert_array_equal(serial[1],threaded[1])
    assert "D3 diagnostic | 216/216 cells (100.0%)" in capsys.readouterr().out


def test_audit_uses_resume_root(tmp_path,monkeypatch):
    import audit_round6
    modules = [SimpleNamespace(REFINED=True) for _ in range(3)]
    monkeypatch.setenv("FEM_HEX64_OUTPUT_ROOT",str(tmp_path))
    with pytest.raises(ValueError,match="audit results"):
        audit_round6.select_results(*modules)
    target = tmp_path/"redwood_1500"/"yz_refined"
    target.mkdir(parents=True)
    assert audit_round6.select_results(*modules) == target
    assert all(module.RESULTS == target for module in modules)
