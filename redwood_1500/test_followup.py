"""Small synthetic regressions for the December 28 register."""
from fractions import Fraction
import numpy as np
from numpy.polynomial import Polynomial
import pytest
import compare as c
import neighborhood_means as means
import shear_average as sa
from test_coverage import cube


@pytest.mark.parametrize("axis",[0,1])
def test_mean_sign_change(axis,monkeypatch):
    def fields(n,factor):
        m,v = cube(n,factor*Polynomial([-8.,16.]))
        v[...,2] = 0
        if axis == 0:
            v[...,0] = v[...,1]*c.D[4,4]/c.D[5,5]
            v[...,1] = 0
        return m,v
    for change in (0.,.03):
        states = [fields(n,1+change if n>1 else 1) for n in (1,2,4)]
        monkeypatch.setattr(c,"load",lambda level: states[level-1])
        base = states[0][0]
        data = np.stack([means.integrate(c,base,i) for i in (1,2,3)])
        for row in means.summarize(c,base,data):
            if row["field"] in (means.NAMES[1-axis],"resultant"):
                if row["pair"] == "D1-D2" and change:
                    assert row["screen"] in ("RECHECK","EXCEEDS")
                else:
                    assert row["screen"] == "WITHIN"


def test_limit_side():
    for offset in (-1,0,1):
        stress = [0,0,0,0,Fraction(128),96+Fraction(offset,10**16)]
        values = c.material_values(np.array([[stress]],float))
        c.coverage_checks.exact_material(values,0,0,stress,c.REFERENCES)
        assert bool(values["shear_parallel"][0,0] > 160) == (offset>0)


def test_swapped_rows(tmp_path,monkeypatch):
    import view_means as viewer
    monkeypatch.setattr(viewer.solve,"fingerprint",lambda base: base)
    path = tmp_path/"means.npz"
    rows = np.array([[10.,11.],[10.,10.]])
    np.savez(path,means=rows,ids=[0,1])
    report = dict(mesh_id="original",archive_sha256=c.checks.file_hash(path))
    viewer.check_archive(tmp_path,report,"original")
    with pytest.raises(ValueError):
        viewer.check_archive(tmp_path,report,"other")
    np.savez(path,means=rows[::-1],ids=[0,1])
    with pytest.raises(ValueError):
        viewer.check_archive(tmp_path,report,"original")


def test_missing_checkpoint(tmp_path,monkeypatch):
    monkeypatch.setattr(sa,"RESULTS",tmp_path)
    for action in (sa.finish,sa.require_checkpoints):
        live = tmp_path/"study.json"
        live.write_text('{"status":"PASS"}')
        with pytest.raises(FileNotFoundError):
            action()
        assert not live.exists()
    assert len(list(tmp_path.glob("study.invalid-*.json"))) == 2


def test_images_and_evidence(tmp_path):
    for name in ("D1_shear_yz_psi.png","D1_shear_xz_psi.png","common_gauss.gz"):
        (tmp_path/name).touch()
    with c.checks.publication(tmp_path,[],checkpoint=1) as stage:
        (stage/"D1.npz").touch()
    assert [p.name for p in tmp_path.iterdir()] == ["D1.npz"]


def test_common_material(tmp_path):
    for value in (150.,161.):
        states = [cube(n,Polynomial([value])) for n in (1,2,4)]
        r = c.coverage_checks.common(c,states,tmp_path)
        for part in (r,r["gauss"]):
            peak = part["material"]["D1"]["shear_parallel"]
            assert peak["element"] == 0 and len(peak["xyz_in"]) == 3
            assert peak["failed"] == (value>160)
            assert part["status"] == ("FAIL" if value>160 else "PASS")
        assert r["gauss"]["eligible"][2] == 64*512
        assert c.coverage_checks.common(c,states,tmp_path,replay=True) == r
    (tmp_path/"common_gauss.gz").write_bytes(b"")
    with pytest.raises(ValueError):
        c.coverage_checks.common(c,states,tmp_path,replay=True)


def test_union_gauss(tmp_path):
    z = Polynomial([0.,1.])
    z0 = c.integration.NODES[2]/4
    g = 3+3*(z-z0)**2*(z-.5)
    for factor in (1.,.999999):
        states = [cube(1,g-1e-6-.5*(1-z)**4),cube(2,g-1e-6),cube(4,factor*(g+1e-6))]
        r = c.coverage_checks.common(c,states,tmp_path)
        assert r["scheduled_status"] == "PASS"
        assert r["gauss"]["failed"][0][2] == (1024 if factor==1 else 0)
        assert r["status"] == ("FAIL" if factor==1 else "PASS")

def test_above_floor_gauss(tmp_path):
    from hex64 import support
    import locate_failures
    z = Polynomial([0.,1.])
    z0 = c.integration.NODES[2]/4
    p = (1-2*z)**5*(1+10*z/(1-12*z0))
    for scale in (1.,.99):
        states = [cube(n,Polynomial([50.])) for n in (1,2,4)]
        left = scale*1.0025*p/p(z0)
        right = scale*.9999*(2*z-1)
        for m,v in states[1:]:
            t = support(m.axes[2])
            u = np.where(t<.5,left.integ()(t),left.integ()(.5)+right.integ(lbnd=.5)(t))
            v[::2,::2,::2,1] += u/c.D[4,4]
            v[::2,::2,1::2,1] += np.where(t<.5,left(t),right(t))/c.D[4,4]
        r = c.coverage_checks.common(c,states,tmp_path)
        failures = locate_failures.common_failures(tmp_path/"common_gauss.gz",
                                                    states[-1][0],r["gauss"],gauss=True)
        assert r["scheduled_status"] == "PASS"
        assert len(failures) == (1024 if scale==1 else 0)
        assert r["status"] == ("FAIL" if scale==1 else "PASS")


def test_supplemental_tampering():
    import audit_round5 as audit
    a = np.zeros((1,4,6))
    a[...,4:] = (10.,8.)
    b = a.copy()
    b[...,4:] = (-10.,5.)
    totals = {}
    mask = np.ones((1,4),bool)
    audit.accumulate_shear(totals,a,b,mask)
    fields,flips = c.summarize_shear(a,b,mask)
    report = {k:dict(eligible=n,failed=f,max_pct=p,status="FAIL") for k,(n,f,p) in fields.items()}
    report["signed_yz"]["reversals"] = flips
    audit.verify_shear(totals,report)
    for key in report:
        with pytest.raises(ValueError):
            audit.verify_shear(totals,{**report,key:dict(report[key],failed=0,max_pct=0,status="PASS")})
    report["signed_yz"]["reversals"] = 0
    with pytest.raises(ValueError):
        audit.verify_shear(totals,report)
