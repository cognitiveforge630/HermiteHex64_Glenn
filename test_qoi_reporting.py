"""Fast reporting regressions, independent of solver and production data."""
from copy import deepcopy
import pytest
from redwood_1500 import qoi_reporting as q


def row(peak, eligible=10, supplemental=False):
    failed=int(peak == "infinite" or peak > 2)
    result=dict(eligible=eligible, failed=failed, max_pct=peak)
    if supplemental:
        result['status']=q.decision(eligible, failed)
    else:
        result['passed']=q.decision(eligible, failed) == 'PASS'
    return result


def pair(name, xz=0., interior=0., material=True, eligible=10):
    result=dict(pair=name, samples_per_component=100, tension=row(2.), compression=row(1.),
                shear=row(0.), within_references=material,
                supplemental_shear=dict(absolute_xz=row(xz,eligible,True), resultant=row(xz,eligible,True)),
                interior=dict(has_eligible=True, peaks=dict(change_pct=dict(maximum=interior,failed=interior>2),
                              shear_parallel=dict(failed=not material))))
    result.update(q.pair_fields(result))
    return result


def common():
    grid=dict(eligible=[1,1,1], failed=[[0,0,0],[0,0,0]], within_references=True)
    return dict(grid,gauss=deepcopy(grid))


def test_individual_statuses_and_material_separation(capsys):
    a=pair('D1_D2',xz=11.677,interior=2.0733)
    b=pair('D2_D3',xz=5.7745,interior=1.0447,material=False)
    result=q.study_fields([a,b],common())
    r=result['qoi_results']
    assert {k:v['both_transitions'] for k,v in r.items()} == dict(
        tension_zz='PASS',compression_zz='PASS',shear_yz='PASS',shear_xz='FAIL',
        resultant_shear='FAIL',expanded_interior='FAIL')
    assert r['expanded_interior']['D2_D3']['status']=='PASS'
    assert b['material_compliance']['status']=='FAIL'
    assert result['material_compliance']['status']=='FAIL'
    assert result['common_validation']['convergence']=='PASS'
    q.print_study(dict(result,status='FAIL'))
    assert 'Resultant longitudinal shear' in capsys.readouterr().out


def test_insufficient_and_unbounded():
    a=pair('D1_D2',eligible=0)
    b=pair('D2_D3',xz='infinite')
    result=q.study_fields([a,b],common())['qoi_results']['shear_xz']
    assert result['D1_D2']['status']=='INSUFFICIENT_DATA'
    assert result['D2_D3']['status']=='FAIL'
    assert result['both_transitions']=='FAIL'
    assert q.combine('PASS','INSUFFICIENT_DATA')=='INSUFFICIENT_DATA'
    assert q.pointwise(row(2.0000000000000004),100)['status']=='FAIL'


def test_reject_forged_or_missing_summary():
    a,b=pair('D1_D2'),pair('D2_D3')
    r=q.study_fields([a,b],common())
    forged=deepcopy(r)
    forged['qoi_results']['tension_zz']['both_transitions']='FAIL'
    with pytest.raises(ValueError,match='summary mismatch'):
        q.validate_fields(forged,r)
    del a['qoi_results']['shear_xz']
    with pytest.raises(ValueError,match='summary mismatch'):
        q.study_fields([a,b],common())
    b['supplemental_shear']['absolute_xz']['status']='FAIL'
    with pytest.raises(ValueError,match='evidence mismatch'):
        q.pair_fields(b)


def test_common_screen_independent():
    c=common()
    c['gauss']['failed'][1][2]=1
    c['within_references']=False
    r=q.study_fields([pair('D1_D2'),pair('D2_D3')],c)
    assert all(x['both_transitions']=='PASS' for x in r['qoi_results'].values())
    assert r['common_validation']['gauss']['D2_D3']=='FAIL'
    assert r['common_validation']['convergence']=='FAIL'
    assert r['material_compliance']['common_d3']=='FAIL'
