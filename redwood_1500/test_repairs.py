"""Follow-up regressions for Redwood publication, operators and evidence."""
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

import audit_round6
import compare as c
import hex64
import solve
import view_psi


@pytest.mark.parametrize("a,b,fail", [
    (3.58913813459268e-05, 3.6609208972845336e-05, True),
    (3.553719008264463e-05, 3.624793388429752e-05, False),
])
def test_exact_threshold(a, b, fail):
    def jets(slope):
        v = np.zeros((8,8,8,3))
        v[0,0,1,1] = slope
        return v
    old, new = (np.array([[[0.,0.,x*c.D[4,4]]]]) for x in (a,b))
    decisions = {}
    c.checks.resolve_thresholds(old, new, lambda: jets(a), lambda: jets(b),
                                np.ones(3), np.ones(3), np.zeros(3),
                                c.POINTS[:1], c.D, decisions)
    eligible, pct = c.screen(old, new)
    c.checks.apply_decisions(eligible, pct, decisions)
    assert eligible[0,0,2] and bool(pct[0,0,2] > 2) == fail


def test_missing_component():
    r = dict(passed=False, within_references=True, failed_cells=0)
    r.update({k: dict(eligible=int(k != "shear")) for k in c.FIELDS})
    assert c.pair_status(r) == "INSUFFICIENT_DATA"


def test_writer_lock_and_rollback(tmp_path, monkeypatch):
    files = ("D2.npz", "study.json", "D1_D2.csv", "D2_D3.npz")
    for name in files:
        (tmp_path / name).write_text(name)
    replace = Path.replace
    def fault(path, target):
        if path.name == "D2.npz" and path.parent.name.endswith("-rollback") is False and path.parent != tmp_path:
            raise PermissionError("injected")
        return replace(path, target)
    monkeypatch.setattr(Path, "replace", fault)
    with pytest.raises(PermissionError, match="injected"):
        with c.checks.publication(tmp_path, [], checkpoint=2) as stage:
            with pytest.raises(OSError), c.checks.result_lock(tmp_path):
                pytest.fail("second writer entered")
            (stage / "D2.npz").write_text("new")
    assert {p.name:p.read_text() for p in tmp_path.iterdir()} == {n:n for n in files}


@pytest.mark.parametrize("error", [None, SystemExit, KeyboardInterrupt])
def test_replay_record(tmp_path, monkeypatch, error):
    path = tmp_path / "study.json"
    path.write_text(json.dumps(dict(status="PASS", verified_pass=True)))
    def verify(*args):
        state = json.loads(path.read_text())
        assert state["verification"] == "RUNNING" and not state["verified_pass"]
        if error:
            raise error()
    monkeypatch.setattr(audit_round6, "_verify", verify)
    if error:
        with pytest.raises(error):
            audit_round6.replay(c, tmp_path)
    else:
        audit_round6.replay(c, tmp_path)
    state = json.loads(path.read_text())
    assert state["verification"] == ("FAILED" if error else "VERIFIED")
    assert state["verified_pass"] == (error is None)


def test_mixed_derivative_peak():
    h = np.array([.125,.0625,.0625])
    m = SimpleNamespace(axes=[np.array([0.,x]) for x in h], lo=np.zeros((1,3)),
                        beam=np.array([True]), h=h[None])
    v = np.zeros((8,8,8,3))
    v[2,3,3,2] = .25
    _, values = view_psi.stress_maps(m,v)
    assert values[0,0] == pytest.approx(2542.27, abs=.01)


def test_domain_and_force_layout():
    axes = [np.array([0.,4.]), np.array([0.,8.]), np.array([-3.,-1.,0.,12.])]
    with pytest.raises(ValueError, match="domain"):
        hex64.System(axes[:2]+[np.array([-3.,-1.,0.,11.])])
    system = hex64.System(axes)
    for f in (system.expand, system.action, system.precondition):
        with pytest.raises(ValueError):
            f(1.)
    v = np.zeros(system.free.shape, dtype=int)
    v[0,0,-2,1] = 1
    expected = system.elastic(v.astype(float))
    assert np.linalg.norm(expected) > 0
    for field in (v, np.asfortranarray(v.astype(float))):
        np.testing.assert_allclose(system.elastic(field), expected)


def test_axes_and_source_changes(monkeypatch):
    m = SimpleNamespace(axes=[np.arange(2.)]*3, xyz=np.array([[0.,0.,0.],[1.,1.,1.]]),
                        cells=np.zeros(1), free=np.ones(1))
    solve.fingerprint(m)
    m.axes[1] = np.array([0.,2.])
    with pytest.raises(ValueError, match="axes"):
        solve.fingerprint(m)
    monkeypatch.setattr(c, "_IMPORTED", ())
    with pytest.raises(ValueError, match="Restart"):
        c.pair_stamp(2)


def test_replay_and_live_revalidation(tmp_path, monkeypatch):
    import audit_round5
    import shear_average as sa
    from test_hex64 import build_pairs
    build_pairs(tmp_path, monkeypatch, workers=1)
    sa.finish()
    summary = tmp_path / "study.json"
    assert json.loads(summary.read_bytes())["verification"] == "PENDING"
    assert audit_round5.replay(c, tmp_path, 2, False) == 0
    pair = tmp_path / "D1_D2.json"
    binary = pair.with_suffix(".npz")
    with np.load(binary) as archive:
        arrays = dict(archive)
    def alter(mutate):
        report = json.loads(pair.read_bytes())
        snapshot = json.loads(arrays["summary"].item())
        for obj in (report, snapshot):
            mutate(obj)
        arrays["summary"] = np.array(json.dumps(snapshot))
        np.savez(binary, **arrays)
        report["sha256"][".npz"] = c.checks.file_hash(binary)
        pair.write_text(json.dumps(report))
    saved = json.loads(pair.read_bytes())
    original = saved["supplemental_shear"]
    original_results = saved["qoi_results"]
    alter(lambda r: r["qoi_results"]["shear_yz"].update(status="FAIL"))
    with pytest.raises(ValueError, match="QoI reporting summary mismatch"):
        audit_round5.replay(c, tmp_path, 2, False)
    alter(lambda r: r.update(qoi_results=original_results))
    alter(lambda r: r["supplemental_shear"]["absolute_xz"].update(
        failed=1, max_pct=37.5, status="FAIL"))
    with pytest.raises(ValueError, match="Invalid eligibility/failure counts"):
        audit_round5.replay(c, tmp_path, 2, False)
    # Also forge a structurally consistent report and its derived QoI row.
    # A summary-only validator would accept it; dense replay must still reject it.
    def forge_shear(r):
        r["supplemental_shear"]["absolute_xz"].update(
            eligible=1, failed=1, max_pct=37.5, status="FAIL")
        r.update(c.qoi_reporting.pair_fields(r))
    alter(forge_shear)
    with pytest.raises(ValueError, match="Supplemental shear"):
        audit_round5.replay(c, tmp_path, 2, False)
    alter(lambda r: r.update(supplemental_shear=original, qoi_results=original_results))
    alter(lambda r: r["shear"].update(coarse_psi=1.))
    assert audit_round5.replay(c, tmp_path, 2, False) > 0
    alter(lambda r: r["sampled_psi"][1].update(shear_parallel=0.))
    with pytest.raises(ValueError, match="material peak"):
        audit_round5.replay(c, tmp_path, 2, False)
    pair.with_suffix(".csv").unlink()
    with pytest.raises(ValueError), c.checks.publication(tmp_path, [3]) as stage:
        sa.finish(stage)
    assert not summary.exists()
    assert len(list(tmp_path.glob("study.invalid-*.json"))) == 1


def test_supplemental_shear():
    old = np.zeros((4,6))
    old[:,4] = [10.,10.,2.,10.]
    old[:,5] = 5.
    new = old.copy()
    new[0,4] = -10.
    new[2,4] = -3.
    new[3,5] = 150.
    eligible, _ = c.screen(abs(old[:,4]), abs(new[:,4]))
    fields, flips = c.shear_diagnostics(old, new, eligible)
    assert flips == 2
    np.testing.assert_allclose(fields["signed_yz"][1], [200.,0.,250.,0.])
    assert fields["resultant"][1][3] == pytest.approx(1244.62, abs=.01)
    assert fields["absolute_xz"][1][3] == 2900.
    assert np.hypot(*new[3,4:]) < c.REFERENCES["shear_parallel"]


def test_partial_refinement():
    from mesh import parents
    a = SimpleNamespace(axes=[np.arange(2.)]*3, lookup=np.zeros((1,1,1), int),
                        beam=np.ones(1, bool), h=np.ones((1,3)))
    b = SimpleNamespace(axes=[np.linspace(0.,1.,3)]*3, beam=np.ones(4,bool),
                        lo=np.zeros((4,3)), h=np.full((4,3),.5))
    with pytest.raises(ValueError, match="uniform"):
        parents(a,b)


def test_changed_external_mesh_preserves_checkpoint(tmp_path, monkeypatch):
    from copy import deepcopy
    from test_hex64 import test_first_run_checkpoint
    test_first_run_checkpoint(tmp_path, monkeypatch)
    m = solve.read(1)
    replacement = deepcopy(m)
    replacement.free[:] = False
    prior = solve.RESULTS / "D1.npz"
    snapshot = prior.read_bytes()
    report = solve.RESULTS / "study.json"
    report.write_text("previous")
    monkeypatch.setattr(solve, "read", lambda level: replacement)
    with pytest.raises(ValueError, match="Mesh changed"):
        solve.save(m, 1, 10)
    assert prior.read_bytes() == snapshot and report.read_text() == "previous"


def test_viewers_reject_wrong_load(monkeypatch):
    import view_qoi
    monkeypatch.setattr(hex64, "LOAD", 7000.)
    for viewer in (view_psi.export, view_qoi.maps):
        with pytest.raises(ValueError, match="1500 lbf"):
            viewer(2)


def test_early_rejection_of_invalid_mesh_selection():
    import os
    import subprocess
    import sys
    result = subprocess.run([sys.executable, "-m", "redwood_1500.solve", "--help"],
                            cwd=Path(__file__).resolve().parents[1],
                            env=dict(os.environ, HEX64_MESH="refind"),
                            capture_output=True, text=True)
    assert result.returncode and "HEX64_MESH must be" in result.stderr


@pytest.mark.parametrize("case", ["impossible_pass", "sign_reversal", "separate_points"])
def test_axial_eligibility_guard(tmp_path, monkeypatch, case):
    """BUG-028: exercise the Redwood mask guard independently of shared I/O."""
    from hashlib import sha256
    flags = np.zeros((1, 3, 174), dtype=np.uint8)
    flags[0, :, 0] = (128, 64 if case == "separate_points" else 128, 128)
    failures = np.zeros_like(flags)
    where = np.zeros((1, 3), dtype=int)
    worst = np.zeros((1, 3))
    if case == "separate_points":
        where[0, 1] = 1
    if case == "sign_reversal":
        failures[0, :2, 0] = 128
        worst[0, :2] = 100.
    counts = np.stack([np.bitwise_count(bits).sum(axis=2)
                       for bits in (flags, failures)])
    np.savez(tmp_path / "D1_D2.npz", eligible_bits=flags, failed_bits=failures,
             counts=counts, where=where, worst=worst)
    peak = 100. if case == "sign_reversal" else 0.
    peaks = {key: dict(maximum=peak if key == "change_pct" else 0.,
                       failed=key == "change_pct" and peak > 2,
                       element=0, local=[0., 0., 0.])
             for key in (*c.REFERENCES, "change_pct")}
    report = dict(samples_per_component=1387, within_references=True,
                  eligibility_sha256=sha256(flags).hexdigest(),
                  interior=dict(peaks=peaks, passed=peak == 0, has_eligible=True),
                  supplemental_shear={key: dict(eligible=1, failed=0, max_pct=0., status="PASS")
                                      for key in ("absolute_xz", "resultant")})
    for j, key in enumerate(c.FIELDS):
        maximum = float(worst[0, j])
        report[key] = dict(eligible=1, failed=int(maximum > 2),
                           max_pct=maximum, passed=maximum <= 2)
    report.update(c.qoi_reporting.pair_fields(report))
    # The common archive validation is tested elsewhere; isolate the additional
    # axial overlap rule with identical eligible counts in every case.
    monkeypatch.setattr(c.checks, "validate_pair", lambda *args: peak == 0)
    args = (tmp_path, 2, report, SimpleNamespace(beam=np.ones(1, bool)),
            "synthetic", c.POINTS, c.REFERENCES)
    if case == "impossible_pass":
        with pytest.raises(ValueError, match="Contradictory axial eligibility"):
            c.validate_pair(*args)
    else:
        assert c.validate_pair(*args) is (peak == 0)
