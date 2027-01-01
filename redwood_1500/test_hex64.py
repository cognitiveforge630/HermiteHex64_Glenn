# redwood_1500/test_hex64.py
"""Component checks only. No CG solve or study comparison."""

import numpy as np
from hex64 import System, shapes, support, D, free_mask
from compare import POINTS, operator, screen, verify_coverage
from mesh import read, parents
from solve import plan


def test_cardinal():
    for i in range(4):
        v, g = shapes(i / 3, 0.125)
        np.testing.assert_allclose([v, g], np.eye(8)[2 * i : 2 * i + 2], atol=1e-11)


def test_affine_energy_and_stress():
    # Synthetic single brick, arbitrary displacement gradient and physical slopes.
    axes = [np.array([0.0, 4.0]), np.array([0.0, 8.0]), np.array([-3.0, -1.0, 0.0, 12.0])]
    a = System(axes)
    v = np.zeros_like(a.free, dtype=float)
    G = np.arange(1.0, 10.0).reshape(3, 3) / 100
    xyz = np.stack(np.meshgrid(*map(support, axes), indexing="ij"), axis=-1)
    v[::2, ::2, ::2] = xyz @ G.T
    v[1::2, ::2, ::2] = G[:, 0]
    v[::2, 1::2, ::2] = G[:, 1]
    v[::2, ::2, 1::2] = G[:, 2]
    strain = np.array([1, 5, 9, 6, 14, 10]) / 100
    np.testing.assert_allclose(
        np.vdot(v, a.elastic(v)), 480 * strain @ D @ strain, rtol=1e-10
    )
    p = v[:, :, :8].ravel() @ operator(POINTS, [4, 8, 2])
    np.testing.assert_allclose(
        p.reshape(-1, 2), np.tile((D @ strain)[[2, 4]], (1387, 1)), rtol=1e-9
    )
    r = np.ones_like(a.b)
    assert r @ a.precondition(r) > 0


def test_mesh_and_bc():
    a, b, c = map(read, (1, 2, 3))
    for m in (a, b, c):
        f = free_mask(m.axes)
        assert f.sum() == plan(m)
        rear = np.repeat(support(m.axes[2]) < -1, 2)
        assert not f[:, :, rear, :].any()
        assert f[:, :, ~rear, :].all()
    for old, new in ((a, b), (b, c)):
        ids, p = parents(old, new)
        verify_coverage(new, ids, np.ones(len(ids)))
        assert np.all(np.unique(p, return_counts=True)[1] == 8)


def test_screen():
    eligible, pct = screen(
        np.array([0.0, 0.0, 100.0, 3.0]), np.array([2.99, 3.0, 102.0, 0.0])
    )
    assert eligible.tolist() == [False, True, True, True]
    assert (pct > 2).tolist() == [False, True, False, True]


def test_quarter():
    from fast import reconstruct
    from numba import set_num_threads

    set_num_threads(4)
    axes = [
        np.array([0.0, 2.0, 4.0]),
        np.array([0.0, 4.0, 8.0]),
        np.array([-3.0, -1.0, 0.0, 12.0]),
    ]
    f, q = System(axes), System(axes, quarter=True)
    r = np.random.default_rng(6)
    x, y = [r.normal(size=q.b.shape) for _ in range(2)]
    X, Y = [reconstruct(q.expand(t)) for t in (x, y)]
    assert not X[~f.free].any()
    np.testing.assert_allclose(X[f.free] @ f.b, 4 * x @ q.b, rtol=1e-10)
    np.testing.assert_allclose(
        X[f.free] @ f.action(Y[f.free]), 4 * x @ q.action(y), rtol=1e-10
    )


def test_first_run_checkpoint(tmp_path, monkeypatch):
    """Exercise the actual checkpoint writer and resume reader with a tiny identity system."""
    from types import SimpleNamespace
    import solve

    path = tmp_path / "results" / "yz_refined"
    monkeypatch.setattr(solve, "RESULTS", path)
    m = SimpleNamespace(
        axes=[np.arange(3.0), np.arange(3.0), np.arange(2.0)],
        xyz=np.array([[0.,0.,0.], [1.,1.,1.], [2.,2.,1.]]),
        cells=np.zeros((1, 8)),
        free=np.ones(1),
    )
    monkeypatch.setattr(solve, "read", lambda i: m)

    def system(axes, quarter):
        assert path.is_dir()
        return SimpleNamespace(
            b=np.ones(1),
                               free=np.pad(np.ones((1,1,1,1),bool), ((0,7),(0,7),(6,1),(1,1))),
            action=lambda x: x.copy(),
            precondition=lambda x: x.copy(),
            expand=lambda x: np.pad(np.array([[[[0., x[0], 0.]]]]),
                                                       ((0,7),(0,7),(6,1),(0,0))),
        )

    monkeypatch.setattr(solve, "System", system)
    solve.save(m, 1, 10)
    assert (path / "D1.npz").is_file()
    assert not (path / "D1.tmp.npz").exists()
    assert solve.load(1)[1].shape == (14, 14, 8, 3)
    stale = [path / name for name in ("study.json", "D1_D2.json", "D1_tension_psi.png")]
    for output in stale:
        output.write_text("stale")
    solve.save(m, 1, 10)
    assert not any(output.exists() for output in stale)
    assert solve.load(1)[1].shape == (14, 14, 8, 3)


def test_bearing():
    from hex64 import taper

    np.testing.assert_allclose(
        taper([-1, -0.75, -0.5, -0.25, 0]),
        97900 * np.array([1, 0.896484375, 0.5, 0.103515625, 0]),
    )
    for count in (2, 5):
        axes = [
            np.linspace(0, 4, count),
            np.array([0.0, 4.0, 8.0]),
            np.r_[-3.0, np.linspace(-1, 0, count), 12.0],
        ]
        a = System(axes)
        v = np.zeros_like(a.free, dtype=float)
        v[::2, ::2, ::2, 1] = 1
        force = a.stiffness(v) - a.elastic(v)
        for j in (0, -2):
            np.testing.assert_allclose(force[::2, j, ::2, 1].sum(), 195800, rtol=1e-10)
            force[:, j, 6:-6, 1] = 0
        assert not force.any()


def test_material_stresses():
    from compare import evaluate
    from types import SimpleNamespace
    from hex64 import LOAD, WEIGHT

    assert LOAD == 1500 and WEIGHT == 0.0174
    m = SimpleNamespace(axes=[np.array([0.0, 1.0])] * 3, lo=np.zeros((1, 3)))
    v = np.zeros((8, 8, 8, 3))
    v[::2, ::2, ::2, 2] = np.arange(4) / 3
    v[::2, ::2, 1::2, 2] = 1
    peaks = {}
    op = operator(POINTS, [1] * 3, full=True)
    reference = np.broadcast_to(D[:, 2], (1, 1387, 6))
    q = evaluate(m, v, np.array([0]), op, peaks, reference)
    np.testing.assert_allclose(q[..., 0], D[2, 2], rtol=1e-9)
    assert peaks["shear_parallel"] < 1e-6
    np.testing.assert_allclose(
        peaks["tension_transverse_unrated"], max(D[:2, 2]), rtol=1e-9
    )


def test_patch():
    from shear_average import in_patch

    a = read(1)
    for i in (2, 3):
        b = read(i)
        ids, p = parents(a, b, ratio=2**(i-1))
        np.testing.assert_array_equal(in_patch(a, p), in_patch(b, ids))
        assert in_patch(b, ids).any()


def build_pairs(tmp_path, monkeypatch, factor=1.0, workers=0):
    """Run both comparisons on small nested bricks with a known constant strain."""
    from types import SimpleNamespace
    import compare, shear_average as sa, json
    from mesh import CORNERS

    states = {}
    for level, n in enumerate((1, 2, 4), 1):
        axis = np.linspace(0, 0.25, n + 1)
        xyz = np.stack(np.meshgrid(axis, axis, axis, indexing="ij"), axis=-1).reshape(
            -1, 3
        )
        origin = np.indices((n,) * 3).reshape(3, -1).T
        cells = np.ravel_multi_index(
            (origin[:, None] + CORNERS).transpose(2, 0, 1), (n + 1,) * 3
        )
        h = np.full((n**3, 3), 0.25 / n)
        m = SimpleNamespace(
            axes=[axis] * 3,
            xyz=xyz,
            lo=xyz[cells[:, 0]],
            cells=cells,
            h=h,
            beam=np.ones(n**3, bool),
            lookup=np.arange(n**3).reshape((n,) * 3),
            groups=[(h[0], np.arange(n**3))],
        )
        v = np.zeros((6 * n + 2,) * 3 + (3,))
        v[::2, ::2, ::2, 1] = support(axis) * 0.0002
        v[::2, ::2, 1::2, 1] = 0.0002
        # Axial strain changes sign across X, with no additional YZ shear.
        x = support(axis)[:, None, None] - 0.125
        z = support(axis)[None, None, :]
        v[::2, ::2, ::2, 2] = 0.0001*x*z
        v[1::2, ::2, ::2, 2] = 0.0001*z
        v[::2, ::2, 1::2, 2] = 0.0001*x
        v[1::2, ::2, 1::2, 2] = 0.0001
        if level == 2:
            v[...,1] *= factor
        states[level] = (m, v)
        np.savez(tmp_path / f"D{level}.npz", model="test", digest=str(level))
    for mod in (compare, sa):
        monkeypatch.setattr(mod, "RESULTS", tmp_path)
        monkeypatch.setattr(mod, "load", states.__getitem__)
    monkeypatch.setattr(sa, "read", lambda i: states[i][0])
    sa.assess(2, workers=workers)
    sa.assess(3, workers=workers)


def test_tensor_decisions(tmp_path, monkeypatch):
    import shear_average as sa
    import pytest
    import json
    build_pairs(tmp_path,monkeypatch,factor=1.1,workers=2)
    with pytest.raises(SystemExit) as stop:
        sa.finish()
    assert stop.value.code == 2
    for r in json.loads((tmp_path/"study.json").read_text())["pairs"]:
        assert r["tensor_workers"] == 2
        assert r["shear"]["failed"] == r["samples_per_component"]
        assert min(r["tension"]["eligible"], r["compression"]["eligible"]) > 0


def test_tensor_guard():
    import tensor_audit as t
    import pytest
    a = np.zeros((1,1387,6))
    limits = (625.,1100.,160.,425.)
    a[0,-1,4] = 160.
    assert t.inspect_stress(a,a,limits)[0]
    ref = a.copy()
    a[0,-1,5] = np.nan
    with pytest.raises(ValueError):
        t.inspect_stress(a,ref,limits)


def test_three_level_report(tmp_path, monkeypatch):
    import json
    import shear_average as sa
    build_pairs(tmp_path, monkeypatch)
    sa.finish()
    r = json.loads((tmp_path / "study.json").read_text())
    assert r["status"] == "PASS"
    from qoi_reporting import LABELS, study_fields, validate_fields
    assert set(r["qoi_results"]) == set(LABELS)
    validate_fields(r, study_fields(r["pairs"], r["common_d3"]))
    assert r["qoi_results"]["tension_zz"]["both_transitions"] == "PASS"
    assert r["material_compliance"]["status"] == "PASS"
    for pair in r["pairs"]:
        assert pair["qoi_results"]["shear_yz"]["status"] == "PASS"
        np.testing.assert_allclose(
            pair["sampled_psi"][1]["shear_parallel"], np.hypot(0.0002 * D[4, 4], 0.000025 * D[5, 5])
        )

def test_clamp_failure_cannot_pass(tmp_path, monkeypatch):
    import json
    import pytest
    import shear_average as sa
    build_pairs(tmp_path, monkeypatch, factor=1.1)
    for i in (2, 3):
        path = tmp_path / f"D{i-1}_D{i}.json"
        r = json.loads(path.read_text())
        assert not r["qoi_pass"] and not r["used_patch_average"]
        r["qoi_pass"] = True  # A stale override must not control the final decision.
        path.write_text(json.dumps(r))
    with pytest.raises(ValueError, match="Contradictory"):
        sa.finish()
    assert not (tmp_path / "study.json").exists()


def test_duplicate_shear_column_rejected(tmp_path, monkeypatch):
    import compare
    import pytest
    original = compare.operator

    def duplicate(*args, **kwargs):
        op = original(*args, **kwargs)
        if kwargs.get("full"):
            op[:, 4] = op[:, 10]
        return op

    monkeypatch.setattr(compare, "operator", duplicate)
    with pytest.raises(ValueError, match="operator"):
        test_three_level_report(tmp_path, monkeypatch)
    assert not (tmp_path / "study.json").exists()

def test_one_corrupt_batch_component(tmp_path, monkeypatch):
    import compare
    import pytest
    original = compare.evaluate

    def corrupt(*args):
        result = original(*args)
        result[-1, -1, 2] = 0.0
        return result

    monkeypatch.setattr(compare, "evaluate", corrupt)
    with pytest.raises(ValueError, match="Stress mismatch"):
        test_three_level_report(tmp_path, monkeypatch)
    assert not (tmp_path / "D1_D2.npz").exists()


def test_missing_or_contradictory_evidence(tmp_path, monkeypatch):
    import json
    import pytest
    import shear_average as sa

    build_pairs(tmp_path, monkeypatch)
    sa.finish()
    for name in ("D1_D2.npz", "D2_D3.csv"):
        path = tmp_path / name
        contents = path.read_bytes()
        path.unlink()
        with pytest.raises(ValueError):
            sa.finish()
        assert not (tmp_path / "study.json").exists()
        path.write_bytes(contents + b"corrupt")
        with pytest.raises(ValueError):
            sa.finish()
        path.write_bytes(contents)
    path = tmp_path / "D1_D2.json"
    original = path.read_text()
    for key in ("eligible", "max_pct", "tension_zz", "within_references"):
        r = json.loads(original)
        if key == "eligible":
            r["shear"][key] -= 1
        elif key == "max_pct":
            r["shear"][key] = 25.0
        elif key == "tension_zz":
            r["sampled_psi"][0][key] = 2000.0
        else:
            r[key] = False
        path.write_text(json.dumps(r))
        with pytest.raises(ValueError):
            sa.finish()
        assert not (tmp_path / "study.json").exists()
    path.write_text(original)
    sa.finish()


def test_material_operator_every_component():
    import pytest
    from compare import checks
    h = np.ones(3)
    op = operator(POINTS, h, full=True)
    for j in range(6):
        col = op[:, j].copy()
        op[:, j] = 0
        with pytest.raises(ValueError, match="operator"):
            checks.reference(POINTS, op, h, np.zeros(3), h, D, True)
        op[:, j] = col


def test_dropped_xz_material_stress():
    import pytest
    from types import SimpleNamespace
    from compare import evaluate
    m = SimpleNamespace(axes=[np.arange(2.)]*3, lo=np.zeros((1, 3)))
    v = np.zeros((8, 8, 8, 3))
    v[::2, ::2, ::2, 0] = np.arange(4)/3 * .003
    v[::2, ::2, 1::2, 0] = .003
    op = operator(POINTS, np.ones(3), full=True)
    reference = np.broadcast_to(.003 * D[:, 5], (1, 1387, 6))
    peaks = {}
    evaluate(m, v, [0], op, peaks, reference)
    assert peaks["shear_parallel"] == pytest.approx(217.8)
    op[:, 5::6] = 0
    with pytest.raises(ValueError, match="Stress mismatch"):
        evaluate(m, v, [0], op, {}, reference)


def test_both_material_screens_required():
    import pytest
    from compare import study_status
    pairs = [dict(pair=name, passed=True, within_references=True)
             for name in ("D1_D2", "D2_D3")]
    for pair in pairs:
        pair.update({k: {"eligible": 1} for k in ("tension","compression","shear")})
    for invalid in (None, {}, {"status":"PENDING"}, {"status":"FAILED"}):
        with pytest.raises(ValueError):
            study_status(pairs,invalid)
    assert study_status(pairs, {"status":"PASS"}) == "PASS"
    for pair in pairs:
        pair["within_references"] = False
        assert study_status(pairs, {"status":"PASS"}) == "FAIL"
        pair["within_references"] = True
    with pytest.raises(ValueError):
        study_status(pairs[:1])


def test_round3_thresholds(monkeypatch):
    import audit_round3 as audit
    import compare as c
    # Isolate the audit instrumentation from all other tests.
    monkeypatch.setattr(c, "evaluate", c.evaluate)
    monkeypatch.setattr(c.checks, "resolve_thresholds", c.checks.resolve_thresholds)
    audit.smoke()
    a = np.array([0., 0., 100., 100., 3.1])
    b = np.array([np.nextafter(3., 0.), 3., 102., np.nextafter(102., np.inf),
                  3.1620000000000004])
    eligible, pct = c.screen(a, b)
    assert eligible.tolist() == [False, True, True, True, True]
    assert (pct > 2).tolist() == [False, True, False, True, True]


def test_round3_nonaffine_parent_mapping():
    import compare as c
    # Uy = Z squared on the parent. Check a mapped grid point and an extra support.
    v = np.zeros((8,8,8,3))
    z = np.arange(4)/3
    v[::2,::2,::2,1] = z*z
    v[::2,::2,1::2,1] = 2*z
    h = np.ones(3)
    k = h/2
    assert c.checks._affine_gradient(v,h) is None
    for point in (POINTS[42], POINTS[-1]):
        result = c.checks._precise_qoi(v,h,k,k,point,D,None)
        np.testing.assert_allclose(result, [0.,0.,D[4,4]*(1+point[2])], rtol=1e-13)


def test_round3_named_material_limits(monkeypatch):
    import compare as c
    from types import SimpleNamespace
    m = SimpleNamespace(axes=[np.arange(2.)]*3, lo=np.zeros((1,3)))
    strain = np.linalg.solve(D, [-500.,0.,0.,0.,0.,0.])
    v = np.zeros((8,8,8,3))
    for j in range(3):
        v[::2,::2,::2,j] = np.moveaxis((np.arange(4)/3)[:,None,None],0,j)*strain[j]
        idx = [slice(None,None,2)]*3
        idx[j] = slice(1,None,2)
        v[tuple(idx)+(j,)] = strain[j]
    op = operator(POINTS, np.ones(3), full=True)
    reference = np.broadcast_to(D @ strain, (1,1387,6))
    for limits in (c.REFERENCES, dict(sorted(c.REFERENCES.items()))):
        monkeypatch.setattr(c, "REFERENCES", limits)
        peaks = {}
        c.evaluate(m,v,[0],op,peaks,reference)
        np.testing.assert_allclose(peaks["compression_transverse"],500.)
        assert peaks["compression_transverse"] > limits["compression_transverse"]
        assert peaks["tension_zz"] < 1e-7


def test_round3_preserve_evidence(tmp_path, monkeypatch):
    import compare as c
    import shear_average as sa
    import pytest
    from pathlib import Path
    monkeypatch.setattr(c, "RESULTS", tmp_path)
    monkeypatch.setattr(sa, "RESULTS", tmp_path)
    previous = {name: name.encode() for name in c.checks.pair_names(2)}
    for name, value in previous.items():
        (tmp_path / name).write_bytes(value)
    def verify():
        assert {p.name:p.read_bytes() for p in tmp_path.iterdir()} == previous
    with pytest.raises(FileNotFoundError):
        c.compare(2)
    verify()
    def partial(level, output):
        (output / "D1_D2.csv").write_text("incomplete")
        raise ValueError("invalid evidence")
    monkeypatch.setattr(sa, "compare", partial)
    with pytest.raises(ValueError, match="invalid evidence"):
        sa.assess(2)
    verify()
    replace = Path.replace
    def locked(path, target):
        if path.name == "D1_D2.csv" and path.parent.name.startswith(".compare-") and not path.parent.name.endswith("-rollback"):
            raise PermissionError("locked")
        return replace(path, target)
    monkeypatch.setattr(Path, "replace", locked)
    with pytest.raises(PermissionError):
        with c.checks.publication(tmp_path, [2]) as out:
            (out / "D1_D2.csv").write_text("new")
    verify()


def test_round4_translation_and_material_limit(monkeypatch):
    import audit_round4 as audit
    import compare as c

    monkeypatch.setattr(c, "evaluate", c.evaluate)
    monkeypatch.setattr(c.checks, "resolve_thresholds", c.checks.resolve_thresholds)
    results, stats = audit.quick()
    assert results[0][:3] == results[1][:3] == (121, 121, 121)
    assert results[2][:3] == (1387, 1387, 1387)
    assert stats["shifted_eligibility_changes"] == 0
    assert stats["shifted_failure_changes"] == 0
    np.testing.assert_allclose(results[3][3], c.REFERENCES["shear_parallel"], rtol=0, atol=1e-9)
    assert results[4][3] > 160 and results[5][3] < 160
    assert stats["material_peaks_near_limit"] == 3


def test_same_count_wrong_location():
    import compare as c
    import pytest
    ref = np.zeros((1,1387,6))
    ref[0,0,4] = 3.
    a = c.components(ref[..., [2,4]])
    mask, pct = c.screen(a,a)
    mask[0,[0,1],2] = [False,True]
    with pytest.raises(ValueError, match="eligibility"):
        c.verify_decisions(ref, ref, a, a, mask, pct, lambda *args: None)


def test_one_omitted_reading_with_matching_totals(tmp_path, monkeypatch):
    import compare as c
    import shear_average as sa
    import pytest
    import json
    build_pairs(tmp_path, monkeypatch)
    path = tmp_path / "D1_D2.npz"
    with np.load(path) as data:
        arrays = dict(data)
    summary = json.loads(arrays["summary"].item())
    report_path = path.with_suffix(".json")
    report = json.loads(report_path.read_text())
    assert arrays["counts"][0,0,2] == 1387
    arrays["counts"][0,0,2] -= 1
    for record in (summary, report):
        record["shear"]["eligible"] -= 1
        record["shear"]["below_floor"] += 1
    arrays["summary"] = json.dumps(summary)
    np.savez_compressed(path, **arrays)
    report["sha256"][".npz"] = c.checks.file_hash(path)
    report_path.write_text(json.dumps(report))
    with pytest.raises(ValueError, match="eligibility"):
        sa.finish()
    assert not (tmp_path / "study.json").exists()


def test_round4_tiny_nonzero_denominator():
    import compare as c

    h = np.array([.25,.125,.25])
    old = np.zeros((1,1,3))
    new = old.copy()
    old[0,0,2], new[0,0,2] = 1e-12, 10.
    def jets(psi):
        v = np.zeros((8,8,8,3))
        v[::2,::2,::2,1] = np.arange(4)/3*h[2]*(psi/D[4,4])
        v[::2,::2,1::2,1] = psi/D[4,4]
        return v
    c.checks.resolve_thresholds(old,new,lambda:jets(1e-12),lambda:jets(10.),
                                h,h,np.zeros(3),POINTS[:1],D)
    _, pct = c.screen(old,new)
    assert 0 < old[0,0,2] < 2e-12
    assert np.isfinite(pct[0,0,2]) and pct[0,0,2] > 1e14


def test_round4_seventh_degree_and_mixed_terms():
    import compare as c
    from types import SimpleNamespace

    # Unstructured random jets exercise the full degree-seven fallback and
    # all mixed entries. Check a mapped interior point and extra support.
    rng = np.random.default_rng(73)
    v = rng.normal(size=(8,8,8,3)) * 1e-5
    h = np.array([.25,.125,.25])
    k = h/2
    d = np.array([k[0],0.,k[2]])
    m = SimpleNamespace(axes=[np.array([0.,w]) for w in h],lo=np.zeros((1,3)))
    points = POINTS[[432, 1377]]
    op = operator((d+points*k)/h,h,full=True)
    original = v.copy()
    actual = (c.local(m,v,[0]) @ op).reshape(-1,6)
    exact = np.array([c.checks.precise_stress(v,h,d,k,t,D,None) for t in points])
    np.testing.assert_allclose(actual,exact,rtol=1e-10,atol=1e-9)
    np.testing.assert_array_equal(v,original)
