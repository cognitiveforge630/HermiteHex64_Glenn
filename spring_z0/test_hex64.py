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
    axes = [np.array([0.0, 4.0]), np.array([0.0, 8.0]), np.array([-3.0, 12.0])]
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
        np.vdot(v, a.stiffness(v)), 480 * strain @ D @ strain, rtol=1e-10
    )
    p = v.ravel() @ operator(POINTS, [4, 8, 15])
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
        for j in (0, -2):
            assert np.array_equal(
                f[0, j, 2 * np.searchsorted(support(m.axes[2]), 0)], [True, True, True]
            )
            assert f[1, j, 2 * np.searchsorted(support(m.axes[2]), 0), 1]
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
        xyz=np.zeros((1, 3)),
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


def test_trace():
    axes = [
        np.array([0.0, 2.0, 4.0]),
        np.array([0.0, 4.0, 8.0]),
        np.array([-3.0, -1.0, 0.0, 12.0]),
    ]
    mask = free_mask(axes)
    u = np.random.default_rng(17).normal(size=mask.shape) * mask
    for j in (0, -2):
        assert mask[:, j + 1, 6:12, :].all()
        assert mask[:, j, 6:12, 0].all() and mask[:, j, 6:12, 2].all()
        assert not mask[:, j, 6:12, 1].any()
        for x, z in [(0.23, 0.43), (0.81, 0.99)]:
            assert mask[:, j, 12:14, :].all()


def test_springs():
    from hex64 import springs

    for i in (1, 2):
        m = read(i)
        j, k = springs(m.axes)
        assert (k > 0).all() and free_mask(m.axes)[:, :, j : j + 2].all()
        np.testing.assert_allclose(k.sum(), 97900 * 32)
