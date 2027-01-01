# tapered/shear_average.py
"""Supplementary D1-volume mean absolute shear. Never changes pointwise status."""

import numpy as np
from compare import load, local, operator, screen, POINTS, LIMIT, pair_stamp
from mesh import RESULTS, parents, require
from threadpoolctl import threadpool_limits


def means(mesh, field, order):
    # Integrate the magnitude before averaging so opposite signs cannot cancel.
    x, w = np.polynomial.legendre.leggauss(order)
    pts = np.indices((order,) * 3).reshape(3, -1).T
    weights = w[pts].prod(axis=1) / 8
    out = np.full(len(mesh.cells), np.nan)
    for h, group in mesh.groups:
        ids = group[mesh.beam[group]]
        if not len(ids):
            continue
        op = operator((x[pts] + 1) / 2, h)[:, 1::2].copy()
        for start in range(0, len(ids), 1024):
            batch = ids[start : start + 1024]
            out[batch] = abs(local(mesh, field, batch) @ op) @ weights
    require(np.isfinite(out[mesh.beam]).all(), "Incomplete integration")
    return out


def report():
    a, u = load(1)
    b, v = load(2)
    ids, p = parents(a, b)
    coarse = np.flatnonzero(a.beam)
    vol = b.h[ids].prod(axis=1)
    total = np.bincount(p, vol, minlength=len(a.cells))[coarse]
    np.testing.assert_allclose(total, a.h[coarse].prod(axis=1), rtol=1e-12, atol=0)
    with np.load(RESULTS / "D1_D2.npz") as data:
        require(
            data["stamp"] == pair_stamp(2) and np.array_equal(ids, data["ids"]),
            "Stale pointwise comparison",
        )
        worst = data["worst"][:, 2]
        i = worst.argmax()
        point = b.lo[ids[i]] + b.h[ids[i]] * POINTS[data["where"][i, 2]]
        values = []
        for m, f, k in [(a, u, p[i]), (b, v, ids[i])]:
            t = (point - m.lo[k]) / m.h[k]
            values.append(
                abs((local(m, f, np.array([k])) @ operator(t[None], m.h[k]))[0, 1])
            )
        print(
            "Pointwise worst D2 ID",
            ids[i],
            "xyz",
            point,
            "psi",
            *values,
            "pct",
            worst[i],
        )
        mask = worst > LIMIT
        print(
            "Failed cells",
            mask.sum(),
            "Z intervals",
            np.unique(np.c_[b.lo[ids, 2], b.h[ids, 2]][mask], axis=0),
            "(start,width)",
        )
        print("Y intervals", np.unique(np.c_[b.lo[ids, 1], b.h[ids, 1]][mask], axis=0))
    strict = np.zeros(len(a.cells))
    np.maximum.at(strict, p, worst)
    for order in (4, 6):
        left = means(a, u, order)[coarse]
        right = (
            np.bincount(p, vol * means(b, v, order)[ids], minlength=len(a.cells))[
                coarse
            ]
            / total
        )
        eligible, pct = screen(left, right)
        print(
            "Gauss order",
            order,
            "D1 volumes",
            len(coarse),
            "eligible",
            eligible.sum(),
            "failed",
            (pct > LIMIT).sum(),
            "max %",
            pct.max(),
            flush=True,
        )
        if order == 4:
            previous = pct
    print("Max quadrature change (percentage points)", abs(pct - previous).max())
    np.savetxt(
        RESULTS / "D1_D2_shear_average.csv",
        np.c_[coarse, a.lo[coarse], left, right, eligible, pct, strict[coarse]],
        fmt="%.14g",
        delimiter=",",
        comments="",
        header="D1_id,x_min,y_min,z_min,D1_mean_abs_psi,D2_mean_abs_psi,eligible,mean_change_pct,pointwise_max_pct",
    )


if __name__ == "__main__":
    with threadpool_limits(4, user_api="blas"):
        report()
