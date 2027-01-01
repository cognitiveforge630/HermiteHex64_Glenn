# tapered/review.py
"""Compare identical D2 cells for the two support models."""

import numpy as np
from compare import RESULTS, FIELDS, pair_stamp, load
from hex64 import support, bearing_mass, line

from mesh import results_for, REFINED
old = results_for("continuous", REFINED)
a = np.load(old / "D1_D2.npz")
b = np.load(RESULTS / "D1_D2.npz")
assert b["stamp"] == pair_stamp(2)
for i in [1, 2]:
    m, v = load(i)
    z = support(m.axes[2])
    mx = line(m.axes[0])[3]
    kz = bearing_mass(m.axes[2])
    for j in [0, -2]:
        print(
            i,
            "face",
            j,
            "net Y bearing reaction (lbf)",
            -(kz @ (mx @ v[:, j, :, 1]))[::2].sum(),
        )
    print(i, "tip", v[::2, ::2, -2, 1].min())
np.testing.assert_array_equal(a["ids"], b["ids"])
lo = m.lo[b["ids"]]
x, y, z = lo.T
near = (z < 1) & ((y < 1) | (y >= 7))
before = a["worst"] > 2
after = b["worst"] > 2
for j, key in enumerate(FIELDS):
    print(
        key,
        "continuous tapered",
        before[:, j].sum(),
        after[:, j].sum(),
        "near",
        before[near, j].sum(),
        after[near, j].sum(),
        "failed points",
        a["counts"][1, :, j].sum(),
        b["counts"][1, :, j].sum(),
    )
aa = before.any(1)
bb = after.any(1)
print(
    "overall",
    aa.sum(),
    bb.sum(),
    "cleared",
    (aa & ~bb).sum(),
    "new",
    (bb & ~aa).sum(),
    "near",
    aa[near].sum(),
    bb[near].sum(),
)
print("z distribution", np.unique(z[bb], return_counts=True))
np.savetxt(
    RESULTS / "before_after.csv",
    np.c_[b["ids"], lo, before, after][aa | bb],
    delimiter=",",
    header="element_id,x,y,z,old_tension,old_compression,old_shear,new_tension,new_compression,new_shear",
    comments="",
    fmt="%g",
)
