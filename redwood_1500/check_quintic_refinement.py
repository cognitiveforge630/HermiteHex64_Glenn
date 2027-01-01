"""Run from the repository root with python redwood_1500/check_quintic_refinement.py."""
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import numpy as np
import pyvista as pv
import hex64 as model
from mesh import CORNERS
from shear_refine import export
from compare import screen, LIMIT

t = np.linspace(0, 1, 101)
k = model.taper(-t) / model.K_MAX
np.testing.assert_allclose(k + k[::-1], 1)
assert (np.diff(k) > 0).all()
np.testing.assert_allclose(model.taper([1, -.25, -2]) / model.K_MAX, [0, .103515625, 1])
x, w = np.polynomial.legendre.leggauss(24)
ref = sum(weight * model.taper((p-1)/2) * np.outer(v, v)/2
          for p, weight in zip(x, w) for v in [model.shapes((p+1)/2, 1)[0]])
np.testing.assert_allclose(model.bearing_mass(np.array([-1., 0.])).toarray(),
                           ref, rtol=1e-10, atol=1e-9)

axes = [np.arange(5.), np.arange(2.), np.arange(-1., 2.)]
xyz = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1).reshape(-1, 3)
nodes = np.arange(len(xyz)).reshape(5, 2, 3)
origins = np.array(list(np.ndindex(4, 1, 2)))
cells = nodes[tuple((origins[:, None] + CORNERS).transpose(2, 0, 1))]
m = SimpleNamespace(axes=axes, xyz=xyz, nodes=nodes, cells=cells, lo=xyz[cells[:, 0]],
                    h=np.ones((8, 3)), beam=origins[:, 2] == 1)
ids = np.flatnonzero(m.beam)
_, pct = screen(np.array([50., 0., 1., 5.]), np.array([51., 3., 2., 6.]))
xz = (pct > LIMIT).astype(int)
yz = xz[[0, 2, 1, 3]]
with TemporaryDirectory() as folder:
    prefix = Path(folder) / "trial"
    export(prefix, m, ids, ids//2, xz, yz, CORNERS)
    g = pv.read(Path(folder) / "trial_preview.vtu")
    np.testing.assert_array_equal(np.bincount(g["fine_id"]), [1,1,1,2,1,2,1,4])
    np.testing.assert_array_equal(np.unique(g.points, axis=0).shape, g.points.shape)
    for i, mask in enumerate(g["split_mask"]):
        a = g.get_cell(i).points
        np.testing.assert_array_equal(a - a[0], CORNERS / [1+(mask&1), 1+(mask>>1), 1])
    table = np.loadtxt(Path(folder) / "trial_splits.csv", delimiter=",", skiprows=1)
    np.testing.assert_array_equal(table[:, [0,4,5]], [[3,1,0],[5,0,1],[7,1,1]])
print("Quintic bearing and local subdivision checks passed")
