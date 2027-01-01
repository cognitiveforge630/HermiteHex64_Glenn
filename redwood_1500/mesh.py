# redwood_1500/mesh.py
"""Import the generator's tagged VTK. Preserve original point and cell IDs."""

from pathlib import Path
import os
import numpy as np
import pyvista as pv

HERE = Path(__file__).resolve().parent
ROOT = Path(
    os.environ.setdefault(
        "FEM_MICROMESH_ROOT", str(HERE.parent.parent / "FEMPyVistaUnstructuredGrid_Outputs")
    )
)
selection = os.environ.get("HEX64_MESH", "refined").strip().lower()
if selection not in ("original", "refined"):
    raise ValueError("HEX64_MESH must be original or refined")
REFINED = selection == "refined"
RESULTS = HERE / "results" / ("yz_refined" if REFINED else "original")
CORNERS = np.array(
    [
        [0, 0, 0],
        [1, 0, 0],
        [1, 1, 0],
        [0, 1, 0],
        [0, 0, 1],
        [1, 0, 1],
        [1, 1, 1],
        [0, 1, 1],
    ]
)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(level):
    require(ROOT.is_absolute(), "FEM_MICROMESH_ROOT must be absolute")
    suffix = "_yz_refined" if REFINED else ""
    path = ROOT / f"micromesh_density{level}{suffix}_bc.vtk"
    return Mesh(pv.read(path))


class Mesh:
    def __init__(self, g):
        self.grid = g
        require(
            isinstance(g, pv.UnstructuredGrid) and np.all(g.celltypes == 12),
            "Expected only Hex8 cells",
        )
        require(list(g.field_data["length_units"]) == ["inches"], "Expected inches")
        self.xyz = x = np.asarray(g.points, float)
        require(
            np.isfinite(x).all() and tuple(g.bounds) == (0, 4, 0, 8, -3, 12),
            "Wrong domain",
        )
        raw = np.asarray(g.cells_dict[12])
        limit = np.iinfo(np.int32).max
        require(raw.dtype.kind in "iu" and raw.shape == (g.n_cells, 8)
                and raw.size and len(x) <= limit and g.n_cells <= limit
                and raw.min() >= 0 and raw.max() < len(x) and raw.max() <= limit,
                "Invalid original Hex8 connectivity")
        self.cells = c = raw.astype(np.int32, copy=False)
        self.axes = axes = [np.unique(a) for a in x.T]
        shape = tuple(map(len, axes))
        require(
            min(shape) >= 4 and np.prod(shape) == len(x),
            "Expected complete Cartesian point grid",
        )
        ijk = tuple(np.searchsorted(a, b) for a, b in zip(axes, x.T))
        self.nodes = np.full(shape, -1, np.int32)
        self.nodes[ijk] = np.arange(len(x))
        require(self.nodes.min() >= 0, "Duplicate or missing points")
        self.lookup = np.full(tuple(i - 1 for i in shape), -1, np.int32)
        origin = np.array(ijk).T[c[:, 0]]
        self.lookup[tuple(origin.T)] = np.arange(len(c))
        require(
            self.lookup.size == len(c) and self.lookup.min() >= 0,
            "Missing or duplicate cells",
        )
        for i, corner in enumerate(CORNERS):
            require(
                np.array_equal(c[:, i], self.nodes[tuple((origin + corner).T)]),
                "Disconnected or misordered Hex8",
            )
        self.lo = x[c[:, 0]]
        self.h = x[c[:, 6]] - self.lo
        self.beam = self.lo[:, 2] >= 0
        require(
            0 in axes[2]
            and np.array_equal(g.cell_data["region"], (~self.beam).astype(int)),
            "Wrong beam/stub tags",
        )
        f = np.asarray(g.point_data["fixed_dofs"])
        expected = np.repeat((x[:, 2] < -1)[:, None], 6, axis=1)
        expected[:, 1] |= (x[:, 2] <= 0) & np.isin(x[:, 1], [0, 8])
        values = g.point_data["dirichlet_values"]
        require(
            -1 in axes[2]
            and np.array_equal(f, expected)
            and values.shape == f.shape
            and np.all(values == 0),
            "Unexpected boundary conditions",
        )
        self.free = ~f.astype(bool)
        self.groups = []
        sizes, index = np.unique(self.h, axis=0, return_inverse=True)
        for i, h in enumerate(sizes):
            self.groups.append((h, np.flatnonzero(index.ravel() == i)))


def parents(a, b, *, ratio=2):
    for old, new in zip(a.axes, b.axes):
        require(
            len(new) > len(old) and np.isin(old, new).all(),
            "Expected nested refinement on each axis",
        )
    ids = np.flatnonzero(b.beam)
    p = a.lookup[
        tuple(
            np.searchsorted(axis, v, side="right") - 1
            for axis, v in zip(a.axes, b.lo[ids].T)
        )
    ]
    require(
        np.array_equal(np.unique(p), np.flatnonzero(a.beam)), "Incomplete beam overlap"
    )
    # Adjacent densities double each beam axis. D1 volume diagnostics
    # also map D3 directly to D1. Stub subdivisions are independent.
    require(ratio in (2, 4)
            and np.all(np.unique(p, return_counts=True)[1] == ratio**3)
            and np.array_equal(b.h[ids] * ratio, a.h[p]),
            "Expected uniform beam refinement on all three axes")
    return ids, p
