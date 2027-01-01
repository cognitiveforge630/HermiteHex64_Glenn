"""Local geometric bisection of the fine mesh. No solver BCs on preview nodes."""
import numpy as np


def subdivide(mesh, flags, corners):
    # Bit 0 halves X, bit 1 halves Y. Keep untouched connectivity verbatim.
    keep = np.flatnonzero(flags == 0)
    parents = [keep]
    cells = [mesh.cells[keep]]
    points = [mesh.xyz]
    blocks = []
    for mask in (1, 2, 3):
        ids = np.flatnonzero(flags == mask)
        if not ids.size:
            continue
        n = np.array([1 + (mask & 1), 1 + (mask >> 1), 1])
        step = mesh.h[ids] / n
        for offset in np.ndindex(*n):
            parents.append(ids)
            blocks.append(mesh.lo[ids, None] + (corners + offset) * step[:, None])
    if blocks:
        # The study's dyadic coordinates make shared midpoints exactly equal.
        xyz, inverse = np.unique(np.concatenate(blocks).reshape(-1, 3),
                                 axis=0, return_inverse=True)
        index = tuple(np.minimum(np.searchsorted(axis, col), len(axis)-1)
                      for axis, col in zip(mesh.axes, xyz.T))
        nodes = mesh.nodes[index].astype(np.int64)
        new = np.any(mesh.xyz[nodes] != xyz, axis=1)
        nodes[new] = len(mesh.xyz) + np.arange(new.sum())
        points.append(xyz[new])
        cells.append(nodes[inverse].reshape(-1, 8))
    return np.concatenate(points), np.concatenate(cells), np.concatenate(parents)


def export(prefix, mesh, ids, coarse, xz, yz, corners):
    import pyvista as pv
    if not np.array_equal(ids, np.flatnonzero(mesh.beam)):
        raise ValueError("Incomplete beam coverage")
    flags = np.zeros(len(mesh.cells), dtype=np.uint8)
    flags[ids] = (xz > 0).astype(np.uint8) + 2 * (yz > 0)
    selected = flags[ids] != 0
    rows = np.column_stack((ids, coarse, xz, yz, xz > 0, yz > 0))
    np.savetxt(str(prefix) + "_splits.csv", rows[selected], fmt="%d", delimiter=",",
               header="fine_id,coarse_id,xz_failed_samples,yz_failed_samples,split_x,split_y",
               comments="")
    points, cells, parent = subdivide(mesh, flags, corners)
    expected = np.array([1, 2, 2, 4])[flags]
    if not np.array_equal(np.bincount(parent), expected):
        raise ValueError("Invalid child count")
    h = points[cells[:, 6]] - points[cells[:, 0]]
    volume = np.bincount(parent, weights=h.prod(axis=1))
    if np.any(h <= 0) or not np.array_equal(volume, mesh.h.prod(axis=1)):
        raise ValueError("Invalid child geometry")
    grid = pv.UnstructuredGrid(np.c_[np.full(len(cells), 8), cells].ravel(),
                               np.full(len(cells), 12, np.uint8), points)
    grid.cell_data["fine_id"] = parent
    grid.cell_data["split_mask"] = flags[parent]
    grid.cell_data["region"] = (~mesh.beam[parent]).astype(np.uint8)
    grid.save(str(prefix) + "_preview.vtu")
    print(prefix.name, "unchanged, X, Y, XY parent counts including stub",
          np.bincount(flags, minlength=4).tolist(), "preview cells", len(cells))
