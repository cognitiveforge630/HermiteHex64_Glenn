"""Explicit experimental nested mapping; does not alter production solver identity."""
import numpy as np

def parents(a, b, *, ratio=2):
    if ratio not in (2, 4):
        raise ValueError("Unsupported nominal refinement ratio")
    for old, new in zip(a.axes, b.axes):
        if not np.isin(old, new).all() or len(new) < len(old):
            raise ValueError("Non-nested axes")
    ids = np.flatnonzero(b.beam)
    p = a.lookup[tuple(np.searchsorted(axis, v, side="right") - 1
                       for axis, v in zip(a.axes, b.lo[ids].T))]
    coarse = np.flatnonzero(a.beam)
    if not np.array_equal(np.unique(p), coarse):
        raise ValueError("Incomplete beam overlap")
    h = b.h[ids]
    H = a.h[p]
    if not ((h > 0).all() and (b.lo[ids] >= a.lo[p]).all()
            and (b.lo[ids] + h <= a.lo[p] + H).all()):
        raise ValueError("Invalid child containment")
    if not np.isin(H / h, [1, 2, 4] if ratio == 4 else [1, 2]).all():
        raise ValueError("Unsupported local refinement ratio")
    if not (H > h).any(axis=1).all():
        raise ValueError("No local density separation")
    volume = np.bincount(p, weights=h.prod(axis=1), minlength=len(a.beam))
    if not np.allclose(volume[coarse], a.h[coarse].prod(axis=1), rtol=1e-12, atol=0):
        raise ValueError("Incomplete parent volume")
    return ids, p
