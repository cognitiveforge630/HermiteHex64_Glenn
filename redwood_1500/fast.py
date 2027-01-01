# redwood_1500/fast.py
"""Parallel sparse tensor contractions and mirror reconstruction for this load."""

import numpy as np
import os

os.environ.setdefault("NUMBA_DISABLE_ERROR_MESSAGE_HIGHLIGHTING", "1")
from numba import njit, prange

# Reflection about X=2 is symmetric. Reflection about Y=4 reverses the load.
PARITY = np.array([[-1, 1, 1], [-1, 1, -1]])


def quarter_axes(axes):
    for a, end in zip(axes, (4, 8)):
        if end / 2 not in a or not np.array_equal(a, end - a[::-1]):
            raise ValueError("Expected symmetric X/Y grids with center planes")
    return [a[: len(a) // 2 + 1] for a in axes[:2]] + [axes[2]]


def reconstruct(q):
    nx, ny, nz, _ = q.shape
    v = np.empty((2 * nx - 2, 2 * ny - 2, nz, 3))
    v[:nx, :ny] = q
    for k, n in enumerate((nx, ny)):
        a = np.moveaxis(v[:, :ny] if k == 0 else v, k, 0)
        for i in range(n, len(a)):
            # Reverse node order, retain value/slope order. Normal derivatives change sign.
            a[i] = a[2 * (n - 2) - i + 2 * (i % 2)] * (
                PARITY[k] if i % 2 == 0 else -PARITY[k]
            )
    return v


@njit(parallel=True, cache=True)
def contract(ptr, cols, data, x, n, stride):
    out = np.empty(x.shape, dtype=np.float64)
    block = min(stride, 2048)
    blocks = (stride + block - 1) // block
    for job in prange(x.size // stride * blocks):
        row = job // blocks
        j = row % n
        offset = job % blocks * block
        length = min(block, stride - offset)
        dst = row * stride + offset
        for r in range(length):
            out[dst + r] = 0.0
        for t in range(ptr[j], ptr[j + 1]):
            src = (row - j + cols[t]) * stride + offset
            w = data[t]
            for r in range(length):
                out[dst + r] += w * x[src + r]
    return out


@njit(parallel=True, cache=True)
def accumulate(out, v, d):
    if not isinstance(out[0, 0], float):
        raise TypeError("Expected float64 accumulator")
    for i in prange(len(v)):
        for j in range(3):
            out[i, j] += v[i, 0] * d[0, j] + v[i, 1] * d[1, j] + v[i, 2] * d[2, j]
