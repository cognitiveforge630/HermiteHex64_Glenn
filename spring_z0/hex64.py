from fast import PARITY, quarter_axes, contract, accumulate

"""Full Hermite Hex64. Each tensor axis interleaves value and physical slope."""

import numpy as np
from scipy.sparse import csr_matrix
from scipy.linalg import eigh
from basis import one_dimensional_hermite

E = 1100000.0
S = np.diag(1 / np.array([0.087, 0.089, 1, 0.011, 0.077, 0.066]))
S[0, 1] = S[1, 0] = -0.373 / 0.087
S[0, 2] = S[2, 0] = -0.360
S[1, 2] = S[2, 1] = -0.346
D = np.linalg.inv(S / E)
WEIGHT = 0.0174
LOAD = 7000.0


def shapes(t, h):
    # t in [0,1]. Convert parent slopes into physical slopes in inches.
    v, g = one_dimensional_hermite(2 * t - 1, 4)
    return (v * [1, h / 2]).ravel(), (g * [2 / h, 1]).ravel()


def support(a):
    return np.r_[(a[:-1, None] + np.diff(a)[:, None] * np.arange(3) / 3).ravel(), a[-1]]


def line(a):
    """Assemble 1D mass, derivative coupling, stiffness and two force integrals."""
    n = 6 * (len(a) - 1) + 2
    M, C, K = np.zeros((3, n, n))
    f, p = np.zeros((2, n))
    points, weights = np.polynomial.legendre.leggauss(8)
    for i, h in enumerate(np.diff(a)):
        j = slice(6 * i, 6 * i + 8)
        for t, w in zip((points + 1) / 2, weights * h / 2):
            v, g = shapes(t, h)
            M[j, j] += w * np.outer(v, v)
            C[j, j] += w * np.outer(g, v)
            K[j, j] += w * np.outer(g, g)
            f[j] += w * v
            p[j] += w * v * (1 - ((a[i] + h * t - 4) / 4) ** 2)
    return M, C, K, f, p


def free_mask(axes, quarter=False):
    x, y, z = map(support, axes)
    free = np.ones((2 * len(x), 2 * len(y), 2 * len(z), 3), bool)
    free[:, :, np.repeat(z < -1, 2), :] = False
    # The face trace has value, X slope, Z slope and XZ mixed slope.
    # Odd Y indices are normal derivatives and remain free in the released zone.
    for j in [0] if quarter else [0, 2 * len(y) - 2]:
        free[:, j, np.repeat((z >= -1) & (z < 0), 2), 1] = False
    return free


def apply(A, v, k):
    if isinstance(A, csr_matrix):
        return contract(
            A.indptr,
            A.indices,
            A.data,
            v.ravel(),
            v.shape[k],
            int(np.prod(v.shape[k + 1 :])),
        ).reshape(v.shape)
    u = np.moveaxis(v, k, 0)
    return np.moveaxis((A @ u.reshape(len(u), -1)).reshape(u.shape), 0, k)


# Each displacement derivative maps to a normal or engineering shear strain.
VOIGT = np.array([[0, 3, 5], [3, 1, 4], [5, 4, 2]])


# Grounded Y springs on the entire interface. Units lbf/in per node.
THICKNESS = 1.0


def springs(axes):
    x, y, z = map(support, axes)

    def widths(a):
        d = np.diff(a)
        return (np.r_[0, d] + np.r_[d, 0]) / 2

    return 2 * int(np.flatnonzero(z == 0)[0]), np.outer(widths(x), widths(y)) * (
        0.089 * E / THICKNESS
    )


class System:
    def __init__(self, axes, quarter=False):
        if quarter:
            axes = quarter_axes(axes)
        self.plane, self.k = springs(axes) if 0 in axes[2] else (None, None)
        self.free = free_mask(axes, quarter)
        if quarter:
            for axis, signs in enumerate(PARITY):
                end = np.moveaxis(self.free, axis, 0)
                end[-2] &= signs > 0
                end[-1] &= signs < 0
        lines = [line(a) for a in axes]
        self.factors = [
            tuple(map(csr_matrix, (m, c, c.T, k))) for m, c, k, _, _ in lines
        ]
        x, y, z = [item[3] for item in lines]
        f = np.zeros(self.free.shape)
        f[..., 1] = -WEIGHT * x[:, None, None] * y[None, :, None] * z
        f[:, :, -2, 1] -= 1.5 * LOAD / 32 * x[:, None] * lines[1][4]
        if not np.isclose(
            f[::2, ::2, ::2, 1].sum() * (4 if quarter else 1), -LOAD - 480 * WEIGHT
        ):
            raise ValueError("Load imbalance")
        self.b = f[self.free]
        # Separable inverse for the uncoupled displacement blocks, with deep clamp.
        self.start = 2 * np.searchsorted(support(axes[2]), -1)
        self.spectra = []
        for i, (m, _, k, _, _) in enumerate(lines):
            j = self.start if i == 2 else 0
            self.spectra.append(eigh(k[j:, j:], m[j:, j:]))
        self.denom = sum(
            np.moveaxis(w[:, None, None, None], 0, i) * np.diag(D)[VOIGT[:, i]]
            for i, (w, V) in enumerate(self.spectra)
        )
        if self.denom.min() <= 0:
            raise ValueError("Invalid preconditioner")

    def expand(self, u):
        v = np.zeros(self.free.shape)
        v[self.free] = u
        return v

    def stiffness(self, v):
        out = np.zeros_like(v)
        for i in range(3):
            for j in range(3):
                a = v
                for k, ops in enumerate(self.factors):
                    a = apply(ops[int(i == k) + 2 * int(j == k)], a, k)
                accumulate(
                    out.reshape(-1, 3),
                    a.reshape(-1, 3),
                    D[np.ix_(VOIGT[:, j], VOIGT[:, i])],
                )
        if self.k is not None:
            out[::2, ::2, self.plane, 1] += self.k * v[::2, ::2, self.plane, 1]
        return out

    def action(self, u):
        return self.stiffness(self.expand(u))[self.free]

    def precondition(self, u):
        v = self.expand(u)
        a = v[:, :, self.start :, :]
        for i, (_, V) in enumerate(self.spectra):
            a = apply(V.T, a, i)
        a /= self.denom
        for i, (_, V) in enumerate(self.spectra):
            a = apply(V, a, i)
        v[:, :, self.start :, :] = a
        return v[self.free]
