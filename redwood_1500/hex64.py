# redwood_1500/hex64.py
if __package__:
    from .fast import PARITY, quarter_axes, contract, accumulate
else:
    from fast import PARITY, quarter_axes, contract, accumulate

"""Full Hermite Hex64. Each tensor axis interleaves value and physical slope."""

import numpy as np
from scipy.sparse import csr_matrix
from scipy.linalg import eigh
if __package__:
    from .basis import one_dimensional_hermite
else:
    from basis import one_dimensional_hermite

E = 1100000.0
S = np.diag(1 / np.array([0.087, 0.089, 1, 0.011, 0.077, 0.066]))
S[0, 1] = S[1, 0] = -0.373 / 0.087
S[0, 2] = S[2, 0] = -0.360
S[1, 2] = S[2, 1] = -0.346
D = np.linalg.inv(S / E)
WEIGHT = 0.0174
LOAD = 1500.0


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


# Assumed transverse Redwood modulus divided by effective pad thickness.
PAD_IN = 1.0
K_MAX = 0.089 * E / PAD_IN


TAPER_PROFILE = "quintic smoothstep"


def taper(z):
    t = np.clip(-np.asarray(z), 0.0, 1.0)  # distance in units of one inch
    return K_MAX * t**3 * (10 + t * (6 * t - 15))


def bearing_mass(z):
    """Integrate k(z) N_i N_j on the last inch of stub only."""
    n = 6 * (len(z) - 1) + 2
    mass = np.zeros((n, n))
    # Two seventh-degree functions and the quintic ramp give degree 19.
    points, weights = np.polynomial.legendre.leggauss(10)
    for i, h in enumerate(np.diff(z)):
        lo, hi = max(z[i], -1.0), min(z[i + 1], 0.0)
        if hi <= lo:
            continue
        j = slice(6 * i, 6 * i + 8)
        for p, w in zip(points, weights):
            a = lo + (p + 1) * (hi - lo) / 2
            v = shapes((a - z[i]) / h, h)[0]
            mass[j, j] += w * (hi - lo) / 2 * taper(a) * np.outer(v, v)
    return csr_matrix(mass)


def free_mask(axes, quarter=False):
    x, y, z = map(support, axes)
    free = np.ones((2 * len(x), 2 * len(y), 2 * len(z), 3), bool)
    free[:, :, np.repeat(z < -1, 2), :] = False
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


class System:
    def __init__(self, axes, quarter=False):
        if len(axes) != 3:
            raise ValueError("Expected three study axes")
        axes = [np.asarray(a, dtype=float) for a in axes]
        for a, lo, hi in zip(axes, (0, 0, -3), (4, 8, 12)):
            if (a.ndim != 1 or len(a) < 2 or a[0] != lo or a[-1] != hi
                    or not np.all(np.diff(a) > 0)):
                raise ValueError("Invalid Redwood study domain")
        if -1 not in axes[2] or 0 not in axes[2]:
            raise ValueError("Missing stub interface")
        if quarter:
            axes = quarter_axes(axes)
        self.free = free_mask(axes, quarter)
        if quarter:
            for axis, signs in enumerate(PARITY):
                end = np.moveaxis(self.free, axis, 0)
                end[-2] &= signs > 0
                end[-1] &= signs < 0
        lines = [line(a) for a in axes]
        self.faces = (0,) if quarter else (0, -2)
        self.Mx = csr_matrix(lines[0][0])
        self.Kz = bearing_mass(axes[2])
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
        u = np.asarray(u)
        if u.shape != self.b.shape or u.dtype.kind not in "iuf":
            raise ValueError("Expected one real value per free DOF")
        v = np.zeros(self.free.shape)
        v[self.free] = u
        return v

    def bearing(self, v, j):
        # Even Y selects the surface value. X and Z retain Hermite slopes.
        return (self.Kz @ (self.Mx @ v[:, j, :, 1]).T).T

    def stiffness(self, v):
        out = self.elastic(v)
        for j in self.faces:
            out[:, j, :, 1] += self.bearing(v, j)
        return out

    def elastic(self, v):
        if v.shape != self.free.shape or v.dtype.kind not in "iuf":
            raise ValueError("Expected a real displacement field matching the system")
        v = np.ascontiguousarray(v, dtype=np.float64)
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
