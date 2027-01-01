"""Mean absolute YZ shear for tridegree <= 7 Hermite stress polynomials."""
from math import comb
import heapq
import numpy as np

# Eight values per axis determine the polynomial. Bernstein coefficients
# bound it on the unit cube and their arithmetic mean integrates it.
def basis(nodes):
    return np.array([[comb(7,j)*x**j*(1-x)**(7-j) for j in range(8)] for x in nodes])


NODES, WEIGHTS = np.polynomial.legendre.leggauss(8)
NODES = (NODES + 1)/2
TRANSFORM = np.linalg.inv(basis(NODES))
HALF = np.array([[comb(i,j)/2**i for j in range(8)] for i in range(8)])
RIGHT = HALF[::-1,::-1]


def coefficients(values):
    a = values.reshape(-1,8,8,8)
    for axis in (1,2,3):
        b = np.moveaxis(a, axis, -1) @ TRANSFORM.T
        a = np.moveaxis(b, -1, axis)
    return a


def adaptive_mean(coeff, *, budget=256, atol=1.e-4):
    """Bisect the largest unresolved integral along its most variable axis."""
    queue = []
    lower = gap = 0.
    serial = 0

    def add(block, volume):
        nonlocal lower, gap, serial
        lo = abs(block.mean()) * volume
        uncertainty = max(0., abs(block).mean() * volume - lo)
        lower += lo
        if uncertainty > 0:
            gap += uncertainty
            serial += 1
            heapq.heappush(queue, (-uncertainty, serial, volume, block))

    add(coeff, 1.)
    for _ in range(budget):
        if gap <= 2*atol or not queue:
            break
        negative, _, volume, block = heapq.heappop(queue)
        gap += negative
        lower -= abs(block.mean()) * volume
        axis = int(np.argmax([abs(np.diff(block, axis=i)).max() for i in range(3)]))
        lines = np.moveaxis(block, axis, -1)
        for half in (HALF, RIGHT):
            add(lines @ half.T, volume/2)
    return lower + gap/2, gap <= 2*atol


def integrate(six, eight):
    """Compare Gauss orders and bound sign-changing cells by subdivision."""
    if not (np.isfinite(six).all() and np.isfinite(eight).all()):
        raise ValueError("Nonfinite shear samples")
    coeff = coefficients(eight)
    if not np.isfinite(coeff).all():
        raise ValueError("Invalid shear polynomial")
    w = WEIGHTS/2
    high = abs(eight) @ np.kron(np.kron(w,w),w)
    refine = ((coeff.min((1,2,3)) < 0) & (coeff.max((1,2,3)) > 0)) | (abs(high-six) > 1.e-4)
    resolved = np.ones(len(six), bool)
    for row in np.flatnonzero(refine):
        high[row], resolved[row] = adaptive_mean(coeff[row])
    return high, resolved
