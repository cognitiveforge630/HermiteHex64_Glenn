# redwood_1500/basis.py
"""Tensor-product, multi-point Hermite interpolation on affine hexahedra."""

from __future__ import annotations

from functools import lru_cache
from itertools import product

import numpy as np


DERIVATIVE_TYPES = tuple(product((0, 1), repeat=3))
DERIVATIVES_PER_COMPONENT_PER_NODE = len(DERIVATIVE_TYPES)


# Build the polynomial system matching values and slopes at all line nodes.
# Cache its inverse so new sample points reuse the same coefficients.
@lru_cache(maxsize=4)
def _one_dimensional_inverse(nodes_per_axis: int):
    """Inverse confluent Vandermonde for values and first derivatives."""
    if nodes_per_axis != 4:
        raise ValueError("Hex64 requires four supports per axis")
    nodes = np.linspace(-1.0, 1.0, nodes_per_axis)
    degree_count = 2 * nodes_per_axis
    matrix = np.empty((degree_count, degree_count), dtype=float)
    for i, point in enumerate(nodes):
        matrix[2 * i] = point ** np.arange(degree_count)
        matrix[2 * i + 1, 0] = 0.0
        matrix[2 * i + 1, 1:] = np.arange(1, degree_count) * point ** np.arange(
            degree_count - 1
        )
    inverse = np.linalg.inv(matrix)
    inverse.flags.writeable = False
    return nodes, inverse


# Evaluate the line basis for both value and slope data.
# Return its parent derivatives as well for later gradient calculations.
def one_dimensional_hermite(parent, nodes_per_axis):
    """Return value and parent-derivative bases for each nodal functional.

    The interpolation degree is five for three points and seven for four
    points. For each point, the two data are the field value and its first
    derivative with respect to the parent coordinate.
    """
    s = float(parent)
    if not np.isfinite(s):
        raise ValueError("parent coordinate must be finite")
    _, inverse = _one_dimensional_inverse(int(nodes_per_axis))
    powers = s ** np.arange(2 * nodes_per_axis)
    derivative_powers = np.zeros_like(powers)
    derivative_powers[1:] = np.arange(1, len(powers)) * s ** np.arange(len(powers) - 1)
    values = powers @ inverse
    derivatives = derivative_powers @ inverse
    return values.reshape(nodes_per_axis, 2), derivatives.reshape(nodes_per_axis, 2)
