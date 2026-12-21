"""Four-wave coupling in the exp(-i omega t) convention."""

import math
from dataclasses import dataclass

import numpy as np
from scipy.constants import c
from scipy.special import roots_legendre

from .geometry import Structure
from .mode import solve_bragg


@dataclass(frozen=True, slots=True)
class Coupling:
    """Complex matrices in inverse metres ordered Rx, Sx, Ry, Sy."""

    direct: np.ndarray
    radiation: np.ndarray


def solve_coupling(structure: Structure, *, order: int = 16) -> Coupling:
    """Compute Bragg coupling for a square guide with one patterned film.

    order sets Gauss-Legendre nodes per dimension of the radiation integral.
    """
    films = [i for i, layer in enumerate(structure.layers) if layer.pattern is not None]
    if len(films) != 1:
        raise ValueError("coupling requires exactly one patterned layer")
    i = films[0]
    ref = solve_bragg(structure)
    k = ref.omega / c
    beta = math.tau / math.hypot(*structure.lattice.a1)
    scale = -(k**2) / (2 * beta)
    direct = np.zeros((4, 4), complex)
    for row, (m, n) in enumerate(((1, 0), (-1, 0), (0, 1), (0, -1))):
        direct[row, row ^ 1] = (
            scale * ref.patterned_overlap * structure.epsilon_fourier(i, 2 * m, 2 * n)
        )
    layers = structure.layers
    bottom = sum(layer.thickness for layer in layers[:i])
    width = layers[i].thickness
    q = k * math.sqrt(structure.epsilon_fourier(i, 0, 0).real)
    if type(order) is not int or order < 1:
        raise ValueError("quadrature order must be a positive integer")
    nodes, weights = roots_legendre(order)
    t = (nodes + 1) / 2
    weights = weights / 2
    field = ref.mode.field
    # Why: Integrate twice over z' < z to avoid the diagonal cusp in Eq. 26b.
    integral = 0j
    for z, w in zip(width * t, weights, strict=True):
        source = [field(bottom + zp) for zp in z * t]
        phase = np.exp(1j * q * z * (1 - t))
        integral += w * z * field(bottom + z) * np.dot(weights * phase, source)
    green_overlap = 1j * width * integral / q
    radiation = np.zeros_like(direct)
    for start, (m, n) in enumerate(((1, 0), (0, 1))):
        out = [structure.epsilon_fourier(i, m, n), structure.epsilon_fourier(i, -m, -n)]
        pair = slice(2 * start, 2 * start + 2)
        radiation[pair, pair] = scale * k**2 * green_overlap * np.outer(out, out[::-1])
    return Coupling(direct, radiation)
