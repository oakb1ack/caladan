"""Four-wave coupling in the exp(-i omega t) convention."""

import math
from dataclasses import dataclass, field
from functools import cache
from itertools import product

import numpy as np
from scipy.constants import c
from scipy.special import roots_legendre

from .geometry import Structure
from .mode import solve_bragg


@dataclass(frozen=True, slots=True)
class Coupling:
    """Complex matrices in inverse metres ordered Rx, Sx, Ry, Sy.

    waves maps those amplitudes to the emitted Ex, Ey at the upper face of the
    patterned film. wavenumber is the emitted vacuum wavenumber in rad/m.
    """

    direct: np.ndarray
    radiation: np.ndarray
    orders: dict[tuple[int, int], np.ndarray] = field(default_factory=dict)
    waves: np.ndarray | None = None
    wavenumber: float | None = None

    @property
    def higher(self) -> np.ndarray:
        """Sum of the individual higher-order matrices in inverse metres."""
        return sum(self.orders.values(), np.zeros_like(self.direct))


def solve_coupling(
    structure: Structure, *, order: int = 16, cutoff: int = 10
) -> Coupling:
    """Compute Bragg coupling for a square guide with one patterned film.

    order sets Gauss-Legendre nodes per dimension for radiation and higher orders.
    cutoff bounds both intermediate indices. Zero disables higher orders.
    """
    if type(cutoff) is not int or cutoff < 0:
        raise ValueError("cutoff must be a nonnegative integer")
    films = [i for i, layer in enumerate(structure.layers) if layer.pattern is not None]
    if len(films) != 1:
        raise ValueError("coupling requires exactly one patterned layer")
    i = films[0]
    ref = solve_bragg(structure)
    k = ref.omega / c
    beta = math.tau / math.hypot(*structure.lattice.a1)
    scale = -(k**2) / (2 * beta)
    direct = np.zeros((4, 4), complex)
    basic = ((1, 0), (-1, 0), (0, 1), (0, -1))
    for row, (m, n) in enumerate(basic):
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
    distances = width * t[:, None] * (1 - t)
    samples = np.array([[field(bottom + z * u) for u in t] for z in width * t])
    outer = np.array([field(bottom + z) for z in width * t])
    weighted = width**2 * (weights * t * outer)[:, None] * weights * samples

    def green(decay):
        return np.sum(weighted * np.exp(-decay * distances)) / decay

    green_overlap = green(-1j * q)
    radiation = np.zeros_like(direct)
    for start, (m, n) in enumerate(((1, 0), (0, 1))):
        out = [structure.epsilon_fourier(i, m, n), structure.epsilon_fourier(i, -m, -n)]
        pair = slice(2 * start, 2 * start + 2)
        radiation[pair, pair] = scale * k**2 * green_overlap * np.outer(out, out[::-1])

    # Reference: Liang 2012 thesis Eqs. 3.20a-3.20b, outgoing Green function.
    upward = np.sum(weights * width * outer * np.exp(1j * q * width * (1 - t)))
    emission = k**2 * 0.5j / q * upward
    waves = np.zeros((2, 4), complex)
    for row, pair, (m, n) in ((0, slice(2, 4), (0, 1)), (1, slice(0, 2), (1, 0))):
        waves[row, pair] = emission * np.array(
            [
                structure.epsilon_fourier(i, -m, -n),
                structure.epsilon_fourier(i, m, n),
            ]
        )

    @cache
    def transverse(radius2):
        decay2 = radius2 * beta**2 - q**2
        if decay2 <= 0:
            raise ValueError("higher orders must be evanescent in the patterned film")
        return k**2 * green(math.sqrt(decay2))

    @cache
    def coefficient(m, n):
        return structure.epsilon_fourier(i, m, n)

    longitudinal = -ref.patterned_overlap / structure.epsilon_fourier(i, 0, 0).real
    film = layers[i]
    zero_contrast = film.pattern.material.epsilon == film.material.epsilon
    orders = {}
    for m, n in product(range(-cutoff, cutoff + 1), repeat=2):
        radius2 = m * m + n * n
        if radius2 <= 1:
            continue
        if zero_contrast:
            orders[m, n] = np.zeros_like(direct)
            continue
        # Reference: Liang 2011 Eqs. 34–36, projected onto Ey, Ey, Ex, Ex.
        parallel = [n, n, m, m]
        perpendicular = [-m, -m, n, n]
        response = longitudinal * np.outer(parallel, parallel) + transverse(
            radius2
        ) * np.outer(perpendicular, perpendicular)
        incoming = [coefficient(m - x, n - y) for x, y in basic]
        outgoing = [coefficient(x - m, y - n) for x, y in basic]
        orders[m, n] = scale / radius2 * response * np.outer(outgoing, incoming)
    return Coupling(direct, radiation, orders, waves, k)
