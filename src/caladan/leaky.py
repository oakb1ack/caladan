"""TE resonances of a lossless guide with an open substrate channel."""

import math
from dataclasses import dataclass
from typing import Any

import numpy as np
from numpy.typing import ArrayLike
from scipy.optimize import root

from .geometry import Structure, _positive
from .stack import _Stack


@dataclass(frozen=True, slots=True, eq=False)
class LeakyMode:
    """Outgoing TE resonance with complex propagation constant beta in rad/m.

    The upward electric wave at the bottom of the highest-index film has
    amplitude one. An outgoing resonance grows into the open exterior, so it
    cannot have the all-space normalization of TEMode.
    """

    beta: complex
    _stack: _Stack
    _waves: np.ndarray

    @property
    def power_loss(self) -> float:
        """Power lost to the exterior per unit propagation length (1/m)."""
        return 2 * self.beta.imag

    def field(self, z: ArrayLike) -> Any:
        """Complex TE electric field at heights z in metres from the stack bottom."""
        z = np.asarray(z, dtype=float)
        if not np.isfinite(z).all():
            raise ValueError("z must be finite")
        edges = self._stack.edges
        j = np.searchsorted(edges, z, side="right")
        q = self._stack.q[j]
        bottom = edges[np.maximum(j - 1, 0)]
        top = edges[np.minimum(j, len(edges) - 1)]
        up, down = self._waves[:, j]
        # Why: In a closed exterior the absent incoming wave would overflow.
        rise = np.where(up == 0, 0, z - bottom)
        fall = np.where(down == 0, 0, top - z)
        return up * np.exp(1j * q * rise) + down * np.exp(1j * q * fall)


def solve_leaky_te(
    structure: Structure, wavelength: float, *, effective_index: float
) -> LeakyMode:
    """Find one outgoing TE pole near a supplied real effective index.

    Use a vacuum wavelength in metres and lossless cell-averaged layers.
    Seed with beta*wavelength/(2*pi) from solve_te on a guide terminated in
    the barriers. At least one exterior must support propagating waves.
    Check the returned index and field when following a branch. This local
    search does not enumerate modes or change the bound-mode Bragg solver.
    """
    _positive(wavelength, "wavelength")
    _positive(effective_index, "effective_index")
    epsilon = np.array(structure._averages())
    if np.any(epsilon.imag != 0) or np.any(epsilon.real <= 0):
        raise ValueError("leakage requires positive lossless media")
    k = math.tau / wavelength
    j = 1 + int(np.argmax(epsilon.real[1:-1]))
    limit = min(epsilon.real[j], max(epsilon.real[0], epsilon.real[-1]))
    if effective_index**2 >= limit:
        raise ValueError(
            "effective_index must lie below the core and at least one exterior index"
        )

    if np.any(epsilon.real == effective_index**2):
        raise ValueError("move effective_index away from a layer light line")

    def residual(x):
        stack = _Stack.build(structure, wavelength, k * complex(*x))
        q = stack.q[j]
        # Why: Divide out the spurious round-trip root at grazing incidence.
        loop = stack.up[j] * stack.down[j] * np.exp(2j * q * stack.widths[j])
        value = (1 - loop) * k / q
        return value.real, value.imag

    result = root(residual, [effective_index, 0.0], tol=1e-12)
    index = complex(*result.x)
    if not (
        0 < index.real < math.sqrt(limit)
        and index.imag > 32 * math.ulp(index.real)
        and np.linalg.norm(result.fun) < 1e-9
    ):
        raise ValueError(
            "no resolved outgoing TE pole near effective_index, try a closer seed or check for negligible leakage"
        )
    beta = k * index
    stack = _Stack.build(structure, wavelength, beta)
    phase = np.exp(1j * stack.q[j] * stack.widths[j])
    reflected = phase * stack.up[j]
    lower = stack.flipped().travel(len(stack.q) - 1 - j, reflected * phase)
    waves = [(up, down) for down, up in reversed(lower)]
    waves.append((1, reflected))
    waves.extend(stack.travel(j, phase))
    return LeakyMode(beta, stack, np.asarray(waves).T)
