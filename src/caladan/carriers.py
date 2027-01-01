"""Gain, index change, recombination and diffusion of carriers."""

import math
from dataclasses import dataclass
from typing import Any

import numpy as np
from numpy.typing import ArrayLike
from scipy import sparse
from scipy.constants import e
from scipy.sparse.linalg import splu

from .finite import _lengths
from .geometry import _positive


@dataclass(frozen=True, slots=True)
class GainMedium:
    """Carrier model of an active layer, in SI units.

    The gain is differential_gain (m²) times transparency_density (m⁻³) times the
    logarithm of the density over transparency_density. The index falls with the
    square root of the density, and henry scales that. Below the two clamp densities
    (m⁻³) gain and index stay constant. absorption_cross_section (m²) gives the
    free-carrier absorption. lifetime (s), radiative (m³/s) and auger (m⁶/s) are the
    Shockley-Read-Hall lifetime and the two recombination coefficients.

    Densities can be arrays, such as a map over the cavity.
    """

    differential_gain: float
    transparency_density: float
    gain_clamp: float
    index_clamp: float
    henry: float
    absorption_cross_section: float
    lifetime: float
    radiative: float
    auger: float

    def __post_init__(self) -> None:
        for name in (
            "differential_gain",
            "transparency_density",
            "gain_clamp",
            "index_clamp",
            "lifetime",
        ):
            _positive(getattr(self, name), name)
        for name in ("absorption_cross_section", "radiative", "auger"):
            value = getattr(self, name)
            if not (math.isfinite(value) and value >= 0):
                raise ValueError(f"{name} must be finite and nonnegative")
        if not math.isfinite(self.henry):
            raise ValueError("henry must be finite")

    # Reference: Wenzel et al., IEEE JQE 61(1), 2025, Eqs. 65, 66, 68, 70 and 72.
    def gain(self, density: ArrayLike) -> Any:
        """Power gain of the layer in inverse metres, without free-carrier loss."""
        ratio = np.maximum(_density(density), self.gain_clamp)
        scale = self.differential_gain * self.transparency_density
        return scale * np.log(ratio / self.transparency_density)

    def density(self, gain: ArrayLike) -> Any:
        """Carrier density that gives a gain, in m⁻³. The inverse of gain."""
        gain = np.asarray(gain, dtype=float)
        # Why: Every density below the clamp has the same gain.
        if not np.all(np.isfinite(gain) & (gain >= self.gain(0))):
            raise ValueError("gain must be finite and at least that of gain_clamp")
        scale = self.differential_gain * self.transparency_density
        return self.transparency_density * np.exp(gain / scale)

    def absorption(self, density: ArrayLike) -> Any:
        """Free-carrier absorption of the layer in inverse metres."""
        return self.absorption_cross_section * _density(density)

    def index_change(self, density: ArrayLike, wavelength: float) -> Any:
        """Complex change of the refractive index at a vacuum wavelength in metres.

        In the exp(-iωt) convention the imaginary part is negative for net gain. Add
        the result to the index of the unpumped layer.
        """
        _positive(wavelength, "wavelength")
        k = math.tau / wavelength
        ratio = np.maximum(_density(density), self.index_clamp)
        # Why: Eq. 68 lacks a density and a wavenumber. With them, its units are right
        # Why: and the ratio of index to gain change agrees with the paper's Fig. 10.
        scale = self.henry * self.differential_gain / k
        real = -scale * np.sqrt(ratio * self.transparency_density)
        return real - 0.5j * (self.gain(density) - self.absorption(density)) / k

    def spontaneous(self, density: ArrayLike) -> Any:
        """Spontaneous emission into a guided wave per length, in inverse metres.

        It approaches the gain at high density.
        """
        ratio = _density(density) / self.transparency_density
        scale = self.differential_gain * self.transparency_density
        return scale * np.log1p(ratio**2) / 2

    def maps(
        self, density: ArrayLike, confinement: float, wavelength: float
    ) -> tuple[Any, Any]:
        """Return the detuning and loss maps for solve_finite and solve_lasing.

        confinement is that of solve_threshold_gain, and wavelength the one in
        vacuum. Both maps are relative to the unpumped layer.
        """
        _positive(confinement, "confinement")
        change = confinement * self.index_change(density, wavelength)
        # Why: A higher index lowers the frequency of the band edge.
        shift = -math.tau / wavelength * change
        return shift.real, -2 * shift.imag

    def recombination(self, density: ArrayLike) -> Any:
        """Carriers lost without stimulated emission, in m⁻³ s⁻¹."""
        return sum(self.recombination_terms(density))

    def recombination_terms(self, density: ArrayLike) -> tuple[Any, Any, Any]:
        """Defect, radiative and Auger recombination, each in m⁻³ s⁻¹.

        These are density / lifetime, radiative · density² and auger · density³. They
        sum to recombination.
        """
        n = _density(density)
        return n / self.lifetime, self.radiative * n**2, self.auger * n**3


@dataclass(frozen=True, slots=True, eq=False)
class CarrierMap:
    """Steady-state carrier density (m⁻³) on a map [y, x], and where carriers go.

    injected, recombined, stimulated and escaped count carriers per second in the
    whole map. The last three sum to injected. escaped is what the sides take.

    defect, radiative and auger are the parts of recombined, also in carriers per
    second. Each is GainMedium.recombination_terms summed over the cells, times the
    cell area and the thickness of all active layers. radiative counts spontaneous
    emission only, because stimulated is separate. When constructing a map by
    hand, omitted contributions are NaN.
    """

    density: np.ndarray
    injected: float
    recombined: float
    stimulated: float
    escaped: float
    defect: float = math.nan
    radiative: float = math.nan
    auger: float = math.nan


def solve_carriers(
    medium: GainMedium,
    current_density: ArrayLike,
    length: float | tuple[float, float],
    thickness: float,
    diffusion: float | tuple[float, float],
    *,
    flux: ArrayLike = 0.0,
    edge_velocity: float | tuple[float, ...] = 0.0,
) -> CarrierMap:
    """Solve the diffusion of carriers in the active layers for a current map.

    current_density (A/m²) is a map [y, x] of what reaches the active layers. It
    covers a square of side length or a rectangle (x, y) in metres. To let carriers
    spread beyond an electrode, include the area around it with zero current.
    thickness is that of all active layers together. diffusion is the ambipolar
    coefficient in m²/s, or a pair (x, y) if carriers spread faster along one axis.

    flux is a map of photons per area and second. Stimulated emission takes flux
    times gain per volume. Where the gain is negative, light creates carriers.

    edge_velocity (m/s) is the surface recombination velocity, for all sides or for
    the left, right, lower and upper one, the order of reflectivity in solve_finite.
    Zero is a side that carriers cannot pass. Infinity keeps the density there at zero.
    The loss at a side converges only once the cells are narrower than the diffusion
    length, often about 1 µm. Wider cells underestimate it.
    """
    sides = _lengths(length)
    _positive(thickness, "thickness")
    current = np.array(current_density, dtype=float)
    if current.ndim != 2 or not current.size:
        raise ValueError("current_density must be a map [y, x]")
    widths = tuple(
        np.full(cells, side / cells)
        for side, cells in zip(sides, current.shape[::-1], strict=True)
    )
    return _solve_cells(
        medium, current, widths, thickness, diffusion, flux, edge_velocity
    )


def _solve_cells(
    medium, current, widths, thickness, diffusion, flux, edge_velocity
) -> CarrierMap:
    """Solve the carriers on cells with the given widths (x, y) in metres."""
    (spread_x, spread_y), (across_x, across_y) = _transport(diffusion, edge_velocity)
    flux = np.broadcast_to(np.asarray(flux, dtype=float), current.shape)
    for name, value in (("current_density", current), ("flux", flux)):
        if not np.all(np.isfinite(value) & (value >= 0)):
            raise ValueError(f"{name} must be finite and nonnegative")

    # Why: In units of the transparency density, every term is a rate per volume.
    unit = medium.transparency_density
    pumped = current.ravel() / (e * thickness * unit)
    flux = flux.ravel() / unit
    along_x, escape_x = _diffusion(widths[0], spread_x, across_x)
    along_y, escape_y = _diffusion(widths[1], spread_y, across_y)
    escape = np.add.outer(escape_y, escape_x).ravel()
    spread = sparse.kronsum(along_x, along_y, format="csc") + sparse.diags(escape)

    def balance(n):
        lost = medium.recombination(n * unit) / unit + flux * medium.gain(n * unit)
        return spread @ n + lost - pumped

    scale = medium.differential_gain * unit
    # Why: Without current and light the density is zero, which no ratio can reach.
    n = np.full(current.size, float(pumped.any() or flux.any()))
    error = balance(n)
    for _ in range(100):
        slope = 1 / medium.lifetime + 2 * medium.radiative * unit * n
        slope += 3 * medium.auger * (unit * n) ** 2
        gaining = n * unit > medium.gain_clamp
        slope[gaining] += scale * flux[gaining] / n[gaining]
        step = splu((spread + sparse.diags(slope)).tocsc()).solve(-error)
        # Why: All terms rise with density, so a short enough step always helps.
        for share in 0.5 ** np.arange(40):
            trial = np.maximum(n + share * step, 0.1 * n)
            trial_error = balance(trial)
            if np.linalg.norm(trial_error) <= (1 - 0.1 * share) * np.linalg.norm(error):
                break
        else:
            break
        done = abs(trial - n).max() < 1e-10 * trial.max()
        n, error = trial, trial_error
        if done:
            break
    rates = np.array([abs(spread) @ n, abs(pumped), abs(flux * medium.gain(n * unit))])
    if np.linalg.norm(error) > 1e-9 * np.linalg.norm(rates):
        raise RuntimeError("the carrier density did not converge")
    # Why: This is the number of carriers per cell at the transparency density.
    volume = np.outer(widths[1], widths[0]).ravel() * thickness * unit
    terms = medium.recombination_terms(n * unit)
    return CarrierMap(
        n.reshape(current.shape) * unit,
        float(volume @ pumped),
        float(volume @ medium.recombination(n * unit) / unit),
        float(volume @ (flux * medium.gain(n * unit))),
        float(volume @ (escape * n)),
        *(float(volume @ term / unit) for term in terms),
    )


def _transport(diffusion, edge_velocity) -> tuple[np.ndarray, np.ndarray]:
    """Return the coefficients along x and y, and the velocities at the ends of both."""
    spreads = np.array(diffusion, dtype=float)
    if spreads.shape not in ((), (2,)):
        raise ValueError("diffusion must be one number or a pair (x, y)")
    if not np.all(np.isfinite(spreads) & (spreads > 0)):
        raise ValueError("diffusion must be finite and positive")
    velocity = np.array(edge_velocity, dtype=float)
    if velocity.shape not in ((), (4,)):
        raise ValueError("edge_velocity must be one number or four")
    # Why: A comparison with NaN is false, so this rejects it too.
    if not np.all(velocity >= 0):
        raise ValueError("edge_velocity must be nonnegative")
    return np.broadcast_to(spreads, 2), np.broadcast_to(velocity, 4).reshape(2, 2)


def _diffusion(widths: np.ndarray, diffusion: float, velocities):
    """Return the exchange between cells along one side, and the loss at its ends."""
    speeds = 2 * diffusion / (widths[:-1] + widths[1:])
    up, down = speeds / widths[:-1], speeds / widths[1:]
    leaving = np.append(up, 0) + np.append(0, down)
    matrix = sparse.diags([leaving, -up, -down], [0, 1, -1])
    escape = np.zeros(len(widths))
    for end, velocity in zip((0, -1), velocities, strict=True):
        if velocity:
            # Why: Carriers cross half a cell before they reach the surface.
            speed = 1 / (1 / velocity + widths[end] / (2 * diffusion))
            escape[end] += speed / widths[end]
    return matrix, escape


def _graded(cells: int, width: float, finest: float, ends) -> list[np.ndarray]:
    """Return the widths of the parts of each cell that resolve the open ends.

    ends says for both ends whether carriers leave there. The parts are finest at such
    an end and grow with the distance from it. Cells far from it stay whole.
    """

    def parts(start):
        steps: list[float] = []
        reached = 0.0
        while reached < width:
            steps.append(finest + 0.25 * (start + reached))
            reached += steps[-1]
        return np.array(steps) * width / reached

    result = []
    for i in range(cells):
        choices = [np.array([width])]
        if ends[0]:
            choices.append(parts(i * width))
        if ends[1]:
            choices.append(parts((cells - 1 - i) * width)[::-1])
        result.append(max(choices, key=len))
    return result


def _density(value) -> np.ndarray:
    density = np.asarray(value, dtype=float)
    if not np.all(np.isfinite(density) & (density >= 0)):
        raise ValueError("carrier density must be finite and nonnegative")
    return density
