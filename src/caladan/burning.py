"""Spatial hole burning: one lasing mode in balance with the carrier map."""

from dataclasses import dataclass, replace
from functools import partial

import numpy as np
from numpy.typing import ArrayLike
from scipy.constants import c, e, hbar
from scipy.optimize import brentq

from .carriers import CarrierMap, GainMedium, _graded, _solve_cells, _transport
from .coupling import Coupling
from .finite import FiniteMode, _lengths, _rebin, _sections, solve_finite
from .geometry import Structure
from .lasing import _confinement, solve_lasing
from .mode import BraggReference, _require_structure, _require_wavenumber
from .output import _reject_gain

TOLERANCE = 1e-5


@dataclass(frozen=True, slots=True, eq=False)
class OperatingPoint:
    """Steady state of a cavity at one current, in SI units.

    mode is the lasing mode in the medium that it depletes. Below threshold it is the
    one with the lowest loss, and power is zero. upward and downward are the powers
    through the surfaces. rivals are the other modes with the lowest net loss in the
    same medium. shape_change is the relative change of the intensity map in the last
    of the iterations.
    """

    current: float
    mode: FiniteMode
    carriers: CarrierMap
    upward: float
    downward: float
    rivals: tuple[FiniteMode, ...]
    iterations: int
    shape_change: float

    @property
    def output(self) -> float:
        """Power through both surfaces in watts."""
        return self.upward + self.downward

    @property
    def margin(self) -> float:
        """Net loss of the next mode in inverse metres. It lases too when negative."""
        return self.rivals[0].power_loss


@dataclass(frozen=True, slots=True, eq=False)
class ModeLimit:
    """Range of currents in which a cavity has a single mode.

    threshold_current is where the first mode starts to lase. points are the steady
    states above it in order of current. The last one is where a second mode reaches
    threshold if found is true. Otherwise it is at the largest current.
    """

    threshold_current: float
    points: tuple[OperatingPoint, ...]
    found: bool


@dataclass(eq=False)
class _Cavity:
    """Everything that stays the same while the current changes."""

    structure: Structure
    reference: BraggReference
    coupling: Coupling
    length: float | tuple[float, float]
    medium: GainMedium
    current_density: ArrayLike
    diffusion: float | tuple[float, float]
    reflectivity: complex | tuple[complex, ...]
    edge_velocity: float | tuple[float, ...]
    sections: int | tuple[int, int]

    def __post_init__(self) -> None:
        _reject_gain(self.structure)
        _require_wavenumber(self.reference, self.coupling.wavenumber)
        _require_structure(self.reference, self.structure)
        self.sections = nx, ny = _sections(self.sections, 20)
        current = np.asarray(self.current_density, dtype=float)
        if current.ndim != 2 or not current.size:
            raise ValueError("current_density must be a map [y, x]")
        rows, columns = (_rebin(*n) for n in zip(current.shape, (ny, nx), strict=True))
        self.current = rows @ current @ columns.T
        self.sides = _lengths(self.length)
        self.area = self.sides[0] * self.sides[1] / (nx * ny)
        self.thickness = sum(x.thickness for x in self.structure.layers if x.active)
        self.confinement = _confinement(self.structure, self.reference)
        self._split_sections()

    def _split_sections(self) -> None:
        """Choose the carrier cells, which resolve the sides where carriers leave."""
        medium, cells = self.medium, self.current.shape[::-1]
        # Why: Every carrier recombines at least at this rate, so no density is higher.
        highest = self.current.max() * medium.lifetime / (e * self.thickness)
        rate = medium.recombination(highest) / highest if highest else 1
        spreads, velocities = _transport(self.diffusion, self.edge_velocity)
        self.widths, self.shares, self.owners = [], [], []
        for count, side, spread, ends in zip(
            cells, self.sides, spreads, velocities > 0, strict=True
        ):
            # Why: Light shortens the decay length near a side, so leave room for it.
            finest = np.sqrt(spread / rate) / 20
            parts = _graded(count, side / count, finest, ends)
            widths = np.concatenate(parts)
            owner = np.repeat(np.arange(count), [len(part) for part in parts])
            self.widths.append(widths)
            self.owners.append(owner)
            shares = (owner == np.arange(count)[:, None]) * widths * count / side
            self.shares.append(shares)

    def _spread(self, values):
        """Give every carrier cell the value of its section."""
        return values[np.ix_(self.owners[1], self.owners[0])]

    def _average(self, values):
        """Average a map of the carrier cells over the sections."""
        return self.shares[1] @ values @ self.shares[0].T

    def carriers(self, scale, light=0.0) -> CarrierMap:
        """Solve the carriers for a map of the photons per second and width."""
        light = np.broadcast_to(light, self.current.shape)
        return _solve_cells(
            self.medium,
            scale * self._spread(self.current),
            self.widths,
            self.thickness,
            self.diffusion,
            self.confinement / self.thickness * self._spread(light),
            self.edge_velocity,
        )

    def total(self, scale) -> float:
        """Return the current in amperes."""
        return float(scale * self.current.sum() * self.area)

    def maps(self, carriers):
        wavelength = 2 * np.pi / (self.reference.omega / c)
        detuning, loss = self.medium.maps(
            carriers.density, self.confinement, wavelength
        )
        return {"detuning": self._average(detuning), "loss": self._average(loss)}

    def settings(self, carriers):
        """Return the arguments that solve_finite and solve_lasing share."""
        edges = {"sections": self.sections, "reflectivity": self.reflectivity}
        return edges | self.maps(carriers)

    def modes(self, carriers, count):
        """Return the modes with the lowest net loss."""
        settings = self.settings(carriers)
        return solve_lasing(self.coupling, self.length, count=count, **settings).modes

    def unlit(self, scale) -> FiniteMode:
        """Return the mode with the lowest net loss before any light depletes gain."""
        return self.modes(self.carriers(scale), 2)[0]

    def shape(self, mode):
        """Return the intensity of a mode with a unit integral over the cavity."""
        power = np.sum(abs(mode.fields) ** 2, axis=0)
        return power / (power.sum() * self.area)


def _overlap(first: FiniteMode, second: FiniteMode) -> float:
    a, b = (m.fields / np.linalg.norm(m.fields) for m in (first, second))
    return float(abs(np.vdot(a, b)))


def _balance(cavity: _Cavity, scale: float, mode: FiniteMode, light: float):
    """Iterate a mode, its power and the carriers from a mode close to the result.

    Return the mode, its photons per second times length, the carriers, the number of
    iterations and the last change of shape.
    """
    shape = cavity.shape(mode)
    shapes: list[np.ndarray] = []
    changes: list[np.ndarray] = []
    for iteration in range(1, 61):
        # Why: In a reciprocal cavity the adjoint mode has all waves reversed, so this
        # Why: gives the first-order change of the eigenvalue for any carrier map.
        weight = mode._adjoint_product / np.sum(mode._adjoint_product)

        def value(amount, mode=mode, shape=shape, weight=weight):
            maps = cavity.maps(cavity.carriers(scale, amount * shape))
            shift = maps["detuning"] - 0.5j * maps["loss"]
            return mode.value / mode.scale + np.sum((shift - mode.shift) * weight)

        def excess(amount, value=value):
            return -2 * value(amount).imag

        if excess(0) >= 0:
            light = 0.0
        else:
            # Why: If every carrier gave a photon that travels 1 mm, there would be
            # Why: this much light. It is only the first guess of an upper limit.
            high = light or 1e-3 * cavity.total(scale) / e
            while excess(high) < 0:
                high *= 4
            light = brentq(excess, 0, high, rtol=1e-9)
        carriers = cavity.carriers(scale, light * shape)
        candidates = solve_finite(
            cavity.coupling,
            cavity.length,
            target=value(light) * mode.scale,
            count=4,
            **cavity.settings(carriers),
        )
        mode = max(candidates, key=partial(_overlap, second=mode))
        change = cavity.shape(mode) - shape
        size = float(np.linalg.norm(change) / np.linalg.norm(shape))
        if size < TOLERANCE and (not light or abs(mode.power_loss) < 1e-3):
            return mode, light, carriers, iteration, size
        shapes = [*shapes[-14:], shape.ravel()]
        changes = [*changes[-14:], change.ravel()]
        shape = _mix(shapes, changes).reshape(shape.shape)
        shape /= shape.sum() * cavity.area
    raise RuntimeError(
        f"the mode and the carriers did not reach a balance; its shape still changes "
        f"by {size:.1e}. Start closer to threshold or reduce the current"
    )


def _mix(shapes, changes) -> np.ndarray:
    """Return the next trial from earlier ones (Anderson acceleration)."""
    if len(shapes) == 1:
        return shapes[0] + changes[0] / 2
    steps, slopes = (np.diff(np.array(x), axis=0).T for x in (shapes, changes))
    share = np.linalg.lstsq(slopes, changes[-1], rcond=1e-8)[0]
    trial = shapes[-1] + changes[-1] - (steps + slopes) @ share
    return np.maximum(trial, 0)


def _operate(cavity: _Cavity, scale: float, count: int, start=None):
    """Return the operating point, starting from another one if given."""
    photon = hbar * c * cavity.coupling.wavenumber
    if start is None:
        mode, light = cavity.unlit(scale), 0.0
    else:
        mode = start.mode
        light = start.output / (photon * mode.surface_loss)
    mode, light, carriers, iterations, change = _balance(cavity, scale, mode, light)
    others = [m for m in cavity.modes(carriers, count + 1) if not _same(m, mode)]
    return OperatingPoint(
        cavity.total(scale),
        mode,
        replace(carriers, density=cavity._average(carriers.density)),
        photon * light * mode.upward_loss,
        photon * light * mode.downward_loss,
        tuple(others[:count]),
        iterations,
        change,
    )


def _same(first: FiniteMode, second: FiniteMode) -> bool:
    return abs(first.value - second.value) < 1e-5 and _overlap(first, second) > 0.99


def solve_operating_point(
    structure: Structure,
    reference: BraggReference,
    coupling: Coupling,
    length: float | tuple[float, float],
    medium: GainMedium,
    current_density: ArrayLike,
    diffusion: float | tuple[float, float],
    *,
    reflectivity: complex | tuple[complex, ...] = 0,
    edge_velocity: float | tuple[float, ...] = 0.0,
    sections: int | tuple[int, int] = 28,
    count: int = 1,
    start: OperatingPoint | None = None,
) -> OperatingPoint:
    """Balance one lasing mode, its power and the carriers that it depletes.

    current_density (A/m²) is a map [y, x] of the current that reaches the active
    layers of the cavity. It is averaged over the sections. The other arguments are
    those of solve_lasing and solve_carriers. count is the number of rivals.

    Near a side with an edge_velocity the carriers are solved on finer cells than the
    sections, because they spread over about 1 µm. carriers.density is their average
    over each section. The density is not resolved at the edge of an electrode.

    Without start, the mode with the lowest loss before depletion lases. Give the
    operating point at a slightly lower current as start to follow the same mode.
    That also helps far above threshold. Raise RuntimeError if the iteration does
    not converge.

    The model leaves out heating and light of a second mode, so a point with a
    negative margin is not a real state. Give the structure without the gain of its
    active layers, because medium adds it.
    """
    cavity = _Cavity(
        structure,
        reference,
        coupling,
        length,
        medium,
        current_density,
        diffusion,
        reflectivity,
        edge_velocity,
        sections,
    )
    return _operate(cavity, 1.0, count, start)


def solve_mode_limit(
    structure: Structure,
    reference: BraggReference,
    coupling: Coupling,
    length: float | tuple[float, float],
    medium: GainMedium,
    current_density: ArrayLike,
    diffusion: float | tuple[float, float],
    *,
    reflectivity: complex | tuple[complex, ...] = 0,
    edge_velocity: float | tuple[float, ...] = 0.0,
    sections: int | tuple[int, int] = 28,
) -> ModeLimit:
    """Raise the current until a second mode reaches threshold.

    current_density is the map at the largest current. The search scales it down to
    threshold and follows the lasing mode up from there. The currents of threshold
    and limit are found within 0.1%. See solve_operating_point for the model and the
    other arguments. Raise ValueError if no mode lases at the largest current.
    """
    cavity = _Cavity(
        structure,
        reference,
        coupling,
        length,
        medium,
        current_density,
        diffusion,
        reflectivity,
        edge_velocity,
        sections,
    )

    def loss(scale):
        return cavity.unlit(scale).power_loss

    if loss(1.0) >= 0:
        raise ValueError("no mode reaches threshold at the largest current")
    first = brentq(loss, 0, 1, xtol=1e-9, rtol=2e-4)
    points: list[OperatingPoint] = []
    scale, step = first, 0.01
    while scale < 1:
        scale = min(first * (1 + step), 1.0)
        points.append(_operate(cavity, scale, 1, points[-1] if points else None))
        if points[-1].margin <= 0:
            break
        step *= 1.6
    else:
        return ModeLimit(cavity.total(first), tuple(points), False)

    beyond = points.pop()
    low = points[-1] if points else None
    tried = [beyond]

    def margin(scale):
        tried.append(_operate(cavity, scale, 1, low))
        return tried[-1].margin

    full = cavity.total(1.0)
    begin = low.current / full if low else first * (1 + 1e-4)
    brentq(margin, begin, scale, rtol=5e-4)
    points.append(min(tried, key=lambda point: abs(point.margin)))
    return ModeLimit(cavity.total(first), tuple(points), True)
