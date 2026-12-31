"""Search for the lowest-loss modes of a finite cavity."""

from __future__ import annotations

import math
import warnings
from dataclasses import dataclass

import numpy as np
from scipy.linalg import eig, solve
from scipy.ndimage import map_coordinates

from .coupling import Coupling
from .finite import (
    FiniteMode,
    _edges,
    _faces,
    _lengths,
    _scale,
    _sections,
    _shift,
    _slopes,
    _upstream,
    solve_finite,
)
from .geometry import Structure, _group_equal, _integer
from .mode import BraggReference, _require_structure, _require_wavenumber

# Why: The full spectrum on this grid takes under a second and resolves four periods.
COARSE = 14
SECTIONS = 28


@dataclass(frozen=True, slots=True, eq=False)
class LasingModes:
    """Resolved modes in order of power loss, starting with the lasing mode.

    grid_errors estimates the error of each power loss from the finite number of
    sections, in inverse metres. For a pair of sections it uses the smaller one.
    """

    modes: tuple[FiniteMode, ...]
    grid_errors: tuple[float, ...]

    @property
    def margin(self) -> float:
        """Extra power loss of the second mode, in inverse metres."""
        return self.modes[1].power_loss - self.modes[0].power_loss


@dataclass(frozen=True, slots=True)
class ThresholdGain:
    """Power gain at threshold in inverse metres.

    modal is the gain of the guided mode and material the gain of the active layers
    that produces it. confinement is modal divided by material.
    """

    modal: float
    material: float
    confinement: float


def solve_threshold_gain(
    structure: Structure, reference: BraggReference, mode: FiniteMode
) -> ThresholdGain:
    """Find the gain that the active layers need to balance the loss of a mode.

    The power loss of the mode includes absorption. The confinement is the overlap
    of every active layer over its full thickness, times its index over the
    effective index. If a layer stands for quantum wells with their barriers, the
    material gain is the average over that layer. First order in the gain. It leaves
    out that the active layers also amplify the light on its way out, which is below
    0.1% of the loss in the Liang 2012 devices.

    Gain or absorption that the layers already have counts as part of the loss, so
    the result is what must be added to it. Raise ValueError if the mode already
    has net gain.
    """
    _require_wavenumber(reference, mode.coupling.wavenumber)
    _require_structure(reference, structure)
    if mode.power_loss <= 0:
        raise ValueError("the mode already has net gain")
    confinement = _confinement(structure, reference)
    return ThresholdGain(mode.power_loss, mode.power_loss / confinement, confinement)


def _confinement(structure: Structure, reference: BraggReference) -> float:
    """Return the ratio of modal gain to the gain of the active layers."""
    confinement = 0.0
    for layer, overlap in zip(structure.layers, reference.overlaps[1:-1], strict=True):
        if layer.active:
            if layer.pattern is not None:
                raise ValueError("a patterned active layer is not supported")
            confinement += overlap * layer.material.n.real / reference.effective_index
    if not confinement:
        raise ValueError("mark at least one layer as active to find its gain")
    return confinement


def _spectrum(coupling: Coupling, length, edges, shift) -> list[FiniteMode]:
    """Return every mode on the coarse grid."""
    n = COARSE
    # Why: With lossless mirrors, a mode that alternates from face to face has an
    # Why: infinite detuning. This keeps it finite and far away.
    edges = edges * (1 - 1e-9)
    upstream = _upstream(n, n, edges).toarray()
    identity = np.eye(4 * n * n)
    slopes = _slopes(_lengths(length), n, n)[:, None]
    operator = np.kron(_scale(length) * coupling.total, np.eye(n * n)).astype(complex)
    operator += np.diag(_scale(length) * np.tile(shift.ravel(), 4))
    # Reference: Liang 2012 Eqs. 21-22, solved for the cell averages.
    operator -= 2j * slopes * solve(identity + upstream, identity - upstream)
    values, vectors = eig(operator)
    faces = solve((identity + upstream) / 2, vectors)
    return [
        FiniteMode(
            value,
            _faces(f.reshape(4, n, n), edges),
            v.reshape(4, n, n),
            0.0,
            length,
            coupling,
            shift,
        )
        for value, v, f in zip(values, vectors.T, faces.T, strict=True)
    ]


def _sample(mode: FiniteMode, shape=(COARSE, COARSE)) -> np.ndarray:
    """Return the unit-norm envelope at the cell centers of a grid [y, x]."""
    centers = [
        (np.arange(points) + 0.5) * n / points - 0.5
        for points, n in zip(shape, mode.fields.shape[1:], strict=True)
    ]
    grid = np.meshgrid(*centers, indexing="ij")
    sample = np.stack(
        [map_coordinates(f, grid, order=1, mode="nearest") for f in mode.fields]
    )
    return sample.ravel() / np.linalg.norm(sample)


def _is_new(mode: FiniteMode, found: list[FiniteMode]) -> bool:
    """Tell whether a mode lies outside the span of found modes of equal value."""
    limit = 1e-7 * (1 + abs(mode.value))
    equal = [m.fields.ravel() for m in found if abs(m.value - mode.value) < limit]
    if not equal:
        return True
    basis = np.linalg.qr(np.column_stack(equal))[0]
    v = mode.fields.ravel()
    outside = np.linalg.norm(v - basis @ (basis.conj().T @ v))
    # Why: A request can cut through a pair and return a mixture of its members.
    return outside > 0.1 * np.linalg.norm(v)


def _is_found(start: FiniteMode, solved: list[FiniteMode]) -> bool:
    """Tell whether a mode of a coarser grid is among those solved on a finer one."""
    near = 0.01 * (1 + abs(start.value))
    v = start.fields.ravel() / np.linalg.norm(start.fields)
    # Why: Neighbors in a dense series overlap too, but by less than this. A mode of a
    # Why: degenerate pair can look new, which only costs a solve.
    return any(
        abs(np.vdot(_sample(m, start.fields.shape[1:]), v)) > 0.98
        for m in solved
        if abs(m.value - start.value) < near
    )


def _fine_detuning(mode: FiniteMode) -> float:
    """Estimate dropped_detuning on a fine grid from a coarse one."""
    # Why: A wave with phase step θ per cell has the slope 2 tan(θ/2) in the averaged
    # Why: differences of the solver, but changes by only 2 sin(θ/2) between cells.
    y, x = (step / max(1 - step / 4, 1e-9) for step in mode._steps())
    return mode._dropped(y, x)


def _grid_errors(modes, before: list[FiniteMode]) -> tuple[float, ...]:
    """Estimate the error of each power loss from its change since a coarser grid."""
    # Why: The two grids split a degenerate pair differently, so match it as a whole.
    values = [m.value for m in before]
    groups = _group_equal(values, [1e-7 * (1 + abs(value)) for value in values])
    bases = [
        np.linalg.qr(np.column_stack([before[i].fields.ravel() for i in group]))[0]
        for group in groups
    ]
    shape = before[0].fields.shape[1:]
    growth = min(modes[0].fields.shape[1:]) / min(shape)
    errors = []
    for mode in modes:
        sample = _sample(mode, shape)
        overlaps = [np.linalg.norm(basis.conj().T @ sample) for basis in bases]
        if max(overlaps) < 0.6:
            raise RuntimeError(
                f"the mode at {mode.value:.4f} has no counterpart on the coarse grid"
            )
        start = before[groups[int(np.argmax(overlaps))][0]]
        # Why: The grid is second-order accurate, so its error falls as 1/sections^2.
        change = abs(mode.power_loss - start.power_loss)
        errors.append(change / (growth**2 - 1))
    return tuple(errors)


def solve_lasing(
    coupling: Coupling,
    length: float | tuple[float, float],
    *,
    count: int = 2,
    sections: int | tuple[int, int] | None = None,
    reflectivity: complex | tuple[complex, ...] = 0,
    detuning=0.0,
    loss=0.0,
) -> LasingModes:
    """Find the count resolved modes with the lowest loss on a finite cavity.

    length is the side of a square in metres, or a pair (x, y) for a rectangle, and
    sections likewise. The full spectrum on a grid of 14 × 14 sections locates every
    candidate, so no target is needed. Each is then solved with the given number of
    sections, at least 20. Modes that FiniteMode.resolved rejects are left out.
    reflectivity describes the edges, and detuning and loss the local shifts, as in
    solve_finite. Raise RuntimeError if a
    mode cannot be followed from one grid to the other.

    Without sections, the grid starts at 28 per side and is refined while a mode that
    would be among the results is only too rough for it. The shape of
    FiniteMode.fields shows the grid. A given number is kept, with a warning if it
    leaves out such a mode.

    Between band-edge modes and cell-to-cell modes lies a gradual series, so the
    limit in FiniteMode.resolved can decide which modes are returned. A warning says
    if a limit 20% higher or lower would change the lasing mode.
    """
    _lengths(length)
    count = _integer(count, "count", 2, 20)
    grid = _sections(SECTIONS if sections is None else sections, 20)
    edges = _edges(reflectivity)
    shift = _shift(detuning, loss, COARSE, COARSE)
    seen = before = _spectrum(coupling, length, edges, shift)
    maps = {"detuning": detuning, "loss": loss}
    for attempt in range(4):
        # Why: After the first pass, the modes are known on a grid of similar size.
        seen = _refine(seen, coupling, length, grid, edges, maps, count, attempt > 0)
        found = [m for m in seen if m.resolved]
        rough = [m for m in seen if m._is_slow() and not m.resolved]
        # Why: More sections cannot change the result once count modes lose less.
        if len(found) >= count:
            rough = [m for m in rough if m.power_loss < found[count - 1].power_loss]
        if not rough:
            break
        # Why: Roughness falls as 1/sections². The target leaves room below 0.3.
        factor = math.sqrt(max(m.roughness for m in rough) / 0.27)
        finer = math.ceil(grid[0] * factor), math.ceil(grid[1] * factor)
        if sections is not None or attempt == 3:
            warnings.warn(
                f"a mode with a power loss of {rough[0].power_loss:.4g} per metre is "
                f"left out because it is too rough for {grid[0]} × {grid[1]} sections; "
                f"use at least {finer[0]} × {finer[1]}",
                stacklevel=2,
            )
            break
        grid, before = finer, seen
    if len(found) < count:
        raise RuntimeError(f"found fewer than {count} resolved modes")
    modes = tuple(found[:count])
    # Why: The limit is a judgment, so say if one 20% away changes the lasing mode.
    if not modes[0]._is_slow(0.2) or any(
        m._is_slow(0.3) and not m._is_slow() and m.power_loss < modes[0].power_loss
        for m in seen
    ):
        warnings.warn(
            "the choice of the lasing mode depends on the limit in FiniteMode.resolved, "
            "because a mode with a low loss varies almost too fast for the model. "
            "Check it with a full-wave solver",
            stacklevel=2,
        )
    return LasingModes(modes, _grid_errors(modes, before))


def _refine(starts, coupling, length, grid, edges, maps, count, known):
    """Solve the candidates on a finer grid and return all modes by power loss."""
    # Why: The coarse grid makes a valid mode look rougher, so only the size of the
    # Why: dropped detuning can rule it out here, with room for the grid error.
    candidates = [
        m
        for m in starts
        if m.roughness < 1.2 and _fine_detuning(m) < 0.35 * m._allowance
    ]
    candidates.sort(key=lambda m: m.power_loss)
    found: list[FiniteMode] = []
    others: list[FiniteMode] = []
    for start in candidates:
        found.sort(key=lambda m: m.power_loss)
        # Why: Refinement changes losses by a few percent and can reorder modes.
        if len(found) >= count:
            last = found[count - 1]
            # Why: The coarse grid blurs a loss map, so its share is uncertain too.
            scale = last._allowance + abs(last.absorption_loss)
            if start.power_loss > last.power_loss + (0.1 if known else 0.2) * scale:
                break
        if known and _is_found(start, found + others):
            continue
        # Why: In a dense series, too few neighbors leave gaps. Beyond a lone mode,
        # Why: they can be cell-to-cell modes, which take minutes to separate on a
        # Why: fine grid.
        near = 0.01 * (1 + abs(start.value))
        close = sum(abs(m.value - start.value) < near for m in starts)
        for mode in solve_finite(
            coupling,
            length,
            sections=grid,
            target=start.value,
            count=min(max(close, 1 if known else 4), 12),
            reflectivity=tuple(edges),
            **maps,
        ):
            group = found if mode.resolved else others
            if _is_new(mode, group):
                group.append(mode)
    return sorted(found + others, key=lambda m: m.power_loss)
