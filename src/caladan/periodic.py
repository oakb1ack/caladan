"""Infinite periodic four-wave spectrum near Bragg."""

from collections.abc import Iterable, Sequence
from dataclasses import dataclass, replace

import numpy as np
from scipy.constants import c
from scipy.optimize import linear_sum_assignment

from .coupling import Coupling
from .geometry import _group_equal, _integer, _positive
from .mode import BraggReference, _require_wavenumber

# Why: Rx and Sx carry Ey along +x and -x, and Ry and Sy carry Ex along +y and -y.
# Why: Each operation moves the waves and turns their field.
_QUARTER = np.array([[0, 0, 0, 1], [0, 0, 1, 0], [-1, 0, 0, 0], [0, -1, 0, 0]])
_OPERATIONS = {
    "half_turn": _QUARTER @ _QUARTER,
    "quarter_turn": _QUARTER,
    "mirror_x": np.array([[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]]),
    "mirror_y": np.array([[-1, 0, 0, 0], [0, -1, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]]),
    "mirror_diagonal": np.array(
        [[0, 0, 1, 0], [0, 0, 0, 1], [1, 0, 0, 0], [0, 1, 0, 0]]
    ),
}


@dataclass(frozen=True, slots=True, eq=False)
class PeriodicMode:
    """Unit-norm right eigenvector, angular frequency (rad/s) and rates (m⁻¹).

    label gives the order in frequency, as in Liang's papers. It can pass from one
    physical mode to another in a sweep. Use parity or track_modes to follow one.
    """

    label: str
    amplitudes: np.ndarray
    omega: float
    detuning: float
    amplitude_loss: float
    residual: float

    @property
    def power_loss(self) -> float:
        """Power attenuation in inverse metres."""
        return 2 * self.amplitude_loss

    def parity(self, operation: str) -> float:
        """Real part of the overlap of the field with its image, from -1 to 1.

        operation is "half_turn", "quarter_turn", "mirror_x" (x to -x),
        "mirror_y" (y to -y) or "mirror_diagonal" (x and y exchanged), about the
        origin of the cell. The result is 1 or -1 if the hole has that symmetry
        and the mode is not degenerate. Modes that are even under a half turn do
        not radiate along the surface normal.
        """
        if operation not in _OPERATIONS:
            raise ValueError(f"operation must be one of {', '.join(_OPERATIONS)}")
        image = _OPERATIONS[operation] @ self.amplitudes
        return float(np.vdot(self.amplitudes, image).real)


def solve_periodic(
    coefficients: Coupling | np.ndarray,
    reference: BraggReference,
    wavevector: tuple[float, float] = (0.0, 0.0),
) -> tuple[PeriodicMode, ...]:
    """Solve for δ − iα in inverse metres, ordered by increasing frequency.

    Matrix rows, columns and mode amplitudes are ordered Rx, Sx, Ry, Sy.

    wavevector is the in-plane Bloch wavevector (kx, ky) from the Γ point, in rad/m.
    Each wave then has the detuning by which its own wavevector is longer than at Γ.
    The coupling and the guided mode keep their values at Γ, so this holds only
    close to it: up to about 0.01 · 2π/a, or 2° in air, for the lasers in
    benchmarks/rcwa.
    """
    _positive(reference.omega, "Bragg angular frequency")
    _positive(reference.group_index, "group index")
    if isinstance(coefficients, Coupling):
        # Why: Matrices from a paper have no wavenumber to compare.
        if coefficients.wavenumber is not None:
            _require_wavenumber(reference, coefficients.wavenumber)
        coefficients = coefficients.total
    matrix = np.asarray(coefficients, dtype=complex)
    if matrix.shape != (4, 4) or not np.isfinite(matrix).all():
        raise ValueError("expected a finite 4 × 4 coupling matrix")
    matrix = matrix + np.diag(_stretch(wavevector, reference.mode.beta))
    values, vectors = np.linalg.eig(matrix)
    if np.linalg.matrix_rank(vectors) < 4:
        raise ValueError("expected four numerically linearly independent eigenvectors")
    norm = np.linalg.norm(matrix, 2)
    modes = []
    for label, i in zip("ABCD", np.argsort(values.real), strict=True):
        value = values[i]
        v = vectors[:, i]
        denominator = (norm + abs(value)) * np.linalg.norm(v)
        residual = (
            np.linalg.norm(matrix @ v - value * v) / denominator if denominator else 0.0
        )
        omega = reference.omega + c * value.real / reference.group_index
        modes.append(PeriodicMode(label, v, omega, value.real, -value.imag, residual))
    return tuple(modes)


def _stretch(wavevector, beta: float) -> np.ndarray:
    """Return how much longer the wavevectors of Rx, Sx, Ry and Sy are than beta."""
    q = np.asarray(wavevector, dtype=float)
    if q.shape != (2,) or not np.all(abs(q) < beta / 4):
        raise ValueError("wavevector must be a pair (kx, ky) close to the Γ point")
    along = np.array([q[0], -q[0], q[1], -q[1]])
    square = q @ q
    # Why: The difference of two almost equal lengths would lose digits.
    return (2 * beta * along + square) / (
        np.sqrt(beta**2 + 2 * beta * along + square) + beta
    )


def solve_bands(
    coefficients: Coupling | np.ndarray,
    reference: BraggReference,
    path: Iterable[tuple[float, float]],
) -> list[tuple[PeriodicMode, ...]]:
    """Follow the four bands along a path of wavevectors (kx, ky) in rad/m.

    Return the four modes at each point, where each position follows one band, as in
    track_modes. The first point is ordered by frequency. See solve_periodic for the
    range in which the bands hold.
    """
    return track_modes(solve_periodic(coefficients, reference, q) for q in path)


def band_curvature(
    coefficients: Coupling | np.ndarray,
    reference: BraggReference,
    band: int,
    *,
    step: float,
) -> np.ndarray:
    """Estimate the 2 × 2 Hessian of angular frequency at Γ in m²/s.

    band is the zero-based frequency rank at Γ. Follow its field independently
    to (±step, 0), (0, ±step) and (±step, ±step) in rad/m. The rows and
    columns are x, y. Halve step to check the second-order differences before
    roundoff dominates. Keep the corners near Γ as in solve_periodic.

    Raise ValueError for a degenerate band or if the Γ field does not put
    more than half its power in exactly one sampled eigenspace.
    """
    band = _integer(band, "band", 0, 3)
    _positive(step, "step")
    center = solve_periodic(coefficients, reference)
    if any(band in group and len(group) > 1 for group, _ in _subspaces(center)):
        raise ValueError("band is degenerate at Γ")
    mode = center[band]

    def shift(x: int, y: int) -> float:
        modes = solve_periodic(coefficients, reference, (x * step, y * step))
        matches = []
        for group, basis in _subspaces(modes):
            share = np.linalg.norm(basis.conj().T @ mode.amplitudes) ** 2
            if abs(share - 0.5) < 1e-12:
                raise ValueError("ambiguous band at sample, reduce step")
            if share > 0.5:
                matches.append(group)
        if len(matches) != 1 or len(matches[0]) != 1:
            raise ValueError("ambiguous or degenerate band at sample, reduce step")
        return modes[matches[0][0]].detuning - mode.detuning

    xx = shift(1, 0) + shift(-1, 0)
    yy = shift(0, 1) + shift(0, -1)
    xy = (shift(1, 1) + shift(-1, -1) - shift(1, -1) - shift(-1, 1)) / 4
    return np.array([[xx, xy], [xy, yy]]) * (c / reference.group_index / step**2)


def _subspaces(modes: Sequence[PeriodicMode]) -> list[tuple[list[int], np.ndarray]]:
    """Group modes of equal value, each with an orthonormal basis."""
    values = np.array([m.detuning - 1j * m.amplitude_loss for m in modes])
    limits = np.full(len(values), 1e-7 * np.max(abs(values)))
    return [
        (group, np.linalg.qr(np.column_stack([modes[i].amplitudes for i in group]))[0])
        for group in _group_equal(values, limits)
    ]


def track_modes(
    sweep: Iterable[Sequence[PeriodicMode]],
) -> list[tuple[PeriodicMode, ...]]:
    """Reorder the modes of a sweep so that each position follows one physical mode.

    sweep holds the result of solve_periodic at neighboring points. The first
    point keeps its order. Each later mode is matched by the overlap of its
    amplitudes with the point before, so holes need no symmetry. Degenerate modes
    are matched as a subspace and turned to fit the point before. Where a pair
    splits, its members have no earlier identity and take either position. Raise
    ValueError when a mode keeps less than half of its power in the field before,
    which calls for smaller steps.
    """
    tracked: list[tuple[PeriodicMode, ...]] = []
    for point, modes in enumerate(sweep):
        if len(modes) != 4:
            raise ValueError("each point must hold the four modes of solve_periodic")
        if not tracked:
            tracked.append(tuple(modes))
            continue
        before = np.column_stack([mode.amplitudes for mode in tracked[-1]])
        groups = _subspaces(modes)
        shares, single = np.empty((4, 4)), np.empty((4, 4))
        for old, p in _subspaces(tracked[-1]):
            for new, q in groups:
                block = np.ix_(old, new)
                # Why: One mode inside the space of a pair keeps its whole power there.
                overlap = np.linalg.norm(p.conj().T @ q) ** 2
                shares[block] = overlap / min(len(old), len(new))
                single[block] = abs(before[:, old].conj().T @ q) ** 2
        rows, columns = linear_sum_assignment(-shares - 1e-6 * single)
        if np.min(shares[rows, columns]) < 0.5:
            raise ValueError(
                f"a mode changes too much before point {point}; use smaller steps"
            )
        position = {column: row for row, column in zip(rows, columns, strict=True)}
        order = {}
        for new, q in groups:
            chosen = [position[i] for i in new]
            left, _, right = np.linalg.svd(q.conj().T @ before[:, chosen])
            for row, i, v in zip(chosen, new, (q @ left @ right).T, strict=True):
                order[row] = replace(modes[i], amplitudes=v)
        tracked.append(tuple(order[row] for row in range(4)))
    return tracked


def group_velocity(
    path: Iterable[tuple[float, float]],
    bands: Sequence[Sequence[PeriodicMode]],
) -> np.ndarray:
    """Return signed dω/ds in m/s for the four tracked bands along a path.

    Pass the same (kx, ky) points in rad/m as to solve_bands and its result.
    Each row corresponds to a point, each column to a tracked band. Distance s
    increases along the path, so reversing the traversal reverses the sign.

    Fit a quadratic through each interior point and its two neighbors, allowing
    unequal spacing. Return NaN at endpoints, turns and wherever the three
    samples include a degeneracy or lack unique field matches in either
    direction. A unique match projects more than half the field power onto
    its own band and less than half onto each other eigenspace. Refine the
    path to check for unresolved crossings.
    """
    points = np.asarray(list(path), dtype=float)
    if points.shape != (len(bands), 2) or len(bands) < 3:
        raise ValueError("expected at least three wavevector pairs and matching bands")
    if any(len(row) != 4 for row in bands):
        raise ValueError("expected four tracked modes per point")
    delta = np.diff(points, axis=0)
    lengths = np.linalg.norm(delta, axis=1)
    if not np.all(np.isfinite(lengths) & (lengths > 0)):
        raise ValueError("expected finite wavevectors with nonzero steps")
    tangents = delta / lengths[:, None]
    straight = np.linalg.norm(np.diff(tangents, axis=0), axis=1) < 1e-10

    # Why: Nonorthogonal fields can have more than one plausible match.
    # Why: Check both directions and compare degenerate spaces as a whole.
    spaces = [_subspaces(row) for row in bands]
    clear = np.ones((len(delta), 4), dtype=bool)
    for i in range(len(delta)):
        for start, end in ((i, i + 1), (i + 1, i)):
            fields = np.column_stack([mode.amplitudes for mode in bands[start]])
            for group, basis in spaces[end]:
                shares = np.sum(abs(basis.conj().T @ fields) ** 2, axis=0)
                unique = shares < 0.5 - 1e-12
                unique[group] = (len(group) == 1) & (shares[group] > 0.5 + 1e-12)
                clear[i] &= unique

    omega = np.array([[mode.omega for mode in row] for row in bands])
    slopes = np.diff(omega, axis=0) / lengths[:, None]
    left, right = lengths[:-1, None], lengths[1:, None]
    derivative = (right * slopes[:-1] + left * slopes[1:]) / (left + right)
    result = np.full(omega.shape, np.nan)
    valid = straight[:, None] & clear[:-1] & clear[1:]
    result[1:-1] = np.where(valid, derivative, np.nan)
    return result
