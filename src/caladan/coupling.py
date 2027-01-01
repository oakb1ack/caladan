"""Four-wave coupling in the exp(-i omega t) convention."""

import math
import warnings
from collections.abc import Callable
from dataclasses import dataclass, field, replace
from functools import cache
from itertools import product

import numpy as np
from scipy.constants import c
from scipy.special import roots_legendre

from .geometry import Material, Structure, _integer
from .mode import BraggReference, _Guide, _normalize, _solve_bragg
from .scattering import BASIC, _Scattering
from .stack import _Stack

# Why: Distance between a TM mode and a band edge, over their coupling. If each mode is
# Why: solved at its own frequency, RCWA finds loss errors above 20% only below it. See
# Why: benchmarks/own_frequency/README.md.
_TM_LIMIT = 6

# Why: In benchmarks/cost/README.md the cutoff changes the loss by much more
# Why: than this residual does. Differences of two results need a smaller value.
_TOLERANCE = 1e-9


@dataclass(frozen=True, slots=True, eq=False)
class Coupling:
    """Complex matrices in inverse metres ordered Rx, Sx, Ry, Sy.

    waves maps those amplitudes to the emitted Ex, Ey just above the whole stack, and
    lower_waves to those just below it, along the same axes.
    wavenumber is the emitted vacuum wavenumber and beta the Bragg wavenumber
    2π/a, both in rad/m. tail estimates the higher orders beyond those in orders.
    absorption is the amplitude attenuation of all four waves from the average
    imaginary permittivity. repeated holds what light that scatters more than once
    adds to the other matrices. It is None if they include one scattering only.

    upward and downward are Hermitian matrices for the emitted power: waves v lose
    v†·upward·v / v†v through the top, in inverse metres. Light that radiation
    takes from the waves but the layers absorb is in neither. Without these
    matrices, half of the radiation leaves on each side. cladding is the larger
    refractive index of the two outer media.
    """

    direct: np.ndarray
    radiation: np.ndarray
    orders: dict[tuple[int, int], np.ndarray] = field(default_factory=dict)
    waves: np.ndarray | None = None
    wavenumber: float | None = None
    beta: float | None = None
    tail: np.ndarray | None = None
    absorption: float = 0.0
    upward: np.ndarray | None = None
    downward: np.ndarray | None = None
    lower_waves: np.ndarray | None = None
    repeated: np.ndarray | None = None
    cladding: float | None = None

    @property
    def higher(self) -> np.ndarray:
        """Sum of the higher-order matrices and their tail in inverse metres."""
        start = np.zeros_like(self.direct) if self.tail is None else self.tail
        return sum(self.orders.values(), start)

    @property
    def total(self) -> np.ndarray:
        """The complete matrix, whose eigenvalues are δ − iα at the band edge."""
        lossy = -1j * self.absorption * np.eye(4)
        matrix = self.direct + self.radiation + self.higher + lossy
        return matrix if self.repeated is None else matrix + self.repeated


def _transparent(structure):
    """Drop weak absorption in the outer media, so that light can leave the stack."""
    lower, upper = (
        Material(medium.name, math.sqrt(medium.epsilon.real))
        for medium in (structure.lower, structure.upper)
    )
    return Structure(structure.lattice, structure.layers, lower=lower, upper=upper)


def _check_reflections(stack, film, stacklevel):
    """Warn if radiation from the film would come back from the rest of the stack."""
    sides = [
        f"{power:.0%} from {name}"
        for name, power in (
            ("below", abs(stack.down[film + 1]) ** 2),
            ("above", abs(stack.up[film + 1]) ** 2),
        )
        # Why: Steps between the semiconductor layers of the Liang stacks reflect up to
        # Why: 0.8%. At 2% a wave of relative amplitude 0.14 returns, which can change
        # Why: the radiated power by about 28%.
        if power > 0.02
    ]
    if sides:
        warnings.warn(
            "the stack reflects light radiated by the patterned layer: "
            f"{' and '.join(sides)}. reflections=False ignores this, so radiation "
            "losses are unreliable",
            stacklevel=stacklevel,
        )


@dataclass(frozen=True, slots=True, eq=False)
class _Profile:
    """Guided mode in one film, on the nodes of a double integral over z' < z."""

    film: int
    width: float
    t: np.ndarray
    single: np.ndarray
    double: np.ndarray

    @classmethod
    def build(cls, mode, layers, film, order):
        bottom = sum(layer.thickness for layer in layers[:film])
        width = layers[film].thickness
        nodes, weights = roots_legendre(order)
        t = (nodes + 1) / 2
        weights = weights / 2
        outer = mode.field(bottom + width * t)
        # Why: Integrate twice over z' < z to avoid the diagonal cusp in Eq. 26b.
        samples = mode.field(bottom + width * np.outer(t, t))
        double = width**2 * (weights * t * outer)[:, None] * weights * samples
        return cls(film, width, t, weights * width * outer, double)


def _green(stack, profiles, squares, reflections):
    """Overlaps of the outgoing Green function with the guided mode.

    squares holds the squared vertical wavenumber in each film without reflections,
    as in Liang's papers. Return the matrix between films, and the amplitude that a
    source in each film sends out of the top and the bottom.
    """
    size = len(profiles)
    overlaps = np.zeros((size, size), complex)
    rises, falls, above, below = np.zeros((4, size), complex)
    flipped = stack.flipped()
    for i, (p, square) in enumerate(zip(profiles, squares, strict=True)):
        medium = p.film + 1
        decay = -1j * (stack.q[medium] if reflections else np.sqrt(complex(square)))
        rises[i] = p.single @ np.exp(-decay * p.width * p.t)
        falls[i] = p.single @ np.exp(-decay * p.width * (1 - p.t))
        phase = np.exp(-decay * p.width)
        up, down = (stack.up[medium], stack.down[medium]) if reflections else (0, 0)
        # Why: Light that leaves one face returns and adds up over all round trips.
        trips = 1 / (1 - up * down * phase**2) / (2 * decay)
        distances = p.width * p.t[:, None] * (1 - p.t)
        overlaps[i, i] = np.sum(p.double * np.exp(-decay * distances)) / decay
        overlaps[i, i] += trips * (
            up * falls[i] ** 2
            + down * rises[i] ** 2
            + 2 * up * down * phase * rises[i] * falls[i]
        )
        above[i] = trips * (falls[i] + down * phase * rises[i])
        below[i] = trips * (rises[i] + up * phase * falls[i])
        if reflections:
            down_waves = flipped.travel(len(stack.q) - 1 - medium, below[i])
            # Why: Reciprocity gives the light that travels up between films.
            for j in range(i):
                fall, rise = down_waves[p.film - profiles[j].film - 1]
                overlaps[i, j] = overlaps[j, i] = fall * falls[j] + rise * rises[j]
            above[i] = stack.travel(medium, above[i])[-1][0]
            below[i] = down_waves[-1][0]
    return overlaps, above, below


def solve_coupling(
    structure: Structure,
    *,
    order: int = 16,
    cutoff: int | None = None,
    mode: int | None = None,
    reflections: bool = True,
    repeated: bool | None = None,
) -> Coupling:
    """Compute Bragg coupling for a square guide with patterned films.

    Light can scatter any number of times between all orders before it returns to
    the four guided waves or leaves. This decides the loss of modes that radiate
    weakly. repeated=False stops after one scattering, as in Liang's papers. Other
    guided waves, such as TM modes, are left out in both cases. Warn if a TM mode is
    close enough to a band edge to change its loss.

    Light that starts in one film can end in another. A hole that changes with
    depth is a stack of films, each with its own pattern.

    order sets Gauss-Legendre nodes per dimension for radiation and higher orders,
    and the number of polynomials per period of height for repeated scattering.
    cutoff bounds both indices of every wave. By default the results for 10, 5 and
    2 are extrapolated to infinity, which leaves an error of about 8% in the loss of
    the weakest mode of the Liang 2012 triangle and below 3% in the others. With
    repeated=False the sums up to 20 and 10 are extrapolated. An explicit cutoff
    gives the plain result, as in Liang's papers with a cutoff of 10. Zero disables
    higher orders and repeated scattering. Holes that fill less than about 0.2% of
    the cell need a larger cutoff.

    Radiation includes the light that surfaces, mirrors and other layers reflect
    back into the patterned films. reflections=False computes it as if a single film
    continued without end above and below, as in Liang's papers, and warns if the
    rest of the stack reflects more than 2% of the power on either side. waves and
    lower_waves then hold the field at the upper and lower face of the film. This
    model has one scattering only.

    mode selects a guided mode as in solve_bragg. Pass the same value to both.

    Repeated scattering is solved to a relative residual of 1e-9. Use
    solve_sensitivities for derivatives, because it solves more tightly than this.
    """
    return _couple(
        structure,
        _TOLERANCE,
        5,
        order=order,
        cutoff=cutoff,
        mode=mode,
        reflections=reflections,
        repeated=repeated,
    )


def _couple(
    structure,
    tolerance,
    stacklevel,
    *,
    order=16,
    cutoff=None,
    mode=None,
    reflections=True,
    repeated=None,
) -> Coupling:
    """Solve as solve_coupling, to a relative residual for repeated scattering."""
    if repeated is None:
        repeated = reflections
    elif repeated and not reflections:
        raise ValueError("repeated scattering requires reflections=True")
    extrapolate = cutoff is None
    if cutoff is None:
        cutoff = 10 if repeated else 20
    return _solve_coupling(
        structure,
        order,
        cutoff,
        extrapolate,
        mode,
        reflections,
        repeated,
        stacklevel,
        tolerance,
    )


def _solve_coupling(
    structure,
    order,
    cutoff,
    extrapolate,
    mode,
    reflections,
    repeated,
    stacklevel,
    tolerance=_TOLERANCE,
) -> Coupling:
    """Solve as solve_coupling, with or without extrapolation from any cutoff."""
    order = _integer(order, "quadrature order", 1)
    cutoff = _integer(cutoff, "cutoff", 0)
    films = [i for i, layer in enumerate(structure.layers) if layer.holes]
    if not films:
        raise ValueError("coupling requires a patterned layer")
    if not reflections and len(films) > 1:
        raise ValueError("reflections=False requires exactly one patterned layer")

    # Why: Every warning is raised from here, because stacklevel counts the calls.
    ref = _solve_bragg(structure, mode, stacklevel=stacklevel)
    problem = _Problem.build(structure, films, ref, order, reflections)
    if not reflections:
        _check_reflections(problem.vertical, films[0], stacklevel)
    coupling = _scatter_once(problem, cutoff, extrapolate)
    tm = _tm_modes(structure, ref, films, problem.coefficients, problem.beta)
    if repeated and cutoff and not problem.zero_contrast:
        coupling, matrix = _scatter_repeatedly(
            problem, coupling, cutoff, extrapolate, tolerance
        )
        _check_guidance(
            matrix, ref.effective_index, problem.exterior, problem.beta, stacklevel
        )
    _check_tm(coupling.total, tm, ref, stacklevel)
    return coupling


@dataclass(frozen=True, slots=True, eq=False)
class _Problem:
    """Patterned films and the guided mode that they couple.

    coefficients(m, n) gives the Fourier coefficient of the permittivity of every
    patterned film. vertical holds the waves that travel straight up and down.
    """

    structure: Structure
    exterior: Structure
    films: list[int]
    ref: BraggReference
    order: int
    reflections: bool
    coefficients: Callable[[int, int], np.ndarray]
    vertical: _Stack
    profiles: list[_Profile]

    @classmethod
    def build(cls, structure, films, ref, order, reflections):
        @cache
        def coefficients(m, n):
            return np.array([structure.epsilon_fourier(i, m, n) for i in films])

        exterior = _transparent(structure)
        vertical = _Stack.build(exterior, math.tau / (ref.omega / c))
        profiles = [_Profile.build(ref.mode, structure.layers, i, order) for i in films]
        return cls(
            structure,
            exterior,
            films,
            ref,
            order,
            reflections,
            coefficients,
            vertical,
            profiles,
        )

    @property
    def k(self) -> float:
        return self.ref.omega / c

    @property
    def beta(self) -> float:
        return math.tau / math.hypot(*self.structure.lattice.a1)

    @property
    def scale(self) -> float:
        """Factor from an overlap with the permittivity to a coupling."""
        return -(self.k**2) / (2 * self.beta)

    @property
    def average(self) -> np.ndarray:
        """Mean permittivity of each film."""
        return self.coefficients(0, 0).real

    @property
    def overlaps(self) -> np.ndarray:
        """Share of the guided mode in each film."""
        return np.array([self.ref.overlaps[i + 1] for i in self.films])

    @property
    def outward(self) -> np.ndarray:
        """Vertical wavenumbers of the light that leaves the top and the bottom."""
        if self.reflections:
            return self.vertical.q[[-1, 0]].real
        return np.full(2, self.k * math.sqrt(self.average[0]))

    @property
    def zero_contrast(self) -> bool:
        layers = self.structure.layers
        return all(
            hole.material.epsilon == layers[i].material.epsilon
            for i in self.films
            for hole in layers[i].holes
        )


def _scatter_once(problem: _Problem, cutoff: int, extrapolate: bool) -> Coupling:
    """Couple the guided waves through light that scatters once on the way."""
    beta, coefficients = problem.beta, problem.coefficients
    exterior = problem.exterior
    direct = np.zeros((4, 4), complex)
    for row, (m, n) in enumerate(BASIC):
        opposite = coefficients(2 * m, 2 * n)
        direct[row, row ^ 1] = problem.scale * (problem.overlaps @ opposite)
    radiation, waves, lower_waves = _radiate(problem)
    # Why: The Poynting flux q|E|^2 over the guided flux beta gives inverse metres.
    upward, downward = (
        _power(q / beta, emitted)
        for q, emitted in zip(problem.outward, (waves, lower_waves), strict=True)
    )
    orders = _higher_orders(problem, cutoff)
    return Coupling(
        direct,
        radiation,
        orders,
        waves,
        problem.k,
        beta,
        _tail(orders, cutoff) if extrapolate else None,
        problem.ref.absorption_loss / 2,
        upward,
        downward,
        lower_waves,
        cladding=max(m.epsilon.real for m in (exterior.lower, exterior.upper)) ** 0.5,
    )


def _radiate(problem: _Problem):
    """Return the coupling through vertical light, and what leaves above and below."""
    k, coefficients = problem.k, problem.coefficients
    green, above, below = _green(
        problem.vertical,
        problem.profiles,
        k**2 * problem.average,
        problem.reflections,
    )
    radiation = np.zeros((4, 4), complex)
    for start, (m, n) in enumerate(((1, 0), (0, 1))):
        out = np.array([coefficients(m, n), coefficients(-m, -n)])
        pair = slice(2 * start, 2 * start + 2)
        radiation[pair, pair] = problem.scale * k**2 * out @ green @ out[::-1].T

    # Reference: Liang 2012 thesis Eqs. 3.20a-3.20b, outgoing Green function.
    waves, lower_waves = np.zeros((2, 2, 4), complex)
    for amplitudes, emitted in ((above, waves), (below, lower_waves)):
        for row, pair, (m, n) in ((0, slice(2, 4), (0, 1)), (1, slice(0, 2), (1, 0))):
            sources = np.array([coefficients(-m, -n), coefficients(m, n)])
            emitted[row, pair] = k**2 * sources @ amplitudes
    return radiation, waves, lower_waves


def _higher_orders(problem: _Problem, cutoff: int) -> dict[tuple[int, int], np.ndarray]:
    """Return the coupling through each evanescent order up to the cutoff."""
    k, beta, average = problem.k, problem.beta, problem.average
    coefficients = problem.coefficients

    @cache
    def transverse(radius2):
        along = radius2 * beta**2
        if along <= k**2 * average.max():
            raise ValueError("higher orders must be evanescent in the patterned film")
        stack = _Stack.build(problem.exterior, math.tau / k, math.sqrt(along))
        squares = k**2 * average - along
        return k**2 * _green(stack, problem.profiles, squares, problem.reflections)[0]

    longitudinal = np.diag(-problem.overlaps / coefficients(0, 0))
    zero_contrast = problem.zero_contrast
    orders = {}
    for m, n in product(range(-cutoff, cutoff + 1), repeat=2):
        radius2 = m * m + n * n
        if radius2 <= 1:
            continue
        if zero_contrast:
            orders[m, n] = np.zeros((4, 4), complex)
            continue
        # Reference: Liang 2011 Eqs. 34–36, projected onto Ey, Ey, Ex, Ex.
        parallel = np.array([n, n, m, m])
        perpendicular = np.array([-m, -m, n, n])
        incoming = np.array([coefficients(m - x, n - y) for x, y in BASIC])
        outgoing = np.array([coefficients(x - m, y - n) for x, y in BASIC])
        orders[m, n] = (problem.scale / radius2) * (
            np.outer(parallel, parallel) * (outgoing @ longitudinal @ incoming.T)
            + np.outer(perpendicular, perpendicular)
            * (outgoing @ transverse(radius2) @ incoming.T)
        )
    return orders


def _scatter_repeatedly(
    problem: _Problem,
    coupling: Coupling,
    cutoff: int,
    extrapolate: bool,
    tolerance: float,
) -> tuple[Coupling, np.ndarray]:
    """Add light that scatters more than once to the coupling of a single scattering.

    Also return the solved matrix, which leaves out the average absorption.
    """
    scattering = _scattering(
        problem.structure, problem.exterior, problem.films, problem.ref, problem.order
    )
    cutoffs = [cutoff]
    if extrapolate:
        cutoffs += [n for n in (cutoff // 2, cutoff // 4) if n]
    weights = _weights(cutoffs)
    results = [scattering.solve(problem.coefficients, n, tolerance) for n in cutoffs]
    matrix, *radiated = (
        sum(w * part for w, part in zip(weights, parts, strict=True))
        for parts in zip(*results, strict=True)
    )
    fluxes = problem.outward / problem.beta
    # Why: The loss of a dark mode is the square of a small amplitude. Its own
    # Why: extrapolation can turn negative, so use the extrapolated amplitude.
    excess = np.array(
        [
            _power(q, radiated[side])
            - sum(
                w * _power(q, result[side + 1])
                for w, result in zip(weights, results, strict=True)
            )
            for side, q in enumerate(fluxes)
        ]
    )
    # Why: Reciprocity holds only for the part that wave reversal keeps.
    reverse = np.ix_([0, 1], [1, 0, 3, 2], [1, 0, 3, 2])
    kept = (excess + excess.transpose(0, 2, 1)[reverse]) / 2
    surplus = kept - excess
    matrix = matrix - 0.5j * kept.sum(axis=0)
    upward, downward = (
        _power(q, e) + extra
        for q, e, extra in zip(fluxes, radiated, surplus, strict=True)
    )
    result = replace(
        coupling,
        waves=np.asarray(radiated[0]),
        lower_waves=np.asarray(radiated[1]),
        upward=upward,
        downward=downward,
        repeated=matrix - coupling.direct - coupling.radiation - coupling.higher,
    )
    return result, matrix


def _tm_modes(structure, ref, films, coefficients, beta):
    """Return the Bragg wavenumber of each guided TM mode and its coupling.

    The coupling, in inverse metres, joins the TE mode to the TM waves at right angles
    to it. There the fields along the layers are parallel. Waves along one axis do not
    couple directly.
    """
    try:
        guide = _Guide.build(structure, lambda s: beta / math.sqrt(s), magnetic=True)
        matches = guide.matches()
    except ValueError:
        return []
    epsilon = np.array(structure._averages()).real
    nodes, weights = roots_legendre(48)
    found = []
    for match in matches:
        mode, shares = _normalize(match)
        overlaps = []
        for i in films:
            bottom = sum(layer.thickness for layer in structure.layers[:i])
            half = structure.layers[i].thickness / 2
            z = bottom + half * (nodes + 1)
            # Why: The electric field along the layers is H'/ε, up to a constant.
            slope = np.polynomial.Legendre.fit(z, mode.field(z), 32).deriv()(z)
            overlaps.append(half * weights @ (ref.mode.field(z) * slope))
        overlaps = np.array(overlaps) / epsilon[[i + 1 for i in films]]
        # Why: Equal guided power in both modes, with the share of ∫H² in each medium.
        scale = match.k / (2 * beta * math.sqrt(sum(shares / epsilon)))
        strength = max(abs(overlaps @ coefficients(1, n)) for n in (1, -1))
        found.append((match.k, scale * strength))
    return found


def _check_tm(matrix, modes, ref, stacklevel):
    """Warn if a guided TM mode is close enough to a band edge to mix with it."""
    k = ref.omega / c
    edges = sorted(np.linalg.eigvals(matrix).real)
    near = [
        label
        for label, edge in zip("ABCD", edges, strict=True)
        if any(
            abs((wavenumber - k) * ref.group_index - edge) < _TM_LIMIT * strength
            for wavenumber, strength in modes
        )
    ]
    if near:
        # Why: Without numbers, the message repeats in a sweep and Python shows it once.
        warnings.warn(
            f"a guided TM mode lies close enough to mix with band {', '.join(near)}. "
            "TM modes are left out, so the loss may be wrong. Check it with a full-wave "
            "solver, or move the TM mode away with another layer thickness",
            stacklevel=stacklevel,
        )


def _scattering(structure, exterior, films, ref, order):
    """Return the solver for light that the patterned films scatter repeatedly."""
    bottoms = [sum(layer.thickness for layer in structure.layers[:i]) for i in films]
    return _Scattering(
        structure,
        exterior,
        [i + 1 for i in films],
        ref.omega / c,
        math.tau / math.hypot(*structure.lattice.a1),
        lambda i, z: ref.mode.field(bottoms[i] + z),
        order,
    )


def _weights(cutoffs):
    """Return the weights that extrapolate results to an infinite cutoff."""
    # Why: The error is a power series in one over the cutoff. Sharp corners make its
    # Why: second term large enough to decide the loss of weakly radiating modes.
    powers = np.vander(1 / np.array(cutoffs, float), increasing=True)
    return np.linalg.inv(powers)[0]


def _power(flux, emitted):
    """Return the Hermitian matrix of the power in emitted waves."""
    return flux * emitted.conj().T @ emitted


def _check_guidance(matrix, index, structure, beta, stacklevel):
    """Warn if the coupling is too strong for a guide that is close to cutoff."""
    cladding = max(m.epsilon.real for m in (structure.lower, structure.upper)) ** 0.5
    room = beta * (1 - cladding / index)
    shift = abs(np.linalg.eigvals(matrix)).max()
    # Why: Repeated scattering diverges from a ratio of about 3. Real lasers have less
    # Why: than 1.
    if shift > 2 * room:
        warnings.warn(
            f"the holes shift the modes by {shift / room:.1f} times the distance of the "
            "guided mode to its cutoff, so all results are unreliable. Use smaller "
            "holes or a stronger guide",
            stacklevel=stacklevel,
        )


def _tail(orders, cutoff: int) -> np.ndarray:
    """Estimate the sum of the orders beyond the cutoff."""
    # Why: The field along G jumps at the hole boundary, so the sum converges as
    # Why: one over the cutoff. Then the rest equals the second half of the sum.
    return sum(
        (v for (m, n), v in orders.items() if max(abs(m), abs(n)) > cutoff // 2),
        np.zeros((4, 4), complex),
    )
