"""Periodic layer geometry and relative permittivity harmonics in SI units."""

from __future__ import annotations

import cmath
import math
from collections.abc import Iterable
from dataclasses import KW_ONLY, dataclass
from operator import index

from scipy.special import j1

Vector = tuple[float, float]


def _positive(value: float, name: str) -> None:
    if not math.isfinite(value) or value <= 0:
        raise ValueError(f"{name} must be positive and finite")


def _vector(vector: Vector) -> Vector:
    x, y = vector
    if not (math.isfinite(x) and math.isfinite(y)):
        raise ValueError("coordinates must be finite")
    return float(x), float(y)


@dataclass(frozen=True, slots=True)
class Material:
    """Named nonmagnetic material with a constant refractive index."""

    name: str
    n: complex

    def __post_init__(self) -> None:
        if not isinstance(self.name, str) or not self.name.strip():
            raise ValueError("material name must be a nonempty string")
        if not cmath.isfinite(self.n):
            raise ValueError("refractive index must be finite")
        object.__setattr__(self, "n", complex(self.n))

    @property
    def epsilon(self) -> complex:
        """Relative permittivity."""
        return self.n * self.n


@dataclass(frozen=True, slots=True)
class Lattice:
    """Two primitive in-plane lattice vectors in metres."""

    a1: Vector
    a2: Vector

    def __post_init__(self) -> None:
        object.__setattr__(self, "a1", _vector(self.a1))
        object.__setattr__(self, "a2", _vector(self.a2))
        _positive(self.area, "cell area")

    @classmethod
    def rectangular(cls, a: float, b: float) -> Lattice:
        """Create an axis-aligned rectangular lattice."""
        _positive(a, "x period")
        _positive(b, "y period")
        return cls((a, 0), (0, b))

    @classmethod
    def square(cls, period: float) -> Lattice:
        """Create an axis-aligned square lattice."""
        return cls.rectangular(period, period)

    @classmethod
    def triangular(cls, period: float) -> Lattice:
        """Create a triangular lattice with a 60-degree primitive angle."""
        _positive(period, "period")
        return cls((period, 0), (period / 2, period * math.sqrt(3) / 2))

    @property
    def _det(self) -> float:
        return self.a1[0] * self.a2[1] - self.a1[1] * self.a2[0]

    @property
    def area(self) -> float:
        """Unit cell area in square metres."""
        return abs(self._det)

    @property
    def b1(self) -> Vector:
        """First reciprocal lattice vector in radians per metre."""
        k = math.tau / self._det
        return k * self.a2[1], -k * self.a2[0]

    @property
    def b2(self) -> Vector:
        """Second reciprocal lattice vector in radians per metre."""
        k = math.tau / self._det
        return -k * self.a1[1], k * self.a1[0]

    def _shortest_period(self) -> float:
        # Gauss reduction finds the nearest copy even for a skew basis.
        u, v = sorted((self.a1, self.a2), key=lambda a: math.hypot(*a))
        while True:
            length = math.hypot(*u)
            if length == 0:
                raise ValueError("lattice is numerically degenerate")
            projection = (v[0] * (u[0] / length) + v[1] * (u[1] / length)) / length
            if not math.isfinite(projection):
                raise ValueError("lattice is numerically degenerate")
            q = round(projection)
            reduced = (v[0] - q * u[0], v[1] - q * u[1])
            if math.hypot(*reduced) >= length:
                return length
            u, v = reduced, u


@dataclass(frozen=True, slots=True)
class Circle:
    """Circular inclusion with Cartesian center and radius in metres."""

    radius: float
    material: Material
    center: Vector = (0.0, 0.0)

    def __post_init__(self) -> None:
        _positive(self.radius, "radius")
        if not isinstance(self.material, Material):
            raise TypeError("material must be a Material")
        object.__setattr__(self, "center", _vector(self.center))


@dataclass(frozen=True, slots=True)
class Layer:
    """Finite layer with optional pattern and gain-region designation."""

    material: Material
    thickness: float
    _: KW_ONLY
    pattern: Circle | None = None
    active: bool = False

    def __post_init__(self) -> None:
        _positive(self.thickness, "thickness")
        if not isinstance(self.material, Material):
            raise TypeError("material must be a Material")
        if self.pattern is not None and not isinstance(self.pattern, Circle):
            raise TypeError("pattern must be a Circle or None")
        if not isinstance(self.active, bool):
            raise TypeError("active must be a boolean")


@dataclass(frozen=True, slots=True, init=False)
class Structure:
    """Bottom-to-top stack sharing one in-plane lattice."""

    lattice: Lattice
    _layers: tuple[Layer, ...]

    def __init__(self, lattice: Lattice, layers: Iterable[Layer]) -> None:
        if not isinstance(lattice, Lattice):
            raise TypeError("lattice must be a Lattice")
        stack = tuple(layers)
        if not stack:
            raise ValueError("at least one layer is required")
        spacing = lattice._shortest_period()
        for layer in stack:
            if not isinstance(layer, Layer):
                raise TypeError("each layer must be a Layer")
            if layer.pattern is not None and 2 * layer.pattern.radius > spacing:
                raise ValueError("circle overlaps a periodic copy")
        object.__setattr__(self, "lattice", lattice)
        object.__setattr__(self, "_layers", stack)

    @property
    def layers(self) -> list[Layer]:
        """Return a copy of the layer list ordered from bottom to top."""
        return list(self._layers)

    def epsilon_fourier(self, layer: int, m: int, n: int) -> complex:
        """Average ε(r) exp(-i G·r) over one cell, with G = m b1 + n b2."""
        layer, m, n = index(layer), index(m), index(n)
        if not 0 <= layer < len(self._layers):
            raise IndexError("layer index out of range")
        film = self._layers[layer]
        background = film.material.epsilon
        value = background if m == n == 0 else 0j
        circle = film.pattern
        if circle is None:
            return value

        b1, b2 = self.lattice.b1, self.lattice.b2
        gx, gy = m * b1[0] + n * b2[0], m * b1[1] + n * b2[1]
        x = circle.radius * math.hypot(gx, gy)
        form = 1.0 if x == 0 else 2 * float(j1(x)) / x
        fill = math.pi * circle.radius**2 / self.lattice.area
        phase = -(gx * circle.center[0] + gy * circle.center[1])
        contrast = circle.material.epsilon - background
        return value + contrast * cmath.rect(fill * form, phase)
