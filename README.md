# Caladan

Caladan is a Python library for modeling periodic optical structures in photonic crystal surface-emitting lasers (PCSELs). It calculates relative permittivity Fourier coefficients, the fundamental bound TE mode, four-wave coupling, infinite periodic and finite square-cavity modes with their linear threshold losses, and polarization-resolved far fields. Gain dynamics are planned.

## Run the example

From the repository root, use Python 3.10–3.14 to install Caladan and its SciPy dependency in a virtual environment.

```sh
python -m venv .venv
source .venv/bin/activate
python -m pip install .
python examples/circular_hole.py
```

The [example](examples/circular_hole.py) prints the cell average and two higher harmonics for an illustrative GaAs slab with air holes. The average should be approximately 9.650808. Increase the hole radius to see how replacing GaAs with air lowers that value.

## Geometry and conventions

- A structure shares one in-plane lattice across all layers, following [Legume](https://legume.readthedocs.io/en/latest/generated/legume.PhotCryst.html) and [S4](https://web.stanford.edu/group/fan/S4/python_api.html). Layers are indexed from zero, bottom to top.
- Pass optional `lower` and `upper` materials to `Structure` for semi-infinite claddings. They have no layer indices. `structure.epsilon_at(z)` returns the in-plane average relative permittivity at height z in metres. The first finite layer starts at zero. Each interface belongs to the medium above it. Sampling an unspecified exterior raises `ValueError`.
- Use metres for all lengths. Construct a lattice with `Lattice.square(period)`, `Lattice.rectangular(a, b)`, `Lattice.triangular(period)` or two Cartesian vectors `Lattice(a1, a2)`.
- Each layer is uniform or has one circular or triangular inclusion per cell. As in [Meep](https://meep.readthedocs.io/en/latest/Python_User_Interface/), geometry carries its material and center. The center defaults to the origin. Periodic copies may touch but cannot overlap.
- Materials are nonmagnetic with constant real or complex index and relative permittivity ε = n². With time dependence exp(−iωt), positive imaginary index denotes attenuation. The optional `active=True` flag only labels a layer.
- `structure.epsilon_fourier(layer, m, n)` returns the cell average of ε(r) exp(−iG·r), where G = m b₁ + n b₂ and aᵢ·bⱼ = 2πδᵢⱼ. For a centered disk of radius R, the nonzero harmonics equal the permittivity contrast times the disk area fraction times 2J₁(|G|R)/(|G|R).

### Triangular holes and Liang indices

Following [Liang 2011, Fig. 2(b)](https://arxiv.org/pdf/1107.1772),
`EquilateralTriangle(side, material, center)` points toward +x with a
vertical left edge. `RightIsoscelesTriangle(side, material, center)` has
its right angle at the lower left and legs of length `side` along +x and
+y. Both use the centroid as `center`, defaulting to (0, 0) metres.
For area fraction f and cell area A, use side lengths √(4fA/√3) and
√(2fA), respectively.

```python
import math
import caladan as cal

a = 295e-9
air = cal.Material("air", 1)
hole = cal.RightIsoscelesTriangle(a * math.sqrt(2 * 0.16), air, (a / 4, 0))
film = cal.Layer(cal.Material("GaAs", 3.57), 0.4 * a, pattern=hole)
guide = cal.Structure(cal.Lattice.square(a), [film])
xi = guide.epsilon_fourier(0, *cal.liang_indices(1, 0))
```

Liang Eq. 12 uses the opposite exponential sign. `liang_indices(m, n)`
returns (−m, −n) in either direction, including for complex materials.

## Fundamental TE mode

`caladan.solve_te(structure, wavelength)` takes a vacuum wavelength in metres and returns a `TEMode`. Both claddings must be specified. The solver uses each layer’s cell average and requires real, positive relative permittivities. It ignores the active label and raises `ValueError` if no bound mode exists.

`mode.beta` is the positive propagation constant in rad/m. `mode.field(z)` returns the real, positive field at height z in metres, using the same origin as `epsilon_at`. The integral of its square over the full line is one, including both exponential tails. See [Liang et al. (2011), Eqs. 15 and 22](https://arxiv.org/pdf/1107.1772).

## Contributing

See the [contribution guide](CONTRIBUTING.md) for development setup, numerical validation and review expectations. The [glossary](GLOSSARY.md) defines the physical terms used here. The [changelog](CHANGELOG.md) tracks user-visible changes.

## Theory and validation

Start with the [mathematical conventions and reference calculation](docs/theory/conventions.md). The [periodic model](docs/theory/liang-2011.md) and [finite-cavity extension](docs/theory/liang-2012.md) describe the solvers and their published benchmarks. The [Fan and Joannopoulos comparison](docs/theory/fan-2002.md) checks them against an independent FDTD calculation in a high-contrast slab. The [Liu and Fan transmission peaks](docs/theory/liu-2012.md) add an S4 spectrum of the same slab.

### Bragg reference

Run `python examples/bragg.py` for the Liang 2011 Fig. 5(a) field profile at
filling fraction 0.16. For a square lattice of period a with lossless layers
and both claddings, `ref = cal.solve_bragg(structure)` finds the fundamental
TE mode at β = 2π/a. It returns `omega` in rad/s, `effective_index` (βc/ω),
and `residual` (recomputed β − 2π/a in rad/m). Sample the normalized field
with `ref.mode.field(z)` in metres.

`ref.overlaps` gives fractions of the integrated squared field in the lower
cladding, each layer in input order, and the upper cladding. A layer can
contribute to both `active_overlap` and `patterned_overlap`. These are
geometric fractions without gain weighting.

### Four-wave coupling

For a square Bragg guide with one patterned film, call
`terms = caladan.solve_coupling(structure, order=16)`. `terms.direct`, `terms.higher` and
`terms.radiation` are complex 4 × 4 arrays in m⁻¹. Rows receive waves from
columns in (Rx, Sx, Ry, Sy) order along the two lattice axes. The square cutoff
defaults to `cutoff=10`. Set it to zero to disable higher orders. Inspect an individual contribution with `terms.orders[1, 1]`. See the [phasor and quadrature notes](docs/theory/conventions.md#four-wave-coupling).

### Infinite periodic modes

```python
import caladan as cal

reference = cal.solve_bragg(structure)
terms = cal.solve_coupling(structure)
modes = cal.solve_periodic(terms, reference, basis=("Rx", "Sx", "Ry", "Sy"))
for mode in modes:
    print(mode.label, mode.omega, mode.detuning, mode.power_loss, mode.residual)
```

Use the same structure for both calculations. You can also pass a finite
complex 4 × 4 matrix in m⁻¹ in place of `terms`, with rows receiving waves
from columns in the stated basis. The solver uses Caladan's exp(−iωt)
convention. For [Liang 2011, Eqs. 19–21](https://arxiv.org/pdf/1107.1772),
the eigenvalue is δ − iα. Detuning δ, amplitude loss α and power loss 2α
are in m⁻¹. Negative loss denotes gain. Near Bragg, ω = ω₀ + cδ/n_eff
in rad/s. The modal loss does not include conversion to material gain.

A through D label increasing frequency at this reference. Within a degenerate
group compare the span of the unit-norm right eigenvectors (`amplitudes`).
The solver raises `ValueError` if NumPy reports numerical rank below four
for the eigenvector matrix. This can occur for defective or nearly defective
inputs even when each residual is small. The rank check cannot detect every
defective matrix. See the [spectrum refinement results](docs/theory/conventions.md#periodic-spectrum-refinement).
Individual phases and labels within the group are arbitrary. The dimensionless
[normalized residual](docs/theory/conventions.md#evidence-required-for-numerical-changes)
is zero for the zero matrix.

### Finite square cavity

```python
modes = cal.solve_finite(terms, 70e-6, sections=14, target=0, count=4)
for mode in modes:
    print(mode.value, mode.residual)
```

`solve_finite` returns the `count` modes nearest `target` on a square of the
given side length in metres, with no incoming waves at its edges. `target`
and `mode.value` are the dimensionless (δ − iα)L, so −Im(value) is the linear
threshold loss αL. Refine `sections` to check grid convergence. See the
[discretization and face indexing](docs/theory/liang-2012.md#staggered-solve).

### Far field

```python
import numpy as np

bands = cal.solve_periodic(terms, reference, basis=("Rx", "Sx", "Ry", "Sy"))
target = 70e-6 * (bands[0].detuning - 1j * bands[0].amplitude_loss)
(mode,) = cal.solve_finite(terms, 70e-6, sections=14, target=target)
theta = np.radians(np.linspace(-2, 2, 201))
beam = cal.solve_far_field(terms, mode, theta, theta)
print(beam.intensity.max(), np.degrees(beam.divergence()))
```

The target is the band edge of mode A, so the solver returns the cavity mode
nearest to it. `solve_far_field` needs `terms` from `solve_coupling` and uses
the side length stored in `mode.length`. `beam.x` and `beam.y` are the complex Ex and Ey amplitudes,
indexed [theta_y, theta_x], with a shared scale. `divergence()` returns the
full widths between the outermost half-maximum points of the two central
cuts. See the [conventions and checks](docs/theory/liang-2012.md#vector-far-fields).
