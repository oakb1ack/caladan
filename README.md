# Caladan

Caladan is a Python library for modeling periodic optical structures in photonic crystal surface-emitting lasers (PCSELs). This first version calculates relative permittivity Fourier coefficients. Finite-cavity coupled-wave theory, gain dynamics, threshold and beam calculations are planned.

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
- Use metres for all lengths. Construct a lattice with `Lattice.square(period)`, `Lattice.rectangular(a, b)`, `Lattice.triangular(period)` or two Cartesian vectors `Lattice(a1, a2)`.
- Each layer is uniform or has one circular inclusion per cell. As in [Meep](https://meep.readthedocs.io/en/latest/Python_User_Interface/), geometry carries its material and center. The center defaults to the origin. Periodic copies may touch but cannot overlap.
- Materials are nonmagnetic with constant real or complex index and relative permittivity ε = n². With time dependence exp(−iωt), positive imaginary index denotes attenuation. The optional `active=True` flag only labels a layer.
- `structure.epsilon_fourier(layer, m, n)` returns the cell average of ε(r) exp(−iG·r), where G = m b₁ + n b₂ and aᵢ·bⱼ = 2πδᵢⱼ. For a centered disk of radius R, the nonzero harmonics equal the permittivity contrast times the disk area fraction times 2J₁(|G|R)/(|G|R).

## Contributing

See the [contribution guide](CONTRIBUTING.md) for development setup, numerical validation and review expectations. The [glossary](GLOSSARY.md) defines the physical terms used here. The [changelog](CHANGELOG.md) tracks user-visible changes.
