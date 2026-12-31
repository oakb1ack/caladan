# Caladan

[![PyPI](https://img.shields.io/pypi/v/caladan)](https://pypi.org/project/caladan/) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25548283.svg)](https://doi.org/10.5281/zenodo.25548283)

Caladan is a Python library for modeling photonic crystal surface-emitting lasers (PCSELs) with coupled-wave theory. It takes a layered structure with a periodic hole pattern and computes the lasing modes, threshold and beam.

![Far fields of cavities with circular and triangular holes](docs/images/far_field.png)

*Far fields of two 70 µm cavities that differ only in hole shape, from [`examples/far_field.py`](examples/far_field.py).*

## Features

- Band edges, radiation loss and [near-Γ bands](examples/near_gamma_bands.py) of periodic structures
- Modes and threshold losses of square and rectangular cavities
- Far fields with polarization, refraction and beam quality
- Threshold gain, output power, linewidth and spatial hole burning
- Circular, elliptical, triangular and polygonal holes, with GDSII export

## Install

Caladan needs Python 3.10–3.14, NumPy and SciPy.

```sh
python -m pip install caladan
```

Caladan is in beta. Interfaces and numerical defaults may change before 1.0. The [changelog](CHANGELOG.md) lists each change.

## Example

Find the lasing mode of a 70 µm cavity with triangular air holes and its threshold power loss.

```python
import caladan as cal

a = 295e-9
gaas = cal.Material("GaAs", 3.52)
algaas = cal.Material("AlGaAs", 3.31)
hole = cal.EquilateralTriangle(0.4 * a, cal.Material("air", 1))
structure = cal.Structure(
    cal.Lattice.square(a),
    [cal.Layer(gaas, 80e-9), cal.Layer(gaas, 90e-9, pattern=hole)],
    lower=algaas,
    upper=algaas,
)

result = cal.solve_lasing(cal.solve_coupling(structure), length=70e-6)
print(f"threshold power loss {result.modes[0].power_loss / 100:.1f} /cm")
```

The [examples](examples/README.md) cover materials, design sweeps, beams and output power. They need a checkout of this repository. Docstrings give the inputs, units and assumptions of each function.

## Conventions

- Lengths are in metres. Layers run from bottom to top.
- Fields vary as exp(−iωt), so a positive imaginary index means loss.
- Coupled waves are ordered Rx, Sx, Ry, Sy.
- Finite-cavity eigenvalues are (δ − iα)L, where α is an amplitude loss. `mode.power_loss` is 2α, which is the value to compare with gain.

## Accuracy

Caladan is suited to low-contrast semiconductor PCSELs. For a typical laser, band-edge frequencies agree with rigorous coupled-wave analysis (RCWA) within 0.2%. The loss of strongly radiating modes is up to about 35% too high for air holes and at most 5% too high at a hole index of 2.5 to 3. See the [validity range](benchmarks/rcwa/README.md#validity-range).

**The model leaves out guided TM modes.** One close to the laser mode can change its loss by more than two times. `solve_coupling` [warns](benchmarks/own_frequency/README.md#when-caladan-warns) then. Check a final design with a full-wave solver.

**The margin to the next mode can be too large.** In crystals 20 and 30 periods wide, it is 1.6 to 8 times the margin in [Meep](benchmarks/finite_3d/README.md#results). The error in larger cavities is not known.

The [benchmarks](benchmarks/README.md) compare Caladan with published results, [RCWA bands near Γ](benchmarks/rcwa/README.md#bands-near-γ) and Meep, and record where they disagree.

## Citation

Cite Ali Muhsin Alfridawi, *Caladan: Coupled-wave modeling of photonic crystal surface-emitting lasers*, with the version you used. The DOI [10.5281/zenodo.25548283](https://doi.org/10.5281/zenodo.25548283) covers all versions. [CITATION.cff](CITATION.cff) holds the metadata.

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md). Caladan is available under the [MIT license](LICENSE).
