# Changelog

## Unreleased

### Added

- Define periodic structures with named materials, a shared lattice and layers containing at most one circular inclusion per cell.
- Calculate reciprocal lattice vectors and complex Fourier coefficients of relative permittivity, including the phase from an off-center inclusion.

### Changed

- Caladan now uses Python and SciPy. Contributors can install the project with `python -m pip install -e .` without building a Rust extension.
