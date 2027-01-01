# Changelog

## Unreleased

### Changed

- **Losses and frequencies change:** `solve_coupling` includes repeated scattering by default. Pass `repeated=False` for the results of 0.1.0. ([#177](https://github.com/oakb1ack/caladan/issues/177))
- `solve_coupling` extrapolates from cutoffs of 10, 5 and 2 by default.
- Default `solve_coupling` runs [2.7 times faster](benchmarks/cost/README.md) on the Liang triangle than before #397.
- `check_convergence` checks cutoffs of 5, 10 and 20 by default.
- Solvers raise `ValueError` if the structure, reference and coupling belong to different devices. Pass the structure used for the reference.

### Added

- Every argument and result of the public functions has a type hint.
- `solve_finite` includes the sideways spreading of light with `spreading=True`. ([#176](https://github.com/oakb1ack/caladan/issues/176))
- `solve_lasing` accepts `spreading=True` too, and then compares the lasing mode with modes that emit at an angle. ([#176](https://github.com/oakb1ack/caladan/issues/176))
- `solve_carriers` accepts a pair of diffusion coefficients along x and y. ([#263](https://github.com/oakb1ack/caladan/issues/263))
- `solve_carriers` accepts a separate `edge_velocity` for each side. ([#262](https://github.com/oakb1ack/caladan/issues/262))
- `FarField.overlap` and `FarField.gaussian` give the coupling of a beam into a Gaussian mode. ([#259](https://github.com/oakb1ack/caladan/issues/259))
- `FiniteMode.edge_losses` gives the net power loss through each edge. ([#250](https://github.com/oakb1ack/caladan/issues/250))
- `CarrierMap` splits `recombined` into `defect`, `radiative` and `auger`. ([#264](https://github.com/oakb1ack/caladan/issues/264))
- `FarField.power_fraction` accepts a tilted collection axis on either surface. ([#258](https://github.com/oakb1ack/caladan/issues/258))
- A [benchmark](benchmarks/finite_3d) compares small finite crystals with Meep in full 3D. The lasing mode agrees, but the gap to the next mode is too large. ([#194](https://github.com/oakb1ack/caladan/issues/194))
- `FarField.encircled_angle` finds the cone enclosing a given fraction of reference power. ([#257](https://github.com/oakb1ack/caladan/issues/257))
- `group_velocity` computes signed slopes in m/s along a path of wavevectors. ([#254](https://github.com/oakb1ack/caladan/issues/254))
- `band_curvature` estimates the curvature tensor of an isolated band at Γ. ([#253](https://github.com/oakb1ack/caladan/issues/253))
- `solve_stack` accepts an incidence `angle` and TE or TM `polarization`. ([#233](https://github.com/oakb1ack/caladan/issues/233))
- `save_results` stores light–current curves and gain media. ([#231](https://github.com/oakb1ack/caladan/issues/231))
- `solve_leaky_te` estimates substrate leakage of a lossless vertical guide. ([#75](https://github.com/oakb1ack/caladan/issues/75))
- `solve_far_field` includes refraction when given `structure`, and computes the lower beam with `surface="lower"`. ([#195](https://github.com/oakb1ack/caladan/issues/195)) ([#203](https://github.com/oakb1ack/caladan/issues/203))
- `FarField.sidelobe_suppression` compares peak intensities inside and outside a main-lobe mask in dB. ([#261](https://github.com/oakb1ack/caladan/issues/261))
- `solve_cell_field` computes Ex, Ey and Hz inside one cell. ([#102](https://github.com/oakb1ack/caladan/issues/102))
- `track_finite_modes` follows the modes of finite cavities through a design sweep. ([#202](https://github.com/oakb1ack/caladan/issues/202))
- `FarField.angular_moments` reports the angular centroid, covariance, principal widths and orientation. ([#260](https://github.com/oakb1ack/caladan/issues/260))
- `FarField.stokes` maps the polarization and collects light over a cone. ([#198](https://github.com/oakb1ack/caladan/issues/198))
- `write_gds` exports the holes of a finite cavity. ([#200](https://github.com/oakb1ack/caladan/issues/200))
- `Circle.outline` and `Ellipse.outline` take the number of points. ([#200](https://github.com/oakb1ack/caladan/issues/200))
- `Structure.diffraction_orders` lists propagating and grazing orders in each cladding. ([#255](https://github.com/oakb1ack/caladan/issues/255))
- `solve_bands` computes the four bands near Γ, and `solve_periodic` accepts a `wavevector`. ([#61](https://github.com/oakb1ack/caladan/issues/61))
- `save_results` and `load_results` store results with their structure and settings in one NPZ file. ([#68](https://github.com/oakb1ack/caladan/issues/68))
- `coupling_coefficients` reports κ1D, κ2D±, R, I, μ and θpc. ([#90](https://github.com/oakb1ack/caladan/issues/90))
- `solve_sensitivities` differentiates frequency, wavelength and power loss with a design parameter. ([#96](https://github.com/oakb1ack/caladan/issues/96))
- `Coupling.repeated` holds the contribution of repeated scattering.
- `solve_coupling` warns when large holes make repeated scattering diverge.
- `solve_coupling` warns when a guided TM mode is close enough to a band edge to change its loss. ([#364](https://github.com/oakb1ack/caladan/issues/364))

### Fixed

- `solve_operating_point` and `solve_mode_limit` no longer underestimate the carriers lost at the sides. ([#448](https://github.com/oakb1ack/caladan/issues/448))
- `solve_lasing` refines its default grid when a low-loss mode is too rough for it, and warns if `sections` is given.
- `solve_lasing` no longer fails for a mode that is resolved only on the finer grid.

## 0.1.0 - 2026-12-22

### Added

- Compare low-contrast cavity designs by wavelength, power loss, mode margin and beam width in `examples/design.py`.
- Reproduce the Cerjan et al. Fig. 1(c) radiative Q map with an optional Meep benchmark.
- License Caladan under MIT.
- Report the installed version in `caladan.__version__`, ship inline types and provide citation metadata.
- Compute polarization-resolved far fields and divergence of finite-cavity modes. `solve_coupling` also returns the emitted wave amplitudes.
- Reproduce Liu and Fan Figs. 7–8 transmission peaks with an optional S4 benchmark.
- Compare Γ-point resonance splitting with Fan and Joannopoulos Fig. 4 and Meep in a runnable benchmark.
- Compare finite thresholds, lateral escape and radiation across cavity sizes.
- Solve finite square cavities on a staggered grid with open edges.
- Reproduce Liang 2011 band-edge frequencies and radiation constants with a runnable CSV benchmark.
- Solve the infinite periodic four-wave spectrum from assembled or supplied coupling matrices.
- Include higher-order scattering in four-wave coupling with an adjustable square cutoff.
- Compute separate direct and radiative four-wave coupling matrices in inverse metres.
- Calculate complex Fourier coefficients for equilateral and right isosceles triangles and convert Liang harmonic indices.
- Compute the real refractive index of AlGaAs at 23 °C with `algaas_index`.
- Solve for the Bragg wavelength and group index with wavelength-dependent materials via `solve_dispersive_bragg`.
- Find the square-lattice Bragg frequency, effective index and layer overlaps of the fundamental TE mode.
- Solve for the fundamental bound TE propagation constant and normalized field at a fixed vacuum wavelength.
- Sample the averaged vertical permittivity profile with optional semi-infinite upper and lower claddings.
- Define periodic structures with named materials, a shared lattice and layers containing at most one circular inclusion per cell.
- Calculate reciprocal lattice vectors and complex Fourier coefficients of relative permittivity, including the phase from an off-center inclusion.
- `solve_stack` computes reflection, transmission and absorption of a layer stack at normal incidence. `solve_source` returns the field of a source plane inside it.
- `mode.field(z)` accepts arrays of heights.
- `solve_te_modes` returns every bound TE mode. `BraggReference.guided` lists their effective indices, and `solve_bragg` and `solve_coupling` warn when there is more than one.
- `Ellipse` and `Polygon` holes, with any rotation. `examples/traced_hole.py` turns the image of a rounded hole into a polygon.
- `PeriodicMode.parity` gives the symmetry of a mode, and `track_modes` follows each physical mode through a sweep when the labels A to D change places.
- `FiniteMode` splits its power loss into `edge_loss` and `surface_loss`, and gives the `surface_fraction`.
- `solve_lasing` finds the resolved modes with the lowest loss, the margin between them and the grid error, without a target.
- `FarField.radiant_intensity(power)` gives the beam in power per steradian and `FarField.power_fraction()` the share of the lost power it carries, so beams of different modes can be compared and added.
- `FarField.quality()` returns M² along x and y, `divergence(level)` measures widths at any level such as 1/e², and `power_fraction(half_angle)` gives the power within a cone.
- Layers and claddings accept weak absorption or gain, up to an averaged imaginary permittivity of 0.1. `BraggReference.absorption_loss` and `FiniteMode.absorption_loss` report it separately from edge and surface loss.
- `solve_threshold_gain` converts the loss of a cavity mode into the material gain that the active layers need. See `examples/threshold_gain.py`.
- `benchmarks/size_scaling` checks how edge and surface losses fall with cavity size against Zhang et al. (2026).
- A layer accepts a sequence of holes in each unit cell, such as a double lattice. `examples/double_lattice.py` shows how their separation weakens the feedback.
- `outline()` on every hole returns its boundary, and `examples/draw_structure.py` draws the layer stack, the guided mode and the unit cell.
- `Coupling.upward` and `Coupling.downward`, and `FiniteMode.upward_loss` and `FiniteMode.downward_loss`, separate the light that leaves through each surface.
- `benchmarks/rcwa` compares the radiation of a PCSEL near an air surface with RCWA.
- `solve_coupling` accepts several patterned layers, for stacked patterns and holes that change with depth.
- `solve_finite` and `solve_lasing` accept a complex `reflectivity` for the cavity edges, one for all or one per side.
- `solve_finite` and `solve_lasing` accept a pair of sides and of section counts for rectangular cavities. `FiniteMode` has `sides`, `scale` and `detuning`.
- `GainMedium` relates carrier density to gain, index change, free-carrier absorption and recombination. See `examples/carriers.py`.
- `benchmarks/wenzel_2025` compares the guided mode, both coupling matrices, threshold gain, current, efficiency and linewidth with Wenzel et al. (2025).
- `solve_light_current` gives output power against current for one mode with uniform carriers. See `examples/light_current.py`.
- `solve_linewidth` gives the intrinsic linewidth of a mode with its effective Henry factor, and `FiniteMode.petermann` the Petermann factor.
- `solve_finite` and `solve_lasing` accept maps of local `detuning` and `loss`, for electrodes smaller than the cavity and gradients. See `examples/electrode.py`.
- `solve_carriers` gives the carrier density for a map of the current, with diffusion, nonlinear recombination, stimulated emission and losses at the sides. `GainMedium.maps` turns it into the detuning and loss maps of `solve_lasing`.
- `check_convergence` varies quadrature order, cutoff and sections of a cavity one at a time and estimates the error that each leaves in wavelength, power loss and margin. Print the result for a table.
- `solve_operating_point` balances a lasing mode with the carriers that it depletes, and `solve_mode_limit` finds the current and power at which a second mode reaches threshold.
- `python -m benchmarks` reruns every benchmark that needs only Caladan and reports what changed against the recorded data.

### Changed

- `FarField.resolution` is a pair (x, y). For a square, use `resolution[0]`.
- Comparisons with published results now live in `benchmarks/`, one directory per paper. See `benchmarks/README.md` for how to run them.
- Caladan now uses Python, NumPy and SciPy. Contributors can install the project with `python -m pip install -e .` without building a Rust extension.
- `solve_far_field(mode, theta_x, theta_y)` takes the coupling from the mode, so a beam cannot mix two devices. Remove the first argument from existing calls. `FiniteMode` has a new `coupling` field.
- `solve_coupling` extrapolates higher orders to an infinite cutoff by default. Radiation losses of triangular holes change most: mode B of the Liang 2012 device rises from 1.69 to 2.90 /cm. Pass `cutoff=10` to get the previous results.
- `solve_coupling` includes the light that the other layers, surfaces and mirrors reflect. Far fields carry the power that leaves through the top. Pass `reflections=False` for the previous model, which Liang's papers use.
- Mode frequencies and the wavelength of `check_convergence` use the group index, as RCWA confirms for weak contrast. `BraggReference.group_index` reports it. Before, the distance of a mode from the Bragg frequency was 2 to 3% too large in a laser and about 23% in a slab in air.

### Fixed

- The higher orders of `solve_coupling` include the absorption or gain of the patterned layer in full. The loss of a dark mode was too low by about 6% of what an absorbing patterned layer takes.
- `order`, `cutoff`, `sections` and `count` accept NumPy integers.
- NumPy is declared as a direct dependency, with 1.21.2 as the oldest supported version.
- `FiniteMode` has `amplitude_loss` and `power_loss` in inverse metres. The README and `examples/far_field.py` now print the power loss, which is twice the amplitude loss they printed before.
- Every result can be pickled, so `multiprocessing` sweeps can return it. `Coupling`, `PeriodicMode`, `FiniteMode` and `FarField` compare by identity instead of raising.
- `solve_finite` keeps extra modes accurate when the target is an eigenvalue, and raises `RuntimeError` instead of returning a mode with a relative residual above 1e-9. Requests for several modes now find every member of a degenerate pair.
- `solve_coupling(reflections=False)` warns when a surface or mirror would reflect more than 2% of the radiation, which that model ignores.
- Repeated `solve_finite` calls return the same fields. The phase and the basis of degenerate modes follow a documented rule.
- `FiniteMode.resolved` tells whether the grid and the envelope equations describe a mode. Unresolved cell-to-cell modes can have the lowest threshold.
- `solve_bragg` and `solve_coupling` follow the mode that overlaps the active layers, so a thick contact layer no longer replaces the laser mode. Pass `mode` to choose another. They raise an error when the laser mode misses the patterned layer.
- `solve_finite` and `solve_lasing` no longer slow down about tenfold on machines with four or more cores, where the threads of NumPy and SciPy competed.
- `solve_finite` is two to three times faster when many modes lie at almost the same distance from the target. Other requests take as long as before.
- `solve_far_field` uses the exact transverse wavevector k·sin θ instead of k·tan θ and stays valid up to grazing angles. `FarField` has a new `z` component, which its intensity includes. The Liang 2012 beam widths change by about 0.01%.
- `FarField.divergence` raises an error when the angle steps are too coarse for the cavity, instead of returning a width that can be 2.5 times too large. `solve_far_field(mode)` chooses the angles from the cavity size and wavelength.
