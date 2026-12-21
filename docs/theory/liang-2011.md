# Infinite periodic PCSELs

[Liang et al., 2011, arXiv:1107.1772v1](https://arxiv.org/pdf/1107.1772) supplies the equation numbering and figures below. The [v0.1.0 milestone](https://github.com/oakb1ack/caladan/milestone/1) targets the paper's CWT predictions. Fourier inputs are available for all three hole shapes in Fig. 2(b).

## Reference device

Figure 1 and Table I describe a square lattice with period a = 295 nm, vertical air holes and a single guided TE mode near the second-order Γ point. Section III sets the air and host relative permittivities to 1 and 12.7449. Use the following layers in Caladan order, increasing z. Material inputs take the square root of each relative permittivity.

| Layer | Thickness | Relative permittivity |
|---|---:|---:|
| p-AlGaAs | semi-infinite | 11.0224 |
| GaAs | 0.2a | 12.7449 |
| Patterned GaAs | 0.4a | f + (1−f)12.7449 |
| Active | 0.3a | 12.8603 |
| n-AlGaAs | semi-infinite | 11.0224 |

Here f is the air area fraction. At f = 0.16 the patterned layer average is 10.865716. Use that average only for the vertical guide. Retain the patterned distribution for scattering. The [2012 structure](liang-2012.md) has different spacers, indices and active thickness, even at the same period and filling fraction.

## From the guide to the four modes

1. **Vertical problem** ([#6](https://github.com/oakb1ack/caladan/issues/6), [#7](https://github.com/oakb1ack/caladan/issues/7), [#8](https://github.com/oakb1ack/caladan/issues/8)). Solve Eq. 15 in the averaged guide with decaying tails. Vary frequency until the fundamental propagation constant equals β₀ = 2π/a. This determines the Bragg reference. Figure 5(a) shows the guided profile. Equations 20–22 distinguish the detuning, index-weighted modal gain and normalization integral.
2. **Harmonics** ([#9](https://github.com/oakb1ack/caladan/issues/9)). Equations 8–14 distinguish four basic waves, the radiating zero order and all remaining orders. Retain complex phases for the equilateral and right-isosceles holes in Fig. 2. See the [index conversion](conventions.md).
3. **Direct and radiation terms** ([#10](https://github.com/oakb1ack/caladan/issues/10)). In Eqs. 19 and 23 the ±2 harmonics couple counterpropagating waves, weighted by the patterned-layer overlap. Equations 24–27 and 38–39 describe scattering into the zero order and back. The outgoing Green function in Eq. 26b is an approximation. Retain the complex radiation amplitudes for later beam reconstruction.
4. **Higher orders** ([#11](https://github.com/oakb1ack/caladan/issues/11)). Orthogonal TE basic waves couple through intermediate orders. Equations 28–37 resolve their vertical response. Reusing the fundamental profile for every order loses the stronger confinement illustrated in Fig. 5(c). Truncate the intermediate indices in a square, |m|, |n| ≤ D. Differences with a basic index can require coefficients out to D + 1.
5. **Spectrum** ([#12](https://github.com/oakb1ack/caladan/issues/12)). Assemble Eq. 19 in the paper basis, keeping the three contributions inspectable. Solve the complex four-dimensional problem for δ + iα. Use Eq. 20 near Bragg to recover frequency. Label A through D by increasing frequency at the reference point. Track degenerate subspaces together.

## Reproduction contract

For [#13](https://github.com/oakb1ack/caladan/issues/13), save predictions, source points, uncertainties and signed differences in a machine-readable table. The following sampling plan is a Caladan choice.

- **Fig. 6**. For the right-isosceles hole at f = 0.16, compare D = 5, 10 and 15. The paper uses D = 10. Check radiation loss separately because frequency stabilizes earlier.
- **Figs. 7–9**. Compare modes A and B at f = 0.10, 0.16 and 0.22 for all three shapes. Plot frequency in units of c/a and power loss in inverse centimetres. Circular holes should give cancellation for A and B. Triangles break that cancellation. A circular-only benchmark cannot validate nonzero radiation.
- **Independent comparisons**. Separate the plotted CWT curves from the FDTD markers. Equation 40 estimates power loss from Q as β₀/Q. Figure 10 illustrates why a two-dimensional plane-wave frequency is a different reference. Record plot-reading uncertainty before evaluating agreement.

## Run the benchmark

From an installed checkout, run `python examples/liang_2011.py > liang.csv`.
The [saved run](liang-2011.csv) uses the stack above and the default quadrature.
Each row gives frequency ωa/(2πc), radiation constant 2α in cm⁻¹ (power
loss in m⁻¹ divided by 100), the corresponding CWT readings and signed
errors (Caladan minus reading). Use absolute errors near cancellation.

I read the filled blue A and red B symbols and connecting lines on pages
8–9 of the linked v1 PDF rendered at 1700 pixels high. Linear interpolation
between ticks gives about 0.000063 per pixel in Fig. 8 and 1.9 cm⁻¹ per
pixel in Fig. 7. Allowing roughly three pixels for marker centres, overlap
and rounding gives ±0.0002 and ±6 cm⁻¹. In Fig. 6 the corresponding bounds
are ±0.00006 and ±2.5 cm⁻¹. These are reading estimates, not solver tolerances.
Open symbols are independent 3D-FDTD results. Eq. 40 converts their Q to
β₀/Q, so they are excluded from the CWT comparison. Fig. 9 explains the
cancellation and supplies no extra data.

At D = 10 all 18 fill rows fall within those reading bounds. The largest
absolute errors are 0.000167 (CC B at 0.10) and 3.97 cm⁻¹ (ET B at 0.10).
Only CC cancels to numerical precision. A plotted zero for a triangle can
hide small positive loss.

The separate RIT cutoff sweep resolves a systematic discrepancy. Frequencies
exceed Fig. 6 by 0.000079–0.000104 at D = 5, 10 and 12, beyond its reading
bound. The cause is unresolved. Both frequencies increase by about 0.00012
from 5 to 10 and by less than 0.000047 from 10 to 15. Over the same steps
A loss rises from 110.19 to 120.98 to 124.69 cm⁻¹ and B falls from 10.29
to 7.91 to 7.23 cm⁻¹. Increasing D does not remove the frequency offset.
Fig. 6 ends at 12, so the D = 15 comparison fields are empty.
