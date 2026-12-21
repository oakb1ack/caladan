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
