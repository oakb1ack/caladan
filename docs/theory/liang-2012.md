# Liang et al. (2012) — finite square-lattice PCSELs

Y. Liang, C. Peng, K. Sakai, S. Iwahashi and S. Noda, [Three-dimensional coupled-wave analysis for square-lattice photonic crystal surface emitting lasers with transverse-electric polarization: finite-size effects](https://doi.org/10.1364/OE.20.015945), *Optics Express* **20**, 15945–15961 (2012). [PubMed 22772283](https://pubmed.ncbi.nlm.nih.gov/22772283) confirms the citation. All section, equation, table and figure references below refer to the [full paper on ResearchGate](https://www.researchgate.net/publication/228443696_Three-dimensional_coupled-wave_analysis_for_square-lattice_photonic_crystal_surface_emitting_lasers_with_transverse-electric_polarization_finite-size_effects). The publisher PDF was inaccessible. The full-text extraction garbles some mathematical symbols, so check matrix entries and phase conventions against typeset equations before implementation. The refinement below uses Caladan.

## Why finite size changes the answer

For equilateral triangular holes (ET), the infinite calculation favors B over A (thresholds 0.82 and 12.35 cm⁻¹ respectively). At a side length of 70 µm, A wins. Light escaping laterally changes the relative losses of the two modes. For circular holes (CC), finite size also allows mode A to radiate. Its local field remains antisymmetric near the center, but cancellation becomes incomplete away from the center. A dark point on the beam axis can therefore coexist with appreciable off-axis emission (§§3.1–3.3, Figs. 3–5).

## Model and observables

- **Reduction** (§2, Fig. 1, Eq. 21 and Appendix A). Assume TE polarization, a single vertical guided mode in the averaged stack and slowly varying in-plane envelopes near the square-lattice band edge. Four basic waves travel along ±x and ±y. Their 4 × 4 coupling matrix incorporates direct Bragg scattering, radiation and higher spatial harmonics. The finite problem retains directional first derivatives of the envelopes. The four components at each position become a much larger eigenproblem after discretization.
- **Open edges** (Eqs. 21–22). On the square [0,L]² impose Rx(0,y) = Sx(L,y) = Ry(x,0) = Sy(x,L) = 0. Only incoming waves vanish. Setting every component to zero on every edge would suppress the outgoing flux. Use staggered finite differences and read detuning δL and threshold αL from the real and imaginary parts of (δ + iα)L.
- **Fields** (Eqs. 23–26, Figs. 2–3). Sum the four squared envelope magnitudes for the in-plane intensity map. For the beam, Fourier transform the complex radiating field over the aperture and retain both polarization components. Transforming the intensity map loses the phase information responsible for cancellation.
- **Power** (Eqs. 28–29). Check that stimulated power equals edge flux plus radiated power. Track both fractions as L changes. A low threshold alone does not establish efficient surface extraction.

## Reproduction targets

Use a = 295 nm, air area fraction f = 0.16 and L = 70 µm. Both designs use a square lattice. ET describes the hole shape. Table 1 gives the following stack in source order.

| Layer | Thickness (nm) | Index |
|---|---:|---:|
| n-AlGaAs | 1500 | 3.307 |
| GaAs spacer | 30 | 3.524 |
| Three quantum wells, effective active layer | 64 | 3.553 |
| GaAs spacer | 40 | 3.524 |
| AlGaAs | 40 | 3.279 |
| GaAs | 22 | 3.524 |
| Patterned GaAs | 118 | √(f + (1−f)3.524²) |
| GaAs | 20 | 3.524 |
| p-AlGaAs | 1500 | 3.307 |

**Available now.** With [Caladan’s conventions](../../README.md#geometry-and-conventions), convert lengths to metres and use an air disk of radius a√(f/π) in GaAs. The derived zero harmonic is 10.59160384. Use its square root for the averaged waveguide index. Keep the actual GaAs background for nonzero harmonics. A uniform averaged layer would erase the coupling.

**Comparison plan.** Start with the 14 sections reported in Fig. 2, then refine independently. Match modes by field symmetry and detuning across refinements. Compare dimensionless αL against Table 2 at its published precision.

| Hole | A | B | C | D |
|---|---:|---:|---:|---:|
| CC | 0.23 | 0.52 | 2.18 | 2.18 |
| ET | 0.43 | 0.57 | 2.08 | 2.01 |

Dividing the rounded B−A differences by 0.007 cm gives approximately 41 and 20 cm⁻¹ for CC and ET. Preserve the CC C/D degeneracy to numerical accuracy. Compare ET envelopes and central cell fields separately against Fig. 2(ii–iii).

For mode A, expect an azimuthally polarized ring for CC and a single, nearly y-polarized lobe for ET in the paper’s orientation. Fig. 3 compares calculations with measurements and reports roughly 1° divergence. Treat this as a scale check. Sweep L through the short (<100 µm) and long (>400 µm) examples in Fig. 5 and check the ET ordering reversal. These ranges depend on the stack and geometry.

## Scope for Caladan

The [current library](../../README.md) supports both geometries and the finite eigenproblem. Vector far fields remain separate work. Reconcile the paper’s positive gain parameter (§2) with Caladan’s positive imaginary index for attenuation before introducing complex materials. The active flag only labels a layer. Linear threshold ordering predicts onset under the model assumptions and cannot establish above-threshold stability, current threshold or absolute output power.

The [finite-cavity milestone](https://github.com/oakb1ack/caladan/milestone/2) tracks the [open-edge discretization](https://github.com/oakb1ack/caladan/issues/14), [threshold and power checks](https://github.com/oakb1ack/caladan/issues/15) and [vector beam reconstruction](https://github.com/oakb1ack/caladan/issues/16).

## Staggered solve

Run `OPENBLAS_NUM_THREADS=1 python examples/finite.py` for the Table 1
stack, with each outer cladding continued at the same index. The example
targets the nearest eigenvalue to the real periodic A detuning times L.

The full-text equations on pp. 15950–15951 give +i times the directional
derivatives (+∂x, −∂x, +∂y, −∂y) in Eq. 21 and the four inflows above
in Eq. 22. Conjugation to Caladan's time convention changes +i to −i and
the spectral parameter to (δ − iα)L. A sign check independent of the text
is that the imaginary part of the transport term integrated against the
field equals **minus** half the outgoing flux for zero inflow.

For N sections, each x component has shape (N, N+1) and each y component
(N+1, N), indexed [y, x]. In cell [j, i], Rx uses columns i and i+1 in
travel order, Sx reverses them, and Ry and Sy do the same with rows j and
j+1. Only downstream faces are unknown. The upstream shift U inserts zero
on incoming edges. With M = (I+U)/2 the cell average, the pencil is
A = L C M − i N (I−U), A v = λ M v. Here C acts locally on four components.
The relative residual is ‖Av−λMv‖/(‖Av‖+‖λMv‖). A separate dense assembly
on a 3×3 grid checks eigenvalues, face vectors and averages.

| N | CC δL | CC αL | CC residual | ET δL | ET αL | ET residual |
|---:|---:|---:|---:|---:|---:|---:|
|14|−6.630968|0.228264|5.4e−13|−4.576854|0.429661|1.0e−13|
|28|−6.628391|0.225906|2.5e−12|−4.574240|0.426323|3.2e−13|
|56|−6.627748|0.225322|2.3e−12|−4.573587|0.425495|4.3e−13|

Residuals vary with the iterative starting vector. The changes in both
thresholds shrink by about four on doubling N.
