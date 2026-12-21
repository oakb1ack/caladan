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

The [current library](../../README.md) supports both geometries, the finite eigenproblem and [vector far fields](#vector-far-fields). Reconcile the paper’s positive gain parameter (§2) with Caladan’s positive imaginary index for attenuation before introducing complex materials. The active flag only labels a layer. Linear threshold ordering predicts onset under the model assumptions and cannot establish above-threshold stability, current threshold or absolute output power.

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

## Thresholds and power

Run `OPENBLAS_NUM_THREADS=1 python examples/thresholds.py > thresholds.csv`.
At 70 μm the initial templates repeat each periodic four-wave vector over
the aperture. Projection onto these templates favors a coherent envelope
with the corresponding component symmetry. For circular C/D use the two
largest projections onto their joint orthonormal subspace. Individual
vectors can rotate within that pair. Search three eigenpairs near each
complex periodic A/B value times L. For C/D search six near that value
plus 0.88 − 0.12i, an empirical shift for this device to reach the leaky
branches above the cluster of transverse modes. The shift only selects
candidates. Report the unmodified eigenvalues.

| Hole | N | A | B | C | D |
|---|---:|---:|---:|---:|---:|
| CC | 14 | 0.2283 | 0.5209 | 2.2219 | 2.2219 |
| CC | 28 | 0.2259 | 0.5166 | 2.2185 | 2.2185 |
| CC | 56 | 0.2253 | 0.5156 | 2.2177 | 2.2177 |
| ET | 14 | 0.4297 | 0.5649 | 1.9820 | 2.0523 |
| ET | 28 | 0.4263 | 0.5605 | 1.9791 | 2.0482 |
| ET | 56 | 0.4255 | 0.5594 | 1.9784 | 2.0472 |

| Hole | N | δL: A | B | C | D |
|---|---:|---:|---:|---:|---:|
| CC | 14 | −6.6310 | −0.5184 | 9.4769 | 9.4769 |
| CC | 28 | −6.6284 | −0.5164 | 9.4727 | 9.4727 |
| CC | 56 | −6.6277 | −0.5159 | 9.4716 | 9.4716 |
| ET | 14 | −4.5769 | −0.0517 | 8.1248 | 9.2289 |
| ET | 28 | −4.5742 | −0.0498 | 8.1209 | 9.2248 |
| ET | 56 | −4.5736 | −0.0494 | 8.1199 | 9.2238 |

For all 70 μm modes and both sweep lengths, the changes in δL and αL shrink
with each doubling of N. From 14 to 56 sections αL changes by less than
0.01, one unit in the last digit of Table 2.

The CSV gives αL minus Table 2. At 14 sections, the grid the paper reports,
A/B agree within 0.01. On finer grids ET B moves to 0.011 below the table.

**C/D are not reproduced.** At 14 sections CC C/D both differ by +0.042, ET C
by −0.098 and ET D by +0.042. At 56 sections the differences are +0.038,
−0.102 and +0.037. The regression checks that they stay larger than 0.01.

The ET C/D ordering also differs from Table 2. Exchanging the two labels
would leave differences of about −0.03 for both, so a labeling or convention
difference is possible. Here C is the lower-frequency branch, following the
[2011 paper's](https://arxiv.org/pdf/1107.1772) ascending-frequency labels.
The 2012 paper's own definition has not been checked because its text was
not accessible. ET C also has the weakest template overlap (0.62).

For the Fig. 5 sweep, match A and B at 150 and 500 μm by largest absolute
normalized complex overlap with the preceding field on the same fractional
grid. Overlaps exceed 0.97. At N = 28 the ET A/B thresholds change from
0.4263/0.5605 to 0.3099/0.2366 and then 0.6598/0.0930. The reversal occurs
between the first two samples on all three grids.

For Eqs. 28–29 let F contain all cell averages, E = Σ|F|² and S be the
sum of squared outgoing face amplitudes. Dividing the power terms by
twice the integrated intensity and multiplying by L gives lateral loss
NS/(2E) and radiation loss −L Im⟨F,C_rad F⟩/E. The CSV balance subtracts
both from αL before rounding. Its magnitude was below 10⁻¹² on all grids.
For ET A at 70 μm, the two contributions change from 0.2450 and 0.1846
at N = 14 to 0.2413 and 0.1842 at N = 56. At 500 μm they are 0.0061 and
0.6537 on the finest grid. The small balance measures discrete conservation, not grid accuracy.

## Vector far fields

Run `OPENBLAS_NUM_THREADS=1 python examples/beam.py` for mode A of both
shapes at 70 μm. `python examples/beam.py CC` or `ET` writes the two
normalized component intensities on a ±2° grid.

### Model

The publisher PDF was inaccessible. These equations follow Y. Liang's
[dissertation](https://repository.kulib.kyoto-u.ac.jp/server/api/core/bitstreams/afc11b0d-8eba-4c24-ab85-b616c19b5d45/content)
(Kyoto University, 2013), Eqs. 3.20a–3.20b and 4.24–4.26 and Fig. 4.3,
which restate this work. Conjugated to exp(−iωt), the emitted field at the
upper face d of the patterned film is

- Ex = k₀² I (ε(0,−1) Ry + ε(0,1) Sy)
- Ey = k₀² I (ε(−1,0) Rx + ε(1,0) Sx)

with I = ∫ i exp(iq(d−z))/(2q) Θ(z) dz over the patterned film, q = k₀√ε̄
and ε(m,n) the public Fourier coefficient. `solve_coupling` stores this map
as `waves`. Each component is then transformed over the aperture,
F(θx,θy) = (cos θx + cos θy − 1) ∫∫ E(x,y) exp[−ik₀(x tan θx + y tan θy)] dx dy,
using the exact integral over every cell of the finite solution. The
intensity |Fx|² + |Fy|² and both components share one scale that makes its
largest sampled value one.

The formula keeps k₀ tan θ as published. A plane wave at projected angles
has a smaller in-plane wavenumber, by a relative amount of about θ²/2, or
0.02% at 1°. The angles describe propagation in the medium of the outer
cladding model and no interface refraction or reflection is applied.

### Checks

- In the outgoing approximation the loss in the radiation matrix equals the
  emitted power, −Im(v†C_rad v) = (q/β₀)|`waves` v|². The test checks this
  to 10⁻⁹ on an off-center triangle, and the amplitudes against adaptive
  quadrature to 10⁻¹⁰.
- A uniform aperture reproduces the sinc² half width to 2 × 10⁻⁴.
- CC mode A has an on-axis intensity below 10⁻¹⁰ of its ring maximum and
  more than 90% of its power in the azimuthal component.
- ET mode A is a single lobe, y-polarized on the θy = 0 cut, peaking at
  θx ≈ −0.3°. The on-axis intensity is 0.785 of the peak. A weaker pair of
  x-polarized lobes above and below leaves 74.6% of the sampled power in
  the y component.

Both patterns agree by eye with Fig. 4.3, including the two x-polarized
lobes of ET. The figure was not digitized.

### Divergence and refinement

Divergence here is the full width between the outermost half-maximum points
of the total intensity on the θy = 0 and θx = 0 cuts, relative to the
largest intensity on the whole grid. For a ring this is its outer diameter.
The paper reports roughly 1° and does not state a definition. The CC ring
peaks are 1.12° apart. A second-moment width is unsuitable because the
abrupt aperture edges give tails for which it grows with the window.

| N | Samples per axis | CC width | ET θx width | ET θy width |
|---:|---:|---:|---:|---:|
| 14 | 401 | 1.70013° | 1.19237° | 1.25261° |
| 28 | 401 | 1.69995° | 1.20372° | 1.25718° |
| 56 | 101 | 1.70024° | 1.20713° | 1.25834° |
| 56 | 201 | 1.70009° | 1.20663° | 1.25833° |
| 56 | 401 | 1.69991° | 1.20645° | 1.25833° |

Changes with N shrink on each doubling. Angle refinement changes widths by
less than 0.1%, limited by linear interpolation of the crossings.
