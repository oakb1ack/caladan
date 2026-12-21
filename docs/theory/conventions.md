# Mathematical conventions and numerical validation

These conventions apply to the existing geometry interface and future solver contributions. The equations below use [Liang 2011](liang-2011.md) numbering.

## Units and signs

- Use metres, seconds, Hz and radians. Vacuum wavelength λ₀ gives k₀ = 2π/λ₀ and ω = 2πc/λ₀. Report normalized frequency as a/λ₀. Convert inverse centimetres to inverse metres by multiplying by 100.
- Layers run bottom to top along +z. Use Cartesian x and y in the plane. The primitive and reciprocal vectors satisfy aᵢ·bⱼ = 2πδᵢⱼ, including for a reversed basis.
- Fields use exp(−iωt). A forward plane wave exp(+ik₀nz) decays for Im(n) > 0. For the real-index reference guide, Liang's positive amplitude gain in Eq. 4 corresponds to Im(n) = −α̃/k₀ in Caladan. Keep the paper's eigenvalue convention explicit when reporting results. A passive outgoing wave must carry energy out of the guide.
- The public coefficient is the cell average of ε(r) exp(−iG·r), G = m b₁ + n b₂. For the same spatial permittivity, Eq. 12 uses **ξ(m,n) = epsilon_fourier(layer, −m, −n)**. Conjugating a coefficient works only for real permittivity. A translation by a/4 along x multiplies the public (1,0) coefficient by −i on an axis-aligned square lattice.
- Use the paper's ordered amplitudes (Rx, Sx, Ry, Sy) for Eq. 19. In Eq. 14 these multiply the (1,0), (−1,0), (0,1), (0,−1) terms of the negative-exponent expansion. The x pair carries Ey and the y pair carries Ex. Document any change of basis before comparing matrices.
- Report the paper's amplitude threshold α and radiation power loss αᵣ = 2α separately for the radiation-only periodic problem. The finite-cavity threshold includes lateral leakage. Always label αL as dimensionless.

## Vertical reference check

For a passive bound TE mode, solve Θ″ + (k₀² ε̄ − β²)Θ = 0 with continuous Θ and Θ′. Use P = ∫|Θ|² dz over all z including exterior tails. Normalize to P = 1 and choose a real positive peak for display. A layer overlap is its share of P. Equation 21 additionally weights material gain by index and k₀/β₀.

The following independent calculation uses the [2011 stack](liang-2011.md) at f = 0.16. It gives a Bragg reference for the averaged guide, before coupling splits the modes. These numbers are derived here, not read from a figure.

```python
from cmath import cos, sin, sqrt
from math import tau

from scipy.optimize import brentq


def mismatch(u):
    # u = a / wavelength, z measured in periods, beta*a fixed at 2*pi
    gamma = tau * sqrt(1 - 11.0224 * u**2)
    field, slope = 1, gamma
    for epsilon, width in [(12.7449, 0.2), (10.865716, 0.4), (12.8603, 0.3)]:
        q = tau * sqrt(epsilon * u**2 - 1)
        c, s = cos(q * width), sin(q * width)
        field, slope = c * field + s * slope / q, -q * s * field + c * slope
    return (slope + gamma * field).real


u = brentq(mismatch, 0.296, 0.298, xtol=1e-14)
print(u, 295e-9 / u, 1 / u)
```

Expect u ≈ 0.2969443003, λ₀ ≈ 993.4523 nm and effective index ≈ 3.367635. The interval isolates this example's root. Use a separate analytic slab test for the general solver.

## Evidence required for numerical changes

1. Record geometry, units, reference equation, precision, solver settings and a command to reproduce the result. Derive expectations independently of the function under test.
2. For scalar comparisons use |actual − reference| ≤ atol + rtol |reference|. Give atol in the observable's units. Set it from roundoff, discretization or reference resolution before inspecting the discrepancy. Near zero, report absolute error.
3. Report the eigenpair residual ‖Av − λv‖₂ / ((‖A‖₂ + |λ|) ‖v‖₂) for nonzero denominators. Compare fields after phase alignment and degenerate modes by subspace. A small residual alone cannot validate the physical model.
4. Refine one numerical control at a time on at least three levels. Record changes in frequency and loss separately. For finite cavities also report power imbalance relative to supplied power. Explain any plateau or failed check before claiming reproduction.

## Four-wave coupling

For [Liang 2011](https://arxiv.org/pdf/1107.1772), Eqs. 19, 23–27 and 38–39,
conjugate the paper's phasors to use exp(−iωt). This preserves the traveling
wave labels and changes their spatial exponents to positive. For real
permittivity, the converted ξ(g) is therefore the public coefficient ε(g).
The converted eigenvalue is δ − iα. A negative imaginary part indicates loss.

Write s = −k₀²/(2β₀). Within each polarization, the direct entry from −g to g
is s ε(2g) times the normalized patterned overlap. The radiation entry from h
to g is s k₀² ε(g) ε(−h) times the double integral of Θ(z) G(z,z′) Θ(z′)
over the patterned film. Eq. 26b approximates G by i exp(iq|z−z′|)/(2q)
with q = k₀√ε̄ in that film. This outgoing homogeneous-medium approximation
neglects interface reflections. Symmetry allows integration over one triangle
with twice the weight. Increase the Gauss–Legendre order for thick films.

Run `python -m unittest discover -s tests -p test_coupling.py` for a 300 nm
period, 200 nm thick index-2 slab in air with a radius-50 nm air hole.
The centered Rx diagonal in m⁻¹ at orders 4, 8 and 16 in double precision is
56025.111 − 16096.444i, 56046.366981 − 16128.755056i and
56046.366983 − 16128.755061i respectively. The analytic slab overlap and
cosine transform checks allow 10⁻¹⁰ relative error for Bragg root and field
roundoff. The cancellation tolerance of 10⁻¹⁰ m⁻¹ allows several rounding
units at this scale.

### Higher-order convergence

Following [Liang 2011](https://arxiv.org/pdf/1107.1772), Eqs. 29–37, retain
intermediate orders g = (m,n) with max(|m|,|n|) ≤ D and |g|² > 1. For basic
input h and output j, the two scattering factors are ε(g−h) and ε(j−g).
Their indices can reach D+1. The longitudinal response is the negative
patterned overlap divided by ε̄. The transverse response uses the double
integral above with kernel exp(−γ|z−z′|)/(2γ), multiplied by k₀², where
γ² = |g|²β₀² − q² must be positive. Project each response onto the basic
polarizations before summing. Only basic waves drive the intermediate orders.
At zero permittivity contrast every scattering term vanishes, so no
evanescent response is needed.

Run `python -m unittest discover -s tests -p test_higher.py`. The test uses
the 295 nm reference stack above with a right isosceles air hole of leg
√0.32 a (16% area), double precision and order 16. Independent adaptive
integration of the (1,1) response uses scaled heights z/a and absolute
tolerance 10⁻¹³. The entry comparisons allow 10⁻¹⁰ relative error for
integration and cancellation.

| D | Higher matrix Frobenius norm (m⁻¹) | Norm of change (m⁻¹) |
|---|---:|---:|
| 5 | 143817.09 | — |
| 10 | 161225.30 | 21560.00 |
| 15 | 167641.55 | 7661.87 |

The last step is 4.57% of the D=15 norm. Increasing quadrature order to 32
at D=15 changes the matrix by less than 10⁻⁸ m⁻¹. The shrinking differences
show cutoff sensitivity and do not bound the error at infinite D. These are
matrix comparisons only. Frequency and loss require the spectrum calculation.

### Periodic spectrum refinement

Use the same triangular hole and double precision as above. For Liang 2011
Eqs. 19–21, compare modes A–D in frequency order. Each change below is
the largest absolute change across the four modes for that observable.

| Cutoff D | Quadrature order | Change in ω (rad/s) | Change in power loss (m⁻¹) |
|---|---|---:|---:|
| 5 → 10 | 16 | 1.1344 × 10¹² | 1078.83 |
| 10 → 15 | 16 | 4.0524 × 10¹¹ | 371.37 |
| 15 | 4 → 8 | 9.7125 × 10⁸ | 0.5660 |
| 15 | 8 → 16 | 1.4676 × 10⁶ | 0.000971 |

Cutoff dominates the observed changes. Mode B power loss falls from
790.87 to 723.10 m⁻¹ (8.6%) between D=10 and 15 at order 16. Refine D
for the intended observable before relying on the default result.

Run this from the repository root with `PYTHONPATH=tests python`.

```python
import numpy as np
import caladan as cal
from test_higher import triangle

guide = triangle()
ref = cal.solve_bragg(guide)
for settings in [[(5, 16), (10, 16), (15, 16)], [(15, 4), (15, 8), (15, 16)]]:
    previous = None
    for cutoff, order in settings:
        terms = cal.solve_coupling(guide, cutoff=cutoff, order=order)
        modes = cal.solve_periodic(terms, ref, basis=("Rx", "Sx", "Ry", "Sy"))
        values = np.array([(m.omega, m.power_loss) for m in modes])
        if previous is not None:
            print(cutoff, order, np.max(abs(values - previous), axis=0), values[1, 1])
        previous = values
```
