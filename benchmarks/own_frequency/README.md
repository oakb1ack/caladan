# Is it worth solving each mode at its own frequency?

Caladan computes the coupling at the Bragg frequency and leaves out guided TM waves. This study measures what changing either would gain and cost, for the decision in [#364](https://github.com/oakb1ack/caladan/issues/364).

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.own_frequency.run finite      # two minutes on four cores
python -m benchmarks.own_frequency.run thickness   # seven minutes, needs grcwa
```

## Own frequency: little gain for lasers

At threshold, gain cancels the loss and the frequency of a mode is real. So a cavity needs the matrix at that real frequency, and `solve_finite` can stay as it is. `shared` uses one matrix, at the frequency of the lasing mode. `own` repeats this for each of the four lowest modes.

| Device | Side (µm) | Loss (cm⁻¹), Bragg | shared | Margin (cm⁻¹), Bragg | shared | own |
|---|---:|---:|---:|---:|---:|---:|
| Liang 2012 ET, air | 70 | 160.3 | 160.9 | 12.98 | 12.63 | 11.94 |
| Liang 2012 CC, air | 70 | 63.0 | 63.8 | 87.6 | 85.2 | 86.0 |
| Double lattice, air | 300 | 14.79 | 14.77 | 18.48 | 18.45 | 18.46 |
| Triangle 180 nm, film 118 nm, index 3 | 150 | 35.2 | 35.4 | 3.41 | 3.44 | 3.40 |
| Triangle 195 nm, film 120 nm, index 3 | 150 | 43.7 | 43.8 | 6.18 | 6.13 | 6.12 |
| Triangle 195 nm, film 135 nm, index 3 | 125 | 53.7 | 54.0 | 6.85 | 6.78 | 6.76 |

- **The threshold loss changes by at most 1.4%** and the margin by at most 8%. The wavelength moves by at most 0.13 nm.
- **The cost is two to three times the run time for `shared`** and six to ten times for `own`, compared with one coupling and one cavity solve.
- **The error in passive Q overstates the problem.** For bright modes with air holes, Q rises from 188 to 206 with the coupling at the right frequency, and to 232 with its slope too ([frequency.csv](../rcwa/frequency.csv), circles). The slope is energy stored outside the four waves. It sets how fast a passive mode decays, but not the loss at a real frequency.

## TM waves: a large error where they cross a bright band

The film thickness moves a guided TM mode through the bright bands. Triangle 195 nm, index 3. Q of band C at Γ:

| Film (nm) | Caladan | Own frequency | With TM eliminated | RCWA | Caladan / RCWA |
|---:|---:|---:|---:|---:|---:|
| 85 | 2254 | 2247 | 3128 | 2918 | 0.77 |
| 95 | 1959 | 1954 | 3741 | 3094 | 0.63 |
| 105 | 1758 | 1755 | 1,390,000 | 3870 | **0.45** |
| 115 | 1625 | 1623 | 2090 | 2343 | 0.69 |
| 125 | 1543 | 1543 | 1818 | 1942 | 0.79 |
| 135 | 1504 | 1506 | 1685 | 1761 | 0.85 |
| 155 | 1541 | 1549 | 1647 | 1694 | 0.91 |
| 175 | 1745 | 1762 | 1835 | 1876 | 0.93 |

- **The surface loss of band C is up to 2.2 times too high,** in a low-contrast stack where Caladan otherwise agrees with RCWA. Its own frequency changes nothing.
- **Folding the TM waves into the four-wave matrix is no fix.** It helps far from the crossing and breaks down at it, where the TM mode is a fifth wave and not a correction. In the Liang ET cavity it lowers the threshold loss from 161 to 38 cm⁻¹, which no reference supports.
- **Band D is mostly spared.** Its Q is 15% too low at 85 nm, 6% at 95 nm and at most 3% beyond.
- The TM mode of the averaged stack, from Caladan's own guide solver, is a rough guide. It lies within 0.0003 in ωa/2πc of band C throughout. It crosses near 130 nm, while the largest error is near 105 nm, so its coupling shifts it.
- RCWA changes by at most 1.6% from 101 to 197 orders, with a fit error below 10⁻⁶.

## What this suggests

1. Keep the Bragg frequency. Offer a frequency argument in `solve_coupling` for the few cases that need it.
2. Warn when a guided TM mode lies close to a bright band. A limit of 0.0005 in ωa/2πc would cover this sweep, but it would also flag band D, which is mostly fine, and other stacks have not been tested.
3. Add the TM waves as waves of their own if such devices matter. That changes `solve_finite` from four waves to eight.

No full-wave solver has checked the finite cavities. Their table shows how much Caladan's result changes, not how right it is. The TM error matters for a laser only if its lasing mode or nearest rival takes much of its light from that band. [finite.csv](finite.csv) lists how far the TM mode is from the lasing mode, and [thickness.csv](thickness.csv) has every band and model.
