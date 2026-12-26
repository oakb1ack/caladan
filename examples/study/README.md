# One design from specifications to mask

Choose a triangular-hole laser, test it against fabrication errors, check it with RCWA and export its mask. All outcomes are simulated.

```sh
python -m examples.study.report   # a second, replays the recorded data without a solver
```

`--plot study.png` draws the figure and needs Matplotlib. `--mask cavity.gds` exports the selected cavity. To compute everything again (about nine minutes with four processes):

```sh
pip install gdstk==1.0.3 autograd && pip install --no-deps grcwa==0.1.2
OPENBLAS_NUM_THREADS=1 python -m examples.study.run
```

![Margin and collected power of the candidates and of the selected design with deviations](study.svg)

## Result

The baseline is the 16% design of [design.py](../design.py) with a triangle side of 180 nm, a patterned film of 118 nm and a 150 µm cavity. The selected design has 195 nm, 135 nm and 125 µm.

| Requirement | Limit | Baseline | Selected | Range | Decision |
|---|---|---:|---:|---:|---|
| Wavelength (nm) | 998 to 1002 | 1001.50 | 1001.21 | 1001.01 to 1001.41 | pass |
| Power loss margin (cm⁻¹) | at least 4 | 3.41 | 6.90 | −0.2 to 14.0 | **uncertain** |
| Lost power collected within 2° above | at least 0.10 | 0.111 | 0.139 | 0.117 to 0.160 | pass |
| Triangle altitude and gap (nm) | at least 100 | 115 | 100 | 100 | pass |
| Devices that meet the first three | at least 90% | | 100% | 0 to 100% | **uncertain** |

The limits are illustrative and were set after a coarse scan of this device family.

- **Do not send this design out on the margin alone.** Caladan's Q of band C at Γ is 14% below RCWA (1504 against 1752). The margin is a small difference of two losses, so this could remove it.
- **A guided TM mode explains most of that.** It lies 0.0004 in ωa/2πc below band C, and Caladan leaves TM waves out. With them, the extended model of [frequency.py](../../benchmarks/rcwa/frequency.py) gives 1685. The other bands are within 7% and all frequencies within 0.02%.
- **The largest margin is not the best design.** The candidate with 8.5 cm⁻¹ lies at 1001.9 nm, and only 64% of its sampled devices stay within the limits.
- **The mask is not the problem.** At a database unit of 0.1 nm it changes the margin by 0.02 cm⁻¹, at 1 nm by 0.08 cm⁻¹.
- **The gap sits exactly at its limit.** A triangle 1 nm larger would miss it.

## Method

1. Solve 100 candidates. 7 meet the first four limits. The others miss the wavelength (37), margin (82) or collection (59), and some miss several.
2. Solve the three with the largest margin again with 44 sections, and with a plain cutoff of 20. Drop any whose lasing mode changes.
3. Sample 64 devices of each, with uniform deviations of ±3 nm in triangle side, ±4 nm in film thickness and ±2 nm in the active layer. Select the one with most passing devices, then the larger margin.
4. Score the selected design with 64 new devices. Follow its lasing mode from the baseline through five designs in between. No match was ambiguous.
5. Compare its four modes at Γ with RCWA, up to 293 orders.
6. Export it to GDSII, read a cell back with gdstk and solve the cavity again.

The range adds the changes from sections and cutoff, the grid error, the mask and the difference from RCWA. The latter counts the largest relative difference of any band, including the last change of RCWA itself, and applies it to the surface losses of both modes in opposite directions. This is cautious and not a confidence interval. The errors can move all devices together, so they enter the last row too.

[study.json](study.json) holds the inputs, the selection and the environment. The tables beside it hold every candidate, refinement, sampled device, resonance and mask.

## What stays open

- RCWA checks an infinite crystal. No 3D solver has checked the finite cavity, its edge loss or its margin ([#194](https://github.com/oakb1ack/caladan/issues/194)).
- Deviations are the same in every cell and their ranges are assumed. The pass share is not a manufacturing yield.
- Heat, gain and current are left out, so the numbers hold at threshold only.
