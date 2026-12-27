# One design from specifications to mask

Choose a triangular-hole laser, test it against fabrication errors, check it with RCWA and export its mask. All results are simulated, and the limits are illustrative.

```sh
python -m examples.study.report   # a second, reads the recorded data
```

`--plot study.png` draws the figure and `--mask cavity.gds` exports the cavity. To compute everything again, in about nine minutes with four processes:

```sh
pip install gdstk==1.0.3 autograd && pip install --no-deps grcwa==0.1.2
OPENBLAS_NUM_THREADS=1 python -m examples.study.run
```

![Margin and collected power of the candidates and of the selected design with deviations](study.svg)

The baseline has a triangle side of 180 nm, a patterned film of 118 nm and a 150 µm cavity. The selected design has 195 nm, 135 nm and 125 µm.

| Requirement | Limit | Baseline | Selected | Range | Decision |
|---|---|---:|---:|---:|---|
| Wavelength (nm) | 998 to 1002 | 1001.50 | 1001.21 | 1001.01 to 1001.41 | pass |
| Power loss margin (cm⁻¹) | at least 4 | 3.41 | 6.90 | −0.2 to 14.0 | uncertain |
| Lost power collected within 2° above | at least 0.10 | 0.111 | 0.139 | 0.117 to 0.160 | pass |
| Triangle altitude and gap (nm) | at least 100 | 115 | 100 | 100 | pass |
| Devices that meet the first three | at least 90% | | 100% | 0 to 100% | uncertain |

- **The margin is not established.** Caladan's Q of band C at Γ is 14% below RCWA, 1504 against 1752. A guided TM mode close to the band explains most of this.
- The candidate with the largest margin, 8.5 cm⁻¹, is not the best design. Only 64% of its sampled devices stay within the limits.
- The mask changes the margin by 0.02 cm⁻¹ at a database unit of 0.1 nm.
- No 3D solver has checked the finite cavity ([#194](https://github.com/oakb1ack/caladan/issues/194)). The numbers hold at threshold, without heat, gain or current.
- Deviations are the same in every cell and their ranges are assumed. The share of passing devices is not a manufacturing yield.

[study.json](study.json) holds the inputs, the selection and the environment. [run.py](run.py) describes the method.
