# Beam steering by a phase ramp

This compares `solve_far_field` with the analytic transform of a 100 × 70 µm aperture at 980 nm. The aperture has uniform power and a linear phase that points the beam at a chosen angle. Its field is along x. In direction cosines s, the reference intensity is (1 − s_y²) times the squared transform of the rectangle. A one-dimensional root gives each peak and width.

```sh
python -m benchmarks.beam_steering.run
python -m benchmarks beam_steering
```

Results through the upper surface with 256 cells per side and 32 angle steps per λ/L, from [results.csv](results.csv). All angles are in degrees, and errors are relative to the analytic beam.

| Target (x, y) | Peak error x | Peak error y | Width x | Width y |
|---|---:|---:|---:|---:|
| (2, 0) | −0.00003 | 0.00000 | 0.4978 | 0.7111 |
| (−2, 0) | 0.00003 | 0.00000 | 0.4978 | 0.7111 |
| (0, 2) | 0.00000 | −0.00003 | 0.4978 | 0.7111 |
| (3, −1.5) | −0.00005 | 0.00002 | 0.4983 | 0.7119 |
| (−8, 6) | 0.00012 | −0.00009 | 0.5049 | 0.7212 |

- A phase that rises along +x steers the beam to positive theta_x through both surfaces. Results for the lower surface are identical.
- The field is constant in each cell, which pulls the peak toward the normal. With N cells per side the relative shift is about 1/N², or 0.009° of 8° at 32 cells.
- Widths agree within 0.00005° in the table. Their error falls with the angle step, because the half-maximum crossings are interpolated.
- The phase must turn by much less than π per cell. At 32 cells and −8° it turns by 2.8 rad, and the transform of the cells puts a second beam with about 60% of the peak on the other side of the normal, outside the sampled window.
