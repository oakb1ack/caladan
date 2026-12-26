# Cerjan, Hsu and Rechtsman (2019): bound states from the environment

Radiative Q of one band of a slab (ε = 7, thickness 0.5a, hole radius 0.22a) between columns (ε = 12), against Fig. 1(c) of [arXiv:1901.07126](https://arxiv.org/pdf/1901.07126). The calculation uses Meep only, because Caladan has no patterned claddings.

![Q map and line cuts](figure.svg)

```sh
python -m benchmarks.cerjan_2019.run --output out
```

Add `--meep --processes 8` to rerun Meep. This takes about three hours on 10 cores.

| Feature, in π/a | Figure | Meep |
|---|---|---|
| High-Q ridge at kx = 0.8 | ky = 0.78 | 0.79 ± 0.01 |
| Boundary between two channels and one | | within 0.02 |
| Q near (0, 0.2) | 1.6 × 10⁶ | 4.7 × 10³ |

- **The isolated bound state near (0, 0.2) does not appear.** It appears with columns of ε = 14, so it is sensitive to the geometry. The reason for the difference is unknown.
- High Q values are lower bounds, 5.6 × 10⁴ for most runs. The 10⁶ to 10⁷ of the figure cannot be checked.
- On kx = 0 above ky = 0.8 the map underestimates Q. Moving the absorber out by 1a raises it from about 10⁴ to a lower bound.
- The paper does not state the position of the columns. Half a period from the holes matches the channel cutoffs and the bound state at Γ.
- Three of 441 points overlap their neighbor by less than 0.9, so the band there may be misidentified.

[map.csv](map.csv) and [studies.csv](studies.csv) hold every mode, and `tracked` marks the followed band. [digitized.csv](digitized.csv) holds the figure readings.
