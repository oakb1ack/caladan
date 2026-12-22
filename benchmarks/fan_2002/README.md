# Fan and Joannopoulos (2002): slab resonances

The four lowest Γ-point resonances of a high-contrast slab in air (ε = 12, thickness 0.5a) as its holes grow, against Fig. 4 of [Phys. Rev. B 65, 235112](https://web.stanford.edu/group/fan/publication/Fan_PRB_65_235112_2002.pdf) and an independent Meep FDTD calculation.

![Figure readings, Meep and Caladan](figure.svg)

```sh
python -m benchmarks.fan_2002.run --output out
```

Add `--meep` to rerun the FDTD, which needs Meep.

- Both solvers give the figure's ordering of two singlets and a doublet.
- **Neither gives its absolute frequencies.** The figure is 1–2% high, even against the exact uniform slab. The paper's resolution is a likely cause but has not been tested.
- Caladan stays within 0.004 of Meep in ωa/(2πc) up to r/a = 0.15. At 0.2 the lower singlet is 0.0053 low.
- **Caladan's radiative Q is too low,** by 1.6 times at r/a = 0.05 and 3.4 times at 0.2 (60 against 206). It neglects reflections at the slab faces, which is the likely cause.

[results.csv](results.csv) holds both solvers at three refinements each. [digitized.csv](digitized.csv) holds the figure readings, good to ±0.0017.
