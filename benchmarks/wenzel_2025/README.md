# Wenzel et al. (2025): coupling matrices, thresholds and linewidth

Two devices of [IEEE JQE 61(1), 2025](https://arxiv.org/pdf/2402.11246), with triangular air holes and InGaP features in GaAs. The paper prints the layer table and both coupling matrices.

```sh
python -m benchmarks.wenzel_2025.run
python -m benchmarks.wenzel_2025.thresholds
python -m benchmarks.wenzel_2025.linewidth
python -m benchmarks.wenzel_2025.hole_burning
python -m benchmarks.wenzel_2025.surface_recombination
```

| | Air, paper | Caladan | InGaP, paper | Caladan |
|---|---:|---:|---:|---:|
| Effective index | 3.328 | 3.3281 | 3.374 | 3.3739 |
| Rx from Rx (/cm) | 776 − 206i | 761.4 − 206.1i | 50 − 14i | 49.1 − 14.4i |
| Rx from Sx (/cm) | −604 − 768i | −604.2 − 757.3i | −330 + 147i | −329.6 + 148.5i |
| Rx from Sy (/cm) | 286 + 47i | 287.6 + 46.2i | 27 + 9i | 26.9 + 9.3i |
| Threshold gain (/cm) | 22.3 | 22.4 | 27.1 | 27.6 |
| Margin (/cm) | 2.3 | 2.33 | 1.5 | 1.61 |
| Current (A) | 0.65 | 0.649 | 1.12 | 1.148 |
| Linewidth × power (kHz W) | 1.42 | 1.44 | 1.94 | 2.02 |

Thresholds and linewidths are for a side of 500 µm. The largest difference in a matrix entry is 1.8% and 0.5% of the largest entry. From 150 to 800 µm, threshold gain agrees within 2.1% and linewidth within 3.9%.

- The printed Rx and Ry blocks differ by up to 7 /cm for air, although symmetry requires them to be equal. This explains up to half of the largest difference. The rest is unexplained.
- The paper scatters light once, so the comparison uses `repeated=False`. The default raises the diagonal for air from 761 to 959 /cm.
- The paper's 20 × 20 grid is too coarse for the next InGaP mode and gives Caladan 1.56 /cm. The default grid gives 1.09 /cm for the printed matrix, or 1.56 /cm with its x/y blocks averaged.
- The paper's free-carrier losses are about 10% lower, because they lack the factor n_a/n_eff of its Eq. 70.
- The paper leaves out spatial hole burning, so [hole_burning.csv](hole_burning.csv) has no published reference. With a side of 800 µm, a second mode lases at 2.66 A (28 sections) or 2.57 A (42). [Absorbing sides](surface_recombination.csv) lower this by 0.07%, but sections miss over 90% of that loss ([#448](https://github.com/oakb1ack/caladan/issues/448)).

[results.csv](results.csv), [thresholds.csv](thresholds.csv) and [linewidth.csv](linewidth.csv) hold every compared quantity.
