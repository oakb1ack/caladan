# TE leakage into a high-index substrate

At a vacuum wavelength of 1 µm a 200 nm film of index 2 sits on an air gap above a substrate of index 2. The upper half-space is air. Run from the repository root.

```sh
python -m benchmarks.leakage.run
```

For a first estimate, use the bound guide with air replacing the substrate. Follow the same resonance as the gap narrows and check its field. The solver searches locally and can select a different pole for a distant guess.

```python
import math
import caladan as cal
from benchmarks.leakage.run import guide, AIR

device = guide(400e-9)
bound = cal.Structure(device.lattice, device.layers, lower=AIR, upper=AIR)
seed = cal.solve_te(bound, 1e-6).beta * 1e-6 / math.tau
mode = cal.solve_leaky_te(device, 1e-6, effective_index=seed)
print(mode.beta, mode.power_loss)
```

A round trip in the highest-index film multiplies an upward wave by the two stack reflection amplitudes and exp(2iqd), with transverse wavenumber q and film thickness d. Setting this product to one gives the outgoing pole. The upward wave starts at unit amplitude at the bottom of that film. With exp(iβx − iωt), power loss is 2 Im β in inverse metres. Very small imaginary parts near machine precision are unresolved.

## Independent check

[Results](results.csv) give Re β in rad/m and power loss in inverse metres. The finite difference calculation integrates E″ + (k²ε − β²)E = 0 on a uniform grid with outgoing and evanescent boundary slopes. It uses a 400 nm gap. The setting is cells per film for finite differences and gap in nm for the outgoing-wave solver.

At 20, 40, 80 and 160 cells the power loss is 7611.67, 7623.93, 7627.00 and 7627.76 against 7628.02. The error falls by about four per doubling, as expected for centered differences. Each additional 200 nm of air reduces leakage by a factor approaching 0.0474, consistent with the squared evanescent tail of the bound mode.
