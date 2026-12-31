"""Compare the same normal ray in the two surface analyzer frames.

With exp(−iωt), (Ex, Ey) = (1, i) gives a real field (cos ωt, sin ωt).
It turns from +x toward +y, so S3/S0 is +1 above. Below, the analyzer
uses −y and the same turn gives −1. In-phase components give a line.
"""

import numpy as np

import caladan as cal

normal = np.array([0.0])
x = np.array([[1.0 + 0j]]) / np.sqrt(2)
unknown = (np.nan, np.nan)

for surface, sign in (("upper", 1), ("lower", -1)):
    for label, phase, expected in (("circular", 1j, sign), ("linear", 1, 0)):
        ray = cal.FarField(
            theta_x=normal,
            theta_y=normal,
            x=x,
            y=phase * x,
            z=np.zeros_like(x),
            resolution=unknown,
            peak=np.nan,
            spread=unknown,
            covariance=unknown,
            surface=surface,
        )
        stokes = ray.stokes()
        circular = (stokes.s3 / stokes.s0).item()
        print(f"{surface} {label}: S3/S0 = {circular:+.2f}")
        assert np.isclose(circular, expected)
