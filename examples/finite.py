"""Liang 2012 Table 1 stack and finite cavity refinement."""

import math

import caladan as cal


def structure(shape):
    """Return the 16% air CC or ET device with index-matched exterior media."""
    a = 295e-9
    air = cal.Material("air", 1)
    if shape == "CC":
        hole = cal.Circle(a * math.sqrt(0.16 / math.pi), air)
    elif shape == "ET":
        hole = cal.EquilateralTriangle(a * math.sqrt(0.64 / math.sqrt(3)), air)
    else:
        raise ValueError("expected CC or ET")
    clad = cal.Material("AlGaAs", 3.307)
    host = cal.Material("GaAs", 3.524)
    return cal.Structure(
        cal.Lattice.square(a),
        [
            cal.Layer(clad, 1500e-9),
            cal.Layer(host, 30e-9),
            cal.Layer(cal.Material("active", 3.553), 64e-9, active=True),
            cal.Layer(host, 40e-9),
            cal.Layer(cal.Material("AlGaAs barrier", 3.279), 40e-9),
            cal.Layer(host, 22e-9),
            cal.Layer(host, 118e-9, pattern=hole),
            cal.Layer(host, 20e-9),
            cal.Layer(clad, 1500e-9),
        ],
        lower=clad,
        upper=clad,
    )


if __name__ == "__main__":
    length = 70e-6
    for shape in ("CC", "ET"):
        guide = structure(shape)
        terms = cal.solve_coupling(guide)
        bands = cal.solve_periodic(
            terms, cal.solve_bragg(guide), basis=("Rx", "Sx", "Ry", "Sy")
        )
        for n in (14, 28, 56):
            (mode,) = cal.solve_finite(
                terms, length, sections=n, target=length * bands[0].detuning
            )
            print(shape, n, mode.value, mode.residual, flush=True)
