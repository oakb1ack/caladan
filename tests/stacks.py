"""Devices shared by the solver tests."""

import math

import caladan as cal

PERIOD = 295e-9


def liang_2011(hole=None):
    """Liang 2011 Table I stack. The default hole is a 16% air circle."""
    a = PERIOD
    host = cal.Material("GaAs", 3.57)
    clad = cal.Material("AlGaAs", 3.32)
    if hole is None:
        hole = cal.Circle(a * math.sqrt(0.16 / math.pi), cal.Material("air", 1))
    return cal.Structure(
        cal.Lattice.square(a),
        [
            cal.Layer(host, 0.2 * a),
            cal.Layer(host, 0.4 * a, pattern=hole),
            cal.Layer(cal.Material("active", math.sqrt(12.8603)), 0.3 * a, active=True),
        ],
        lower=clad,
        upper=clad,
    )
