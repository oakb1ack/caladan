"""Translate a circular hole by a quarter period along +x.

The Fourier convention exp(−i G·r) gives a phase factor exp(−i m π/2).
The first x harmonic gains a factor of −i. The mean and y harmonic stay fixed.
"""

import cmath

import caladan as cal

a = 295e-9
gaas = cal.Material("GaAs", 3.5)
air = cal.Material("Air", 1.0)


def slab(x):
    hole = cal.Circle(70e-9, air, center=(x, 0))
    return cal.Structure(cal.Lattice.square(a), [cal.Layer(gaas, 150e-9, pattern=hole)])


before, after = slab(0), slab(a / 4)
print("(m, n)   centered             shifted by a/4")
for m, n in ((0, 0), (1, 0), (0, 1)):
    original = before.epsilon_fourier(0, m, n)
    shifted = after.epsilon_fourier(0, m, n)
    print(f"({m}, {n})   {original: .6f}   {shifted: .6f}")
    assert cmath.isclose(shifted / original, -1j if m == 1 else 1, abs_tol=1e-12)
