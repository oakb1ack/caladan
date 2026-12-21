"""Relative permittivity harmonics for an illustrative square-lattice slab."""

import caladan as cal

gaas = cal.Material(name="GaAs", n=3.5)
air = cal.Material(name="Air", n=1.0)
hole = cal.Circle(radius=80e-9, material=air)
slab = cal.Layer(material=gaas, thickness=150e-9, pattern=hole)
structure = cal.Structure(lattice=cal.Lattice.square(period=295e-9), layers=[slab])

for m, n in [(0, 0), (1, 0), (1, 1)]:
    print((m, n), structure.epsilon_fourier(layer=0, m=m, n=n))
