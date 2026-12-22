"""Refine mode A of the Liang 2012 cavities at 70 um. Write to stdout."""

import caladan as cal
from benchmarks.liang_2012.device import structure

if __name__ == "__main__":
    length = 70e-6
    for shape in ("CC", "ET"):
        guide = structure(shape)
        terms = cal.solve_coupling(guide)
        bands = cal.solve_periodic(terms, cal.solve_bragg(guide))
        for n in (14, 28, 56):
            (mode,) = cal.solve_finite(
                terms, length, sections=n, target=length * bands[0].detuning
            )
            print(shape, n, mode.value, mode.residual, flush=True)
