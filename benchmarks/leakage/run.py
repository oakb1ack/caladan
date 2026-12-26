"""Independent TE finite differences with outgoing Robin conditions."""

import cmath
import math

from scipy.optimize import newton

import caladan as cal

AIR = cal.Material("air", 1)
CORE = cal.Material("core", 2)
WAVELENGTH = 1e-6


def guide(barrier):
    return cal.Structure(
        cal.Lattice.square(300e-9),
        [cal.Layer(AIR, barrier), cal.Layer(CORE, 200e-9)],
        lower=CORE,
        upper=AIR,
    )


def finite_difference(cells):
    """Return beta in rad/m for the 400 nm barrier, with cells per 200 nm."""
    h = 0.2 / cells
    k = math.tau

    def mismatch(beta):
        # Why: Cell-centered fields straddle each face. At an outer face,
        # Why: approximate E by their average and E' by their difference.
        bottom = -1j * cmath.sqrt(4 * k * k - beta**2)
        top = -cmath.sqrt(beta**2 - k * k)
        left, right = 1 - h * bottom / 2, 1 + h * bottom / 2
        for epsilon, count in ((1, 2 * cells), (4, cells)):
            diagonal = 2 + h * h * (beta**2 - k * k * epsilon)
            for _ in range(count):
                left, right = right, diagonal * right - left
        return (right - left) / h - top * (right + left) / 2

    # Why: SciPy 1.10 cannot choose its own second secant point for complex beta.
    seed = 1.57 * k + 0.004j
    return newton(mismatch, seed, x1=seed + 0.001, tol=1e-10) / WAVELENGTH


def main():
    print("method,setting,beta_real,power_loss")
    for cells in (20, 40, 80, 160):
        beta = finite_difference(cells)
        print(f"fd,{cells},{beta.real:.3f},{2 * beta.imag:.6g}")
    for nm in (400, 600, 800, 1000):
        mode = cal.solve_leaky_te(guide(nm * 1e-9), WAVELENGTH, effective_index=1.57)
        print(f"outgoing,{nm},{mode.beta.real:.3f},{mode.power_loss:.6g}")


if __name__ == "__main__":
    main()
