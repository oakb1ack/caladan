"""Compare the dispersive group index of a three-layer guide with its slab equation.

The reference solves the TE phase condition and differentiates it by hand. It shares no
code with Caladan.
"""

import csv
import math
import sys

from scipy.constants import c
from scipy.optimize import brentq

import caladan as cal

PERIOD = 295e-9
THICKNESS = 600e-9
BOUNDS = (930e-9, 1040e-9)
# Why: Smooth one-pole laws ε = A + B λ²/(λ² - C²), with C in µm, resemble AlGaAs.
LAWS = {"lower": (3.0, 7.0, 0.36), "core": (3.5, 7.5, 0.41), "upper": (2.5, 6.0, 0.30)}
STEPS = (1e-2, 5e-3, 2.5e-3, 1e-3, 1e-4)
FIELDS = (
    *("indices", "mode", "method", "step", "wavelength_nm"),
    *("phase_index", "group_index", "phase_error", "group_error"),
)


def permittivity(name, wavelength):
    """Return ε and its slope k dε/dk of one material."""
    a, b, pole = LAWS[name]
    square = (wavelength * 1e6) ** 2
    epsilon = a + b * square / (square - pole**2)
    return epsilon, 2 * b * pole**2 * square / (square - pole**2) ** 2


def materials(wavelength, frozen):
    """Return ε and k dε/dk of each layer. frozen fixes ε at that wavelength."""
    values = {name: permittivity(name, frozen or wavelength) for name in LAWS}
    return {n: (eps, 0.0 if frozen else slope) for n, (eps, slope) in values.items()}


def phase(index, wavelength, mode, frozen=None):
    """Return the round-trip phase condition, zero for a guided mode."""
    eps = {n: value for n, (value, _) in materials(wavelength, frozen).items()}
    q = math.sqrt(eps["core"] - index**2)
    decay = sum(math.atan(math.sqrt(index**2 - eps[n]) / q) for n in ("lower", "upper"))
    return math.tau / wavelength * THICKNESS * q - decay - mode * math.pi


def phase_index(wavelength, mode, frozen=None):
    """Return the effective index at one wavelength."""
    eps = {n: value for n, (value, _) in materials(wavelength, frozen).items()}
    low, high = math.sqrt(eps["lower"]), math.sqrt(eps["core"])
    return brentq(
        lambda n: phase(n, wavelength, mode, frozen),
        low * (1 + 1e-12),
        high * (1 - 1e-12),
        xtol=1e-15,
    )


def bragg_wavelength(mode):
    """Return the wavelength at which the effective index equals λ/a."""
    return brentq(
        lambda w: phase_index(w, mode) - w / PERIOD, *BOUNDS, xtol=1e-22, rtol=1e-15
    )


def implicit_group_index(wavelength, mode, frozen=None):
    """Return dβ/dk from the partial derivatives of the phase condition."""
    values = materials(wavelength, frozen)
    n = phase_index(wavelength, mode, frozen)
    core, core_slope = values["core"]
    # Reference: With q² = ε - n² and p² = n² - ε', d atan(p/q) equals
    # Reference: (q dp - p dq) / (q² + p²), where q² + p² = ε - ε'.
    q = math.sqrt(core - n**2)
    path = math.tau / wavelength * THICKNESS
    by_index, by_k = -path * n / q, path * (q + core_slope / (2 * q))
    for name in ("lower", "upper"):
        clad, slope = values[name]
        p = math.sqrt(n**2 - clad)
        by_index -= (q * n / p + p * n / q) / (core - clad)
        by_k += (q * slope / (2 * p) + p * core_slope / (2 * q)) / (core - clad)
    return n - by_k / by_index


def difference_group_index(wavelength, mode, step, frozen=None):
    """Return dβ/dk from a central difference with a relative step in k."""
    high, low = (
        s * phase_index(wavelength / s, mode, frozen) for s in (1 + step, 1 - step)
    )
    return (high - low) / (2 * step)


def structure(wavelength):
    lower, core, upper = (
        cal.Material(name, math.sqrt(permittivity(name, wavelength)[0]))
        for name in LAWS
    )
    return cal.Structure(
        cal.Lattice.square(PERIOD),
        [cal.Layer(core, THICKNESS)],
        lower=lower,
        upper=upper,
    )


def rows():
    """Yield the implicit derivative, its differences and Caladan for each guide."""
    for mode in (0, 1):
        wavelength = bragg_wavelength(mode)
        n = phase_index(wavelength, mode)
        for indices, frozen in (("dispersive", None), ("frozen", wavelength)):
            if frozen:
                guide = cal.solve_bragg(structure(frozen), mode=mode)
            else:
                _, guide = cal.solve_dispersive_bragg(structure, BOUNDS, mode=mode)
            exact = implicit_group_index(wavelength, mode, frozen)
            results = [("implicit", "", wavelength, n, exact)]
            for step in STEPS:
                group = difference_group_index(wavelength, mode, step, frozen)
                results.append(("difference", f"{step:g}", wavelength, n, group))
            wave = math.tau * c / guide.omega
            results.append(
                ("caladan", "", wave, guide.effective_index, guide.group_index)
            )
            for method, step, wave, index, group in results:
                yield (
                    *(indices, mode, method, step, f"{wave * 1e9:.9f}"),
                    *(f"{index:.12f}", f"{group:.12f}"),
                    *(f"{index - n:.3e}", f"{group - exact:.3e}"),
                )


def main():
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(FIELDS)
    writer.writerows(rows())


if __name__ == "__main__":
    main()
