"""Compare solver tolerances for repeated scattering with a tolerance of 1e-13.

Each row holds the block GMRES steps at cutoffs 10, 5 and 2, the relative change of the
coupling matrix and that of the lowest power loss of the four band edges.
"""

import csv
import sys
import warnings
from unittest.mock import patch

import numpy as np

import caladan as cal
from benchmarks.liang_2012.device import structure
from caladan import coupling, scattering

PERIOD = 295e-9


def film(side):
    """Return a triangle with a side in periods in a plain guide."""
    core, clad = cal.Material("GaAs", 3.52), cal.Material("AlGaAs", 3.31)
    hole = cal.EquilateralTriangle(side * PERIOD, cal.Material("air", 1))
    return cal.Structure(
        cal.Lattice.square(PERIOD),
        [cal.Layer(core, 80e-9), cal.Layer(core, 90e-9, pattern=hole)],
        lower=clad,
        upper=clad,
    )


def solve(device, tolerance):
    """Return the matrix, its lowest power loss and the steps at each cutoff."""
    steps = []
    original = scattering._solve

    def count(apply, right, tolerance):
        steps.append(0)

        def counted(x):
            steps[-1] += 1
            return apply(x)

        return original(counted, right, tolerance)

    with patch.object(scattering, "_solve", count):
        matrix = coupling._couple(device, tolerance, 3).total
    return matrix, -2 * np.linalg.eigvals(matrix).imag.max(), steps


def main():
    warnings.simplefilter("ignore")
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        "device,tolerance,steps,matrix_change,lowest_loss_per_m,loss_change".split(",")
    )
    devices = {
        "Liang 2012": structure("ET"),
        "side 0.4": film(0.4),
        "side 0.15": film(0.15),
    }
    for name, device in devices.items():
        exact, least, _ = solve(device, 1e-13)
        for tolerance in (1e-12, 1e-11, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6):
            matrix, loss, steps = solve(device, tolerance)
            change = np.linalg.norm(matrix - exact) / np.linalg.norm(exact)
            writer.writerow(
                [
                    name,
                    tolerance,
                    " ".join(map(str, steps)),
                    f"{change:.1e}",
                    f"{loss:.6g}",
                    f"{abs(loss / least - 1):.1e}",
                ]
            )


if __name__ == "__main__":
    main()
