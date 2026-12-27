"""Fit resonances to raw spectra and ringdowns, and match them to a Caladan mode.

Every solver reports the same six channels at the middle of the patterned film: the
cell averages of Ex and Ey, and those of Ey and Ex weighted with the cosine and sine
of 2πx/a and 2πy/a. The last four give the four waves Rx, Sx, Ry and Sy.
Frequencies are ωa/2πc and fields vary as exp(-iωt).

Light polarized as the mode emits drives the crystal at Γ. S4 records the channels over
frequency, and Meep over time after a pulse. A pole f gives Q = f / (2|Im f|). The overlap is
the share of the four waves that lies in Caladan's mode, or in the span of a degenerate
pair. Below 0.5 it counts as another mode.

The remaining error is the last change times r / (1 - r), where r is the ratio of the last
two changes, and one to three times the last change. It assumes refinements by equal
factors. A replay fits the raw data again and keeps Caladan's recorded values.
"""

import numpy as np

CHANNELS = "ex", "ey", "ey_cos", "ey_sin", "ex_cos", "ex_sin"


def project(ex, ey, x, y, weights=1.0):
    """Return the channels of fields with axes [y, x]. x and y are in periods."""
    weights = np.broadcast_to(weights, np.shape(ex))
    total = np.sum(weights)
    px, py = 2 * np.pi * np.asarray(x), 2 * np.pi * np.asarray(y)[:, None]
    shapes = (
        ex,
        ey,
        ey * np.cos(px),
        ey * np.sin(px),
        ex * np.cos(py),
        ex * np.sin(py),
    )
    return np.array([np.sum(weights * shape) / total for shape in shapes])


def waves(channels):
    """Return the amplitudes of Rx, Sx, Ry and Sy."""
    _, _, a, b, c, d = np.moveaxis(np.asarray(channels), -1, 0)
    return np.stack([a - 1j * b, a + 1j * b, c - 1j * d, c + 1j * d], axis=-1)


def fit_scan(frequency, channels, count=2):
    """Fit poles that all channels share, each on a quadratic background.

    Return the poles, the residue of every channel at each pole, and the largest
    misfit relative to the largest channel.
    """
    frequency = np.asarray(frequency, float)
    middle, half = np.mean(frequency), np.ptp(frequency) / 2
    x = (frequency - middle) / half
    data = np.asarray(channels) / np.max(abs(channels))
    size, width = data.shape
    numerator = np.vander(x, count + 3)
    # Why: data times the denominator is a polynomial, so the fit is linear.
    matrix = np.zeros((size * width, count + width * (count + 3)), complex)
    for i in range(width):
        rows = slice(i * size, (i + 1) * size)
        matrix[rows, :count] = data[:, i, None] * np.vander(x, count)
        start = count + i * (count + 3)
        matrix[rows, start : start + count + 3] = -numerator
    target = -(data * x[:, None] ** count).T.ravel()
    solution = np.linalg.lstsq(matrix, target, rcond=None)[0]
    poles = np.roots([1, *solution[:count]])
    basis = np.column_stack([1 / (x[:, None] - poles), np.vander(x, 3)])
    amplitudes = np.linalg.lstsq(basis, data, rcond=None)[0]
    error = np.max(abs(basis @ amplitudes - data))
    return middle + half * poles, amplitudes[:count], float(error)


def fit_ringdown(time, channels, rank=24):
    """Fit decaying waves to channels sampled at equal steps after the pulse.

    Return the poles with positive frequency, the amplitude of every channel, and
    the root mean square misfit relative to the signal.
    """
    data = np.asarray(channels, float)
    step = time[1] - time[0]
    size, width = data.shape
    delays = size // 3
    stacked = np.array([data[i : size - delays + i].ravel() for i in range(delays)])
    stacked = stacked.reshape(delays, size - delays, width)
    stacked = stacked.transpose(0, 2, 1).reshape(delays * width, -1)
    u, s, v = np.linalg.svd(stacked[:, :-1], full_matrices=False)
    keep = min(rank, int(np.sum(s > 1e-7 * s[0])))
    u, s, v = u[:, :keep], s[:keep], v[:keep]
    factors = np.linalg.eigvals((u.T @ stacked[:, 1:] @ v.T) / s)
    # Why: Rounding lets a dark mode grow slowly. Anything faster is noise.
    factors = factors[abs(factors) < 1 + 1e-5]
    basis = factors ** np.arange(size)[:, None]
    amplitudes = np.linalg.lstsq(basis, data, rcond=None)[0]
    misfit = np.linalg.norm(basis @ amplitudes - data) / np.linalg.norm(data)
    poles = 1j * np.log(factors) / (2 * np.pi * step)
    positive = poles.real > 0
    return poles[positive], amplitudes[positive], float(misfit)


def match(poles, amplitudes, expected, guess, reach):
    """Return the pole within reach of guess that looks most like the expected mode.

    expected holds orthonormal columns of the four waves, more than one for a
    degenerate mode. The overlap is the share of the four waves in their span. Poles
    a hundred times weaker than the strongest one are left out as noise. Return
    None if nothing is left.
    """
    found = waves(amplitudes)
    strength = np.linalg.norm(found, axis=1)
    near = (abs(poles.real - guess) < reach) & (poles.imag < 0)
    if not near.any():
        return None
    near &= strength > 0.01 * np.max(strength[near])
    overlaps = np.linalg.norm(found.conj() @ expected, axis=1) ** 2
    overlaps = np.where(near, overlaps / np.maximum(strength, 1e-300) ** 2, -1)
    best = int(np.argmax(overlaps))
    return complex(poles[best]), float(overlaps[best])


def quality(pole):
    return pole.real / (2 * abs(pole.imag))
