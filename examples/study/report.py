"""Decide each requirement of the design study from its recorded data.

Run python -m examples.study.report from the repository root. It reads the files beside
it and runs no solver. --plot study.png needs Matplotlib. --mask cavity.gds exports the
selected cavity. Regenerate the data with examples.study.run.
"""

import argparse
import json
import math
from pathlib import Path

from benchmarks.records import table

HERE = Path(__file__).parent
METRICS = "wavelength_nm", "margin_per_cm", "collected"
TEXT = {
    "wavelength_nm": "Wavelength (nm)",
    "margin_per_cm": "Power loss margin (/cm)",
    "collected": "Collected share",
    "feature_nm": "Smallest feature (nm)",
    "yield": "Share of devices that pass",
}


def clearance(triangle, period):
    """Return the smaller of the triangle altitude and the gap to its neighbor."""
    return min(math.sqrt(3) / 2 * triangle, period - triangle)


def broken(row, limits):
    """Return the names of the limits that a design misses."""
    return [
        name
        for name, (low, high) in limits.items()
        if name in row
        and (
            (low is not None and row[name] < low)
            or (high is not None and row[name] > high)
        )
    ]


def decide(low, high, limits):
    """Compare the range of a quantity with its limits."""
    least = -math.inf if limits[0] is None else limits[0]
    most = math.inf if limits[1] is None else limits[1]
    if least <= low and high <= most:
        return "pass"
    return "fail" if high < least or low > most else "uncertain"


def load():
    """Return the inputs with every table, numbers as floats."""

    def number(text):
        try:
            return float(text)
        except ValueError:
            return text

    record = json.loads((HERE / "study.json").read_text())
    for name in ("designs", "refined", "tolerance", "mask", "rcwa"):
        rows = table(HERE / f"{name}.csv")
        record[name] = [{k: number(v) for k, v in row.items()} for row in rows]
    for row in record["designs"]:
        period = record["inputs"]["period_nm"]
        row["feature_nm"] = clearance(row["triangle_nm"], period)
    return record


def discrepancy(rows):
    """Return the largest relative difference in frequency and Q from RCWA.

    The change of RCWA itself in its last refinement counts as part of it.
    """
    worst = [0.0, 0.0]
    for band in {row["band"] for row in rows}:
        ours, *_, before, last = (row for row in rows if row["band"] == band)
        for i, key in enumerate(("frequency", "q")):
            error = abs(ours[key] - last[key]) + abs(before[key] - last[key])
            worst[i] = max(worst[i], error / last[key])
    return worst


def errors(record):
    """Return the refined values and what refinement, RCWA and the mask change."""
    chosen = record["selected"]
    coarse, fine, plain = (
        row
        for row in record["refined"]
        if all(row[key] == value for key, value in chosen.items())
    )
    frequency, q = discrepancy(record["rcwa"])
    model = {
        "wavelength_nm": frequency * fine["wavelength_nm"],
        # Why: RCWA checks radiation only, so its difference scales the surface losses.
        "margin_per_cm": q
        * (fine["surface_loss_per_cm"] + fine["rival_surface_loss_per_cm"]),
        "collected": q * fine["collected"],
    }
    intended, *_, exported = record["mask"]
    result = {}
    for key in METRICS:
        numerical = abs(fine[key] - coarse[key]) + abs(fine[key] - plain[key])
        if key == "margin_per_cm":
            numerical += fine["grid_error_per_cm"]
        shift = abs(exported[key] - intended[key])
        result[key] = fine[key], numerical, model[key], shift
    return result


def passes(row, limits, margins=None):
    """Return whether a device passes, or None if that is uncertain.

    margins holds the error of each metric, which can move all devices together.
    """
    margins = margins or dict.fromkeys(METRICS, 0)
    results = [
        decide(row[key] - margins[key], row[key] + margins[key], limits[key])
        for key in METRICS
    ]
    if "fail" in results or row["rank"] not in (0, "uncertain"):
        return False
    return None if "uncertain" in results or row["rank"] == "uncertain" else True


def scored(record):
    """Return the devices that were not used to select the design."""
    return [row for row in record["tolerance"] if row["purpose"] == "scoring"]


def yields(rows, limits, margins=None):
    """Return the least and largest share of devices that pass."""
    found = [passes(row, limits, margins) for row in rows]
    return found.count(True) / len(rows), 1 - found.count(False) / len(rows)


def decisions(record):
    """Return name, value, least, largest and decision of each requirement."""
    limits = record["inputs"]["limits"]
    rows = []
    for key, (value, *parts) in errors(record).items():
        rows.append((key, value, value - sum(parts), value + sum(parts)))
    intended, *_, exported = (row["feature_nm"] for row in record["mask"])
    pair = sorted((intended, exported))
    rows.append(("feature_nm", exported, *pair))
    devices = scored(record)
    margins = {key: sum(parts) for key, (_, *parts) in errors(record).items()}
    # Why: The first half of a Sobol sample is itself a sample of the same devices.
    halves = devices, devices[: len(devices) // 2]
    low, high = zip(*(yields(rows, limits, margins) for rows in halves), strict=True)
    rows.append(("yield", yields(devices, limits)[0], min(low), max(high)))
    return [(*row, decide(*row[2:], limits[row[0]])) for row in rows]


def plot(record, path):
    import matplotlib.pyplot as plt

    limits = record["inputs"]["limits"]
    figure, axes = plt.subplots(1, 2, figsize=(9, 3.8), layout="constrained")
    names = (
        "baseline",
        *(
            "meets every limit" if not broken(row, limits) else "rejected"
            for row in record["designs"][1:]
        ),
    )
    styles = {
        "rejected": ("o", "#b8b8b8"),
        "meets every limit": ("o", "#2a78d6"),
        "baseline": ("s", "#eb6834"),
    }
    for name, (marker, color) in styles.items():
        rows = [r for r, n in zip(record["designs"], names, strict=True) if n == name]
        axes[0].scatter(
            [r["margin_per_cm"] for r in rows],
            [r["collected"] for r in rows],
            marker=marker,
            color=color,
            label=name,
        )
    chosen = record["selected"].items()
    (best,) = (r for r in record["designs"][1:] if all(r[k] == v for k, v in chosen))
    axes[0].scatter(
        best["margin_per_cm"],
        best["collected"],
        s=140,
        facecolors="none",
        edgecolors="black",
        label="selected",
    )
    axes[0].set_title("Candidate designs")
    for value, name in ((True, "pass"), (False, "fail"), (None, "uncertain mode")):
        rows = [r for r in scored(record) if passes(r, limits) is value]
        if rows:
            axes[1].scatter(
                [r["margin_per_cm"] for r in rows],
                [r["collected"] for r in rows],
                color={"pass": "#2a78d6", "fail": "#eb6834"}.get(name, "#b8b8b8"),
                marker={"pass": "o", "fail": "X"}.get(name, "^"),
                label=name,
            )
    axes[1].set_title("Selected design with fabrication deviations")
    for axis in axes:
        axis.axvline(limits["margin_per_cm"][0], color="0.4", ls="--", lw=1)
        axis.axhline(limits["collected"][0], color="0.4", ls="--", lw=1)
        axis.set_xlabel(TEXT["margin_per_cm"])
        axis.grid(alpha=0.2)
    axes[0].legend(ncols=2, loc="upper left", fontsize="small")
    axes[0].set_ylim(0, 0.27)
    axes[1].legend(loc="upper left", fontsize="small")
    axes[0].set_ylabel("Share of lost power within 2° above")
    figure.savefig(path, dpi=180)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plot", metavar="PATH")
    parser.add_argument("--mask", metavar="PATH")
    args = parser.parse_args()
    record = load()
    limits, designs = record["inputs"]["limits"], record["designs"]
    print("Replay of recorded data. No solver runs. All outcomes are simulated.\n")
    base = designs[0]
    missed = ", ".join(broken(base, limits)) or "none"
    print(f"baseline misses: {missed}")
    reasons = [broken(row, limits) for row in designs[1:]]
    print(f"{len(reasons)} candidates, {reasons.count([])} meet every limit")
    for name in limits:
        if count := sum(name in r for r in reasons):
            print(f"  {count:3} miss {name}")
    print("finalists, with the share of sampled devices that pass:")
    names = tuple(record["selected"])
    groups = {}
    for row in record["tolerance"]:
        if row["purpose"] == "selection":
            groups.setdefault(tuple(row[k] for k in names), []).append(row)
    for design, rows in groups.items():
        text = ", ".join(f"{k} {v:g}" for k, v in zip(names, design, strict=True))
        print(f"  {text}: {yields(rows, limits)[0]:.0%}")
    print("selected:", ", ".join(f"{k} {v:g}" for k, v in record["selected"].items()))
    print(f"\n{'requirement':28}{'value':>10}{'least':>10}{'largest':>10}  decision")
    for name, value, low, high, decision in decisions(record):
        print(f"{TEXT[name]:28}{value:10.6g}{low:10.6g}{high:10.6g}  {decision}")
    print(f"\n{'error from':28}{'numerics':>10}{'RCWA':>10}{'mask':>10}")
    for name, (_, *parts) in errors(record).items():
        print(f"{TEXT[name]:28}" + "".join(f"{part:10.2g}" for part in parts))
    if args.plot:
        plot(record, args.plot)
    if args.mask:
        import caladan as cal
        from examples.study.run import nominal

        chosen = record["selected"]
        cal.write_gds(
            args.mask,
            nominal(chosen["triangle_nm"], chosen["film_nm"]),
            chosen["cavity_um"] * 1e-6,
            unit=record["inputs"]["mask_unit_nm"] * 1e-9,
        )


if __name__ == "__main__":
    main()
