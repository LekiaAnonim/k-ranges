"""Step 1 reads the shock-tube ignition delays of the ChemKED files into one table.

It leaves out two groups of points, and it writes them with their reason to left_out_points.csv:
- the points named in LEFT_OUT (errors in the files);
- the points below LOW_T_LIMIT without a pressure rise in their file. Below about 1000 K the delays of shock tubes
  depend on facility effects (the pressure rise behind the reflected shock), and the papers that we could read give no
  pressure rise for these points (data/facility_effects.csv). Olm et al. 2014 and Varga et al. 2015 and 2016 left out
  these points for the same reason.

usage: python measurements.py [--data DATA_FOLDER] [--out OUT_FOLDER]
By default, it reads the hydrogen folder of the ChemKED database and writes to results/ next to this file.
"""
import argparse
import json
import math
import warnings
from collections import Counter
from pathlib import Path

import matplotlib
import pandas as pd
import yaml
from pyked import ChemKED

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

UNCERTAINTY_SIGMAS = 2.0                # a point fits within two standard deviations of its delay
LOW_T_LIMIT = 1000.0                    # K
LOW_T = (f"shock tube below {LOW_T_LIMIT:.0f} K without a pressure rise in the file: facility effects are not known "
         "(data/facility_effects.csv)")

EXPONENT = "delay 10^4 times its neighbours (exponent e+002 where e-002 continues the series); not checked with the paper"
LEFT_OUT = {("Zhang_2012_st_p10bar.yaml", i): EXPONENT for i in (5, 6, 7, 8, 9)}
LEFT_OUT.update({("Zhang_2012_st_p5bar.yaml", i): EXPONENT for i in (5, 6)})


def formula_of(species):
    """Return the formula of a mixture species from its InChI: InChI=1S/H2O/h1H2 gives H2O."""
    if species.InChI:
        return species.InChI.split("/")[1]
    return species.species_name


def mole_fractions(datapoint):
    """Return the mixture as {formula: mole fraction}."""
    kind = datapoint.composition_type
    amounts = {formula_of(s): float(s.amount.magnitude) for s in datapoint.composition.values()}
    if kind == "mole percent":
        amounts = {k: v / 100.0 for k, v in amounts.items()}
    elif kind != "mole fraction":
        raise ValueError(f"composition type {kind} is not read here")
    return amounts


LOADER = getattr(yaml, "CSafeLoader", yaml.SafeLoader)      # the C loader, about ten times faster when it is there


def value_in(quantity, unit):
    """Return the value of a quantity in unit as a float, without its uncertainty. For example, Chaumeix 2007
    gives p as 213.5 ± 16.5 kPa."""
    magnitude = quantity.to(unit).magnitude
    return float(getattr(magnitude, "nominal_value", magnitude))


def standard_deviations(document, path):
    """Return the relative standard deviation of the delay of each data point of a file, in the
    order of the file."""
    found = []
    for point in document["datapoints"]:
        value, uncertainty = point["ignition-delay"]
        if uncertainty.get("evaluated-standard-deviation-type") != "relative":
            raise ValueError(f"{path}: a delay without a relative standard deviation")
        found.append(float(str(uncertainty["evaluated-standard-deviation"]).split()[0]))
    return found


def read(folder):
    """Return one row for each shock-tube ignition delay of the ChemKED files under folder, and the number of data
    points of each such file."""
    rows, points_in_files = [], Counter()
    paths = sorted(Path(folder).rglob("*.yaml"))
    for number, path in enumerate(paths, start=1):
        document = yaml.load(open(path), Loader=LOADER)
        if document.get("experiment-type") != "ignition delay" or (document.get("apparatus") or {}).get("kind") != "shock tube":
            continue
        print(f"{number:3d}/{len(paths)}  {path.relative_to(folder)}", flush=True)
        sigmas = standard_deviations(document, path)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            record = ChemKED(dict_input=document, skip_validation=True)     # the ChemKED database files are validated
        source = path.relative_to(folder).parts[0]
        points_in_files[source] += len(sigmas)
        for index, (point, sigma) in enumerate(zip(record.datapoints, sigmas)):
            signal = point.ignition_type
            rows.append({"source": source, "file": path.name, "index": index,
                         "temperature_K": value_in(point.temperature, "K"), "pressure_Pa": value_in(point.pressure, "Pa"),
                         "mixture": json.dumps(mole_fractions(point), sort_keys=True), "delay_s": value_in(point.ignition_delay, "s"),
                         "signal_target": signal["target"], "signal_type": signal["type"], "signal_amount": signal.get("amount"),
                         "sigma_relative": sigma, "uncertainty_2sigma": math.log1p(UNCERTAINTY_SIGMAS * sigma),
                         "pressure_rise_per_s": (value_in(point.pressure_rise, "1/s") if point.pressure_rise is not None
                                                 else math.nan)})
    return pd.DataFrame(rows), points_in_files


def plot(table, path):
    """Plot tau against 1000/T, one panel for each source, with the measurement uncertainty (2σ) of each point as an
    error bar, and save
    the figure to path."""
    sources = sorted(table["source"].unique())
    columns = 4
    rows = math.ceil(len(sources) / columns)
    fig, axes = plt.subplots(rows, columns, figsize=(16, 3.6 * rows), sharex=True, sharey=True, facecolor="white")
    for ax, source in zip(axes.flat, sources):
        part = table[table["source"] == source]
        ax.errorbar(1000.0 / part["temperature_K"], part["delay_s"] * 1e6,
                    yerr=[part["delay_s"] * 1e6 * (1 - 1 / (1 + UNCERTAINTY_SIGMAS * part["sigma_relative"])),
                          part["delay_s"] * 1e6 * UNCERTAINTY_SIGMAS * part["sigma_relative"]],
                    fmt="o", color="#0047FF", ecolor="#7F7F7F", markersize=6, elinewidth=1.5)
        ax.set_yscale("log")
        ax.set_title(f"{source} ({len(part)})", fontsize=14)
        ax.tick_params(labelsize=12)
        ax.grid(True, color="#D9D9D9")
    for ax in axes.flat[len(sources):]:
        ax.axis("off")
    for ax in axes[-1]:
        ax.set_xlabel("1000 / T (1/K)", fontsize=14)
    for ax in axes[:, 0]:
        ax.set_ylabel("τ (µs)", fontsize=14)
    fig.suptitle(f"{len(table)} shock-tube ignition delays; bars: the measurement uncertainty "
                 f"(±{UNCERTAINTY_SIGMAS:g} σ)", fontsize=16)
    fig.tight_layout()
    fig.savefig(path, dpi=150)


def leave_out(table):
    """Split the table into the points kept and the points left out, with their reason: the points of LEFT_OUT, and
    the points below LOW_T_LIMIT without a pressure rise."""
    keys = list(zip(table["file"], table["index"]))
    named = pd.Series([k in LEFT_OUT for k in keys], index=table.index)
    if named.sum() != len(LEFT_OUT) or (table.loc[named, "delay_s"] < 1.0).any():
        raise ValueError("the points to leave out are not the ones named in LEFT_OUT: check the files")
    low = (table["temperature_K"] < LOW_T_LIMIT) & table["pressure_rise_per_s"].isna() & ~named
    out = table[named | low].copy()
    out["reason"] = [LEFT_OUT.get(k, LOW_T) for k in zip(out["file"], out["index"])]
    return table[~(named | low)].reset_index(drop=True), out


def main(folder, out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    every, points_in_files = read(folder)
    print(every)
    print(points_in_files)
    table, left_out = leave_out(every)
    print(left_out['delay_s'])

    table.to_csv(out / "measurements.csv", index=False)
    left_out.to_csv(out / "left_out_points.csv", index=False)
    # plot(table, out / "measurements.png")

    # read_by_source = every["source"].value_counts()
    # kept_by_source = table["source"].value_counts()
    # print("source: points read / points in the files, kept")

    # for source in sorted(points_in_files):
    #     print(f"  {source:16s} {read_by_source.get(source, 0):4d} / {points_in_files[source]:4d}, kept {kept_by_source.get(source, 0):4d}"
    #           + ("" if read_by_source.get(source, 0) == points_in_files[source] else "   DIFFERENT"))
        
    # print(f"left out {len(left_out)} points (results/left_out_points.csv): {left_out['reason'].iloc[0] if len(left_out) else ''}")
    # sums = table["mixture"].map(lambda m: sum(json.loads(m).values()))
    # species = Counter(s for m in table["mixture"] for s in json.loads(m))
    # print(f"points {len(table)} | sources {table['source'].nunique()} | T {table['temperature_K'].min():.0f} to "
    #       f"{table['temperature_K'].max():.0f} K | p {table['pressure_Pa'].min() / 101325:.3g} to {table['pressure_Pa'].max() / 101325:.3g} atm")
    # print(f"mixture species {dict(species)} | mole fractions add to 1 within {abs(sums - 1).max():.1e}")
    # print(f"signals {dict(Counter(zip(table['signal_target'], table['signal_type'])))}")
    # print(f"sigma {table['sigma_relative'].min():.2f} to {table['sigma_relative'].max():.2f} (median {table['sigma_relative'].median():.2f}) | "
    #       f"uncertainty (2 sigma, ln) {table['uncertainty_2sigma'].min():.3f} to {table['uncertainty_2sigma'].max():.3f} (median {table['uncertainty_2sigma'].median():.3f})")


HERE = Path(__file__).resolve().parent
DATA = HERE.parents[2] / "Prometheus" / "ChemKED-database" / "hydrogen"

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Step 1: read the shock-tube ignition delays into one table.")
    parser.add_argument("--data", default=DATA, type=Path, help=f"folder of the ChemKED files (default: {DATA})")
    parser.add_argument("--out", default=HERE / "results", type=Path, help="folder of the results (default: results/)")
    arguments = parser.parse_args()
    main(arguments.data, arguments.out)
