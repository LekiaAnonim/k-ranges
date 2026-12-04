"""Step 1 reads the measurements of the experiments of the job (job.py) from the ChemKED files into one table.

Only shock-tube ignition delays can be read and simulated now (job.SIMULATED). Step 1 also writes
available_experiments.csv: every pair (experiment type, apparatus kind) in the folder of the data, with its files
and data points, thus the user can see what other experiments are in the data.

It leaves out two groups of points, and it writes them with their reason to left_out_points.csv:
- the points named in LEFT_OUT (errors in the files);
- the points below LOW_T_LIMIT without a pressure rise in their file. Below about 1000 K the delays of shock tubes
  depend on facility effects (the pressure rise behind the reflected shock), and the papers that we could read give no
  pressure rise for these points (data/facility_effects.csv). Olm et al. 2014 and Varga et al. 2015 and 2016 left out
  these points for the same reason.

run (from k_ranges): python -m minimal.run JOB_FILE, with from_step: 1 and to_step: 1 in the job file
By default, it reads the hydrogen folder of the ChemKED database and writes to the folder results of k_ranges.
"""
import json
import math
import warnings
from collections import Counter
from pathlib import Path

import matplotlib
import pandas as pd
import yaml
from pyked import ChemKED

from minimal import job

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

UNCERTAINTY_SIGMAS = float(job.setting("measurements", "uncertainty_sigmas"))    # a point fits within this many sigma
LOW_T_LIMIT = float(job.setting("measurements", "low_temperature_limit_K"))
TEMPERATURE_RANGE = job.setting("measurements", "temperature_K")                 # K; None is no limit
PRESSURE_RANGE = job.setting("measurements", "pressure_atm")                     # atm; None is no limit
PA_PER_ATM = 101325.0
LOW_T = (f"shock tube below {LOW_T_LIMIT:.0f} K without a pressure rise in the file: facility effects are not known "
         "(data/facility_effects.csv)")

# (file, index of the point) -> the reason, from the job: points with errors in their files
LEFT_OUT = {(entry["file"], index): entry["reason"] for entry in job.setting("measurements", "left_out")
            for index in entry["points"]}
EXPERIMENTS = set(job.JOB["experiments"])      # the pairs (experiment type, apparatus kind) that step 1 keeps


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
    """Return one row for each data point of the ChemKED files under folder whose experiment is in EXPERIMENTS, the
    number of data points of each source of these files, and a table of every pair (experiment type, apparatus kind)
    in folder with its files, its data points and if step 1 keeps it."""
    rows, points_in_files = [], Counter()
    available = Counter()
    paths = sorted(Path(folder).rglob("*.yaml"))
    for number, path in enumerate(paths, start=1):
        document = yaml.load(open(path), Loader=LOADER)
        if not isinstance(document, dict) or "datapoints" not in document:
            continue                                      # not a ChemKED file
        experiment = (document.get("experiment-type"), (document.get("apparatus") or {}).get("kind"))
        available[experiment + ("files",)] += 1
        available[experiment + ("points",)] += len(document["datapoints"])
        if experiment not in EXPERIMENTS:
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
    pairs = sorted({key[:2] for key in available}, key=lambda pair: (str(pair[0]), str(pair[1])))
    experiments = pd.DataFrame([{"experiment_type": kind, "apparatus_kind": apparatus,
                                 "files": available[(kind, apparatus, "files")],
                                 "data_points": available[(kind, apparatus, "points")],
                                 "kept_by_the_job": (kind, apparatus) in EXPERIMENTS} for kind, apparatus in pairs])
    return pd.DataFrame(rows), points_in_files, experiments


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


def outside(values, limits, scale, name, unit):
    """Return the points with values outside limits ([low, high], None for no limit) and the reason."""
    low, high = limits
    out = pd.Series(False, index=values.index)
    if low is not None:
        out |= values < float(low) * scale
    if high is not None:
        out |= values > float(high) * scale
    shown = [f"{limit} {unit}" if limit is not None else "no limit" for limit in (low, high)]
    return out, f"outside the {name} range of the job ({shown[0]} to {shown[1]})"


def leave_out(table):
    """Split the table into the points kept and the points left out, with their reason: the points of LEFT_OUT, the
    points below LOW_T_LIMIT without a pressure rise, and the points outside TEMPERATURE_RANGE or PRESSURE_RANGE. A
    point with more than one reason has the first one."""
    keys = list(zip(table["file"], table["index"]))
    named = pd.Series([k in LEFT_OUT for k in keys], index=table.index)
    if named.sum() != len(LEFT_OUT) or (table.loc[named, "delay_s"] < 1.0).any():
        raise ValueError("the points to leave out are not the ones named in LEFT_OUT: check the files")
    low = (table["temperature_K"] < LOW_T_LIMIT) & table["pressure_rise_per_s"].isna() & ~named
    hot, hot_reason = outside(table["temperature_K"], TEMPERATURE_RANGE, 1.0, "temperature", "K")
    hot &= ~named & ~low
    pressed, pressed_reason = outside(table["pressure_Pa"], PRESSURE_RANGE, PA_PER_ATM, "pressure", "atm")
    pressed &= ~named & ~low & ~hot
    dropped = named | low | hot | pressed
    out = table[dropped].copy()
    out["reason"] = [LEFT_OUT[k] if k in LEFT_OUT else LOW_T if is_low else hot_reason if is_hot else pressed_reason
                     for k, is_low, is_hot in zip(zip(out["file"], out["index"]), low[dropped], hot[dropped])]
    return table[~dropped].reset_index(drop=True), out


HERE = Path(__file__).resolve().parents[1]       # the folder k_ranges
DATA = job.path_of(job.setting("system", "data"))
