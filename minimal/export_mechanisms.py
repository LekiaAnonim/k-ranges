"""Write each verified point of each mechanism as a Cantera mechanism file, with the verified ranges in the file.

A verified point is a full set of values of the active rate parameters. At a verified point, the simulation fits
every measurement of the group of the mechanism (|miss| <= u), and the rates obey the physical laws of the job.
The verified range of a parameter is the range from its lowest to its highest value over the verified points.
The two ends of a range are usually at two different points. Thus a model must take all rates from one point: a set
of values from different points has no simulation that shows a fit.

  1. The model of the simulations (simulate.model_yaml) is the core of the mechanism with the thermochemistry of
     ATcT, the sub-mechanism of OH*, and three-body reactions split into one reaction for each measured collider.
     The exported file starts from this model, thus the file gives the same simulations as the run. The reverse
     rates come from the thermochemistry of the file; other thermochemistry gives other reverse rates.
  2. simulate.Mechanism.set_point sets the point. Each rate that is not a fall-off rate is then an Arrhenius rate
     A T^b exp(-Ea / RT), and the file gives it as Cantera computes it.
  3. A fall-off rate of the run has the change of its k0, its k_inf, the efficiency of each collider, and F_cent.
     When F_cent does not change, the file gives a Cantera Troe rate with the changed k0, k_inf and efficiencies.
     When F_cent changes, the change has the Arrhenius form d_alpha + d_n ln T - d_eps / T, which the Troe form of
     Cantera cannot give. The file then gives the rate type troe-fcent-offset (troe_fcent_offset.py), which must
     be on the Python path of the program that loads the file.
  4. The description of the file gives the point, what it fits, and the value of each active parameter at this
     point with its verified range. Each reaction of a rate with active parameters has a note with the same values.
  5. The program compares the forward and the reverse rate constants of each file with the rate constants of the
     model of the run at the same point, at RATE_TEMPERATURES and RATE_PRESSURES. A relative difference larger than
     RATE_TOLERANCE stops the program. With --check, the program also simulates the group with the files of some
     points and compares the misses with the misses of the model of the run at the same point on the same computer.
     A difference larger than CHECK_TOLERANCE stops the program. The difference from the misses of the run
     (verified_points.npz) is also printed; it also includes the differences between computers.
  6. The single file <mechanism>_verified.yaml has the rates of point 0, the start point of the walks. Each reaction
     of a rate with active parameters also has its bounds over the verified points (add_bounds): the bound curves of
     each rate expression (for example rate-constant-low and rate-constant-high), the bounds of the change of F_cent,
     and the bounds of the efficiencies. These bounds replace the notes of item 4 in this file. Cantera keeps these
     fields in Reaction.input_data and does not use them. A bound curve is not a limit on A, b and Ea one at a time:
     A, b and Ea change together. The ends of different
     bounds come from different points, thus a set of rates chosen from inside the bounds is not verified: only the
     rates of the file and of the point files fit the group.

The program writes <out>/verified_mechanisms/<mechanism>/<mechanism>_point_<number>.yaml (one file for each verified
point), <mechanism>_points.csv (the label of each point and the value of each active parameter in k units),
<mechanism>_verified_ranges.csv (the verified range of each active parameter in k units), and a copy of
troe_fcent_offset.py. It also writes <mechanism>_verified.yaml, one file with the rates of the start point (point 0)
and, on each reaction of a rate with active parameters, the bounds of the rate (item 6).
run (from k_ranges): K_RANGES_JOB=JOB_FILE python -m minimal.export_mechanisms [--check COUNT]
"""
import argparse
import copy
import datetime
import shutil
import sys
import time
from pathlib import Path

import cantera as ct
import numpy as np
import pandas as pd
import yaml

from minimal import falloff_rate
from minimal import fit_test
from minimal import job
from minimal import problem as pr
from minimal import walk_to_corners


OUT = job.OUT / "verified_mechanisms"
EXTENSION = Path(__file__).with_name("troe_fcent_offset.py")
# item 5, relative: the rate constants of the file and of the model of the run differ only by rounding (5e-15 in a
# test of Burke H2)
RATE_TOLERANCE = 1e-12
# item 5, the states of the rate test: temperatures (K), pressures (atm) and one mixture with every collider
RATE_TEMPERATURES = (800, 1000, 1500, 2000, 2554, 3000)
RATE_PRESSURES = (1, 10, 100)
RATE_MIXTURE = "H2:0.2, O2:0.1, AR:0.5, H2O:0.1, N2:0.1"
# item 5, in ln tau: with the same rates, a Cantera Troe rate in place of the Python rate of the run changes the time
# steps of the solver. The delay depends on the time steps: 1000 in place of 500 steps per measured delay changes
# ln tau by up to 7.3e-4 (simulate.STEPS_PER_DELAY)
CHECK_TOLERANCE = 7.3e-4
NO_CHANGE = (0.0, 0.0, 0.0)


class Block(str):
    """A text that the YAML file shows as a block."""


yaml.SafeDumper.add_representer(Block, lambda dumper, text: dumper.represent_scalar("tag:yaml.org,2002:str", text,
                                                                                     style="|"))


def k_value(kind, value):
    """Return the parameter in k units: exp of a ln quantity; F_cent as it is."""
    return float(value) if kind == "F_cent" else float(np.exp(value))


def k_units(units):
    """Return the units of k from the units of the parameter, for example 'ln of cm3/mol/s' -> 'cm3/mol/s'."""
    return units.replace("ln of ", "") if units != "1" else "no units"


def label(parameters, row):
    """Return the name of a parameter, for example 'H + O2 <=> HO2, k0(Ar) at 1000 K'."""
    q = parameters.loc[row]
    kind = q.kind.replace("ln ", "")
    return f"{q.key}, {kind}" + ("" if "/" in kind else f" at {q.anchor_K:.0f} K")


def point_labels(problem, corners):
    """Return the label of each verified point: point 0 is the start point; point j is the end of walk j - 1. A walk
    with side 1 goes to the low end of its parameter, a walk with side -1 to the high end (walk_to_corners)."""
    labels = ["the start point of the walks"]
    for parameter, side in zip(corners["parameter"], corners["side"]):
        end = "low" if side == 1 else "high"
        labels.append(f"the end of the walk to the {end} end of {label(problem.parameters, problem.rows[parameter])}")
    return labels


def changed_arrhenius(parameters, change):
    """Return [A, b, Ea] (SI) of A T^b exp(-Ea / RT) times exp(d_alpha + d_n ln T - d_eps / T)."""
    a, b, ea = parameters
    d_alpha, d_n, d_eps = NO_CHANGE if change is None else change
    return [float(a * np.exp(d_alpha)), float(b + d_n), float(ea + d_eps * ct.gas_constant)]


def with_third_body(equation, collider):
    """Return the equation with (+collider) on each side."""
    left, right = equation.split(" <=> ")
    return f"{left} (+{collider}) <=> {right} (+{collider})"


def falloff_entry(entry, change, species):
    """Return the reaction of a fall-off rate of the run at the current point (item 3)."""
    low = changed_arrhenius(entry["low"], change.get("low"))
    high = changed_arrhenius(entry["high"], change.get("high"))
    efficiencies = np.asarray(entry["collider_efficiencies"], dtype=float) * change.get("efficiency_factors", 1.0)
    fcent = change.get("fcent")
    if fcent is not None and tuple(fcent) != NO_CHANGE:
        new = {"equation": entry["equation"], "type": "troe-fcent-offset", "low-P-rate-constant-SI": low,
               "high-P-rate-constant-SI": high, "Troe": [float(c) for c in entry["troe"]],
               "Fcent-offset": [float(c) for c in fcent], "Fcent-limits": [float(c) for c in falloff_rate.FCENT_LIMITS],
               "collider-efficiencies": {s: float(e) for s, e in zip(species, efficiencies)}}
    else:
        alone = [s for s, e in zip(species, efficiencies) if e != 0]
        if len(alone) == 1 and efficiencies[species.index(alone[0])] == 1.0:
            new = {"equation": with_third_body(entry["equation"], alone[0])}
        else:
            new = {"equation": with_third_body(entry["equation"], "M"),
                   "efficiencies": {s: float(e) for s, e in zip(species, efficiencies) if e != 1.0}}
        troe = [float(c) for c in entry["troe"]]
        new.update({"type": "falloff", "low-P-rate-constant": dict(zip(("A", "b", "Ea"), low)),
                    "high-P-rate-constant": dict(zip(("A", "b", "Ea"), high)),
                    "Troe": {"A": troe[0], "T3": troe[1], "T1": troe[2],
                             **({"T2": troe[3]} if len(troe) > 3 and troe[3] != 0 else {})}})
        efficiencies_entry = new.pop("efficiencies", None)
        if efficiencies_entry:
            new["efficiencies"] = efficiencies_entry
    if entry.get("duplicate"):
        new["duplicate"] = True
    return new


def exported_reactions(model, document):
    """Return the reactions of the model at its current point (items 2 and 3)."""
    species = [s["name"] for s in document["species"]]
    reactions = copy.deepcopy(document["reactions"])
    for i, entry in enumerate(reactions):
        if entry.get("type") == "k-ranges-troe":
            reactions[i] = falloff_entry(entry, falloff_rate.CHANGES.get(entry["label"], {}), species)
        elif "rate-constant" in entry:
            rate = model.gas.reaction(i).rate
            entry["rate-constant"] = {"A": float(rate.pre_exponential_factor), "b": float(rate.temperature_exponent),
                                      "Ea": float(rate.activation_energy)}
    return reactions


def rate_notes(problem, model, values, ranges, number):
    """Return the note of each reaction of a rate with active parameters (item 4): {reaction index: text}."""
    notes = {}
    rows = problem.parameters.loc[problem.rows]
    for key, group in rows.groupby("key", sort=False):
        lines = [f"Verified point {number}. Parameters of the rate {key} (the rate in the direction of this "
                 "equation):"]
        for row in group.index:
            q = problem.parameters.loc[row]
            low, high = ranges[row]
            lines.append(f"  {label(problem.parameters, row)}: {values[row]:.6g} {k_units(q.units)}; verified range "
                         f"{low:.6g} to {high:.6g}")
        held = problem.parameters[(problem.parameters.key == key) & ~problem.parameters.index.isin(problem.rows)
                                  & problem.parameters[problem.name].notna()]
        if len(held):
            lines.append("  Not searched (the published value): "
                         + "; ".join(label(problem.parameters, row) for row in held.index))
        for i, direction in model.by_key[key]:
            text = list(lines)
            if direction != 1:
                text.append("This reaction is written in the other direction: its rate is the rate of the key "
                            "divided by the equilibrium constant of the thermochemistry of this file.")
            notes[i] = Block("\n".join(text) + "\n")
    return notes


def anchors_of(problem):
    """Return the three temperatures of the parameters (K)."""
    q = problem.parameters
    anchors = np.unique(q.anchor_K[~q.kind.str.contains("/") & (q.kind != "F_cent")].round(6).to_numpy())
    if len(anchors) != 3:
        raise SystemExit(f"expected three temperatures of the parameters, not {anchors}")
    return anchors


def arrhenius_k(rate, temperatures):
    """Return A T^b exp(-Ea / RT) of rate {A, b, Ea} or [A, b, Ea] (SI) at temperatures."""
    a, b, ea = (rate["A"], rate["b"], rate["Ea"]) if isinstance(rate, dict) else rate
    return a * temperatures ** b * np.exp(-ea / (ct.gas_constant * temperatures))


def arrhenius_through(temperatures, k):
    """Return {A, b, Ea} (SI) of the rate A T^b exp(-Ea / RT) that goes through k at the three temperatures."""
    basis = np.column_stack([np.ones(3), np.log(temperatures), -1000 / temperatures])
    ln_a, b, ea_by_r_kk = np.linalg.solve(basis, np.log(k))
    return {"A": float(np.exp(ln_a)), "b": float(b), "Ea": float(ea_by_r_kk * 1000 * ct.gas_constant)}


BOUND_FIELDS = {"rate-constant": "rate-constant", "low-P-rate-constant": "low-P-rate-constant",
                "low-P-rate-constant-SI": "low-P-rate-constant", "high-P-rate-constant": "high-P-rate-constant",
                "high-P-rate-constant-SI": "high-P-rate-constant"}


def offset_through(temperatures, change):
    """Return [d_alpha, d_n, d_eps] of the change d_alpha + d_n ln T - d_eps / T that goes through change at the three
    temperatures."""
    basis = np.column_stack([np.ones(3), np.log(temperatures), -1000 / temperatures])
    d_alpha, d_n, d_eps_kk = np.linalg.solve(basis, change)
    return [float(d_alpha), float(d_n), float(d_eps_kk * 1000)]


def troe_of(entry):
    """Return [a, T3, T1, T2] of the Troe F_cent of a fall-off reaction, or None for another reaction."""
    troe = entry.get("Troe")
    if troe is None:
        return None
    return (list(troe) + [0.0])[:4] if isinstance(troe, list) else [troe["A"], troe["T3"], troe["T1"],
                                                                     troe.get("T2", 0.0)]


def fcent_of(entry, temperatures):
    """Return F_cent of a fall-off reaction at temperatures, with its change and its limits (falloff_rate.fcent)."""
    value = falloff_rate.troe_fcent(troe_of(entry), temperatures)
    if "Fcent-offset" not in entry:
        return value
    d_alpha, d_n, d_eps = entry["Fcent-offset"]
    return np.clip(value + d_alpha + d_n * np.log(temperatures) - d_eps / temperatures, *entry["Fcent-limits"])


def efficiencies_of(entry, species):
    """Return the third-body efficiency of each species of a fall-off reaction with (+M), or None."""
    if "collider-efficiencies" in entry:
        return np.array([entry["collider-efficiencies"].get(s, 0.0) for s in species])
    if "(+M)" in entry["equation"]:
        return np.array([entry.get("efficiencies", {}).get(s, entry.get("default-efficiency", 1.0)) for s in species])
    return None


def add_bounds(reactions, all_reactions, anchors, active, species):
    """Add the bounds to each reaction of a rate with active parameters (item 6) and return the largest excess of a
    verified point outside them between the lowest and the highest temperature.

    For each rate expression of the reaction that changes over the points (rate-constant, or the low-pressure and
    high-pressure rates of a fall-off rate), the low curve goes through the lowest k of the expression over the
    verified points at the three temperatures, and the high curve through the highest k. Both curves have the
    Arrhenius form of the run. When F_cent
    changes over the points, Fcent-offset-low and Fcent-offset-high are the changes of the Troe F_cent of the reaction
    that go through the lowest and the highest F_cent at the three temperatures. When the efficiencies change over
    the points, efficiencies-low and efficiencies-high give the lowest and the highest efficiency of each changed
    species. The return value is (the largest factor of a rate outside its curves, its expression, the largest
    difference of F_cent outside its bounds)."""
    between = np.linspace(anchors[0], anchors[-1], 300)
    largest, largest_fcent = (1.0, ""), 0.0
    for i in sorted(active):
        reaction = reactions[i]
        entries = [point[i] for point in all_reactions]
        for field, name in BOUND_FIELDS.items():
            if field not in reaction:
                continue
            expression = lambda r: next(r[f] for f, n in BOUND_FIELDS.items() if n == name and f in r)
            k = np.array([arrhenius_k(expression(r), anchors) for r in entries])
            if np.ptp(np.log(k), axis=0).max() <= 1e-12:
                continue                                    # this expression is the same at every verified point
            low = reaction[f"{name}-low"] = arrhenius_through(anchors, k.min(axis=0))
            high = reaction[f"{name}-high"] = arrhenius_through(anchors, k.max(axis=0))
            k = np.array([arrhenius_k(expression(r), between) for r in entries])
            excess = max(np.max(arrhenius_k(low, between) / k), np.max(k / arrhenius_k(high, between)))
            if excess > largest[0]:
                largest = (float(excess), f"{name} of {reaction['equation']}")
        if troe_of(reaction) is not None:
            fcent = np.array([fcent_of(r, anchors) for r in entries])
            if np.ptp(fcent, axis=0).max() > 1e-12:
                own = falloff_rate.troe_fcent(troe_of(reaction), anchors)
                limits = [float(c) for c in falloff_rate.FCENT_LIMITS]
                for end, values in (("low", fcent.min(axis=0)), ("high", fcent.max(axis=0))):
                    reaction[f"Fcent-offset-{end}"] = offset_through(anchors, values - own)
                bound = {end: fcent_of({**reaction, "Fcent-offset": reaction[f"Fcent-offset-{end}"],
                                        "Fcent-limits": limits}, between) for end in ("low", "high")}
                fcent = np.array([fcent_of(r, between) for r in entries])
                largest_fcent = max(largest_fcent, float(np.max(bound["low"] - fcent)),
                                    float(np.max(fcent - bound["high"])))
        efficiencies = [efficiencies_of(r, species) for r in entries]
        if efficiencies[0] is not None:
            efficiencies = np.array(efficiencies)
            changed = [j for j in range(len(species)) if np.ptp(efficiencies[:, j]) > 1e-12]
            if changed:
                reaction["efficiencies-low"] = {species[j]: float(efficiencies[:, j].min()) for j in changed}
                reaction["efficiencies-high"] = {species[j]: float(efficiencies[:, j].max()) for j in changed}
    return largest[0], largest[1], largest_fcent


def single_file_description(name, problem, count):
    """Return the first lines of the description of the single file (item 6)."""
    return [f"{name}: the rates of verified point 0 (the start point of the walks) of the k_ranges run "
            f"({job.OUT.parent.name}), with the bounds of each changed rate over the {count} verified points.",
            "For each rate expression of a changed reaction, the fields rate-constant-low and rate-constant-high (for "
            "a fall-off rate, low-P-rate-constant-low, low-P-rate-constant-high, high-P-rate-constant-low and "
            "high-P-rate-constant-high) give the bound curves. They have the same form and units as rate-constant. "
            "The low curve goes through the lowest k of this reaction over the verified points at each temperature "
            "of the parameters, and the high curve through the highest k. Between these temperatures, the rate of a "
            "verified point can be outside the curves. At a temperature that was not searched, the two "
            "curves meet at the published value: this is not a limit that a measurement gives.",
            "The bounds are not limits on A, b and Ea one at a time: A, b and Ea change together, and a set of A, b "
            "and Ea from different curves gives a k far outside the bounds.",
            "For a fall-off rate, Fcent-offset-low and Fcent-offset-high are the changes of the Troe F_cent of the "
            "reaction (the form of Fcent-offset of the rate type troe-fcent-offset) that go through the lowest and "
            "the highest F_cent over the verified points at the temperatures of the parameters. efficiencies-low "
            "and efficiencies-high give the lowest and the highest third-body efficiency of each species whose "
            "efficiency changes.",
            "Cantera keeps these fields in Reaction.input_data and does not use them.",
            "The ends of different bounds come from different verified points. Thus a set of rates chosen from "
            "inside the bounds has no simulation that shows a fit. The rates of this file fit the group. The files "
            f"{problem.stem}_point_NN.yaml give the other verified points.",
            ""]


def description(name, problem, values, ranges, number, point_label, count):
    """Return the description of the file of one verified point (item 4)."""
    lines = [f"{name}: verified point {number} of {count} of the k_ranges run ({job.OUT.parent.name}).",
             f"This point is {point_label}.",
             f"At this point, the simulation fits each of the {len(problem.u)} measurements of the group of {name} "
             "(the simulated ignition delay is inside the 2-sigma uncertainty of the measurement), and the rates "
             "obey the physical laws of the run.",
             "The rates of the other verified points are in the other files. The two ends of a verified range are "
             "usually at two different points. Take all rates from one file: a set of rates from different files "
             "has no simulation that shows a fit.",
             f"The measurements of the group are from {problem.measurements.temperature_K.min():.0f} to "
             f"{problem.measurements.temperature_K.max():.0f} K. Between the temperatures of the parameters, a "
             "changed rate is the published rate times exp(d_alpha + d_n ln T - d_eps / T) through the values at "
             "these temperatures. Outside this temperature range the change is an extrapolation that no "
             "measurement tested: the exponent b of a changed rate can differ much from its published value.",
             "The thermochemistry is the thermochemistry of the run (ATcT enthalpies of formation). The reverse rates "
             "come from it.",
             "The rate type troe-fcent-offset needs troe_fcent_offset.py on the Python path.",
             "Units: m, kmol, s, J/kmol (SI), as Cantera writes them.",
             "",
             f"Active parameters (value at this point; verified range over the {count} verified points):"]
    for row in problem.rows:
        q = problem.parameters.loc[row]
        low, high = ranges[row]
        lines.append(f"  {label(problem.parameters, row)}: {values[row]:.6g} ({low:.6g} to {high:.6g}) "
                     f"{k_units(q.units)}")
    return Block("\n".join(lines) + "\n")


def rate_difference(model, path):
    """Return the largest relative difference of the forward and the reverse rate constants of the file from the model
    of the run at its current point (item 5)."""
    if str(path.parent) not in sys.path:
        sys.path.insert(0, str(path.parent))
    exported = ct.Solution(str(path))
    largest = 0.0
    for temperature in RATE_TEMPERATURES:
        for pressure in RATE_PRESSURES:
            for gas in (model.gas, exported):
                gas.TPX = temperature, pressure * ct.one_atm, RATE_MIXTURE
            for run, mine in ((model.gas.forward_rate_constants, exported.forward_rate_constants),
                              (model.gas.reverse_rate_constants, exported.reverse_rate_constants)):
                largest = max(largest, float(np.max(np.abs(run - mine) / np.maximum(np.abs(run), 1e-300))))
    return largest


def simulate_with_file(name, folder, path, rows):
    """Return the simulated ignition delay of each measurement of rows with the mechanism file path (item 5). This
    function runs in a worker of the simulation pool."""
    if str(folder) not in sys.path:
        sys.path.insert(0, str(folder))
    model = copy.copy(fit_test.mechanism(name))
    model.gas, model.equilibria, model.volume_profiles = ct.Solution(str(path)), {}, {}
    return [model.ignition_delay(m)[0] for _, m in rows.iterrows()]


def export(name, check_count, pool):
    """Write the files of one mechanism (items 1 to 4) and check check_count of them (item 5)."""
    problem, _ = walk_to_corners.group_problem(name, job.OUT)
    saved = np.load(job.OUT / f"{problem.stem}_verified_points.npz")
    corners = np.load(job.OUT / f"{problem.stem}_corners.npz")
    points = saved["point"][saved["counts"]]
    numbers = np.flatnonzero(saved["counts"])
    labels = point_labels(problem, corners)
    folder = OUT / problem.stem
    folder.mkdir(parents=True, exist_ok=True)
    shutil.copy(EXTENSION, folder / EXTENSION.name)
    model = fit_test.mechanism(name)
    document = yaml.safe_load(Path(model.model_file).read_text())
    ranges = {row: (k_value(problem.parameters.at[row, "kind"], points[:, j].min()),
                    k_value(problem.parameters.at[row, "kind"], points[:, j].max()))
              for j, row in enumerate(problem.rows)}
    table, files, largest_rate_difference, all_reactions = [], [], 0.0, []
    for number, values in zip(numbers, saved["point"][numbers]):
        model.set_point(fit_test.point_of(problem.parameters, problem.name, problem.rows, values))
        k = {row: k_value(problem.parameters.at[row, "kind"], v) for row, v in zip(problem.rows, values)}
        reactions = exported_reactions(model, document)
        for i, text in rate_notes(problem, model, k, ranges, number).items():
            reactions[i]["note"] = text
        exported = {"description": description(name, problem, k, ranges, number, labels[number], len(points)),
                    "generator": "k_ranges minimal/export_mechanisms.py",
                    "date": datetime.date.today().isoformat(),
                    "units": {"length": "m", "quantity": "kmol", "activation-energy": "J/kmol"}}
        if any(r.get("type") == "troe-fcent-offset" for r in reactions):
            exported["extensions"] = [{"type": "python", "name": EXTENSION.stem}]
        exported.update({"phases": document["phases"], "species": document["species"], "reactions": reactions})
        if number == numbers[0]:
            single = copy.deepcopy(exported)
            for reaction in single["reactions"]:
                reaction.pop("note", None)                  # the bounds of the reaction replace the note
            single["description"] = Block("\n".join(single_file_description(name, problem, len(points)))
                                          + exported["description"])
        all_reactions.append(reactions)
        path = folder / f"{problem.stem}_point_{number:02d}.yaml"
        path.write_text(yaml.safe_dump(exported, sort_keys=False, default_flow_style=None, width=120,
                                       allow_unicode=True))
        difference = rate_difference(model, path)
        if not difference <= RATE_TOLERANCE:
            raise SystemExit(f"{name}: {path.name}: the rate constants differ from the model of the run by "
                             f"{difference:.2e}")
        largest_rate_difference = max(largest_rate_difference, difference)
        files.append(path)
        table.append({"point": number, "file": path.name, "point_is": labels[number],
                      **{label(problem.parameters, row): k[row] for row in problem.rows}})
    anchors = anchors_of(problem)
    active = {i for key in problem.parameters.loc[problem.rows, "key"].unique() for i, _ in model.by_key[key]}
    species = [s["name"] for s in document["species"]]
    excess, where, fcent_excess = add_bounds(single["reactions"], all_reactions, anchors, active, species)
    text = (f"verified point can be outside the curves: from {anchors[0]:.0f} to {anchors[-1]:.0f} K, by at most a "
            f"factor {excess:.3g} (the {where}).")
    if fcent_excess > 0:
        text += f" F_cent of a verified point can be outside its bounds by at most {fcent_excess:.3g}."
    single["description"] = Block(single["description"].replace("verified point can be outside the curves.", text, 1))
    single_path = folder / f"{problem.stem}_verified.yaml"
    single_path.write_text(yaml.safe_dump(single, sort_keys=False, default_flow_style=None, width=120,
                                          allow_unicode=True))
    model.set_point(fit_test.point_of(problem.parameters, problem.name, problem.rows, saved["point"][numbers[0]]))
    difference = rate_difference(model, single_path)
    if not difference <= RATE_TOLERANCE:
        raise SystemExit(f"{name}: {single_path.name}: the rate constants differ from the model of the run by "
                         f"{difference:.2e}")
    model.set_point(None)
    pd.DataFrame(table).to_csv(folder / f"{problem.stem}_points.csv", index=False)
    rows = []
    for j, row in enumerate(problem.rows):
        q = problem.parameters.loc[row]
        rows.append({"key": q.key, "kind": q.kind.replace("ln ", ""), "anchor_K": q.anchor_K, "units": k_units(q.units),
                     "published": k_value(q.kind, q[problem.name]), "verified_low": ranges[row][0],
                     "verified_high": ranges[row][1], "point_of_low": int(numbers[np.argmin(points[:, j])]),
                     "point_of_high": int(numbers[np.argmax(points[:, j])])})
    pd.DataFrame(rows).to_csv(folder / f"{problem.stem}_verified_ranges.csv", index=False)
    print(f"{name}: {len(files)} mechanism files in {folder}; largest relative difference of the rate constants "
          f"from the model of the run {largest_rate_difference:.1e}", flush=True)
    if check_count:
        check(name, problem, saved, numbers, files, check_count, pool)


def check(name, problem, saved, numbers, files, count, pool):
    """Simulate the group with the files of count points, spread over the points, and compare (item 5). The
    reference is the simulation with the model of the run at the same point on this computer. The difference from
    the misses of the run (verified_points.npz) is also printed: it includes the differences between computers."""
    chosen = np.unique(np.linspace(0, len(files) - 1, count).round().astype(int))
    chunks = np.array_split(problem.measurements.index.to_numpy(), 8)
    began = time.perf_counter()
    for j in chosen:
        folder = files[j].parent
        parts = pool.map(simulate_with_file, [name] * len(chunks), [folder] * len(chunks), [files[j]] * len(chunks),
                         [problem.measurements.loc[c] for c in chunks])
        delays = np.concatenate([np.asarray(p, dtype=float) for p in parts])
        miss = np.log(delays) - problem.ln_measured
        model_miss = pr.misses(pool, problem, saved["point"][numbers[j]][None, :])[0]
        difference = np.nanmax(np.abs(miss - model_miss))
        from_run = np.nanmax(np.abs(miss - saved["miss"][numbers[j]]))
        fits = int((np.abs(miss) <= problem.u).sum())
        print(f"{name}: {files[j].name}: {fits} of {len(miss)} measurements fit; largest difference of the miss "
              f"from the model of the run on this computer {difference:.2e}, from the misses of the run "
              f"{from_run:.2e}", flush=True)
        if not difference <= CHECK_TOLERANCE:
            raise SystemExit(f"{name}: {files[j].name} does not give the simulations of the model of the run")
    print(f"{name}: check of {len(chosen)} files in {time.perf_counter() - began:.0f} s", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", type=int, default=0, help="the number of files to check by simulation")
    arguments = parser.parse_args()
    selected = job.setting("run", "selected_mechanisms")
    names = list(job.JOB["mechanisms"]) if selected == "all" else selected
    with fit_test.simulation_pool() as pool:
        for name in names:
            export(name, arguments.check, pool)
