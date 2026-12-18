"""Write one Cantera mechanism file for each end point of the verified ranges of GRI-Mech 3.0, and check the files.

An end point is a full set of the 17 active parameter values where one parameter (or several) has the lowest or the
highest value of its verified range, and where all 429 measurements of the group fit (step 9). The 34 range ends come
from fewer points, because one point can be the end of several ranges.

The file of a point is the model of step 5 at that point, in the standard Cantera form:
- the core of GRI-Mech 3.0 with the ATcT enthalpies of step 3 and the OH* sub-model;
- the three-body reactions with M written as one reaction for each collider of the measurements, as in step 5 (the
  efficiency of such a collider in the M reaction is 0, and its own reaction has A times its efficiency);
- no transport data (OH* has none; an ignition delay needs none);
- the rates changed as simulate.Mechanism.set_point changes them. The Arrhenius-type reactions take the changed rates
  from the model directly. The Troe fall-off reaction, which step 5 computes with a Python rate, is written as a
  standard Cantera Troe reaction with the same change: A of k0 or k_inf times exp(d_alpha), n plus d_n, Ea plus
  d_eps R, and the efficiency of a species times its factor. A change of F_cent has no standard Troe form, and the
  script stops if a point has one (GRI-Mech 3.0 has no active F_cent parameter).

The check simulates, with each written file, the CHECKED measurements that are nearest to the edge of their
uncertainty at that point, and compares ln(tau_simulated / tau_measured) with the miss of step 9.

Result: results/tradeoffs/GRI-Mech_3.0_end_points/ with one YAML file per point and end_points.csv (the index: the
range ends of each point, its 17 values and the check).
Run: python -m tradeoffs.export_end_points   (from k_ranges; about 100 simulations)
"""
from collections import defaultdict

import cantera as ct
import numpy as np
import pandas as pd

from minimal import falloff_rate, fit_test, simulate
from minimal import parameter_space as space
from tradeoffs import combinations

CHECKED = 4                     # measurements checked at each point: the ones with the largest |miss| / u
NO_CHANGE = (0.0, 0.0, 0.0)


def changed_arrhenius(rate, change):
    """Return a copy of an Arrhenius rate with the change (d_alpha, d_n, d_eps) of set_point."""
    d_alpha, d_n, d_eps = change
    return ct.ArrheniusRate(rate.pre_exponential_factor * np.exp(d_alpha), rate.temperature_exponent + d_n,
                        rate.activation_energy + d_eps * ct.gas_constant)


def standard_troe(published, change, species_names):
    """Return the standard Troe reaction of a published Troe reaction with the change of the current point.
    species_names gives the species order of the efficiency factors of the change."""
    if any(v != 0.0 for v in change.get("fcent", NO_CHANGE)):
        raise NotImplementedError(f"{published.equation}: a change of F_cent has no standard Troe form")
    rate = published.rate
    troe = ct.TroeRate(low=changed_arrhenius(rate.low_rate, change.get("low", NO_CHANGE)),
                       high=changed_arrhenius(rate.high_rate, change.get("high", NO_CHANGE)),
                       falloff_coeffs=rate.falloff_coeffs)
    body = published.third_body
    efficiencies, default = dict(body.efficiencies), body.default_efficiency
    factors = change.get("efficiency_factors")
    if factors is not None:
        for species, factor in zip(species_names, factors):
            if factor != 1.0:
                efficiencies[species] = efficiencies.get(species, default) * factor
    reaction = ct.Reaction(equation=published.equation, rate=troe,
                           third_body=ct.ThirdBody(body.name, efficiencies=efficiencies, default_efficiency=default))
    reaction.duplicate = published.duplicate
    return reaction


def main():
    problem, _, _, _, _, _ = combinations.load()
    _, run = combinations.walk_run()
    name, rows = problem.name, [int(r) for r in problem.rows]
    parameters = pd.read_csv(space.OUT / "parameters.csv")
    verified = pd.read_csv(combinations.NEW_WALK / f"{problem.stem}_verified.csv")
    saved = np.load(combinations.NEW_WALK / f"{problem.stem}_verified_points.npz")
    points, misses = saved["point"], saved["miss"]
    ends = defaultdict(list)
    for k, row in enumerate(rows):
        ends[int(verified.low_point[k])].append(("low", row))
        ends[int(verified.high_point[k])].append(("high", row))

    model = simulate.Mechanism(name, parameters)
    published = space.load_core_with_atct(name)
    out = combinations.OUT / f"{problem.stem}_end_points"
    out.mkdir(exist_ok=True)
    checker = simulate.Mechanism(name, parameters, native=True)
    records = []
    for index in sorted(ends):
        point = points[index]
        model.set_point(fit_test.point_of(parameters, name, problem.rows, point))
        reactions = []
        for i in range(model.gas.n_reactions):
            if i in model.labels:
                reactions.append(standard_troe(published.reaction(i), falloff_rate.CHANGES.get(model.labels[i], {}),
                                                   model.gas.species_names))
            else:
                reactions.append(model.gas.reaction(i))
        gas = ct.Solution(thermo="ideal-gas", kinetics="gas",
                          species=model.gas.species(), reactions=reactions)
        label = "_".join(f"{side}{row}" for side, row in ends[index])
        path = out / f"point_{index:02d}_{label}.yaml"
        gas.update_user_header({"description": (
            f"GRI-Mech 3.0 core (ATcT enthalpies, OH* sub-model, three-body reactions split by collider) at end "
            f"point {index} of the verified ranges ({run}). This point is the "
            + ", ".join(f"{side} end of parameter row {row}" for side, row in ends[index])
            + f". All {len(problem.u)} measurements of the group fit at this point in step 9 (largest |miss| / u "
            f"{np.nanmax(np.abs(misses[index]) / problem.u):.4f}). Written by tradeoffs/export_end_points.py.")})
        gas.write_yaml(str(path))

        # the check: simulate the measurements nearest to the edge with the written file
        checker.gas, checker.model_file, checker.equilibria = ct.Solution(str(path)), str(path), {}
        ratio = np.abs(misses[index]) / problem.u
        nearest = np.argsort(-np.nan_to_num(ratio))[:CHECKED]
        differences = []
        for i in nearest:
            measurement = problem.measurements.iloc[i]
            delay, _ = checker.ignition_delay(measurement)
            differences.append(np.log(delay) - problem.ln_measured[i] - misses[index, i])
        record = {"file": path.name, "point": index,
                  "range_ends": "; ".join(f"{side} end of row {row}" for side, row in ends[index]),
                  "largest_miss_over_u": float(np.nanmax(ratio)),
                  "check_largest_ln_tau_difference": float(np.max(np.abs(differences)))}
        record.update({f"row_{row}_{parameters.kind[row].replace(' ', '_')}_{parameters.anchor_K[row]:.0f}K": point[k]
                       for k, row in enumerate(rows)})
        records.append(record)
        print(f"{path.name}: largest |miss| / u {record['largest_miss_over_u']:.4f}; check of {CHECKED} measurements, "
              f"largest |ln tau difference| {record['check_largest_ln_tau_difference']:.2e}", flush=True)
    pd.DataFrame(records).to_csv(out / "end_points.csv", index=False, float_format="%.6g")
    print(f"{len(records)} files in {out}")


if __name__ == "__main__":
    main()
