"""This is the check of step 5: the model, the point of the parameters and the simulated ignition delay.

The checks compare species creation and destruction rates, because the model splits the three-body reactions by
collider and thus has other reactions than the native model.
1. At the published point, the model (Python Troe rates, split three-body reactions) must give the creation and the
   destruction rate of each species of the native model (Cantera's own Troe rate, no split) at RATE_STATES random
   states, within RATE_LIMIT.
2. At a random point in the allowed ranges (seed SEED), with F_cent at its published values, the model must give the
   same rates as a native model that this check changes by itself, from the rules of step 4 alone (not with
   simulate.Mechanism.set_point): the check writes the new efficiencies into the model file, and it changes the rates
   with modify_reaction. With a random F_cent as well, F_cent of each Python Troe rate at the anchors must equal the
   point within SAME_LIMIT.
3. At the published point, the delay of each mechanism must equal the delay of the native model within OWN_LIMIT, at
   the point of median temperature of each source.
4. These delays must agree with PyTeCK (the native model file, PyTeCK's own reactor and ignition detection) within
   PYTECK_LIMIT. PyTeCK takes the time of a peak at the solver's own steps, without a time-step limit and without a
   parabola, thus its delays scatter more than ours. Chaumeix 2007 is left out: PyTeCK has no type "relative
   concentration".
5. The delay with STEPS_PER_DELAY times FINE_FACTOR time steps per delay must differ by less than STEP_LIMIT.
The check also reports, without a limit, the simulated / measured delay of each mechanism at the published point at
these points. No data file gives a pressure rise (step 1), thus these delays are at constant volume.
Run simulate.py first. This check writes results/simulate/check.csv.
usage (from k_ranges): python -m checks.check_simulate
"""
import tempfile
import warnings

import cantera as ct
import numpy as np
import pandas as pd
import yaml
from pyked import ChemKED

from minimal import core
from minimal import measurements as step1
from minimal import parameter_space as space
from minimal import simulate

RATE_STATES = 30
RATE_LIMIT = 1e-9
SAME_LIMIT = 1e-12
OWN_LIMIT = 0.005
PYTECK_LIMIT = 0.02
FINE_FACTOR = 4
STEP_LIMIT = 0.002
SEED = 0


def random_states(gas, rng):
    """Yield RATE_STATES random states: T from 800 to 3000 K, p from 0.2 to 100 atm, random mole fractions."""
    for _ in range(RATE_STATES):
        yield rng.uniform(800, 3000), rng.uniform(0.2, 100) * ct.one_atm, rng.random(gas.n_species)


def rate_miss(gas_a, gas_b, rng):
    """Return the largest relative difference of the species creation and destruction rates of two models at random
    states (the two models have the same species in the same order)."""
    worst = 0.0
    for state in random_states(gas_a, rng):
        gas_a.TPX = gas_b.TPX = state
        for a, b in ((gas_a.creation_rates, gas_b.creation_rates), (gas_a.destruction_rates, gas_b.destruction_rates)):
            worst = max(worst, float(np.max(np.abs(a - b) / np.maximum(np.abs(b), 1e-300))))
    return worst


def shifted(rate, offset, ln_factor=0.0):
    """Return a copy of an Arrhenius rate with an Arrhenius-form change and a factor exp(ln_factor) on A."""
    d_alpha, d_n, d_eps = offset
    return ct.ArrheniusRate(rate.pre_exponential_factor * np.exp(d_alpha + ln_factor), rate.temperature_exponent + d_n,
                            rate.activation_energy + d_eps * ct.gas_constant)


def changed_native_model(name, parameters, reactions, point):
    """Return the native model of a mechanism, changed by this check to the point, from the rules of step 4. The new
    efficiencies go into the model file, because modify_reaction does not apply them."""
    path, _ = simulate.model_yaml(name, native=True)
    rows = parameters[parameters[name].notna()]
    rows = rows.assign(change=point.loc[rows.index] - rows[name])
    by_key = space.core_reactions_by_key(reactions, name)
    document = yaml.safe_load(path.read_text())
    base = ct.Solution(str(path))
    for (key, kind), group in rows.groupby(["key", "kind"], sort=False):
        if not space.is_collider_ratio(kind):
            continue
        collider = space.species_name(base, kind[len("ln k0("):kind.index(")")])
        for i, _ in by_key[key]:
            body = base.reaction(i).third_body
            if body is not None and body.name == "M":
                efficiencies = document["reactions"][i].setdefault("efficiencies", {})
                efficiencies[collider] = float(efficiencies.get(collider, body.default_efficiency) * np.exp(group.change.iloc[0]))
    changed = path.with_name(path.stem + "_check.yaml")
    changed.write_text(yaml.safe_dump(document, sort_keys=False, default_flow_style=None, width=120))
    gas = ct.Solution(str(changed))
    for (key, kind), group in rows.groupby(["key", "kind"], sort=False):
        ratio = space.is_collider_ratio(kind)
        collider = space.species_name(gas, kind[len("ln k0("):kind.index(")")]) if ratio else None
        offset = (0.0, 0.0, 0.0) if ratio else space.arrhenius_offset(group.anchor_K.to_numpy(), group.change.to_numpy())
        ln_factor = float(group.change.iloc[0]) if ratio else 0.0
        for i, _ in by_key[key]:
            r = gas.reaction(i)
            body = r.third_body
            efficiencies = None if body is None else dict(body.efficiencies)       # already changed in the file
            explicit_factor = ln_factor if ratio and body is not None and body.name == collider else 0.0
            if r.reaction_type == "Arrhenius":
                new = ct.Reaction(equation=r.equation, rate=shifted(r.rate, offset))
            elif r.reaction_type == "three-body-Arrhenius":
                third_body = (ct.ThirdBody("M", efficiencies=efficiencies, default_efficiency=body.default_efficiency)
                              if body.name == "M" else None)
                new = ct.Reaction(equation=r.equation, rate=shifted(r.rate, offset, explicit_factor), third_body=third_body)
            elif kind == "F_cent":
                continue
            else:
                low = shifted(r.rate.low_rate, offset if kind.startswith("ln k0(") else (0, 0, 0), explicit_factor)
                high = shifted(r.rate.high_rate, offset if kind == "ln k_inf" else (0, 0, 0))
                third_body = (ct.ThirdBody("M", efficiencies=efficiencies, default_efficiency=body.default_efficiency)
                              if body.name == "M" else None)
                new = ct.Reaction(equation=r.equation, third_body=third_body,
                                  rate=ct.TroeRate(low=low, high=high, falloff_coeffs=r.rate.falloff_coeffs))
            gas.modify_reaction(i, new)
    return gas


def median_points(table):
    """Return the measured point of median temperature of each source."""
    return table.loc[[group.temperature_K.sub(group.temperature_K.median()).abs().idxmin()
                      for _, group in table.groupby("source")]]


def pyteck_delay(model_file, measurement, gas):
    """Return PyTeCK's delay of one measurement with a model file."""
    from pyteck.simulation import create_simulation
    path = next(step1.DATA.rglob(measurement.file))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        point = ChemKED(str(path), skip_validation=True).datapoints[int(measurement["index"])]
        species_key = {s.species_name: space.species_name(gas, s.species_name) for s in point.composition.values()}
        case = create_simulation("ignition delay", "shock tube", {"id": f"{path.stem}_{measurement['index']}"}, point)
        with tempfile.TemporaryDirectory() as folder:
            case.setup_case(model_file, species_key, folder)
            case.run_case()
            case.process_results()
    return case.meta["simulated-ignition-delay"].to("second").magnitude


def main():
    parameters = pd.read_csv(space.OUT / "parameters.csv")
    reactions = pd.read_csv(core.OUT / "reactions.csv")
    points = median_points(pd.read_csv(core.MEASUREMENTS))
    rng = np.random.default_rng(SEED)
    rows = []
    for name in core.MECHANISMS:
        mechanism = simulate.Mechanism(name, parameters)
        native = simulate.Mechanism(name, parameters, native=True)
        mechanism.set_point()
        miss_published = rate_miss(mechanism.gas, native.gas, rng)

        own = parameters.loc[mechanism.parameters.index]
        point = pd.Series(rng.uniform(own.allowed_low, own.allowed_high), index=own.index)
        fcent = own.kind == "F_cent"
        point[fcent] = own.loc[fcent, name]
        mechanism.set_point(point)
        miss_point = rate_miss(mechanism.gas, changed_native_model(name, parameters, reactions, point), rng)
        point[fcent] = rng.uniform(own.loc[fcent, "allowed_low"], own.loc[fcent, "allowed_high"])
        mechanism.set_point(point)
        fcent_miss = max([abs(mechanism.gas.reaction(i).rate.fcent(row.anchor_K) - point[index])
                          for index, row in own[fcent].iterrows()
                          for i, _ in mechanism.by_key[row.key] if i in mechanism.labels] or [0.0])
        print(f"{name}: rates at the published point vs the native model: largest miss {miss_published:.1e} -> "
              f"{'pass' if miss_published <= RATE_LIMIT else 'FAIL'}; at a random point vs the native model changed by "
              f"this check: {miss_point:.1e} -> {'pass' if miss_point <= RATE_LIMIT else 'FAIL'}; F_cent at the anchors: "
              f"{fcent_miss:.1e} -> {'pass' if fcent_miss <= SAME_LIMIT else 'FAIL'}", flush=True)

        mechanism.set_point()
        for _, measurement in points.iterrows():
            delay, status = mechanism.ignition_delay(measurement)
            native_delay, _ = native.ignition_delay(measurement)
            simulate.STEPS_PER_DELAY *= FINE_FACTOR
            fine_delay, _ = mechanism.ignition_delay(measurement)
            simulate.STEPS_PER_DELAY //= FINE_FACTOR
            reference = (np.nan if measurement.signal_type == "relative concentration"
                         else pyteck_delay(native.model_file, measurement, native.gas))
            rows.append({"mechanism": name, "source": measurement.source, "temperature_K": measurement.temperature_K,
                         "pressure_atm": measurement.pressure_Pa / ct.one_atm, "signal": f"{measurement.signal_target} "
                         f"{measurement.signal_type}", "measured_s": measurement.delay_s, "simulated_s": delay,
                         "status": status, "native_s": native_delay, "fine_s": fine_delay, "pyteck_s": reference})
    table = pd.DataFrame(rows)
    table["own_miss"] = (table.simulated_s / table.native_s - 1).abs()
    table["pyteck_miss"] = (table.simulated_s / table.pyteck_s - 1).abs()
    table["step_miss"] = (table.simulated_s / table.fine_s - 1).abs()
    table["simulated_over_measured"] = table.simulated_s / table.measured_s
    simulate.OUT.mkdir(parents=True, exist_ok=True)
    table.to_csv(simulate.OUT / "check.csv", index=False)
    for label, column, limit in [("own delay vs the native model", "own_miss", OWN_LIMIT),
                                 ("delay vs PyTeCK", "pyteck_miss", PYTECK_LIMIT),
                                 (f"delay vs {FINE_FACTOR} times smaller steps", "step_miss", STEP_LIMIT)]:
        worst = table[column].max()
        print(f"{label}: largest relative miss {worst:.2e} (limit {limit:g}) -> {'pass' if worst <= limit else 'FAIL'}")
    print("\nreported, not a limit: simulated / measured delay at the published point (constant volume)")
    print(table.pivot(index=["source", "temperature_K", "signal"], columns="mechanism", values="simulated_over_measured")
          .round(2).to_string())
    print("status:", table.status.value_counts().to_dict())


if __name__ == "__main__":
    main()
