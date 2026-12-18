"""A test of the forward sensitivities of Cantera in place of central differences, for the ln k parameters of the walk.

The walk of step 8 needs S = d ln tau / d p for each measurement of the group and each active parameter. Now central
differences give S, with 2n simulations of each measurement. Cantera (CVODES) can integrate the sensitivities of the
state together with the state. Its parameter is a multiplier on the rate of one reaction, the same at every
temperature. This test asks two questions:
  1. How accurate is S from Cantera for the ln k parameters? A ln k parameter p_j changes ln k(T) by
     weight_j(T) = d_alpha + d_n ln T - d_eps / T (the Arrhenius-form change through a unit change at its anchor,
     parameter_space.arrhenius_offset). The multiplier changes ln k by the same amount at every T. Thus the test uses
     S_j = weight_j(T0) x d ln tau / d ln(multiplier), with T0 the initial temperature of the measurement. This is
     exact only when the temperature stays at T0 up to the ignition signal.
  2. What does it cost? The test measures the time of one run with sensitivities against one run without them.
The kinds ln k0, F_cent and the collider ratios have no reaction multiplier, thus the test does not include them.

The method, for one measurement at the start point of the group:
  a. The run is the run of simulate.Mechanism.ignition_delay, with the sensitivities of every reaction of the keys of
     the ln k parameters (also its duplicates).
  b. At each time step, the derivative of the signal follows from the normalized sensitivities of Cantera
     (d ln y / d ln multiplier): for a concentration, d ln c = d ln m - d ln V + d ln Y; for the pressure,
     d ln P = d ln m - d ln V + d ln T + sum_k (Y_k / W_k) d ln Y_k / sum_k (Y_k / W_k).
  c. d tau / d ln(multiplier) is the derivative of simulate.signal_time on the trace s + e ds, by a central difference
     in e with e = LINEAR_STEP. The trace is linear in e, thus this difference has no error of the simulation.
  d. The reference is S by central differences with the steps h of step 7, the method of the walk.
The error is given as in step 7: (S_cantera - S_central) x (allowed width) / u, the error of the linear change of the
delay, in uncertainties of the measurement, when the parameter moves over its allowed range.

This test writes <out>/cantera_sensitivity_test.csv (one row per measurement and parameter) and prints a summary.
run (from k_ranges): K_RANGES_JOB=JOB_FILE python -m checks.check_cantera_sensitivities [MECHANISM] [COUNT]
"""
import json
import sys
import time

import cantera as ct
import numpy as np
import pandas as pd

from minimal import core
from minimal import fit_test
from minimal import job
from minimal import parameter_space as space
from minimal import problem as pr
from minimal import sensitivities as sens
from minimal import simulate
from minimal import walk_to_corners

MEASUREMENT_COUNT = 50
SEED = 0
LINEAR_STEP = 1e-6


def signal_derivative(reactor, gas, network, target):
    """Return the signal and its derivative with respect to each sensitivity parameter (ln multiplier) at this time."""
    S = network.sensitivities()                      # d ln y / d ln multiplier, (variables x parameters)
    d_mass, d_volume = S[reactor.component_index("mass")], S[reactor.component_index("volume")]
    if target is None:
        moles = gas.Y / gas.molecular_weights
        d_species = S[[reactor.component_index(s) for s in gas.species_names]]
        d_ln = d_mass - d_volume + S[reactor.component_index("temperature")] + moles @ d_species / moles.sum()
        return gas.P, gas.P * d_ln
    value = gas.concentrations[target]
    d_ln = d_mass - d_volume + S[reactor.component_index(gas.species_name(target))]
    return value, value * d_ln


def delay_and_derivatives(model, measurement, reactions):
    """Return the delay, d tau / d ln(multiplier) of each reaction in reactions, and the time of the run. The run is
    the run of simulate.Mechanism.ignition_delay (keep the two in step), with sensitivities."""
    gas = model.gas
    mixture = {space.species_name(gas, s): x for s, x in json.loads(measurement.mixture).items()}
    target = None if measurement.signal_target == "pressure" else gas.species_index(measurement.signal_target)
    gas.TPX = measurement.temperature_K, measurement.pressure_Pa, mixture
    key = (measurement.file, measurement["index"])
    if key not in model.equilibria:
        model.ignition_delay(measurement)                # fills the equilibrium of this measurement
        gas.TPX = measurement.temperature_K, measurement.pressure_Pa, mixture
    temperature_rise, signal_rise = model.equilibria[key]
    began = time.perf_counter()
    reactor = ct.IdealGasReactor(gas, clone=False)
    wall = model.pressure_rise_wall(reactor, measurement)
    network = ct.ReactorNet([reactor])
    for i in reactions:
        reactor.add_sensitivity_reaction(i)
    network.max_time_step = measurement.delay_s / simulate.STEPS_PER_DELAY
    network.atol = simulate.ABSOLUTE_TOLERANCE
    initial_signal = gas.P if target is None else gas.concentrations[target]
    times, values, derivatives = [0.0], [initial_signal], [np.zeros(len(reactions))]
    ignition, end = None, simulate.END_FACTOR * measurement.delay_s
    highest, highest_time = initial_signal, 0.0
    while network.time < end:
        network.step()
        value, derivative = signal_derivative(reactor, gas, network, target)
        times.append(network.time)
        values.append(value)
        derivatives.append(derivative)
        if ignition is None and reactor.T > measurement.temperature_K + simulate.IGNITION_FRACTION * temperature_rise:
            ignition = network.time
            end = min(end, simulate.AFTER_IGNITION * ignition)
        if values[-1] > highest:
            highest, highest_time = values[-1], network.time
        elif (values[-1] < (1 - simulate.SIGNAL_DROP) * highest
              and network.time >= simulate.AFTER_IGNITION * highest_time
              and highest - initial_signal >= simulate.IGNITION_FRACTION * signal_rise):
            break
    seconds = time.perf_counter() - began
    del wall
    times, values, derivatives = np.array(times), np.array(values), np.array(derivatives)
    delay = simulate.signal_time(times, values, measurement.signal_type, measurement.signal_amount)[0]
    d_tau = np.array([(simulate.signal_time(times, values + LINEAR_STEP * derivatives[:, j], measurement.signal_type,
                                            measurement.signal_amount)[0]
                       - simulate.signal_time(times, values - LINEAR_STEP * derivatives[:, j], measurement.signal_type,
                                              measurement.signal_amount)[0]) / (2 * LINEAR_STEP)
                      for j in range(len(reactions))])
    return delay, d_tau, seconds


def sensitivity_rows(name, point, rows, keys):
    """For each measurement in rows: d ln tau / d ln(multiplier of the key) for each key, and the time of a run with
    and without sensitivities. Runs in a process of the pool."""
    model = fit_test.mechanism(name)
    model.set_point(point)
    members = {key: [i for i, _ in model.by_key[key]] for key in keys}
    reactions = sorted({i for i in sum(members.values(), [])})
    results = []
    for index, measurement in rows.iterrows():
        began = time.perf_counter()
        plain_delay, _ = model.ignition_delay(measurement)
        plain_seconds = time.perf_counter() - began
        delay, d_tau, seconds = delay_and_derivatives(model, measurement, reactions)
        by_reaction = dict(zip(reactions, d_tau / delay))
        results.append({"row": index, "plain_delay": plain_delay, "delay": delay, "plain_seconds": plain_seconds,
                        "sensitivity_seconds": seconds, "reactions": len(reactions),
                        "d_ln_tau": {key: sum(by_reaction[i] for i in members[key]) for key in keys}})
    return results


def main(name, count):
    out = job.OUT
    problem, start = walk_to_corners.group_problem(name, out)
    chosen = np.random.default_rng(SEED).choice(len(problem.u), size=min(count, len(problem.u)), replace=False)
    problem = pr.with_measurements(problem, problem.measurements.index[np.sort(chosen)])
    ln_k = np.flatnonzero(problem.kinds == "ln k")
    table = problem.parameters.loc[problem.rows[ln_k]]
    keys = list(dict.fromkeys(table.key))
    point = fit_test.point_of(problem.parameters, name, problem.rows, start)
    print(f"{name}: {len(ln_k)} ln k parameters of {len(problem.rows)} ({len(keys)} keys), {len(problem.u)} "
          f"measurements", flush=True)
    with fit_test.simulation_pool() as pool:
        # the reference: central differences at the start point, as in the walk
        steps = np.full(len(ln_k), sens.STEP_LN)
        moved = [start + s * h * np.eye(len(start))[k] for k, h in zip(ln_k, steps) for s in (1, -1)]
        miss = pr.misses(pool, problem, np.array(moved))
        central = ((miss[0::2] - miss[1::2]) / (2 * steps[:, None])).T         # measurements x ln k parameters
        chunks = [c for c in np.array_split(problem.measurements.index.to_numpy(), fit_test.WORKERS) if len(c)]
        parts = pool.map(sensitivity_rows, [name] * len(chunks), [point] * len(chunks),
                         [problem.measurements.loc[c] for c in chunks], [keys] * len(chunks))
        found = pd.DataFrame([r for part in parts for r in part]).set_index("row").loc[problem.measurements.index]
    rows = []
    for j, k in enumerate(ln_k):
        entry = problem.parameters.loc[problem.rows[k]]
        anchors = problem.parameters.query("key == @entry.key and kind == 'ln k'").anchor_K.to_numpy()
        unit = (anchors == entry.anchor_K).astype(float)
        d_alpha, d_n, d_eps = space.arrhenius_offset(anchors, unit)
        width = problem.width[k]
        for m, (index, measurement) in enumerate(problem.measurements.iterrows()):
            t0 = measurement.temperature_K
            weight = d_alpha + d_n * np.log(t0) - d_eps / t0
            cantera = weight * found.loc[index, "d_ln_tau"][entry.key]
            rows.append({"parameter_row": problem.rows[k], "key": entry.key, "anchor_K": entry.anchor_K,
                         "measurement_row": index, "temperature_K": t0, "signal_type": measurement.signal_type,
                         "signal_target": measurement.signal_target, "weight": weight, "central": central[m, j],
                         "cantera": cantera,
                         "error_in_u": (cantera - central[m, j]) * width / problem.u[m],
                         "central_in_u": central[m, j] * width / problem.u[m]})
    result = pd.DataFrame(rows)
    result.to_csv(out / "cantera_sensitivity_test.csv", index=False, float_format=core.FULL_PRECISION)
    error, size = result.error_in_u.abs(), result.central_in_u.abs()
    print(f"\nDelay of the sensitivity run against the plain run: largest |ln ratio| "
          f"{np.max(np.abs(np.log(found.delay / found.plain_delay))):.2e}")
    print(f"Error of S (Cantera - central) over the allowed range, in u: median {error.median():.3g}, "
          f"90 % {error.quantile(0.9):.3g}, largest {error.max():.3g}; the size of S itself: median "
          f"{size.median():.3g}")
    print(f"Relative error where |S| over the range is above 0.1 u: median "
          f"{(error / size)[size > 0.1].median():.3g}, 90 % {(error / size)[size > 0.1].quantile(0.9):.3g}")
    print(result.assign(abs_error=error).groupby("signal_type").abs_error.describe()[["count", "50%", "max"]])
    ratio = found.sensitivity_seconds / found.plain_seconds
    print(f"Time: a run with {int(found.reactions.iloc[0])} sensitivity parameters takes {ratio.median():.2f} times a "
          f"plain run (median; 10 % to 90 %: {ratio.quantile(0.1):.2f} to {ratio.quantile(0.9):.2f}). Central "
          f"differences for the {len(ln_k)} ln k parameters take {2 * len(ln_k)} plain runs.")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "Burke H2",
         int(sys.argv[2]) if len(sys.argv) > 2 else MEASUREMENT_COUNT)
