"""The drivers of the steps of the minimal code: one function for each step.

Each driver reads the files of the steps before it, calls the functions of its step module and writes the files of
its step. The step modules have the computation only. run.py runs the drivers from the command line.

| Step | Driver | Step module | It writes |
|---|---|---|---|
| 1 | read_measurements | measurements.py | results/measurements.csv, results/left_out_points.csv |
| 2 | cut_mechanisms | core.py | results/core/<mechanism>.yaml |
| 3 | put_atct_enthalpies | thermo.py | results/thermo/atct.csv, changes.csv, <mechanism>.yaml |
| 4 | write_parameter_space | parameter_space.py; with rate_network: true also rate_studies.py, rate_network.py | results/parameters/parameters.csv, zero_rates.csv; results/network/ |
| 5 | simulate_one_measurement | simulate.py | nothing; it prints one delay |
| 6 | test_published_fit | fit_test.py | results/fit_test/<mechanism>.csv |
| 7 | screen_sensitivities | sensitivities.py | results/sensitivities/<mechanism>.npz, <mechanism>_screening.csv |
| 8, part 1 | find_largest_group | largest_group.py | <out>/<mechanism>_group.npz |
| 8, part 2 | walk_to_all_corners | walk_to_corners.py | <out>/<mechanism>_corners.npz, <out>/<mechanism>_walks/ |
| 9 | write_verified_ranges | verified_range.py | <out>/<mechanism>_verified.csv, _verified_points.npz |
| 9.2 | widen_allowed_ranges | widen_allowed.py (with steps 8.2 and 9 in a loop) | <out>/<mechanism>_allowed.csv, _widenings.csv |
| 10 | write_proven_ranges | proven_range.py | <out>/<mechanism>_proven.csv, _region.npz |
"""
import time
from pathlib import Path

import cantera as ct
import cvxpy as cp
import numpy as np
import pandas as pd
import yaml

from minimal import core
from minimal import fit_test
from minimal import largest_group
from minimal import measurements
from minimal import nagy2015
from minimal import parameter_space as space
from minimal import problem as pr
from minimal import proven_range
from minimal import rate_network
from minimal import sensitivities as sens
from minimal import simulate
from minimal import thermo
from minimal import verified_range
from minimal import walk_to_corners
from minimal import widen_allowed


def read_measurements(folder, out):
    """Step 1: read the measurements of the experiments of the job from the ChemKED files in folder into one table."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    every, points_in_files, experiments = measurements.read(folder)
    print(every)
    print(points_in_files)
    table, left_out = measurements.leave_out(every)
    print(left_out['delay_s'])
    print("the experiments in the data (available_experiments.csv):")
    print(experiments.to_string(index=False))

    table.to_csv(out / "measurements.csv", index=False)
    left_out.to_csv(out / "left_out_points.csv", index=False)
    experiments.to_csv(out / "available_experiments.csv", index=False)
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


def cut_mechanisms():
    """Step 2: cut each mechanism to the species and reactions of the measured mixtures (its core)."""
    core.OUT.mkdir(parents=True, exist_ok=True)
    mixtures = core.mixture_species(pd.read_csv(core.MEASUREMENTS))
    print('Experimental mixture: ', mixtures)
    cores = {}
    for name in core.MECHANISMS:
        cores[name] = core.core_model(name, mixtures)
        for i, r in enumerate(cores[name].reactions()):
            print(i, r.equation, r.rate.input_data)
        cores[name].write_yaml(str(core.core_file(name)), skip_user_defined=True)
        print(f"{name}: full {len(ct.Species.list_from_file(str(core.source_file(name))))} species -> core "
              f"{cores[name].n_species} species, {cores[name].n_reactions} reactions", flush=True)
    found = core.keys(cores)
    table = pd.DataFrame([{"mechanism": name, "core index": i, "equation": r.equation, "key": found[(name, i)][0],
                           "direction": found[(name, i)][1]}
                          for name, gas in cores.items() for i, r in enumerate(gas.reactions())])
    print('Mechanism core', table)
    table.to_csv(core.OUT / "reactions.csv", index=False)          # step 4 reads this table


def put_atct_enthalpies():
    """Step 3: put the ATcT enthalpy of formation of each species into each core."""
    thermo.OUT.mkdir(parents=True, exist_ok=True)
    atct = thermo.atct_table()
    atct.to_csv(thermo.OUT / "atct.csv")
    print(atct[["atct_id", "version", "dfH_298_kJ_per_mol", "uncertainty_kJ_per_mol"]].to_string(), "\n")
    changes = []
    for name in core.MECHANISMS:
        text, rows = thermo.with_atct(name, atct)
        (thermo.OUT / core.core_file(name).name).write_text(
            yaml.safe_dump(text, sort_keys=False, default_flow_style=None, width=120))
        changes += rows
    changes = pd.DataFrame(changes)
    changes.to_csv(thermo.OUT / "changes.csv", index=False)
    print(changes.pivot(index="formula", columns="mechanism", values="shift_kJ_per_mol").round(3).to_string())


def rate_network_of(gases, reactions, anchors, colliders):
    """Part of step 4 when parameters.rate_network is true: read the direct and theory studies, make the blocks,
    solve the rate network and write its files to results/network/. Return the network."""
    space.NETWORK_OUT.mkdir(parents=True, exist_ok=True)
    network, blocks, found, own_studies, skipped = space.solved_network(gases, reactions, anchors, colliders)

    pd.DataFrame(skipped, columns=["file", "reason"]).to_csv(space.NETWORK_OUT / "skipped_files.csv", index=False)
    pd.DataFrame([item for b in blocks for item in b.left_out], columns=["file", "temperature_K", "reason"]).to_csv(
        space.NETWORK_OUT / "left_out_values.csv", index=False)
    position = {id(b): i for i, b in enumerate(network.used)}
    block_rows = []
    for b in blocks:
        i = position.get(id(b))
        unknowns = network.index(b.key, b.kind)
        block_rows.append({
            "source": b.source, "key": b.key, "kind": b.kind, "class": b.study_class, "files": " ".join(b.files),
            "method": b.method, "values": len(b.temperature),
            "lowest_K": b.temperature.min() if len(b.temperature) else np.nan,
            "highest_K": b.temperature.max() if len(b.temperature) else np.nan,
            "u_sys_median": float(np.median(2 * b.systematic)) if len(b.systematic) else np.nan,
            "u_sys_from": b.u_sys_from,
            "point_sigma_median": float(np.median(b.point_sigma)) if len(b.point_sigma) else np.nan,
            "uncertainty_factor": network.factor[i] if i is not None else np.nan,
            "test": network.test[i] if i is not None else np.nan,
            "largest_share": network.share[i][unknowns].max() if i is not None else np.nan,
            "left_out_values": len(b.left_out)})
    pd.DataFrame(block_rows).to_csv(space.NETWORK_OUT / "blocks.csv", index=False, float_format="%.6g")
    value_rows = []
    for r, (key, kind) in enumerate(network.rates):
        for a, anchor in enumerate(anchors):
            j = 3 * r + a
            leader = int(np.argmax(network.share[:, j]))
            value_rows.append({"key": key, "kind": kind, "anchor_K": anchor, "covered": network.covered[j],
                               "value": network.value[j], "sigma": np.sqrt(network.covariance[j, j]),
                               "weak_share": network.weak_share[j], "largest_source": network.used[leader].source,
                               "largest_share": network.share[leader, j]})
    pd.DataFrame(value_rows).to_csv(space.NETWORK_OUT / "values.csv", index=False, float_format="%.6g")
    offenders = network_offenders(network)
    offenders.to_csv(space.NETWORK_OUT / "offenders.csv", index=False, float_format="%.6g")
    network_provenance(network, anchors).to_csv(space.NETWORK_OUT / "provenance.csv", index=False,
                                                float_format="%.6g")
    print(f"rate network: {len(found)} ReSpecTh studies and {len(own_studies)} studies of the input file on core keys, "
          f"{len(skipped)} files skipped; {len(network.used)} blocks with values on {len(network.rates)} rates; "
          f"{network.adjustments} adjustments of the worst offender, {len(offenders)} blocks with a larger uncertainty "
          f"(largest factor {network.factor.max():.2f}; results/network/offenders.csv)")
    for row in offenders.head(LOGGED_OFFENDERS).to_dict("records"):
        print(f"rate network:   offender {row['source']} ({row['key']}, {row['kind']}, {row['class']}, "
              f"{row['values']} values): factor {row['uncertainty_factor']:.2f}, test value {row['first_test']:.2f} "
              f"at the start")
    return network


LOGGED_OFFENDERS = 5          # the offenders with the largest factors that step 4 names in its output
SHOWN_SHARE = 1e-3            # provenance.csv lists a block when its share is at least this


def network_offenders(network):
    """Return the table of the offenders: the blocks whose uncertainty the worst-offender loop made larger, with the
    largest factor first. first_test is the test value q_b before the first adjustment; adjustments is the number of
    steps of rate_network.OFFENDER_STEP on the block."""
    rows = []
    for i, b in enumerate(network.used):
        if network.factor[i] <= 1:
            continue
        rows.append({"source": b.source, "key": b.key, "kind": b.kind, "class": b.study_class,
                     "files": " ".join(b.files), "values": len(b.temperature), "lowest_K": b.temperature.min(),
                     "highest_K": b.temperature.max(), "u_sys_from": b.u_sys_from,
                     "first_test": network.first_test[i],
                     "adjustments": int(round(np.log(network.factor[i]) / np.log(rate_network.OFFENDER_STEP))),
                     "uncertainty_factor": network.factor[i], "final_test": network.test[i]})
    columns = ["source", "key", "kind", "class", "files", "values", "lowest_K", "highest_K", "u_sys_from",
               "first_test", "adjustments", "uncertainty_factor", "final_test"]
    return pd.DataFrame(rows, columns=columns).sort_values("uncertainty_factor", ascending=False)


def network_provenance(network, anchors):
    """Return the provenance table: for each rate, the share of each block in the variance of ln k at each covered
    anchor and of the apparent activation energy Ea = R (ln k_b - ln k_a) / (1/T_a - 1/T_b) between two neighbouring
    covered anchors (rate_network.shares_along). A block is listed when its share is at least SHOWN_SHARE; the weak
    term has one row (source 'weak term'). Blocks of other rates have no share."""
    gas_constant_kcal = ct.gas_constant / 4.184e6                  # kcal/mol/K
    rows = []
    for r, (key, kind) in enumerate(network.rates):
        quantities = []
        for a, anchor in enumerate(anchors):
            if network.covered[3 * r + a]:
                c = np.zeros(len(network.value))
                c[3 * r + a] = 1.0
                quantities.append((f"ln k at {anchor:g} K", anchor, anchor, "ln k", c))
        for a in range(len(anchors) - 1):
            if network.covered[3 * r + a] and network.covered[3 * r + a + 1]:
                factor = gas_constant_kcal / (1 / anchors[a] - 1 / anchors[a + 1])
                c = np.zeros(len(network.value))
                c[3 * r + a + 1], c[3 * r + a] = factor, -factor
                quantities.append((f"Ea between {anchors[a]:g} and {anchors[a + 1]:g} K", anchors[a], anchors[a + 1],
                                   "kcal/mol", c))
        for quantity, low, high, units, c in quantities:
            value, sigma = c @ network.value, float(np.sqrt(c @ network.covariance @ c))
            shares, weak = rate_network.shares_along(network, c)
            common = {"key": key, "kind": kind, "quantity": quantity, "low_K": low, "high_K": high, "units": units,
                      "value": value, "sigma": sigma}
            for i in np.argsort(-shares):
                if shares[i] < SHOWN_SHARE:
                    break
                b = network.used[i]
                rows.append({**common, "source": b.source, "class": b.study_class, "values": len(b.temperature),
                             "lowest_K": b.temperature.min(), "highest_K": b.temperature.max(),
                             "uncertainty_factor": network.factor[i], "share": shares[i]})
            rows.append({**common, "source": "weak term", "class": "", "values": 0, "lowest_K": np.nan,
                         "highest_K": np.nan, "uncertainty_factor": np.nan, "share": weak})
    return pd.DataFrame(rows)


def write_parameter_space():
    """Step 4: the parameters of each mechanism at the anchor temperatures, and their allowed ranges."""
    space.OUT.mkdir(parents=True, exist_ok=True)
    reactions = pd.read_csv(core.OUT / "reactions.csv")
    measured = pd.read_csv(core.MEASUREMENTS)
    anchors = space.anchor_temperatures(measured)
    reference, other_colliders = space.colliders(measured)
    reverse_nagy_keys = [key for (key, _), row in nagy2015.TABLE_2.items() if row[1] < 0]

    rows, zero_rates, ln_kc = [], [], {key: [] for key in reverse_nagy_keys}
    gases = {}
    for name in core.MECHANISMS:
        gas = space.load_core_with_atct(name)
        by_key = space.core_reactions_by_key(reactions, name)
        gases[name] = (gas, by_key)
        values, zero = space.published_values(gas, by_key, anchors, reference, other_colliders)
        rows += [(name, *row) for row in values]
        zero_rates += [(name, *rate) for rate in zero]
        for key in reverse_nagy_keys:
            ln_kc[key].append(space.ln_kc_of(gas, by_key[key], key, anchors))

    long = pd.DataFrame(rows, columns=["mechanism", "key", "kind", "anchor_K", "units", "value"])
    table = long.pivot(index=["key", "kind", "anchor_K", "units"], columns="mechanism", values="value").reset_index()
    # The row order is fixed: for each key, the rate parameters first and then the collider ratios, each group in
    # alphabetical order of the kind. Later steps refer to a parameter by its row in parameters.csv.
    table = (table.assign(is_ratio=table["kind"].map(space.is_collider_ratio))
             .sort_values(["key", "is_ratio", "kind", "anchor_K"]).drop(columns="is_ratio").reset_index(drop=True))
    space.add_allowed_ranges(table, {key: np.mean(values, axis=0) for key, values in ln_kc.items()})
    columns = list(space.COLUMNS)
    if space.RATE_NETWORK:
        network = rate_network_of(gases, reactions, anchors, [reference, *other_colliders])
        outside = space.add_network_ranges(table, network, anchors, reference, space.NETWORK_SIGMAS)
        columns += ["network_value", "network_sigma", "network_low", "network_high"]
        pd.DataFrame(outside, columns=["mechanism", "key", "kind", "anchor_K", "published", "network_value",
                                       "network_sigma"]).assign(
            sigmas_from_network=lambda d: (d.published - d.network_value) / d.network_sigma).to_csv(
            space.NETWORK_OUT / "published_outside.csv", index=False)
        print(f"rate network: {table.network_value.notna().sum()} anchors covered; {len(outside)} published values "
              f"outside their network range (results/network/published_outside.csv)")
    table[columns].to_csv(space.OUT / "parameters.csv", index=False)
    pd.DataFrame(zero_rates, columns=["mechanism", "key", "kind"]).to_csv(space.OUT / "zero_rates.csv", index=False)

    print(f"anchors {', '.join(f'{t:.0f}' for t in anchors)} K; reference collider {reference}; "
          f"other colliders {', '.join(other_colliders)}")
    print("published k0 zero, no parameter: " + ("; ".join(f"{m}: {k} {d}" for m, k, d in zero_rates) or "none"))
    for key, values in ln_kc.items():
        print(f"ln Kc of {key}, for its reverse Nagy row: largest spread between the mechanisms "
              f"{np.ptp(values, axis=0).max():.4f}")
    group = table["kind"].where(~table["kind"].map(space.is_collider_ratio), "collider ratios")
    for kind, part in table.groupby(group, sort=False):
        print(f"{kind}: {part.groupby(['key', 'kind']).ngroups} rates, {len(part)} parameters; "
              + "; ".join(f"{name} {part[name].notna().sum()}" for name in core.MECHANISMS))
    print(f"all: {len(table)} parameters; " + "; ".join(f"{name} {table[name].notna().sum()}" for name in core.MECHANISMS)
          + f"; a Nagy range at {(table.nagy != '').sum()} anchors, wider than the rule at "
          + f"{((table.nagy_low < table.rule_low) | (table.nagy_high > table.rule_high)).sum()}")


def simulate_one_measurement(name, row):
    """Step 5: print the delay of one measurement (a row of results/measurements.csv) at the published point."""
    parameters = pd.read_csv(space.OUT / "parameters.csv")
    measurement = pd.read_csv(core.MEASUREMENTS).iloc[row]
    mechanism = simulate.Mechanism(name, parameters)
    mechanism.set_point()
    delay, status = mechanism.ignition_delay(measurement)
    print(f"{name}, {measurement.source} {measurement.temperature_K:.0f} K, {measurement.pressure_Pa / 101325:.2f} atm, "
          f"signal {measurement.signal_target} {measurement.signal_type}: simulated {delay * 1e6:.2f} us ({status}), "
          f"measured {measurement.delay_s * 1e6:.2f} us")


def test_published_fit(names):
    """Step 6: simulate every measurement at the published point of each mechanism, and apply the fit test."""
    fit_test.OUT.mkdir(parents=True, exist_ok=True)
    measured = pd.read_csv(core.MEASUREMENTS)
    for name in names:
        start = time.perf_counter()
        table = fit_test.misses(name, measured)
        table.to_csv(fit_test.OUT / f"{core.core_file(name).stem}.csv", index_label="row")
        ok = table.status == "ok"
        print(f"{name}: {len(table)} measurements in {time.perf_counter() - start:.0f} s "
              f"(one simulation: median {table.seconds.median() * 1e3:.0f} ms, 95 % "
              f"{table.seconds.quantile(0.95) * 1e3:.0f} ms); "
              f"status {table.status.value_counts().to_dict()}; fit {int(table.fits.sum())} of {int(ok.sum())} "
              f"({table.fits.sum() / ok.sum():.0%}); median |miss| "
              f"{table.miss_in_uncertainties.abs().median():.2f} uncertainties (2 sigma)", flush=True)


def screen_sensitivities(names):
    """Step 7: S = d ln tau / d p of every parameter at the published point, and the active parameters."""
    sens.OUT.mkdir(parents=True, exist_ok=True)
    parameters = pd.read_csv(space.OUT / "parameters.csv")
    measured = pd.read_csv(core.MEASUREMENTS)
    for name in names:
        start = time.perf_counter()
        base = pd.read_csv(fit_test.OUT / f"{core.core_file(name).stem}.csv", index_col="row").loc[measured.index]
        own, steps, delays, status, seconds = sens.perturbed_delays(name, parameters, measured)
        ln_base = np.log(base.simulated_s.to_numpy())
        forward = (np.log(delays[+1]) - ln_base) / steps[:, None]
        backward = (ln_base - np.log(delays[-1])) / steps[:, None]
        central = (np.log(delays[+1]) - np.log(delays[-1])) / (2 * steps[:, None])
        width = (own.allowed_high - own.allowed_low).to_numpy()
        linear_change = central * width[:, None] / measured.uncertainty_2sigma.to_numpy()[None, :]
        largest_linear_change = np.nanmax(np.abs(linear_change), axis=1)
        stem = core.core_file(name).stem
        np.savez_compressed(sens.OUT / f"{stem}.npz", parameter_rows=own.index.to_numpy(),
                            measurement_rows=measured.index.to_numpy(), steps=steps, forward=forward,
                            backward=backward, central=central, linear_change=linear_change, seconds=seconds)
        own.assign(largest_linear_change=largest_linear_change, active=largest_linear_change > sens.ACTIVE_LIMIT,
                   point_of_largest_change=np.nanargmax(np.abs(linear_change), axis=1))[
            ["key", "kind", "anchor_K", "allowed_low", "allowed_high", "largest_linear_change", "active",
             "point_of_largest_change"]
        ].to_csv(sens.OUT / f"{stem}_screening.csv", index_label="parameter_row")
        singular = np.linalg.svd(np.nan_to_num(linear_change), compute_uv=False)
        print(f"{name}: {len(own)} parameters x {len(measured)} measurements in {time.perf_counter() - start:.0f} s "
              f"(one simulation: median {np.median(seconds) * 1e3:.0f} ms, mean {seconds.mean() * 1e3:.0f} ms); "
              f"status {status}; active (largest_linear_change > {sens.ACTIVE_LIMIT}): "
              f"{int((largest_linear_change > sens.ACTIVE_LIMIT).sum())}; largest singular values "
              f"{np.round(singular[:8], 1).tolist()}", flush=True)


def find_largest_group(names, active_limit, out, parameter_rows=None, measurement_rows=None):
    """Step 8, part 1: the largest group of measurements that fit together, and the start point."""
    out.mkdir(parents=True, exist_ok=True)
    with fit_test.simulation_pool() as pool:
        for name in names:
            problem = pr.problem_of(name, parameter_rows, measurement_rows, active_limit)
            print(f"{name}: {len(problem.rows)} active parameters, {len(problem.u)} measurements", flush=True)
            start, miss, history = largest_group.search(pool, problem, lambda text: print(f"{name}:{text}", flush=True))
            group = pr.fits(miss, problem)
            np.savez(out / f"{problem.stem}_group.npz", parameter_rows=problem.rows,
                     measurement_rows=problem.measurements.index.to_numpy(), start=start, group=group, miss=miss,
                     history=np.array(history))
            print(f"{name}: the group has {int(group.sum())} of {len(group)} measurements; measurements that fit "
                  f"after each kept round: {history}", flush=True)


def known_points(problem, walks, start, start_miss):
    """Return the known points of F and the misses of the group there: the start point (row 0) and the corner of each
    walk file in the folder walks that fits the whole group. These are the points of the verified range of step 9.
    Also return the allowed limits under which each point was found (one row per point): the limits that the walk
    file records (allowed_low, allowed_high), and the step-4 limits for the start point and for a file without them."""
    step4 = (problem.parameters.allowed_low[problem.rows].to_numpy(),
             problem.parameters.allowed_high[problem.rows].to_numpy())
    points, misses, found_low, found_high = [start], [start_miss], [step4[0]], [step4[1]]
    for k in range(len(problem.rows)):
        for side in ("low", "high"):
            walk_file = walks / f"parameter_{k}_{side}.npz"
            if walk_file.exists():
                saved = np.load(walk_file)
                if pr.fits(saved["corner_miss"], problem).all():
                    points.append(saved["corner"])
                    misses.append(saved["corner_miss"])
                    found_low.append(saved["allowed_low"] if "allowed_low" in saved else step4[0])
                    found_high.append(saved["allowed_high"] if "allowed_high" in saved else step4[1])
    return np.array(points), np.array(misses), np.array(found_low), np.array(found_high)


def continued_walk(pool, problem, walk_file, saved, begin, begin_miss, k, sign, report, fresh_rounds=False):
    """Continue the earlier walk of the file walk_file (its arrays are saved) from the known point begin, and write
    the file again. Return the corner, the misses there, the rounds and the direct simulations of both walks, and the
    reason for the stop. With fresh_rounds (a walk after a widening of step 9.2), the walk can do most_rounds new
    rounds; otherwise most_rounds counts the rounds of the earlier walk too. The file records the allowed limits of
    the problem (allowed_low, allowed_high), under which the new corner was found.

    The new file has the simulations of both walks (the call numbers of the new walk come after those of the earlier
    walk). It also keeps each earlier corner, its rounds and its reason (earlier_corners, earlier_rounds,
    earlier_reasons) and each point where a continuation began (begin_points). The file is written under another name
    first and then renamed, thus an interruption does not leave a broken file."""
    n, m = len(problem.rows), len(problem.u)
    with pr.recording() as record:
        p, miss, rounds, simulations, reason = walk_to_corners.walk(
            pool, problem, begin, begin_miss, None, k, sign, report=report,
            done_rounds=0 if fresh_rounds else int(saved["rounds"]))
    if fresh_rounds:
        rounds += int(saved["rounds"])
    points, misses, calls = record.arrays(n, m)
    if sign * (p[k] - begin[k]) > 0:
        raise RuntimeError(f"parameter {k}: the continued walk went back from {begin[k]} to {p[k]}")
    first_call = int(saved["call"].max()) + 1 if saved["call"].size else 0
    record_of = {
        "points": np.vstack([saved["points"], points]), "misses": np.vstack([saved["misses"], misses]),
        "call": np.concatenate([saved["call"], calls + first_call]), "corner": p, "corner_miss": miss,
        "rounds": rounds, "simulations": int(saved["simulations"]) + simulations, "reason": reason,
        "earlier_corners": np.vstack([saved.get("earlier_corners", np.empty((0, n))), saved["corner"][None, :]]),
        "earlier_rounds": np.append(saved.get("earlier_rounds", np.empty(0, dtype=int)), int(saved["rounds"])),
        "earlier_reasons": np.append(saved.get("earlier_reasons", np.empty(0, dtype=str)), str(saved["reason"])),
        "begin_points": np.vstack([saved.get("begin_points", np.empty((0, n))), begin[None, :]]),
        "allowed_low": problem.low, "allowed_high": problem.high}
    partial = walk_file.with_name(walk_file.stem + "_partial.npz")
    np.savez(partial, **record_of)
    partial.replace(walk_file)
    return p, miss, rounds, record_of["simulations"], reason


def walk_to_all_corners(names, out):
    """Step 8, part 2: the low and the high corner of each active parameter, by a walk from the start point.

    The folder <out>/<mechanism>_walks keeps every direct simulation of the step. start.npz has the misses and the
    slopes at the start point, with their simulations. One file for each walk, for example parameter_3_high.npz, has
    the points and the misses of all simulations of the walk, the number of the call of problem.misses for each point,
    and the corner with the rounds and the reason for the stop. Each file is written when its walk ends. When the step
    runs again (for example after the time limit of the cluster), it reads the files that exist and does not walk
    again. Thus the step can continue after an interruption.

    With continue_walks: true in the walk section of the job, an earlier walk can also continue
    (walk_to_corners.continuation): when it stopped at its largest number of rounds and most_rounds is now larger, or
    when its corner is short of a known point of F. The known points are the start point and the corners of the walk
    files when the step begins. A continued walk begins at the farthest known point on its side (the verified end of
    step 9), and continued_walk writes its file again. The corner of a continued walk is at the farthest known point or
    further, and its rounds are most_rounds or it stopped for another reason. Thus a job that runs again after an
    interruption does not continue the walk a second time, unless another continued walk found a point further on
    its side."""
    with fit_test.simulation_pool() as pool:
        for name in names:
            problem, start = walk_to_corners.group_problem(name, out)
            walks = out / f"{problem.stem}_walks"
            walks.mkdir(parents=True, exist_ok=True)
            print(f"{name}: {len(problem.rows)} active parameters, {len(problem.u)} measurements in the group",
                  flush=True)
            began, corners = time.perf_counter(), []
            # all walks start at the start point, thus they use the same slopes there
            start_file = walks / "start.npz"
            if start_file.exists():
                saved = np.load(start_file)
                if not np.array_equal(saved["start"], start):
                    raise RuntimeError(f"{start_file} has another start point; remove the folder {walks}")
                start_miss, start_slopes = saved["start_miss"], saved["start_slopes"]
                print(f"{name}: the misses and the slopes at the start point come from {start_file}", flush=True)
            else:
                with pr.recording() as record:
                    start_miss = pr.misses(pool, problem, start)[0]
                    start_slopes = pr.central_slopes(pool, problem, start)
                points, misses, calls = record.arrays(len(problem.rows), len(problem.u))
                np.savez(start_file, start=start, start_miss=start_miss, start_slopes=start_slopes, points=points,
                         misses=misses, call=calls)
            if not pr.fits(start_miss, problem).all():
                raise RuntimeError(f"{name}: the group does not fit at the start point")
            start_simulations = 2 * start_slopes.size
            widened = widen_allowed.allowed_path(out, problem.stem).exists()
            if walk_to_corners.CONTINUE_WALKS or widened:
                known, known_miss, found_low, found_high = known_points(problem, walks, start, start_miss)
                print(f"{name}: the walks can continue from {len(known)} known points of F (the start point and the "
                      f"corners of the walk files)", flush=True)
            for k in range(len(problem.rows)):
                for sign, side in ((1, "low"), (-1, "high")):
                    walk_file = walks / f"parameter_{k}_{side}.npz"
                    def report(text, k=k, side=side):
                        print(f"{name}:   parameter {k} {side}, {text}", flush=True)
                    if walk_file.exists():
                        saved = dict(np.load(walk_file))
                        p, miss, rounds = saved["corner"], saved["corner_miss"], int(saved["rounds"])
                        simulations, reason = int(saved["simulations"]), str(saved["reason"])
                        print(f"{name}:  parameter {k} {side} corner {p[k]:.4f} comes from {walk_file.name}",
                              flush=True)
                        begin, why, fresh = None, "", False
                        if walk_to_corners.CONTINUE_WALKS:
                            begin, why = walk_to_corners.continuation(problem, k, sign, p, rounds, reason, known)
                        if begin is None and widened:
                            begin, why = widen_allowed.continuation_after_widening(
                                problem, k, sign, known, found_low, found_high, walk_to_corners.END_TOLERANCE)
                            fresh = True
                        if begin is not None:
                            print(f"{name}:  parameter {k} {side} continues from known point {begin} "
                                  f"(p_k {known[begin, k]:.4f}) because {why}", flush=True)
                            p, miss, rounds, simulations, reason = continued_walk(
                                pool, problem, walk_file, saved, known[begin], known_miss[begin], k, sign,
                                report, fresh_rounds=fresh)
                            print(f"{name}:  parameter {k} {side} corner {p[k]:.4f}: {rounds} rounds in all, "
                                  f"{simulations} direct simulations in all; the walk stops because {reason}",
                                  flush=True)
                    else:
                        with pr.recording() as record:
                            p, miss, rounds, simulations, reason = walk_to_corners.walk(
                                pool, problem, start, start_miss, start_slopes, k, sign, report=report)
                        points, misses, calls = record.arrays(len(problem.rows), len(problem.u))
                        np.savez(walk_file, points=points, misses=misses, call=calls, corner=p, corner_miss=miss,
                                 rounds=rounds, simulations=simulations, reason=reason, allowed_low=problem.low,
                                 allowed_high=problem.high)
                        print(f"{name}:  parameter {k} {side} corner {p[k]:.4f}: {rounds} rounds, {simulations} "
                              f"direct simulations; the walk stops because {reason}", flush=True)
                    corners.append((k, sign, p, miss, rounds, simulations, reason))
            np.savez(out / f"{problem.stem}_corners.npz", parameter=np.array([c[0] for c in corners]),
                     side=np.array([c[1] for c in corners]), corner=np.array([c[2] for c in corners]),
                     miss=np.array([c[3] for c in corners]), rounds=np.array([c[4] for c in corners]),
                     simulations=np.array([c[5] for c in corners]), reason=np.array([c[6] for c in corners]),
                     start_simulations=start_simulations)
            print(f"{name}: {len(corners)} corners in {time.perf_counter() - began:.0f} s with "
                  f"{start_simulations + sum(c[5] for c in corners)} direct simulations ({start_simulations} for the "
                  f"slopes at the start point)", flush=True)


def write_verified_ranges(names, out):
    """Step 9: the verified range of each active parameter, from the start point and the corners."""
    with fit_test.simulation_pool() as pool:
        for name in names:
            problem, start = walk_to_corners.group_problem(name, out)
            corners = np.load(out / f"{problem.stem}_corners.npz")["corner"]
            points = np.vstack([start[None, :], corners])            # point 0 is the start point
            miss = pr.misses(pool, problem, points)
            # a point counts when every measurement of the group fits and, with priors, every row of the priors holds
            fit_all = pr.fits(miss, problem).all(axis=1)
            priors_hold = (problem.prior_rows.holds_at(points) if problem.prior_rows is not None
                           else np.ones(len(points), dtype=bool))
            counts = fit_all & priors_hold
            if not counts.any():
                raise SystemExit(f"{name}: no point fits the group and satisfies the priors; run step 8.1 again "
                                 "with the priors, so that the start point satisfies them")
            np.savez(out / f"{problem.stem}_verified_points.npz", point=points, miss=miss, counts=counts,
                     fit_all=fit_all, priors_hold=priors_hold)
            table = verified_range.verified_table(problem, points, counts)
            table = verified_range.mark_allowed_limits(problem, points, table, walk_to_corners.END_TOLERANCE)
            table = verified_range.mark_priors(problem, points, table, walk_to_corners.END_TOLERANCE)
            allowed_file = widen_allowed.allowed_path(out, problem.stem)
            limits = (pd.read_csv(allowed_file) if allowed_file.exists()
                      else widen_allowed.first_table(problem.parameters, problem.rows))
            table["low_limit_status"] = limits.low_status.to_numpy()
            table["high_limit_status"] = limits.high_status.to_numpy()
            table.to_csv(out / f"{problem.stem}_verified.csv", index=False, float_format=core.FULL_PRECISION)
            print(f"{name}: {int(fit_all.sum())} of {len(points)} points fit the whole group in direct simulation; "
                  f"{int(counts.sum())} of these also satisfy the priors", flush=True)
            print(table[["parameter_row", "kind", "key", "verified_low", "verified_high", "at_allowed_limit"]]
                  .round(4).to_string(index=False), flush=True)
            print(f"{name}: {verified_range.limit_summary(table)}", flush=True)


def widen_allowed_ranges(names, out):
    """Step 9.2: widen the allowed limits that hold an end of a verified range, until the data define the ends or the
    limits reach their caps (widen_allowed.py). Each pass of the loop continues the walks whose limits moved (step
    8.2), writes the verified ranges again (step 9), and widens the limits of the ends that are at their limit. The
    limits go to <out>/<mechanism>_allowed.csv, and each widening adds its rows to <out>/<mechanism>_widenings.csv.
    The step can run again after an interruption: the walks whose limits moved since their corner was found continue,
    and the others are read from their files."""
    if not widen_allowed.WIDEN_ALLOWED:
        print("step 9.2 does nothing: widen.widen_allowed is false in the job file", flush=True)
        return
    for name in names:
        problem, _ = walk_to_corners.group_problem(name, out)
        allowed_file = widen_allowed.allowed_path(out, problem.stem)
        history_file = out / f"{problem.stem}_widenings.csv"
        while True:
            walk_to_all_corners([name], out)
            write_verified_ranges([name], out)
            table = (pd.read_csv(allowed_file) if allowed_file.exists()
                     else widen_allowed.first_table(problem.parameters, problem.rows))
            verified = pd.read_csv(out / f"{problem.stem}_verified.csv", keep_default_na=False)
            if not np.array_equal(verified.parameter_row.to_numpy(), table.parameter_row.to_numpy()):
                raise RuntimeError(f"{name}: the verified table and {allowed_file.name} have other parameter rows")
            done = int(table.widenings.max())
            if done >= widen_allowed.MOST_WIDENINGS:
                print(f"{name}: the widening stops after {done} widenings (most_widenings); limits: "
                      f"{widen_allowed.summary(table)}", flush=True)
                break
            table, changes = widen_allowed.widened(table, verified)
            if not changes:
                print(f"{name}: no end can widen after {done} widenings; limits: {widen_allowed.summary(table)}",
                      flush=True)
                break
            table.to_csv(allowed_file, index=False, float_format=core.FULL_PRECISION)
            history = pd.DataFrame(changes)
            history.insert(0, "widening", done + 1)
            history.to_csv(history_file, mode="a", header=not history_file.exists(), index=False,
                           float_format=core.FULL_PRECISION)
            print(f"{name}: widening {done + 1}: {len(changes)} sides", flush=True)
            for c in changes:
                print(f"{name}:   row {c['parameter_row']} {c['kind']} {c['side']}: end {c['end']:.4f}, limit "
                      f"{c['old_limit']:.4f} -> {c['new_limit']:.4f} (step {c['step']:.4f}, {c['status']})",
                      flush=True)


def write_proven_ranges(names, out):
    """Step 10: the proven range of each active parameter in a region about the verified ranges."""
    with fit_test.simulation_pool() as pool:
        for name in names:
            problem, _ = walk_to_corners.group_problem(name, out)
            verified = pd.read_csv(out / f"{problem.stem}_verified.csv")
            n = len(problem.rows)
            middle, half, low_face_inside, high_face_inside = proven_range.region_of(problem, verified)
            # 2. the samples
            total = proven_range.SAMPLES_PER_TERM * (n + 1) * (n + 2) // 2
            held = total // proven_range.HELD_BACK_EVERY
            w = np.random.default_rng(proven_range.SEED).uniform(-1.0, 1.0, (total, n))
            held_back = np.arange(total) >= total - held
            began = time.perf_counter()
            miss = pr.misses(pool, problem, middle + half * w)
            print(f"{name}: {total} points ({held} held back) x {len(problem.u)} measurements in "
                  f"{time.perf_counter() - began:.0f} s", flush=True)
            # 3. the quadratics and epsilon
            c, b, A, epsilon = proven_range.fitted_quadratics(w, miss, held_back)
            wider = problem.u + epsilon
            print(f"{name}: epsilon / u: median {np.median(epsilon / problem.u):.3f}, largest "
                  f"{np.max(epsilon / problem.u):.3f}", flush=True)
            # 4. the bounds
            direction = cp.Parameter(n)
            extra = ()
            if problem.prior_rows is not None:
                G, h = problem.prior_rows.G, problem.prior_rows.h
                extra = (lambda w: (G * half) @ w <= h - G @ middle,)
            program, w_bound = proven_range.relaxation(c, b, A, wider, direction, extra)
            rows = []
            for k, row in enumerate(problem.rows):
                entry = verified.iloc[k][["parameter_row", "key", "kind", "allowed_low", "allowed_high",
                                          "verified_low", "verified_high"]].to_dict()
                entry.update({"region_low": middle[k] - half[k], "region_high": middle[k] + half[k]})
                for sign, side in ((1, "low"), (-1, "high")):
                    direction.value = sign * np.eye(n)[k]
                    program.solve(solver=cp.CLARABEL)
                    entry[f"proven_{side}"] = middle[k] + half[k] * w_bound.value[k] \
                        if program.status in proven_range.FEASIBLE else np.nan
                    entry[f"proven_{side}_status"] = program.status
                # 5. the faces of the region inside the allowed box
                failed = []
                for side, inside_box in ((-1, low_face_inside[k]), (1, high_face_inside[k])):
                    if inside_box:
                        face, _ = proven_range.relaxation(c, b, A, wider, np.zeros(n), [lambda v: v[k] == side])
                        face.solve(solver=cp.CLARABEL)
                        if face.status != "infeasible":
                            failed.append(f"{'low' if side < 0 else 'high'} ({face.status})")
                entry["failed_faces"] = " ".join(failed)
                # 6. each verified end fits in direct simulation, thus a correct proven range contains it
                excluded, tolerance = [], proven_range.BOUND_TOLERANCE * half[k]
                if entry["proven_low"] > entry["verified_low"] + tolerance:
                    excluded.append(f"low by {entry['proven_low'] - entry['verified_low']:.3g}")
                if entry["proven_high"] < entry["verified_high"] - tolerance:
                    excluded.append(f"high by {entry['verified_high'] - entry['proven_high']:.3g}")
                entry["excludes_verified"] = " ".join(excluded)
                rows.append(entry)
            table = pd.DataFrame(rows)
            # one failed face lets F leave the region, thus no bound holds; one bound that is not found proves nothing;
            # one bound that excludes a verified end shows that epsilon is not a bound on the error of the quadratics
            table["proven"] = bool((table.failed_faces == "").all()
                                   and (table.excludes_verified == "").all()
                                   and table.proven_low_status.isin(proven_range.FEASIBLE).all()
                                   and table.proven_high_status.isin(proven_range.FEASIBLE).all())
            table.to_csv(out / f"{problem.stem}_proven.csv", index=False, float_format=core.FULL_PRECISION)
            np.savez(out / f"{problem.stem}_region.npz", middle=middle, half=half, w=w, held_back=held_back,
                     miss=miss, c=c, b=b, A=A, epsilon=epsilon)
            print(f"{name}: the ranges are {'proven' if table.proven.all() else 'NOT proven'}; parameters with a "
                  f"face that fails: {int((table.failed_faces != '').sum())} of {n}; parameters with a bound that "
                  f"excludes a verified end: {int((table.excludes_verified != '').sum())} of {n}", flush=True)
            print(table[["kind", "key", "proven_low", "verified_low", "verified_high", "proven_high",
                         "failed_faces", "excludes_verified"]].round(4).to_string(index=False), flush=True)
