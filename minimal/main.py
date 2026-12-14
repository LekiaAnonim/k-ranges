"""The drivers of the steps of the minimal code: one function for each step.

Each driver reads the files of the steps before it, calls the functions of its step module and writes the files of
its step. The step modules have the computation only. run.py runs the drivers from the command line.

| Step | Driver | Step module | It writes |
|---|---|---|---|
| 1 | read_measurements | measurements.py | results/measurements.csv, results/left_out_points.csv |
| 2 | cut_mechanisms | core.py | results/core/<mechanism>.yaml |
| 3 | put_atct_enthalpies | thermo.py | results/thermo/atct.csv, changes.csv, <mechanism>.yaml |
| 4 | write_parameter_space | parameter_space.py | results/parameters/parameters.csv, zero_rates.csv |
| 5 | simulate_one_measurement | simulate.py | nothing; it prints one delay |
| 6 | test_published_fit | fit_test.py | results/fit_test/<mechanism>.csv |
| 7 | screen_sensitivities | sensitivities.py | results/sensitivities/<mechanism>.npz, <mechanism>_screening.csv |
| 8, part 1 | find_largest_group | largest_group.py | <out>/<mechanism>_group.npz |
| 8, part 2 | walk_to_all_corners | walk_to_corners.py | <out>/<mechanism>_corners.npz, <out>/<mechanism>_walks/ |
| 9 | write_verified_ranges | verified_range.py | <out>/<mechanism>_verified.csv, _verified_points.npz |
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
from minimal import sensitivities as sens
from minimal import simulate
from minimal import thermo
from minimal import verified_range
from minimal import walk_to_corners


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


def write_parameter_space():
    """Step 4: the parameters of each mechanism at the anchor temperatures, and their allowed ranges."""
    space.OUT.mkdir(parents=True, exist_ok=True)
    reactions = pd.read_csv(core.OUT / "reactions.csv")
    measured = pd.read_csv(core.MEASUREMENTS)
    anchors = space.anchor_temperatures(measured)
    reference, other_colliders = space.colliders(measured)
    reverse_nagy_keys = [key for (key, _), row in nagy2015.TABLE_2.items() if row[1] < 0]

    rows, zero_rates, ln_kc = [], [], {key: [] for key in reverse_nagy_keys}
    for name in core.MECHANISMS:
        gas = space.load_core_with_atct(name)
        by_key = space.core_reactions_by_key(reactions, name)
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
    table[space.COLUMNS].to_csv(space.OUT / "parameters.csv", index=False)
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
          + f"{((table.low_from == 'Nagy') | (table.high_from == 'Nagy')).sum()}")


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


def walk_to_all_corners(names, out):
    """Step 8, part 2: the low and the high corner of each active parameter, by a walk from the start point.

    The folder <out>/<mechanism>_walks keeps every direct simulation of the step. start.npz has the misses and the
    slopes at the start point, with their simulations. One file for each walk, for example parameter_3_high.npz, has
    the points and the misses of all simulations of the walk, the number of the call of problem.misses for each point,
    and the corner with the rounds and the reason for the stop. Each file is written when its walk ends. When the step
    runs again (for example after the time limit of the cluster), it reads the files that exist and does not walk
    again. Thus the step can continue after an interruption."""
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
            for k in range(len(problem.rows)):
                for sign, side in ((1, "low"), (-1, "high")):
                    walk_file = walks / f"parameter_{k}_{side}.npz"
                    if walk_file.exists():
                        saved = np.load(walk_file)
                        p, miss, rounds = saved["corner"], saved["corner_miss"], int(saved["rounds"])
                        simulations, reason = int(saved["simulations"]), str(saved["reason"])
                        print(f"{name}:  parameter {k} {side} corner {p[k]:.4f} comes from {walk_file.name}",
                              flush=True)
                    else:
                        def report(text, k=k, side=side):
                            print(f"{name}:   parameter {k} {side}, {text}", flush=True)
                        with pr.recording() as record:
                            p, miss, rounds, simulations, reason = walk_to_corners.walk(
                                pool, problem, start, start_miss, start_slopes, k, sign, report=report)
                        points, misses, calls = record.arrays(len(problem.rows), len(problem.u))
                        np.savez(walk_file, points=points, misses=misses, call=calls, corner=p, corner_miss=miss,
                                 rounds=rounds, simulations=simulations, reason=reason)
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
            counts = pr.fits(miss, problem).all(axis=1)
            np.savez(out / f"{problem.stem}_verified_points.npz", point=points, miss=miss, counts=counts)
            table = verified_range.verified_table(problem, points, counts)
            table.to_csv(out / f"{problem.stem}_verified.csv", index=False, float_format=core.FULL_PRECISION)
            print(f"{name}: {int(counts.sum())} of {len(points)} points fit the whole group in direct simulation",
                  flush=True)
            print(table[["kind", "key", "verified_low", "verified_high"]].round(4).to_string(index=False), flush=True)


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
            program, w_bound = proven_range.relaxation(c, b, A, wider, direction)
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
