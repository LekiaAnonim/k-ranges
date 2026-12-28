"""Collect the numbers and points of the k_ranges video from the result files (steps 1 to 9.2).

The video shows Burke H2 of the physical run with the laws A1-A3 on the cluster (results_physical_laws) and the
widening of the laptop test with law A4 (results_physical_a4_old_limit). This script only reads these files and
Cantera; it writes video/data/video_data.npz, which the scenes (scenes.py) read. The law rows of Burke H2
(data/Burke_H2_prior_rows.npz: G p <= h on the 18 active parameters) were rebuilt from the run code without simulation:

    K_RANGES_JOB=$PWD/minimal/jobs/physical_laws.yaml python -c "from minimal import walk_to_corners as wc, job;
        problem, start = wc.group_problem('Burke H2', job.OUT); rows = problem.prior_rows"

Run from k_ranges in the ratecamp environment:  python -m video.prepare_data
"""
import json
from pathlib import Path

import cantera as ct
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
K = HERE.parent
RUN = K / "results_physical_laws"
TEST = K / "results_physical_a4_old_limit"
OUT = HERE / "data" / "video_data.npz"
MECH = "Burke_H2"
SLICE = (2, 6)              # the walk indices k of the 2-D slices: ln k(H + HO2 = OH + OH) and ln k0(Ar)(H + O2 + M) at 1000 K
CUBE = (2, 6, 13)           # the three axes of the 3-D scenes; k13 = ln k(H + O2 = O + OH) at 1000 K
FAN = (2, 3)                # ln k(H + HO2 = OH + OH) at 1000 K and at 1437 K: the slice of the law fan
ANCHORS = np.array([1000.0, 1437.25, 2554.0])


def walk_path(walk):
    """Return the accepted points, the trial points and the fit of each trial of one walk file: a call of 36 points
    is the slope evaluation around an accepted point (its mean), and a call of one point is a trial or bisection point."""
    points, misses, call = walk["points"], walk["misses"], walk["call"]
    accepted, trials, fits = [], [], []
    for c in np.unique(call):
        mine = call == c
        if mine.sum() > 1:
            accepted.append(points[mine].mean(axis=0))
        else:
            trials.append(points[mine][0])
            fits.append(misses[mine][0])
    return np.array(accepted), np.array(trials), np.array(fits)


def ignition_trace(row, thermo_file):
    """Return time, OH mole fraction and temperature of a constant-volume adiabatic ignition at the conditions of a
    measurement row."""
    gas = ct.Solution(str(thermo_file))
    gas.TPX = row.temperature_K, row.pressure_Pa, json.loads(row.mixture)
    reactor = ct.IdealGasReactor(gas)
    net = ct.ReactorNet([reactor])
    times, oh, temperature = [], [], []
    while net.time < 3 * row.delay_s * 4:
        net.step()
        times.append(net.time)
        oh.append(reactor.thermo["OH"].X[0])
        temperature.append(reactor.T)
    return np.array(times), np.array(oh), np.array(temperature)


def ln_k_curve(thermo_file, equation, temperatures):
    """Return ln k (cm3 mol-1 s-1) of a bimolecular reaction of a mechanism at the temperatures."""
    gas = ct.Solution(str(thermo_file))
    index = [r.equation for r in gas.reactions()].index(equation)
    values = []
    for t in temperatures:
        gas.TP = t, ct.one_atm
        values.append(np.log(gas.forward_rate_constants[index] * 1e3))
    return np.array(values)


def main():
    data = {}
    measurements = pd.read_csv(RUN / "measurements.csv")
    left = pd.read_csv(RUN / "left_out_points.csv")
    data["meas_T"] = measurements.temperature_K.to_numpy()
    data["meas_tau"] = measurements.delay_s.to_numpy()
    data["meas_u"] = measurements.uncertainty_2sigma.to_numpy()
    data["left_T"] = left.temperature_K.to_numpy()
    data["left_tau"] = left.delay_s.to_numpy()

    reactions = pd.read_csv(RUN / "core" / "reactions.csv")
    data["core_counts"] = reactions.groupby("mechanism").size().reindex(["Burke H2", "Glarborg 2018", "GRI-Mech 3.0"]).to_numpy()
    data["core_keys"] = np.array(sorted(reactions.key.unique()))
    changes = pd.read_csv(RUN / "thermo" / "changes.csv")
    data["thermo_changes"] = changes[["mechanism", "species", "shift_kJ_per_mol"]].to_numpy().astype(str)

    parameters = pd.read_csv(RUN / "parameters" / "parameters.csv")
    data["par_key"] = parameters.key.to_numpy().astype(str)
    data["par_kind"] = parameters.kind.to_numpy().astype(str)
    data["par_anchor"] = parameters.anchor_K.to_numpy(dtype=float)
    data["par_low"] = parameters.allowed_low.to_numpy(dtype=float)
    data["par_high"] = parameters.allowed_high.to_numpy(dtype=float)
    data["par_burke"] = parameters["Burke H2"].to_numpy(dtype=float)
    data["par_glarborg"] = parameters["Glarborg 2018"].to_numpy(dtype=float)
    data["par_gri"] = parameters["GRI-Mech 3.0"].to_numpy(dtype=float)
    base = pd.read_csv(RUN / "parameters" / "base_points.csv")
    moved = base[(base.mechanism == "GRI-Mech 3.0") & (base.change.abs() > 1e-9)]
    data["gri_moved"] = moved[["key", "kind", "anchor_K", "published", "base"]].to_numpy().astype(str)

    # one simulation: Asaba 1965, row 0, with the Burke H2 core (base point = published point)
    row = measurements.iloc[0]
    times, oh, temperature = ignition_trace(row, RUN / "thermo" / f"{MECH}.yaml")
    data["trace_t"], data["trace_oh"], data["trace_T"] = times, oh, temperature
    data["trace_tau_sim"] = times[np.argmax(oh)]
    data["trace_tau_meas"] = row.delay_s
    data["trace_u"] = row.uncertainty_2sigma

    fit = pd.read_csv(RUN / "fit_test" / f"{MECH}.csv")
    data["fit_miss_u"] = fit.miss_in_uncertainties.to_numpy()
    data["fit_miss"] = fit.miss.to_numpy()

    sens = np.load(RUN / "sensitivities" / f"{MECH}.npz")
    data["sens_rows"] = sens["parameter_rows"]
    data["sens_c"] = sens["linear_change"]
    data["sens_S"] = sens["central"]
    screening = pd.read_csv(RUN / "sensitivities" / f"{MECH}_screening.csv")
    data["sens_largest"] = screening.largest_linear_change.to_numpy()
    data["sens_active"] = screening.active.to_numpy(dtype=bool)

    group = np.load(RUN / "minimal" / f"{MECH}_group.npz")
    rows = group["parameter_rows"]
    data["active_rows"] = rows
    data["group"] = group["group"].astype(bool)
    data["group_history"] = group["history"]
    data["start"] = group["start"]
    data["start_miss_all"] = group["miss"]
    walks = RUN / "minimal" / f"{MECH}_walks"
    start = np.load(walks / "start.npz")
    data["start_slopes"] = start["start_slopes"]
    data["start_miss"] = start["start_miss"]
    u_group = measurements.uncertainty_2sigma.to_numpy()[data["group"]]
    data["u_group"] = u_group
    published = parameters["Burke H2"].to_numpy(dtype=float)
    data["published_active"] = published[rows]
    low, high = parameters.allowed_low.to_numpy(float)[rows], parameters.allowed_high.to_numpy(float)[rows]
    data["low_active"], data["high_active"] = low, high

    # the slopes at the base point on the 18 active parameters, for the slabs at the base point
    order = [list(sens["parameter_rows"]).index(r) for r in rows]
    data["base_slopes"] = sens["central"][order].T                 # (650, 18)
    data["base_miss"] = fit.miss.to_numpy()
    data["u_all"] = measurements.uncertainty_2sigma.to_numpy()
    # the count that the linear model at the base point predicts along the straight line from the base point to the
    # start point (a prediction, not a simulation)
    shift = data["start"] - data["published_active"]
    fractions = np.linspace(0, 1, 101)
    data["line_fraction"] = fractions
    data["line_count"] = np.array([np.sum(np.abs(data["base_miss"] + data["base_slopes"] @ (f * shift)) <= data["u_all"])
                                   for f in fractions])

    corners = np.load(RUN / "minimal" / f"{MECH}_corners.npz")
    data["corner_points"] = corners["corner"]
    data["corner_parameter"] = corners["parameter"]
    data["corner_side"] = corners["side"]
    data["corner_rounds"] = corners["rounds"]
    data["corner_simulations"] = corners["simulations"]
    paths, trial_sets, trial_fits = [], [], []
    for k, side in zip(corners["parameter"], corners["side"]):
        walk = np.load(walks / f"parameter_{k}_{'low' if side == 1 else 'high'}.npz")
        accepted, trials, fits = walk_path(walk)
        path = np.vstack([data["start"][None], accepted, walk["corner"][None]])
        paths.append(path)
        trial_sets.append(trials)
        trial_fits.append(np.max(np.abs(fits) / u_group, axis=1) if len(fits) else np.zeros(0))
    lengths = [len(p) for p in paths]
    data["path_lengths"] = np.array(lengths)
    data["path_points"] = np.vstack(paths)
    data["trial_lengths"] = np.array([len(t) for t in trial_sets])
    data["trial_points"] = np.vstack([t for t in trial_sets if len(t)])
    data["trial_worst"] = np.concatenate([f for f in trial_fits if len(f)])

    verified = np.load(RUN / "minimal" / f"{MECH}_verified_points.npz")
    data["verified_points"] = verified["point"]
    data["verified_counts"] = verified["counts"]
    table = pd.read_csv(RUN / "minimal" / f"{MECH}_verified.csv")
    data["ver_low"] = table.verified_low.to_numpy()
    data["ver_high"] = table.verified_high.to_numpy()
    data["ver_limit"] = table.at_allowed_limit.fillna("none").to_numpy().astype(str)
    data["ver_key"] = table.key.to_numpy().astype(str)
    data["ver_kind"] = table.kind.to_numpy().astype(str)
    data["ver_anchor"] = parameters.anchor_K.to_numpy(float)[table.parameter_row.to_numpy()]

    # the sheet: the directions of the linear fit model at the start point, in widths per uncertainty
    widths = high - low
    scaled = data["start_slopes"] * widths[None, :] / u_group[:, None]
    _, singular, vt = np.linalg.svd(scaled, full_matrices=False)
    data["sheet_singular"] = singular
    data["sheet_v"] = vt
    data["sheet_points"] = ((verified["point"] - data["start"]) / widths) @ vt.T

    # the law fan in the slice (k2, k3) through the start point, and all law rows
    prior = np.load(HERE / "data" / "Burke_H2_prior_rows.npz", allow_pickle=True)
    G, h = prior["G"], prior["h"]
    a, b = FAN
    rest = h - G @ data["start"] + G[:, a] * data["start"][a] + G[:, b] * data["start"][b]
    touch = (np.abs(G[:, a]) + np.abs(G[:, b])) > 0
    data["fan_G"] = G[touch][:, [a, b]]
    data["fan_h"] = rest[touch]
    data["fan_T"] = prior["temperatures"][touch]
    data["fan_law"] = np.array(["A2" if s.startswith("collision") else "A3" for s in prior["laws"][touch]])
    data["law_rows"] = np.array([len(G)])

    # the rate curve and its anchors: H + O2 <=> O + OH in Burke H2 (rows 35, 36, 37)
    temperatures = np.linspace(950, 2650, 200)
    data["arr_T"] = temperatures
    data["arr_lnk"] = ln_k_curve(RUN / "thermo" / f"{MECH}.yaml", "H + O2 <=> O + OH", temperatures)
    data["arr_anchor_values"] = published[[35, 36, 37]]
    data["arr_start_values"] = np.array([data["start"][13], data["start"][14], published[37]])
    data["arr_low"] = parameters.allowed_low.to_numpy(float)[[35, 36, 37]]
    data["arr_high"] = parameters.allowed_high.to_numpy(float)[[35, 36, 37]]

    # the collision limit of OH + H2O2 -> H2O + HO2 (the report on GRI-Mech 3.0)
    from reports.gri_oh_h2o2_collision_limit import rates
    t = np.linspace(800.0, 3000.0, 300)
    data["coll_T"] = t
    data["coll_gri"] = rates.rate("GRI-Mech 3.0", t)
    data["coll_burke"] = rates.rate("Burke H2", t)
    data["coll_z"] = rates.collision_rate(t)

    # the widening (laptop test with law A4, old limit, one round per walk)
    widen = pd.read_csv(TEST / "minimal" / f"{MECH}_widenings.csv")
    data["widen"] = widen[["parameter_row", "key", "kind", "side", "end", "old_limit", "new_limit"]].to_numpy().astype(str)
    allowed = pd.read_csv(TEST / "minimal" / f"{MECH}_allowed.csv")
    test_ver = pd.read_csv(TEST / "minimal" / f"{MECH}_verified.csv")
    data["widen_after"] = test_ver.set_index("parameter_row").loc[[23, 67], ["verified_low", "verified_high"]].to_numpy()
    data["widen_allowed"] = allowed.set_index("parameter_row").loc[[23, 67], ["step4_low", "step4_high", "allowed_low",
                                                                                "allowed_high"]].to_numpy()

    np.savez_compressed(OUT, **data)
    print(f"wrote {OUT}")
    print(f"simulated delay {data['trace_tau_sim'] * 1e6:.2f} us (the run: 72.56 us); ln k(1000 K) of H + O2 = O + OH "
          f"{np.interp(1000, temperatures, data['arr_lnk']):.4f} (the run: {published[35]:.4f})")
    print(f"line count from base to start (linear model at the base point): {data['line_count'][0]} -> "
          f"{data['line_count'][-1]}; fit at base {int((np.abs(data['fit_miss_u']) <= 1).sum())}")
    print(f"walk paths {len(paths)}, accepted points {sum(lengths)}, trials {len(data['trial_worst'])}")


if __name__ == "__main__":
    main()
