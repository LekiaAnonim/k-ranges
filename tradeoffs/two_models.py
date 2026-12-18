"""Simulate the ignition delay against temperature for the two end points of the widest verified range of GRI-Mech 3.0.

The widest verified range is row 6 (H + HO2 -> H2 + O2, k at 1000 K). The low end of this range is a full point of
the 17 active parameters that fits all 429 measurements; the high end is another such point. Both points are in
results/minimal_new_walk/GRI-Mech_3.0_verified_points.npz. This script finds the candidate condition of
tradeoffs/experiment_search.py where the two end points give the most different delays (the separation, in widths of
the error bar of a new measurement), and simulates the delay at that pressure, equivalence ratio and bath gas over a
temperature range, at the start point and at the two end points.

The separation of parameter k at condition c is |ln tau_c(high end) - ln tau_c(low end)| / (2 U_NEW). A separation
above 1 means that no single measured value with the error bar U_NEW can agree with both end points.

The simulation uses the same code as the walk (minimal/fit_test.ln_delays). The first pass simulates the start point
with a long end time and gives the delay that sets the end time of the second pass, as in experiment_search.py. The
script checks that the second pass reproduces ln tau of experiment_search.py at the candidate condition.

Output: results/tradeoffs/GRI-Mech_3.0_two_models.npz.
Run: python -m tradeoffs.two_models   (from k_ranges)
"""
import json

import numpy as np
import pandas as pd

from minimal import fit_test
from tradeoffs import combinations, experiment_search

ROW = 6                                           # the widest verified range of GRI-Mech 3.0
TEMPERATURES_K = np.arange(950.0, 1301.0, 25.0)
WORKERS = 2                                       # a small part of the laptop, because the Burke run uses the rest
STEM = "GRI-Mech_3.0"


def separation(search, low_point, high_point, k):
    """Return the separation of parameter k at each candidate condition, from the verified end points."""
    y = search["y"]
    return np.abs(y[high_point[k]] - y[low_point[k]]) / (2 * float(search["u_new"]))


def condition_rows(temperatures, pressure_atm, phi, bath, delays):
    """Return candidate measurement rows at the temperatures for one pressure, equivalence ratio and bath gas."""
    h2 = 2 * phi * experiment_search.O2_FRACTION
    mixture = json.dumps({"H2": h2, "O2": experiment_search.O2_FRACTION, bath: 1 - h2 - experiment_search.O2_FRACTION})
    table = pd.DataFrame([{"source": "candidate", "file": "candidate", "index": j, "temperature_K": float(t),
                           "pressure_Pa": pressure_atm * experiment_search.ATM, "mixture": mixture,
                           "delay_s": float(d), "signal_target": experiment_search.SIGNAL_TARGET,
                           "signal_type": experiment_search.SIGNAL_TYPE, "signal_amount": np.nan,
                           "sigma_relative": experiment_search.U_NEW / 2,
                           "uncertainty_2sigma": experiment_search.U_NEW, "pressure_rise_per_s": np.nan}
                          for j, (t, d) in enumerate(zip(temperatures, delays))])
    table.index = 200000 + table["index"]
    return table


def main():
    problem, start, _, _, _, _ = combinations.load()
    rows = list(problem.rows)
    k = rows.index(ROW)
    search = np.load(combinations.OUT / f"{STEM}_experiment_search.npz", allow_pickle=True)
    verified = pd.read_csv(combinations.NEW_WALK / f"{STEM}_verified.csv")
    points = np.load(combinations.NEW_WALK / f"{STEM}_verified_points.npz")["point"]
    assert np.allclose(points, search["test_points"][:len(points)]), "verified points are not test points 0 to 34"
    low_point, high_point = verified.low_point.to_numpy(), verified.high_point.to_numpy()

    score = np.where(search["possible"], separation(search, low_point, high_point, k), np.nan)
    best = int(np.nanargmax(score))
    pressure, phi, bath = float(search["pressure_atm"][best]), float(search["phi"][best]), str(search["bath"][best])
    temperature = float(search["temperature_K"][best])
    print(f"row {ROW}: largest separation {score[best]:.3f} at {temperature:.0f} K, {pressure:g} atm, phi {phi:g}, "
          f"{bath}; low end point {low_point[k]}, high end point {high_point[k]}")

    temperatures = np.union1d(TEMPERATURES_K, [temperature])
    labels = ("start", "low end", "high end")
    chosen = [points[0], points[low_point[k]], points[high_point[k]]]
    full = [fit_test.point_of(problem.parameters, problem.name, problem.rows, p) for p in chosen]
    with fit_test.simulation_pool(WORKERS) as pool:
        first = condition_rows(temperatures, pressure, phi, bath,
                               np.full(len(temperatures), experiment_search.FIRST_DELAY_GUESS_S))
        first_ln = fit_test.ln_delays(pool, problem.name, full[:1], first)[0]
        second = condition_rows(temperatures, pressure, phi, bath, np.exp(first_ln))
        ln_tau = fit_test.ln_delays(pool, problem.name, full, second)

    j = int(np.flatnonzero(temperatures == temperature)[0])
    expected = search["y"][[0, low_point[k], high_point[k]], best]
    difference = np.abs(ln_tau[:, j] - expected)
    print(f"check at {temperature:.0f} K: |ln tau - experiment_search| = {', '.join(f'{d:.2e}' for d in difference)}")
    assert np.all(difference < 1e-3), "the simulation does not reproduce experiment_search.py"
    for t, values in zip(temperatures, ln_tau.T):
        print(f"  {t:6.0f} K  " + "  ".join(f"{name} {np.exp(v) * 1e3:7.3f} ms" for name, v in zip(labels, values))
              + f"  separation {abs(values[2] - values[1]) / (2 * experiment_search.U_NEW):.2f}")

    np.savez(combinations.OUT / f"{STEM}_two_models.npz", row=ROW, parameter=k, temperatures_K=temperatures,
             ln_tau=ln_tau, labels=np.array(labels), points=np.array(chosen),
             point_index=np.array([0, low_point[k], high_point[k]]), pressure_atm=pressure, phi=phi, bath=bath,
             best_temperature_K=temperature, best_separation=score[best], u_new=experiment_search.U_NEW)


if __name__ == "__main__":
    main()
