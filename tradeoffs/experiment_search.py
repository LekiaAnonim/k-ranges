"""Find new measurement conditions that would cut the trade-offs of combinations.py, by direct simulation at known
points of F.

The test. Two points q_low and q_high of F are the ends of a range: for a parameter, its low corner and its high
corner; for a combination of parameters (a direction of combinations.py), the two known points of F at the ends of
its known spread. Both points fit every measurement of the group. A new measurement at condition c, with the
uncertainty U_NEW, reads one value y. A point q fits the new measurement when |ln tau_c(q) - y| <= U_NEW. If
|ln tau_c(q_high) - ln tau_c(q_low)| > 2 U_NEW, no value y fits both points: whatever the new measurement reads, at
least one end of the range stops fitting. The score of condition c for a range is

    score = |ln tau_c(q_high) - ln tau_c(q_low)| / (2 U_NEW).

A score above 1 means that the measurement must cut the range. The test is the same for one parameter, for a pair
and for a combination of many parameters; only the two end points change.

How much the range becomes smaller. A point that stops fitting is one end, and another point of F can be near it.
Thus the script also simulates the best conditions at all known points of F. For each known point q0 as the truth (the
new measurement reads ln tau_c(q0)), the known points that still fit are the points with
|ln tau_c(q) - ln tau_c(q0)| <= U_NEW, and the remaining width of a parameter is its range over these points. The
script gives the largest remaining width over all q0 (the worst case) and the median. These widths come from the
known points only: the true new range needs a new walk (steps 8.2 and 9) with the new measurement in the group.

The parts of the script.
1. The alone ranges of combinations.py: a direct simulation at each end and at 1.2 times each end, to show that the
   ends fit and that a slightly longer move does not fit.
2. The candidate conditions: a grid of temperature, pressure, equivalence ratio and bath gas, inside the range of the
   group measurements (1000 K to 1954 K, 0.25 atm to 87 atm). The first pass simulates each condition at the start
   point with a guess of the delay; the delay sets the time steps and the end of the run (simulate.py), thus the
   second pass uses the delay of the first pass. The second pass simulates each condition at the start point, at the
   34 corners and at the end points of the open directions.
3. The best conditions for the target rows: a simulation at every known point of F, and the remaining widths.
4. The existing measurements as a reference: their score for each parameter, from the misses of step 9 at the two
   corners, with their own uncertainty (at most 1, because both corners fit) and with U_NEW (a new, more exact
   measurement at an existing condition).

Result: results/tradeoffs/GRI-Mech_3.0_experiment_search.npz and GRI-Mech_3.0_candidates.csv.
Run: python -m tradeoffs.experiment_search   (from k_ranges; about 45 000 direct simulations)
"""
import json
import time

import numpy as np
import pandas as pd

from minimal import fit_test
from minimal import problem as pr
from tradeoffs import combinations

WORKERS = 4                         # a part of the laptop, because the Glarborg run uses the other cores
U_NEW = 0.2                         # 2 sigma in ln tau of a new measurement; our choice (group: 10 % below 0.18)
TEMPERATURES_K = (1000, 1050, 1100, 1150, 1200, 1300, 1400, 1600, 1900)
PRESSURES_ATM = (1, 3, 10, 30, 80)
EQUIVALENCE_RATIOS = (0.5, 1.0, 2.0)
O2_FRACTION = 0.01                  # H2 = 2 phi O2, the bath gas is the rest
BATH_GASES = ("Ar", "N2")
SIGNAL_TARGET, SIGNAL_TYPE = "OH*", "max"
FIRST_DELAY_GUESS_S = 0.01          # the end of the first run is END_FACTOR (100) times this guess
LONGEST_DELAY_S = 0.01              # a longer delay is not possible in most shock tubes; such a condition is not ranked
SHORTEST_DELAY_S = 1e-5             # a shorter delay is too short to measure well; such a condition is not ranked
OPEN_SIGMA = 10.0                   # a direction of combinations.py with sigma below this value is open
TARGET_ROWS = (12, 35)
BEST_PER_TARGET = 4
ALONE_FACTORS = (1.0, 1.2)
ATM = 101325.0


def log(text):
    """Print one line with the time."""
    print(f"{time.strftime('%H:%M:%S')} {text}", flush=True)


def candidate_conditions():
    """Return the candidate conditions as rows in the format of results/measurements.csv."""
    rows = []
    for bath in BATH_GASES:
        for phi in EQUIVALENCE_RATIOS:
            for pressure in PRESSURES_ATM:
                for temperature in TEMPERATURES_K:
                    h2 = 2 * phi * O2_FRACTION
                    mixture = {"H2": h2, "O2": O2_FRACTION, bath: 1 - h2 - O2_FRACTION}
                    rows.append({"source": "candidate", "file": "candidate", "index": len(rows),
                                 "temperature_K": float(temperature), "pressure_Pa": pressure * ATM,
                                 "mixture": json.dumps(mixture), "delay_s": FIRST_DELAY_GUESS_S,
                                 "signal_target": SIGNAL_TARGET, "signal_type": SIGNAL_TYPE, "signal_amount": np.nan,
                                 "sigma_relative": U_NEW / 2, "uncertainty_2sigma": U_NEW,
                                 "pressure_rise_per_s": np.nan, "bath": bath, "phi": phi, "pressure_atm": pressure})
    table = pd.DataFrame(rows)
    table.index = 100000 + table["index"]
    return table


def ln_delays(pool, problem, points, conditions):
    """Return ln tau (points x conditions) of the conditions at the points of the active parameters."""
    full = [fit_test.point_of(problem.parameters, problem.name, problem.rows, p) for p in points]
    return fit_test.ln_delays(pool, problem.name, full, conditions)


def remaining_widths(y, known_x):
    """Return the worst-case and the median remaining width of each parameter after one new measurement, from the
    predictions y (one per known point) and the known points known_x (in fractions of the width)."""
    finite = np.isfinite(y)
    y, known_x = y[finite], known_x[finite]
    widths = []
    for y0 in y:
        survivors = known_x[np.abs(y - y0) <= U_NEW]
        widths.append(survivors.max(axis=0) - survivors.min(axis=0))
    widths = np.array(widths)
    return widths.max(axis=0), np.median(widths, axis=0)


def main():
    problem, start, _, start_miss, known, known_miss = combinations.load()
    saved = np.load(combinations.OUT / f"{problem.stem}_combinations.npz")
    rows, width, u = problem.rows, problem.width, problem.u
    n = len(rows)
    corner_file = np.load(combinations.NEW_WALK / f"{problem.stem}_corners.npz")
    low_corner = np.array([np.flatnonzero((corner_file["parameter"] == k) & (corner_file["side"] == 1))[0]
                           for k in range(n)])
    high_corner = np.array([np.flatnonzero((corner_file["parameter"] == k) & (corner_file["side"] == -1))[0]
                            for k in range(n)])
    open_directions = np.flatnonzero(saved["sigma"] < OPEN_SIGMA)

    # 4. the existing measurements as a reference, from the misses of step 9 at the corners
    corner_change = np.abs(corner_file["miss"][high_corner] - corner_file["miss"][low_corner])    # n x measurements
    existing_own = np.nanmax(corner_change / (2 * u[None, :]), axis=1)
    existing_new = np.nanmax(corner_change / (2 * U_NEW), axis=1)
    end_change = np.abs(saved["direction_end_misses"][:, 1] - saved["direction_end_misses"][:, 0])
    existing_direction_new = np.nanmax(end_change / (2 * U_NEW), axis=1)

    with fit_test.simulation_pool(WORKERS) as pool:
        # 1. the alone ranges
        alone = saved["alone"]
        alone_points, alone_labels = [], []
        for k in range(n):
            for end, t in (("low", alone[k, 0]), ("high", alone[k, 1])):
                for factor in ALONE_FACTORS:
                    p = start.copy()
                    p[k] = start[k] + factor * t * width[k]
                    if problem.low[k] <= p[k] <= problem.high[k]:
                        alone_points.append(p)
                        alone_labels.append((k, end == "high", factor))
        log(f"part 1: {len(alone_points)} points of the alone ranges")
        alone_miss = pr.misses(pool, problem, np.array(alone_points))
        alone_worst = np.nanmax(np.abs(alone_miss) / u[None, :], axis=1)
        for (k, high, factor), worst in zip(alone_labels, alone_worst):
            print(f"  row {rows[k]:3d} {'high' if high else 'low '} end x {factor:.1f}: largest |miss| / u "
                  f"{worst:.4f}", flush=True)

        # 2. the candidate conditions
        conditions = candidate_conditions()
        log(f"part 2: {len(conditions)} candidate conditions, first pass at the start point")
        first = ln_delays(pool, problem, [start], conditions)[0]
        conditions["delay_s"] = np.exp(first)
        usable = conditions[np.isfinite(first)].copy()
        log(f"  {len(usable)} of {len(conditions)} conditions give a delay; delays from "
            f"{usable.delay_s.min():.2e} s to {usable.delay_s.max():.2e} s")
        end_points = saved["direction_end_points"][open_directions].reshape(-1, n)
        test_points = np.vstack([start[None, :], corner_file["corner"], end_points])
        log(f"  second pass at {len(test_points)} points: the start point, {len(corner_file['corner'])} corners and "
            f"{len(end_points)} end points of {len(open_directions)} open directions")
        y = ln_delays(pool, problem, test_points, usable)                      # points x conditions
        y_low, y_high = y[1 + low_corner], y[1 + high_corner]
        parameter_score = np.abs(y_high - y_low).T / (2 * U_NEW)               # conditions x parameters
        first_end = 1 + len(corner_file["corner"])
        y_ends = y[first_end:].reshape(len(open_directions), 2, -1)
        direction_score = np.abs(y_ends[:, 1] - y_ends[:, 0]).T / (2 * U_NEW)  # conditions x open directions
        spread_score = (np.nanmax(y, axis=0) - np.nanmin(y, axis=0)) / (2 * U_NEW)

        # 3. the best conditions for the target rows, at every known point
        possible = usable.delay_s.between(SHORTEST_DELAY_S, LONGEST_DELAY_S).to_numpy()
        columns = [int(np.flatnonzero(rows == r)[0]) for r in TARGET_ROWS]
        both = np.min(parameter_score[:, columns], axis=1)
        chosen = []
        for order in [parameter_score[:, c] for c in columns] + [both]:
            ranked = [i for i in np.argsort(-np.nan_to_num(order, nan=-1)) if possible[i]]
            chosen.extend(i for i in ranked[:BEST_PER_TARGET] if i not in chosen)
        chosen = np.array(chosen)
        log(f"part 3: {len(chosen)} best conditions at {len(known)} known points of F")
        y_known = ln_delays(pool, problem, known, usable.iloc[chosen])         # known points x chosen
    known_x = (known - start) / width
    worst_width, median_width = zip(*[remaining_widths(y_known[:, j], known_x) for j in range(len(chosen))])
    known_width = known_x.max(axis=0) - known_x.min(axis=0)

    table = usable[["temperature_K", "pressure_atm", "phi", "bath", "delay_s"]].copy()
    table["shock_tube_possible"] = possible
    table["spread_score"] = spread_score
    for k in range(n):
        table[f"score_row_{rows[k]}"] = parameter_score[:, k]
    for j, m in enumerate(open_directions):
        table[f"score_direction_{m}"] = direction_score[:, j]
    table.to_csv(combinations.OUT / f"{problem.stem}_candidates.csv", float_format="%.5g")
    np.savez(combinations.OUT / f"{problem.stem}_experiment_search.npz", rows=rows, u_new=U_NEW,
             alone_points=np.array(alone_points), alone_labels=np.array(alone_labels, dtype=float),
             alone_worst=alone_worst, condition_index=usable.index.to_numpy(),
             temperature_K=usable.temperature_K.to_numpy(), pressure_atm=usable.pressure_atm.to_numpy(),
             phi=usable.phi.to_numpy(), bath=usable.bath.to_numpy(), delay_s=usable.delay_s.to_numpy(),
             possible=possible, test_points=test_points, y=y, parameter_score=parameter_score,
             open_directions=open_directions, direction_score=direction_score, spread_score=spread_score,
             chosen=chosen, y_known=y_known, worst_width=np.array(worst_width),
             median_width=np.array(median_width), known_width=known_width, existing_own=existing_own,
             existing_new=existing_new, existing_direction_new=existing_direction_new)

    log("results")
    print("row  best score (shock tube possible)  existing best (own u)  existing best (U_NEW)")
    for k in range(n):
        best = np.nanmax(np.where(possible, parameter_score[:, k], np.nan))
        print(f"{rows[k]:3d}  {best:31.2f}  {existing_own[k]:21.2f}  {existing_new[k]:21.2f}")
    print("\nopen direction  best score  existing best (U_NEW)")
    for j, m in enumerate(open_directions):
        print(f"{m:14d}  {np.nanmax(np.where(possible, direction_score[:, j], np.nan)):10.2f}  "
              f"{existing_direction_new[m]:21.2f}")
    print("\nbest conditions: remaining width of each target row (worst case / median) as a fraction of the known width")
    for j, i in enumerate(chosen):
        c = usable.iloc[i]
        parts = [f"row {r}: score {parameter_score[i, col]:.2f}, remaining {worst_width[j][col] / known_width[col]:.2f}"
                 f" / {median_width[j][col] / known_width[col]:.2f}" for r, col in zip(TARGET_ROWS, columns)]
        print(f"  {c.temperature_K:.0f} K, {c.pressure_atm:g} atm, phi {c.phi:g}, {c.bath}, delay {c.delay_s:.2e} s: "
              + "; ".join(parts))


if __name__ == "__main__":
    main()
