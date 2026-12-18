"""An offline test: does a minimax fit of the quadratics make epsilon much smaller than the least-squares fit?

The proof of gate test 3 uses epsilon, the largest error of a quadratic at the held-back samples. The least-squares
fit (proven_range.fitted_quadratics) makes the mean square error small, not the largest error. In round 2 of the
new-piece run, the largest held-back error is a median of 4.7 times the root-mean-square error. A minimax fit makes
the largest error at the fit samples as small as possible: it minimises t with |q(w_s) - miss_s| <= t at each fit
sample s, a linear program. The quadratic keeps its form, thus the relaxation of the face test does not change.

The pieces are the 28 pieces that round 2 of the run tested, with the samples that the round used. The test uses only
the measurements with a miss at FULL_FILL samples of the piece or more, and only those with epsilon / u above
REFIT_ABOVE with the least-squares fit. Both fits use the same samples and the same held-back samples. Epsilon is the
largest error at the held-back samples, as in proven_range.fitted_quadratics.

The test writes minimax_epsilon.csv (one row per piece and measurement) into the folder of the run.
run (from k_ranges): python -m checks.gate_minimax_epsilon
"""
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
from scipy.optimize import linprog

from checks import gate_cut_boxes as third_gate
from checks import gate_faces_without_measurements as without
from minimal import core
from minimal import job
from minimal import proven_range
from minimal import walk_to_corners

MECHANISM = "GRI-Mech 3.0"
RUN_FOLDER = "gate_cut_boxes_new_part"
LAST_ROUND = 2
FACE_POINTS_OF_LAST_ROUND = 125          # the face points that samples.npz has after the fits of the last round
REFIT_ABOVE = 0.2
FULL_FILL = 642
OH_STAR_PEAKS = (258, 262, 371, 393, 394, 400)
WORKERS = 6


def minimax_coefficients(design, values):
    """Return the coefficients that make the largest |design @ coefficients - values| as small as possible."""
    count, terms = design.shape
    objective = np.zeros(terms + 1)
    objective[-1] = 1.0
    limits = np.vstack([np.hstack([design, -np.ones((count, 1))]), np.hstack([-design, -np.ones((count, 1))])])
    result = linprog(objective, A_ub=limits, b_ub=np.concatenate([values, -values]),
                     bounds=[(None, None)] * terms + [(0, None)], method="highs")
    assert result.status == 0, result.message
    return result.x[:terms]


def piece_errors(arguments):
    """Return one row for each measurement of a piece that the test uses."""
    number, w, miss, held_back, u, index = arguments
    design = proven_range.features(w)
    rows = []
    for i in range(miss.shape[1]):
        usable = np.isfinite(miss[:, i])
        if usable.sum() < FULL_FILL:
            continue
        train, test = usable & ~held_back, usable & held_back
        least_squares = np.linalg.lstsq(design[train], miss[train, i], rcond=None)[0]
        epsilon = np.max(np.abs(design[test] @ least_squares - miss[test, i])) / u[i]
        if epsilon <= REFIT_ABOVE:
            continue
        minimax = minimax_coefficients(design[train], miss[train, i])
        rows.append({"piece": number, "measurement_row": index[i], "samples": int(train.sum()),
                     "least_squares_epsilon_over_u": epsilon,
                     "least_squares_fit_error_over_u": np.max(np.abs(design[train] @ least_squares
                                                                     - miss[train, i])) / u[i],
                     "minimax_epsilon_over_u": np.max(np.abs(design[test] @ minimax - miss[test, i])) / u[i],
                     "minimax_fit_error_over_u": np.max(np.abs(design[train] @ minimax - miss[train, i])) / u[i]})
    return rows


def main():
    out = job.OUT
    problem, _ = walk_to_corners.group_problem(MECHANISM, out)
    folder = out / RUN_FOLDER / problem.stem
    data = np.load(folder / "samples.npz")
    samples = data["point"][:-FACE_POINTS_OF_LAST_ROUND]
    misses = data["miss"][:-FACE_POINTS_OF_LAST_ROUND]
    held_back = data["held_back"][:-FACE_POINTS_OF_LAST_ROUND].astype(bool)
    jobs = []
    for number, low, high in without.last_round_pieces(folder, len(problem.rows), LAST_ROUND):
        mask = third_gate.inside(samples, low, high)
        jobs.append((number, (samples[mask] - (low + high) / 2) / ((high - low) / 2), misses[mask], held_back[mask],
                     problem.u, problem.measurements.index.to_numpy()))
    with ProcessPoolExecutor(WORKERS) as pool:
        table = pd.DataFrame([row for rows in pool.map(piece_errors, jobs) for row in rows])
    table["minimax_over_least_squares"] = table["minimax_epsilon_over_u"] / table["least_squares_epsilon_over_u"]
    table.to_csv(folder / "minimax_epsilon.csv", index=False, float_format=core.FULL_PRECISION)

    def summary(part):
        columns = ["least_squares_epsilon_over_u", "minimax_epsilon_over_u", "minimax_fit_error_over_u",
                   "minimax_over_least_squares"]
        result = part[columns].describe(percentiles=[0.1, 0.5, 0.9]).round(3)
        shares = {"minimax smaller": np.mean(part["minimax_over_least_squares"] < 1),
                  "at most half": np.mean(part["minimax_over_least_squares"] <= 0.5),
                  "at most a tenth": np.mean(part["minimax_over_least_squares"] <= 0.1)}
        return result.to_string() + "\n" + "  ".join(f"{k}: {v:.3f}" for k, v in shares.items())

    print(f"{len(table)} pieces x measurements ({table['measurement_row'].nunique()} different measurements)")
    print(summary(table))
    print(f"\nthe 6 OH* peak delays (rows {OH_STAR_PEAKS}):")
    print(summary(table[table["measurement_row"].isin(OH_STAR_PEAKS)]))


if __name__ == "__main__":
    main()
