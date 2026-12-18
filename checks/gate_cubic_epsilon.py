"""An offline test: does a cubic make epsilon much smaller than the quadratic of gate test 3?

The test with a smaller epsilon on round 2 of the new-piece run (checks/gate_replay_smaller_epsilon.py) showed that
epsilon must become about 10 times smaller before most of the failed faces pass. More samples do not make the error
of a quadratic shape smaller. This test fits other shapes to the same samples and compares their epsilon.

The pieces are the 28 pieces that round 2 of the run tested, with the samples that the round used. For each piece, the
test fits the quadratic of each measurement as proven_range.fitted_quadratics does: least squares on the samples that
are not held back, and epsilon is the largest error at the held-back samples. The test uses only the measurements with
a miss at FULL_FILL samples of the piece or more. In a half of a cheap cut, the other measurements have too few
samples for a fit, and the run keeps the quadratics of the piece for them. A measurement that has epsilon / u above
REFIT_ABOVE with the quadratic gets these other shapes, on the same samples and with the same held-back samples:
  - the quadratic and w_j^3 for each parameter j;
  - the quadratic and all cubic terms in the TOP parameters with the largest change of the quadratic (change_along of
    gate test 3), for each TOP in TOPS.
A full cubic in 17 parameters has 1140 terms. That is more than the samples of a piece (about 513 that are not held
back), thus the test does not fit it.

The test writes cubic_epsilon.csv (one row per piece, measurement and shape) into the folder of the run.
run (from k_ranges): python -m checks.gate_cubic_epsilon
"""
import itertools

import numpy as np
import pandas as pd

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
FULL_FILL = 642                          # the samples of a piece with a miss of the measurement, for a fit
TOPS = (4, 6, 8)
OH_STAR_PEAKS = (258, 262, 371, 393, 394, 400)


def cubic_columns(w, parameters):
    """Return the columns w_i w_j w_k (i <= j <= k) of the parameters."""
    return np.column_stack([w[:, i] * w[:, j] * w[:, k]
                            for i, j, k in itertools.combinations_with_replacement(parameters, 3)])


def held_back_error(design, miss, held_back):
    """Return the largest held-back error of a least-squares fit, and the number of samples of the fit."""
    usable = np.isfinite(miss)
    train, test = usable & ~held_back, usable & held_back
    coefficients = np.linalg.lstsq(design[train], miss[train], rcond=None)[0]
    return float(np.max(np.abs(design[test] @ coefficients - miss[test]))), int(train.sum())


def main():
    out = job.OUT
    problem, _ = walk_to_corners.group_problem(MECHANISM, out)
    folder = out / RUN_FOLDER / problem.stem
    n = len(problem.rows)
    data = np.load(folder / "samples.npz")
    samples = data["point"][:-FACE_POINTS_OF_LAST_ROUND]
    misses = data["miss"][:-FACE_POINTS_OF_LAST_ROUND]
    held_back = data["held_back"][:-FACE_POINTS_OF_LAST_ROUND].astype(bool)
    pieces = without.last_round_pieces(folder, n, LAST_ROUND)
    rows = []
    for number, low, high in pieces:
        mask = third_gate.inside(samples, low, high)
        w = (samples[mask] - (low + high) / 2) / ((high - low) / 2)
        miss, back = misses[mask], held_back[mask]
        quadratic = proven_range.features(w)
        _, b, A, _ = proven_range.fitted_quadratics(w, miss, back)
        for i in range(len(problem.u)):
            if np.sum(np.isfinite(miss[:, i])) < FULL_FILL:
                continue
            epsilon, train = held_back_error(quadratic, miss[:, i], back)
            if epsilon / problem.u[i] <= REFIT_ABOVE:
                continue
            row = {"piece": number, "measurement_row": problem.measurements.index[i], "u": problem.u[i]}
            rows.append({**row, "shape": "quadratic", "terms": quadratic.shape[1], "samples": train,
                         "epsilon_over_u": epsilon / problem.u[i]})
            shapes = [("quadratic + w_j^3", np.hstack([quadratic, w ** 3]))]
            order = np.argsort(-third_gate.change_along(b, A, i))
            shapes += [(f"quadratic + cubic in top {top}", np.hstack([quadratic, cubic_columns(w, order[:top])]))
                       for top in TOPS]
            for shape, design in shapes:
                epsilon, train = held_back_error(design, miss[:, i], back)
                rows.append({**row, "shape": shape, "terms": design.shape[1], "samples": train,
                             "epsilon_over_u": epsilon / problem.u[i]})
        print(f"piece {number}: {int(mask.sum())} samples, "
              f"{sum(r['piece'] == number and r['shape'] == 'quadratic' for r in rows)} measurements above "
              f"{REFIT_ABOVE}", flush=True)

    table = pd.DataFrame(rows)
    base = table[table["shape"] == "quadratic"].set_index(["piece", "measurement_row"])["epsilon_over_u"]
    table["over_quadratic"] = table["epsilon_over_u"].to_numpy() / base.loc[
        list(zip(table["piece"], table["measurement_row"]))].to_numpy()
    table.to_csv(folder / "cubic_epsilon.csv", index=False, float_format=core.FULL_PRECISION)

    def summary(part):
        return part.groupby("shape", sort=False).agg(
            terms=("terms", "first"), samples_median=("samples", "median"),
            epsilon_over_u_median=("epsilon_over_u", "median"), epsilon_over_u_largest=("epsilon_over_u", "max"),
            over_quadratic_median=("over_quadratic", "median"),
            at_most_half=("over_quadratic", lambda r: float(np.mean(r <= 0.5))),
            at_most_tenth=("over_quadratic", lambda r: float(np.mean(r <= 0.1))))

    print(f"\n{base.size} pieces x measurements with epsilon / u above {REFIT_ABOVE} with the quadratic "
          f"({base.index.get_level_values(1).nunique()} different measurements)")
    print(summary(table).round(3).to_string())
    print(f"\nthe 6 OH* peak delays (rows {OH_STAR_PEAKS}):")
    print(summary(table[table["measurement_row"].isin(OH_STAR_PEAKS)]).round(3).to_string())


if __name__ == "__main__":
    main()
