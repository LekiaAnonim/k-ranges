"""An offline test: how much smaller does epsilon become when gate test 3 cuts a piece into two halves?

The tests of cubic terms (checks/gate_cubic_epsilon.py) and of a minimax fit (checks/gate_minimax_epsilon.py) showed
that only a smaller piece makes epsilon much smaller. This test measures the change of epsilon in one cut, with the
data of the new-piece run. It replays the run (checks/gate_replay_smaller_epsilon.py), thus it needs no simulations.

In a cheap cut, each measurement with epsilon / u above REFIT_ABOVE in the piece gets a new quadratic in each half.
For each such measurement and half, the test records:
  - epsilon of the piece (the half keeps it with the quadratic of the piece);
  - epsilon of the new quadratic of the half, from the samples of the half;
  - True when the cut parameter is the parameter with the largest change of the quadratic of the measurement in the
    piece (change_along of gate test 3).
The ratio of the new epsilon to epsilon of the piece is the change of epsilon in one cut.

The test writes epsilon_per_cut.csv (one row per half and measurement) into the folder of the run.
run (from k_ranges): python -m checks.gate_epsilon_per_cut
"""
import numpy as np
import pandas as pd

from checks import gate_cut_boxes as third_gate
from checks import gate_replay_smaller_epsilon as replay
from minimal import core
from minimal import proven_range

TARGET = 0.1                                    # the ratio of epsilon that the smaller-epsilon test asks for


def main():
    cuts, rows = {}, []

    def on_cut(round_number, quadratics, piece_low, piece_high, part_low, part_high):
        _, b, A, epsilon = quadratics
        largest_change = np.array([int(np.argmax(third_gate.change_along(b, A, i))) for i in range(len(epsilon))])
        cut = int(np.flatnonzero((part_low != piece_low) | (part_high != piece_high))[0])
        cuts[(part_low.tobytes(), part_high.tobytes())] = (cut, largest_change, epsilon.copy())

    def on_half(round_number, piece, samples, misses, held_back, quadratics):
        cut, largest_change, piece_epsilon = cuts[(piece.low.tobytes(), piece.high.tobytes())]
        if not piece.refit.any():
            return
        mask = third_gate.inside(samples, piece.low, piece.high) & np.all(np.isfinite(misses[:, piece.refit]), axis=1)
        *_, new_epsilon = proven_range.fitted_quadratics((samples[mask] - piece.middle) / piece.half,
                                                         misses[mask][:, piece.refit], held_back[mask])
        for i, row in enumerate(np.flatnonzero(piece.refit)):
            rows.append({"round": round_number, "half": piece.number, "piece": piece.parent,
                         "cut_parameter_row": piece.cut_row, "measurement": row, "samples": int(mask.sum()),
                         "piece_epsilon": piece_epsilon[row], "new_epsilon": new_epsilon[i],
                         "kept_epsilon": quadratics[3][row],
                         "cut_along_largest_change": bool(largest_change[row] == cut)})

    problem, run, _ = replay.replay_run(on_cut, on_half)
    table = pd.DataFrame(rows)
    table["measurement_row"] = problem.measurements.index[table["measurement"]]
    table["piece_epsilon_over_u"] = table["piece_epsilon"] / problem.u[table["measurement"]]
    table["ratio"] = table["new_epsilon"] / table["piece_epsilon"]
    table["kept_ratio"] = table["kept_epsilon"] / table["piece_epsilon"]
    table.to_csv(run / "epsilon_per_cut.csv", index=False, float_format=core.FULL_PRECISION)

    def summary(part):
        return pd.Series({"pairs": len(part), "ratio_10": part["ratio"].quantile(0.1),
                          "ratio_median": part["ratio"].median(), "ratio_90": part["ratio"].quantile(0.9),
                          "new_smaller": np.mean(part["ratio"] < 1), "half_or_less": np.mean(part["ratio"] <= 0.5),
                          "kept_ratio_median": part["kept_ratio"].median(),
                          "geometric_mean_ratio": float(np.exp(np.mean(np.log(part["ratio"]))))})

    print(f"\n{len(table)} pairs of a half and a measurement, from {table['half'].nunique()} halves")
    print(table.groupby("round").apply(summary).round(3).to_string())
    print(table.groupby("cut_along_largest_change").apply(summary).round(3).to_string())
    large = table[table["piece_epsilon_over_u"] > 1]
    print(f"pieces with epsilon / u above 1:\n{summary(large).round(3).to_string()}")
    mean_ratio = float(np.exp(np.mean(np.log(table["ratio"]))))
    if mean_ratio < 1:
        print(f"cuts in a row for a ratio of {TARGET} at the geometric mean ratio per cut: "
              f"{np.log(TARGET) / np.log(mean_ratio):.1f}")


if __name__ == "__main__":
    main()
