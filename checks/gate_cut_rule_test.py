"""An offline test of the rule that chooses the cut parameter of a piece in gate test 3.

The rule of the run: each failed face of a piece votes with the change of the quadratic of the measurement with the
largest miss at its face point (change_along). The test of the change of epsilon in one cut
(checks/gate_epsilon_per_cut.py) showed that a cut along the parameter with the largest change of a measurement makes
its epsilon much smaller (geometric mean of the ratio 0.64) than a cut along a different parameter (0.87). The rule
of the run follows one measurement, but a piece has many measurements with a large epsilon.

The new rule (gate_cut_boxes.cut_votes_by_epsilon): each measurement with epsilon / u above REFIT_ABOVE votes with
epsilon / u times its change along each parameter over its largest change.

The test uses the 13 pieces that the run cut at the end of round 1. In round 2, each half of these pieces got samples
of the measurements with epsilon / u above REFIT_ABOVE in the piece, until the half had the full count. Thus these
samples fill all of the piece, and a cut along each of the 17 parameters has samples in its two halves. For each
piece, each parameter j and each measurement with epsilon / u above REFIT_ABOVE, the test fits the quadratic in the
two halves of the cut along j, as the run does. The ratio is epsilon of the half over epsilon of the piece. The test
then compares the parameters that these rules choose:
  - the rule of the run (the cut that the run made);
  - the new rule;
  - the measurement with the largest epsilon / u alone;
  - the best parameter for the piece (the smallest geometric mean of the ratio): the limit of each rule.
The replay of the run (checks/gate_replay_smaller_epsilon.py) gives the quadratics of the pieces and the samples of
round 2. It needs no simulations.

The test writes cut_rule_test.csv (one row per piece, cut parameter, half and measurement) into the folder of the run.
run (from k_ranges): python -m checks.gate_cut_rule_test
"""
import numpy as np
import pandas as pd

from checks import gate_cut_boxes as third_gate
from checks import gate_replay_smaller_epsilon as replay
from minimal import core
from minimal import proven_range

CUT_ROUND = 1                                   # the round at the end of which the pieces were cut
TARGET = 0.1


def half_boxes(low, high, j):
    """Return the two halves (low, high) of the box [low, high] for a cut along parameter j."""
    cut = (low[j] + high[j]) / 2
    return [(low, np.where(np.arange(len(low)) == j, cut, high)), (np.where(np.arange(len(low)) == j, cut, low), high)]


def main():
    parents, round_data = {}, {}

    def on_cut(round_number, quadratics, piece_low, piece_high, part_low, part_high):
        if round_number == CUT_ROUND:
            cut = int(np.flatnonzero((part_low != piece_low) | (part_high != piece_high))[0])
            parents[(piece_low.tobytes(), piece_high.tobytes())] = (piece_low.copy(), piece_high.copy(), cut,
                                                                   tuple(x.copy() for x in quadratics))

    def on_half(round_number, piece, samples, misses, held_back, quadratics):
        if round_number == CUT_ROUND + 1:
            round_data.update(samples=samples, misses=misses, held_back=held_back)

    problem, run, _ = replay.replay_run(on_cut, on_half)
    samples, misses, held_back = round_data["samples"], round_data["misses"], round_data["held_back"]
    u, n = problem.u, len(problem.rows)
    rows, choices = [], []
    for number, (low, high, run_cut, (c, b, A, epsilon)) in enumerate(parents.values()):
        refit = epsilon / u > third_gate.REFIT_ABOVE
        for j in range(n):
            for side, (part_low, part_high) in enumerate(half_boxes(low, high, j)):
                mask = third_gate.inside(samples, part_low, part_high) & np.all(np.isfinite(misses[:, refit]), axis=1)
                middle, half = (part_low + part_high) / 2, (part_high - part_low) / 2
                *_, new_epsilon = proven_range.fitted_quadratics((samples[mask] - middle) / half,
                                                                 misses[mask][:, refit], held_back[mask])
                for i, row in enumerate(np.flatnonzero(refit)):
                    rows.append({"piece": number, "cut_parameter": j, "side": side, "samples": int(mask.sum()),
                                 "measurement_row": problem.measurements.index[row],
                                 "piece_epsilon_over_u": epsilon[row] / u[row],
                                 "ratio": new_epsilon[i] / epsilon[row]})
        largest = int(np.argmax(np.where(refit, epsilon / u, -np.inf)))
        choices.append({"piece": number, "measurements": int(refit.sum()), "run": run_cut,
                        "epsilon weighted": int(np.argmax(third_gate.cut_votes_by_epsilon(b, A, epsilon, u))),
                        "largest epsilon alone": int(np.argmax(third_gate.change_along(b, A, largest)))})
        print(f"piece {number}: {int(refit.sum())} measurements, cut of the run along row {problem.rows[run_cut]}",
              flush=True)

    table = pd.DataFrame(rows)
    table.to_csv(run / "cut_rule_test.csv", index=False, float_format=core.FULL_PRECISION)
    table["log_ratio"] = np.log(table["ratio"])
    per_cut = table.groupby(["piece", "cut_parameter"])["log_ratio"].mean()
    choices = pd.DataFrame(choices).set_index("piece")
    choices["best"] = per_cut.groupby(level=0).idxmin().map(lambda key: key[1])

    def rule_summary(rule):
        chosen = table[table["cut_parameter"] == table["piece"].map(choices[rule])]
        large = chosen[chosen["piece_epsilon_over_u"] > 1]
        geometric = float(np.exp(chosen["log_ratio"].mean()))
        return pd.Series({"geometric_mean_ratio": geometric, "median_ratio": chosen["ratio"].median(),
                          "half_or_less": np.mean(chosen["ratio"] <= 0.5),
                          "geometric_mean_ratio_epsilon_above_1": float(np.exp(large["log_ratio"].mean())),
                          "cuts_for_a_tenth": np.log(TARGET) / np.log(geometric) if geometric < 1 else np.inf,
                          "same_as_best": np.mean(choices[rule] == choices["best"])})

    print(f"\n{len(choices)} pieces, {len(table) // (2 * n)} pairs of a piece and a measurement for each cut parameter")
    print(pd.DataFrame({rule: rule_summary(rule) for rule in ("run", "epsilon weighted", "largest epsilon alone",
                                                              "best")}).T.round(3).to_string())
    print("\nthe cut parameter (parameter row) of each rule:")
    print(choices.assign(**{rule: [problem.rows[j] for j in choices[rule]]
                            for rule in ("run", "epsilon weighted", "largest epsilon alone", "best")}).to_string())


if __name__ == "__main__":
    main()
