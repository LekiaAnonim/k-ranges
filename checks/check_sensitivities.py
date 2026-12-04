"""This is the check of step 7: the sensitivities, the active parameters and the cost of steps 8 and 9.

1. Every perturbed simulation must have a delay (no missing value in the forward or the backward difference).
2. The forward and the backward differences must agree where a sensitivity matters: for each entry with
   |linear_change| (S * allowed width / measurement uncertainty, see sensitivities.py) above ACTIVE_LIMIT, |forward - backward| <=
   AGREE_RELATIVE * |central| + NOISE, at least for AGREE_SHARE of these entries. NOISE comes from the time-step test of
   step 5 (a relative error of 1.6e-4 in a delay gives 2 * 1.6e-4 / h in a difference). A larger difference means
   curvature over the step; the check lists the parameters where it is largest, because the surrogates of step 8 must
   follow that curvature. AGREE_RELATIVE and AGREE_SHARE are choices.
The check also reports, without a limit:
- the number of active parameters for several values of ACTIVE_LIMIT (you set the value for step 8);
- the singular values of the linear_change matrix, thus the number of combinations of the parameters that move the
  delays by more than ACTIVE_LIMIT measurement uncertainties (root-sum-square over the points);
- the time of one simulation and the cost of steps 8 and 9: quadratic terms (n + 1)(n + 2) / 2 for n active parameters,
  SAMPLES_PER_TERM samples for each term, each sample one simulation of every measurement.
Run sensitivities.py first. This check writes results/sensitivities/check.csv.
usage (from k_ranges): python -m checks.check_sensitivities
"""
import numpy as np
import pandas as pd

from minimal import core
from minimal import fit_test
from minimal import sensitivities as sens

AGREE_RELATIVE = 0.2
AGREE_SHARE = 0.95
NOISE = 2 * 1.6e-4 / sens.STEP_LN
ACTIVE_LIMITS = (0.05, 0.1, 0.2, 0.5, 1.0)
SAMPLES_PER_TERM = 3
SEARCH_RUNS_PER_END = 10                   # step 9: direct simulations of all measurements for each end (an estimate)


def main():
    rows = []
    for name in core.MECHANISMS:
        stem = core.core_file(name).stem
        data = np.load(sens.OUT / f"{stem}.npz")
        screening = pd.read_csv(sens.OUT / f"{stem}_screening.csv")
        forward, backward, central = data["forward"], data["backward"], data["central"]
        linear_change = data["linear_change"]
        missing = int(np.isnan(forward).sum() + np.isnan(backward).sum())
        matters = np.abs(linear_change) > sens.ACTIVE_LIMIT
        agree = np.abs(forward - backward) <= AGREE_RELATIVE * np.abs(central) + NOISE
        share = float(agree[matters].mean()) if matters.any() else 1.0
        print(f"{name}: missing delays {missing} -> {'pass' if missing == 0 else 'FAIL'}; forward and backward agree for "
              f"{share:.1%} of the {int(matters.sum())} entries that matter (limit {AGREE_SHARE:.0%}) -> "
              f"{'pass' if share >= AGREE_SHARE else 'FAIL'}")
        curved = pd.Series((~agree & matters).sum(axis=1), index=screening.key + " " + screening.kind + " " +
                           screening.anchor_K.round(0).astype(int).astype(str) + " K")
        if curved.max() > 0:
            print("  curvature over the step (entries that matter and do not agree), the largest:",
                  curved[curved > 0].sort_values(ascending=False).head(6).to_dict())

        singular = np.linalg.svd(np.nan_to_num(linear_change), compute_uv=False)
        seconds = data["seconds"]
        measurements = linear_change.shape[1]
        for limit in ACTIVE_LIMITS:
            n = int((screening.largest_linear_change > limit).sum())
            terms = (n + 1) * (n + 2) // 2
            samples = SAMPLES_PER_TERM * terms
            step8 = samples * measurements * seconds.mean() / fit_test.WORKERS / 3600
            step9 = 2 * n * SEARCH_RUNS_PER_END * measurements * seconds.mean() / fit_test.WORKERS / 3600
            rows.append({"mechanism": name, "active_limit": limit, "active": n,
                         "directions": int((singular > limit).sum()), "quadratic_terms": terms,
                         "step8_samples": samples, "step8_hours": step8, "step9_hours": step9})
        print(f"  one simulation: median {np.median(seconds) * 1e3:.0f} ms, mean {seconds.mean() * 1e3:.0f} ms; "
              f"largest singular values {np.round(singular[:10], 1).tolist()}")
    table = pd.DataFrame(rows)
    table.to_csv(sens.OUT / "check.csv", index=False)
    print(f"\nreported, not a limit: active parameters, resolvable directions and cost on {fit_test.WORKERS} processes")
    print(table.round({"step8_hours": 1, "step9_hours": 1}).to_string(index=False))


if __name__ == "__main__":
    main()
