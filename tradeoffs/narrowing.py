"""Estimate how much a new direct measurement would narrow each wide verified range of GRI-Mech 3.0.

A wide range is a verified range (the run in results/minimal_new_walk) where the high value is WIDE_FACTOR times the low
value or more. A direct measurement (or a theory calculation) of one parameter gives that parameter a band: the
value at the start point, times or divided by (1 + BAND). The question is: how wide is the range of a wide parameter
when one parameter or two parameters must stay inside such a band?

The model. The miss of measurement i is linear in the parameters from the start point of step 8.2:
miss_i(p) = miss_i(start) + sum_j S_ij (p_j - start_j), with S the central-difference slopes at the start point. A point
fits when |miss_i(p)| <= u_i for all 429 measurements and every parameter is inside its allowed range. The range of
parameter k is the minimum and the maximum of p_k over these points: two linear programmes. A band changes the
allowed range of the measured parameter only.

The ln of a linear range is 0.97 to 1.38 times the ln of the verified range (the script prints the comparison),
thus the model gives the right size. It is an estimate: the walks of step 8.2 give the verified ranges with the slopes at many points,
and the model uses the slopes at the start point only.

For each of the 17 parameters (the wide ones are flagged) the script calculates the range factor exp(high - low) for:
- now: no new measurement;
- itself: the wide parameter itself in a band;
- best partner: the one other parameter whose band gives the smallest range;
- best pair: the two other parameters whose bands together give the smallest range;
- each other parameter in a band, one at a time (the matrix each_measured).
For H + HO2 at 1000 K, whose two product channels H2 + O2 (row 6) and OH + OH (row 12) are both active, it also
calculates the ranges of the two channels when the total rate is measured.
It also records which ends of each linear range are at the allowed limit of the wide parameter: such an end comes from
our limit, not from the data.

Result: results/tradeoffs/GRI-Mech_3.0_narrowing.npz and GRI-Mech_3.0_narrowing.csv.
Run: python -m tradeoffs.narrowing   (from k_ranges; no simulation, about three minutes)
"""
from itertools import combinations as pairs_of

import numpy as np
import pandas as pd
from scipy.optimize import linprog

from tradeoffs import combinations

WIDE_FACTOR = 1.5
BANDS = (0.1, 0.2)              # a measurement band of times or divided by 1.1 and 1.2
AT_LIMIT = 0.01                 # an end within this fraction of the allowed width is at the allowed limit


def linear_range(k, slopes, u, start, start_miss, lowest, highest):
    """Return the lowest and the highest value of parameter k over the points where the linear misses fit and every
    parameter is inside [lowest, highest]."""
    a_ub = np.vstack([slopes, -slopes])
    b_ub = np.concatenate([u - start_miss + slopes @ start, u + start_miss - slopes @ start])
    ends = []
    for sign in (1, -1):
        objective = np.zeros(len(start))
        objective[k] = sign
        result = linprog(objective, A_ub=a_ub, b_ub=b_ub, bounds=list(zip(lowest, highest)), method="highs")
        if result.status != 0:
            raise RuntimeError(f"linear programme for parameter {k}: {result.message}")
        ends.append(result.x[k])
    return ends[0], ends[1]


def banded(lowest, highest, start, measured, band):
    """Return copies of the allowed limits where each measured parameter must stay within start +- ln(1 + band)."""
    lowest, highest = lowest.copy(), highest.copy()
    for j in measured:
        lowest[j] = max(lowest[j], start[j] - np.log(1 + band))
        highest[j] = min(highest[j], start[j] + np.log(1 + band))
    return lowest, highest


def range_with_total_measured(k, members, slopes, u, start, start_miss, lowest, highest, band):
    """Return the lowest and the highest value of parameter k when the total rate of the channels `members` (one
    reaction, several product channels) is measured within x/ (1 + band) of its value at the start point. The ln of the
    total is linear near the start point: d ln(sum k_j) = sum f_j d ln k_j, with f_j the channel fractions at the
    start point."""
    fractions = np.exp(start[members]) / np.exp(start[members]).sum()
    total = np.zeros(len(start))
    total[members] = fractions
    half = np.log(1 + band)
    a_ub = np.vstack([slopes, -slopes, total, -total])
    b_ub = np.concatenate([u - start_miss + slopes @ start, u + start_miss - slopes @ start,
                           [total @ start + half, -(total @ start - half)]])
    ends = []
    for sign in (1, -1):
        objective = np.zeros(len(start))
        objective[k] = sign
        result = linprog(objective, A_ub=a_ub, b_ub=b_ub, bounds=list(zip(lowest, highest)), method="highs")
        if result.status != 0:
            raise RuntimeError(f"linear programme for parameter {k} with a total measured: {result.message}")
        ends.append(result.x[k])
    return ends[0], ends[1], fractions


def main():
    problem, start, slopes, start_miss, _, _ = combinations.load()
    u, rows, width = problem.u, problem.rows, problem.width
    allowed_low, allowed_high = np.array(problem.low, float), np.array(problem.high, float)
    verified = pd.read_csv(combinations.NEW_WALK / f"{problem.stem}_verified.csv")
    verified_factor = np.exp(verified.verified_high.to_numpy() - verified.verified_low.to_numpy())
    order = list(np.argsort(-verified_factor))
    n = len(rows)

    def factor(k, measured, band):
        low, high = linear_range(k, slopes, u, start, start_miss,
                                 *banded(allowed_low, allowed_high, start, measured, band))
        return np.exp(high - low), (low, high)

    print("row  verified  linear   ln linear / ln verified")
    for k in range(n):
        linear = factor(k, (), 0)[0]
        print(f"{rows[k]:3d}  {verified_factor[k]:8.2f}  {linear:6.2f}  {np.log(linear) / np.log(verified_factor[k]):6.2f}")

    records = []
    now = np.zeros(n)
    own_limit = np.zeros((n, 2), bool)
    itself, partner, pair = (np.zeros((n, len(BANDS))) for _ in range(3))
    each_measured = np.full((n, n, len(BANDS)), np.nan)          # [k, j, band]: range of k when j is measured
    partner_row, pair_rows = np.zeros((n, len(BANDS)), int), np.zeros((n, len(BANDS), 2), int)
    for w, k in enumerate(order):
        now[w], (low, high) = factor(k, (), 0)
        own_limit[w] = (abs(low - allowed_low[k]) <= AT_LIMIT * width[k], abs(high - allowed_high[k]) <= AT_LIMIT * width[k])
        others = [j for j in range(n) if j != k]
        for b, band in enumerate(BANDS):
            itself[w, b] = factor(k, (k,), band)[0]
            for j in others:
                each_measured[w, j, b] = factor(k, (j,), band)[0]
            best = min(others, key=lambda j: each_measured[w, j, b])
            partner[w, b], partner_row[w, b] = each_measured[w, best, b], rows[best]
            double = {(i, j): factor(k, (i, j), band)[0] for i, j in pairs_of(others, 2)}
            best_pair = min(double, key=double.get)
            pair[w, b], pair_rows[w, b] = double[best_pair], [rows[best_pair[0]], rows[best_pair[1]]]
            records.append({"row": rows[k], "verified_factor": verified_factor[k], "linear_factor": now[w],
                            "wide": verified_factor[k] >= WIDE_FACTOR,
                            "low_end_at_own_limit": own_limit[w, 0], "high_end_at_own_limit": own_limit[w, 1],
                            "band": f"x/ {1 + band:.1f}", "itself_measured": itself[w, b],
                            "best_partner_row": rows[best], "best_partner_measured": partner[w, b],
                            "best_pair_rows": f"{rows[best_pair[0]]} and {rows[best_pair[1]]}",
                            "best_pair_measured": pair[w, b]})

    # H + HO2 at 1000 K has two product channels in the active set: H2 + O2 (row 6) and OH + OH (row 12).
    channels = [list(rows).index(6), list(rows).index(12)]
    total_measured = np.zeros((len(channels), len(BANDS)))
    for c, k in enumerate(channels):
        for b, band in enumerate(BANDS):
            low, high, fractions = range_with_total_measured(k, channels, slopes, u, start, start_miss, allowed_low,
                                                             allowed_high, band)
            total_measured[c, b] = np.exp(high - low)
    print(f"\nH + HO2 at 1000 K: channel fractions at the start point {np.round(fractions, 3)} (rows 6, 12); "
          f"range when the total rate is measured: row 6 {np.round(total_measured[0], 2)}, "
          f"row 12 {np.round(total_measured[1], 2)} (bands {BANDS})")

    stem = problem.stem
    order_rows = np.array(rows)[order]
    np.savez(combinations.OUT / f"{stem}_narrowing.npz", rows=order_rows, all_rows=np.array(rows),
             verified=verified_factor[order], wide=verified_factor[order] >= WIDE_FACTOR, now=now, own_limit=own_limit,
             bands=np.array(BANDS), itself=itself, partner=partner, partner_row=partner_row, pair=pair,
             pair_rows=pair_rows, each_measured=each_measured, total_channel_rows=np.array([6, 12]),
             total_channel_fractions=fractions, total_measured=total_measured)
    table = pd.DataFrame(records)
    table.to_csv(combinations.OUT / f"{stem}_narrowing.csv", index=False, float_format="%.4g")
    print()
    print(table.to_string(index=False, float_format=lambda x: f"{x:.2f}"))


if __name__ == "__main__":
    main()
