"""Report the partners of each verified range and what holds each end (step 1 of the strategy for trade-offs in
PLAN.md), for the GRI-Mech 3.0 group of the run in results/minimal_new_walk. The script makes no simulation.

The two end points. Step 9 gives each end of the verified range of parameter k as a real point of F: the start point
or a corner of a walk that fits every measurement of the group. The low end point has the smallest p_k, and the high
end point has the largest p_k. Every parameter is a logarithm (ln k, ln k0 or ln of a ratio), thus a change dp of a
parameter is a factor exp(dp) on its quantity.

The partners of parameter k are the other parameters that change between the two end points. The report gives two
measures for each partner j:
1. the factor exp(p_j(high end) - p_j(low end)) on its quantity;
2. the cancelled part: the part of the effect of the change of p_k on the delays that the change of p_j cancels. With
   the slopes S of step 8.2 at the start point and the weights w_i = 1 / u_i^2,
       cancelled_j = - sum_i w_i (S_ik dp_k)(S_ij dp_j) / sum_i w_i (S_ik dp_k)^2.
   It is 1 when the change of p_j cancels the full effect of p_k, and it is negative when the change of p_j adds to
   it. The sum over all partners is near 1 when the delays do not change between the end points. The slopes come from
   the start point only, thus the cancelled parts are an approximation.
A partner is listed when its cancelled part is at least PARTNER_SHARE in magnitude.

What holds an end. At each end point, the report gives:
- if p_k is at its allowed limit (within BOUND_FRACTION of the allowed width): then the allowed bound holds the end;
- the other parameters at an allowed limit: their bounds can hold the end together with the data;
- the measurements at the edge of their uncertainty (|miss| / u >= EDGE): the data hold the end;
- the reason why the walk that found the point stopped. "N rounds" (N is most_rounds of the job file of the run)
  means that the walk used all its rounds; the true end of F can be farther. "the trust square is smaller than END_TOLERANCE" means that the walk could not move
  farther.

Times at an end point: for each parameter j, the number of range ends (of the other parameters) where p_j is at its
allowed limit. A parameter with a large number is a partner of many ranges through its allowed bound.

Result: results/tradeoffs/GRI-Mech_3.0_partner_report.md, GRI-Mech_3.0_partner_report.csv and
GRI-Mech_3.0_partner_network.npz (the end holders of figures/narrowing.py).
Run: python -m tradeoffs.partner_report   (from k_ranges)
"""
import json

import numpy as np
import pandas as pd

from tradeoffs import combinations

PARTNER_SHARE = 0.10
BOUND_FRACTION = 0.01
EDGE = 0.99
WIDE_FACTOR = 1.5                  # a range wider than this factor on its quantity is wide
LISTED_SOURCES = 20


def name_of(parameters, row):
    """Return the quantity, the reaction and the anchor temperature of a parameter row."""
    entry = parameters.loc[row]
    temperature = "" if np.isnan(entry["anchor_K"]) else f" at {entry['anchor_K']:.0f} K"
    return f"{entry['kind'].replace('ln ', '')} of {entry['key']}{temperature}"


def bath_gas(mixture):
    """Return the bath gas of a mixture: the species with the largest mole fraction."""
    fractions = json.loads(mixture)
    return max(fractions, key=fractions.get)


def edge_measurements(miss, problem):
    """Return the number of measurements at the edge of their uncertainty and a short list of their sources."""
    ratio = np.abs(miss) / problem.u
    at_edge = ratio >= EDGE
    if not at_edge.any():
        return 0, ""
    table = problem.measurements[at_edge].copy()
    table["bath"] = table.mixture.apply(bath_gas)
    table["too_slow"] = miss[at_edge] > 0
    parts = []
    for source, group in table.groupby("source"):
        slow = int(group.too_slow.sum())
        parts.append((len(group), f"{source} ({len(group)}: {group.temperature_K.min():.0f}-"
                                   f"{group.temperature_K.max():.0f} K, {group.pressure_Pa.min() / 101325:.3g}-"
                                   f"{group.pressure_Pa.max() / 101325:.3g} atm, {'/'.join(sorted(set(group.bath)))}; "
                                   f"{slow} too slow, {len(group) - slow} too fast)"))
    parts.sort(key=lambda part: -part[0])
    listed = "; ".join(text for _, text in parts[:LISTED_SOURCES])
    if len(parts) > LISTED_SOURCES:
        listed += f"; {len(parts) - LISTED_SOURCES} more sources"
    return int(at_edge.sum()), listed


def walk_of(point_index, corner_file, rows):
    """Return the walk that found a verified point (point 0 is the start point) and the reason for its stop."""
    if point_index == 0:
        return "start point", "-"
    j = point_index - 1
    side = "low" if corner_file["side"][j] == 1 else "high"
    return f"{side} walk of row {rows[corner_file['parameter'][j]]}", str(corner_file["reason"][j])


def main():
    problem, start, slopes, _, _, _ = combinations.load()
    stem, rows, width, u = problem.stem, problem.rows, problem.width, problem.u
    parameters = problem.parameters
    verified = pd.read_csv(combinations.NEW_WALK / f"{stem}_verified.csv")
    saved = np.load(combinations.NEW_WALK / f"{stem}_verified_points.npz")
    points, misses = saved["point"], saved["miss"]
    corner_file = np.load(combinations.NEW_WALK / f"{stem}_corners.npz")
    rounds, run = combinations.walk_run()
    all_rounds_reason = f"{rounds} rounds"
    weights = 1 / u ** 2
    n = len(rows)

    records, sections = [], []
    shares, partner_factors = np.full((n, n), np.nan), np.full((n, n), np.nan)
    holders, all_rounds, edge_counts = np.empty((n, 2), dtype=object), np.zeros((n, 2), bool), np.zeros((n, 2), int)
    times_at_end, times_at_end_side = np.zeros(n, int), np.empty(n, dtype=object)
    for k in range(n):
        line = verified.iloc[k]
        low_index, high_index = int(line.low_point), int(line.high_point)
        change = points[high_index] - points[low_index]
        factor = float(np.exp(change[k]))
        own_effect = slopes[:, k] * change[k]
        cancelled = np.array([-np.sum(weights * own_effect * slopes[:, j] * change[j]) / np.sum(weights * own_effect ** 2)
                              if j != k else np.nan for j in range(n)])
        shares[k], partner_factors[k] = cancelled, np.exp(change)
        order = [j for j in np.argsort(-np.abs(np.nan_to_num(cancelled))) if j != k and abs(cancelled[j]) >= PARTNER_SHARE]
        partners = [f"row {rows[j]} {name_of(parameters, rows[j])}: x {np.exp(change[j]):.2f}, cancels "
                    f"{100 * cancelled[j]:.0f} %" for j in order]
        ends = []
        for side, index, limit in (("low", low_index, problem.low), ("high", high_index, problem.high)):
            p = points[index]
            own_at_bound = abs(p[k] - limit[k]) <= BOUND_FRACTION * width[k]
            others = [f"row {rows[j]} at its allowed {'low' if abs(p[j] - problem.low[j]) <= BOUND_FRACTION * width[j] else 'high'}"
                      for j in range(n) if j != k and min(abs(p[j] - problem.low[j]), abs(p[j] - problem.high[j]))
                      <= BOUND_FRACTION * width[j]]
            count, sources = edge_measurements(misses[index], problem)
            walk, reason = walk_of(index, corner_file, rows)
            if own_at_bound:
                holder = "its own allowed bound"
            elif count:
                holder = "the data" + (" and the bounds of other parameters" if others else "")
            else:
                holder = "not found"
            ends.append({"side": side, "value": p[k], "holder": holder, "others": others, "count": count,
                         "sources": sources, "walk": walk, "reason": reason})
            column = 0 if side == "low" else 1
            holders[k, column], edge_counts[k, column] = holder, count
            all_rounds[k, column] = reason == all_rounds_reason
            for j in range(n):
                if j == k:
                    continue
                for bound_side, bound in (("low", problem.low[j]), ("high", problem.high[j])):
                    if abs(p[j] - bound) <= BOUND_FRACTION * width[j]:
                        times_at_end[j] += 1
                        times_at_end_side[j] = bound_side
        wide = factor >= WIDE_FACTOR
        records.append({"row": rows[k], "parameter": name_of(parameters, rows[k]), "verified_low": line.verified_low,
                        "verified_high": line.verified_high, "factor": factor, "wide": wide,
                        "cancelled_sum": float(np.nansum(cancelled)),
                        "partners": "; ".join(partners), **{f"{e['side']}_end_holder": e["holder"] for e in ends},
                        **{f"{e['side']}_end_walk_stop": e["reason"] for e in ends},
                        **{f"{e['side']}_end_measurements_at_edge": e["count"] for e in ends},
                        **{f"{e['side']}_end_point": int(i) for e, i in zip(ends, (low_index, high_index))},
                        **{f"{e['side']}_end_others_at_limit": "; ".join(e["others"]) for e in ends},
                        **{f"{e['side']}_end_sources_at_edge": e["sources"] for e in ends}})
        text = [f"### Row {rows[k]}: {name_of(parameters, rows[k])}", "",
                f"Verified range {line.verified_low:.3f} to {line.verified_high:.3f}: a factor of {factor:.2f} on the "
                f"quantity{' (wide)' if wide else ''}.", "",
                f"Partners (between the low end point and the high end point; the partners listed cancel together "
                f"{100 * np.nansum(cancelled[order]):.0f} % of the effect, all parameters "
                f"{100 * np.nansum(cancelled):.0f} %):"]
        text += [f"- {partner}" for partner in partners] or ["- none above the limit"]
        text.append("")
        for e in ends:
            text.append(f"{e['side'].capitalize()} end {e['value']:.3f}, held by {e['holder']}. The point comes from the "
                        f"{e['walk']} (stop: {e['reason']}).")
            if e["others"]:
                text.append(f"- other parameters at an allowed limit: {', '.join(e['others'])}")
            text.append(f"- measurements at the edge (|miss| / u >= {EDGE}): {e['count']}"
                        + (f": {e['sources']}" if e["count"] else ""))
        sections.append("\n".join(text))

    factors = np.array([r["factor"] for r in records])
    np.savez(combinations.OUT / f"{stem}_partner_network.npz", rows=rows,
             names=np.array([name_of(parameters, r) for r in rows]), factors=factors, shares=shares,
             partner_factors=partner_factors, holders=holders.astype(str), all_rounds=all_rounds,
             edge_counts=edge_counts, times_at_end=times_at_end, times_at_end_side=times_at_end_side.astype(str),
             partner_share=PARTNER_SHARE, wide_factor=WIDE_FACTOR)
    table = pd.DataFrame(records).sort_values("factor", ascending=False)
    table.to_csv(combinations.OUT / f"{stem}_partner_report.csv", index=False, float_format="%.5g")
    order = list(table.index)
    rounds_limit = int(np.sum(corner_file["reason"] == all_rounds_reason))
    summary = ["| Row | Parameter | Factor | Low end held by | High end held by | Main partners |", "|---|---|---|---|---|---|"]
    for k in order:
        r = records[k]
        main = "; ".join(p.split(":")[0] + " (" + p.split("cancels ")[1] + ")" for p in r["partners"].split("; ")[:3]) \
            if r["partners"] else "none"
        flag = lambda side: r[f"{side}_end_holder"] + (" (walk used all rounds)" if r[f"{side}_end_walk_stop"] == all_rounds_reason
                                                      and r[f"{side}_end_holder"] != "its own allowed bound" else "")
        summary.append(f"| {r['row']} | {r['parameter']} | {r['factor']:.2f} | {flag('low')} | {flag('high')} | {main} |")
    header = [f"# Partners and end holders of the verified ranges: {problem.name}", "",
              f"Made by tradeoffs/partner_report.py from the {run}, without new "
              "simulations. Read the module docstring for the definitions.", "",
              f"{rounds_limit} of the {len(corner_file['reason'])} walks used all {rounds} rounds. When such a walk gives an "
              "end that is not at an allowed bound, the true end of F can be farther.", "",
              f"A range is wide when its factor is at least {WIDE_FACTOR}. The factor is exp(verified high - verified "
              "low) on the quantity (k, k0 or the ratio of k0).", "", "## Summary", ""] + summary + ["", "## Each range", ""]
    report = "\n".join(header) + "\n" + "\n\n".join(sections[k] for k in order) + "\n"
    (combinations.OUT / f"{stem}_partner_report.md").write_text(report)
    print("\n".join(summary))


if __name__ == "__main__":
    main()
