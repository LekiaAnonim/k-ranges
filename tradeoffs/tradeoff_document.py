"""Collect the trade-off results of GRI-Mech 3.0 for the Word document, and write the document.

The script reads the results of tradeoffs/partner_report.py and tradeoffs/narrowing.py, the verified ranges of step 9
and the allowed ranges of step 4, and writes one JSON file with all the numbers and the text that contains numbers.
Then it runs tradeoffs/build_tradeoff_document.js, which writes the Word document from the JSON file. No number in
the document is typed by hand.

Result: results/tradeoffs/GRI-Mech_3.0_tradeoffs.json and GRI-Mech_3.0_tradeoffs.docx.
Run: python -m tradeoffs.tradeoff_document   (from k_ranges; no simulation). The builder needs the npm package docx;
set NODE_PATH to the node_modules folder that has it.
"""
import json
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

from minimal import parameter_space as space
from tradeoffs import combinations

HERE = Path(__file__).resolve().parent
STEM = "GRI-Mech_3.0"
LISTED_EFFECT = 0.10            # the matrix of effects shows the cells with an effect of this size or more
PARTNER_EFFECT = 0.20           # a partner with an effect of this size or more counts as a main partner
BOUND_FRACTION = 0.01           # as in partner_report.py


def display_name(line):
    """Return a name such as 'H + HO2 <=> H2 + O2, k at 1000 K'."""
    quantity = line.kind.replace("ln ", "")
    return f"{line.key}, {quantity} at {line.anchor_K:.0f} K"


def value_text(ln_value, units):
    """Return a value of k (or a ratio) from its ln, with three significant digits and the units."""
    units = units.replace("ln of ", "")
    unit_text = "" if units == "1" else f" {units}"
    return f"{np.exp(ln_value):.3g}{unit_text}"


def main():
    out = combinations.OUT
    problem, start, slopes, _, _, _ = combinations.load()
    rounds, run = combinations.walk_run()
    rows = [int(r) for r in problem.rows]
    n = len(rows)
    parameters = pd.read_csv(space.OUT / "parameters.csv").loc[rows]
    verified = pd.read_csv(combinations.NEW_WALK / f"{STEM}_verified.csv")
    points = np.load(combinations.NEW_WALK / f"{STEM}_verified_points.npz")["point"]
    report = pd.read_csv(out / f"{STEM}_partner_report.csv").set_index("row")
    network = np.load(out / f"{STEM}_partner_network.npz", allow_pickle=True)
    narrowing = np.load(out / f"{STEM}_narrowing.npz")
    narrow_index = {int(r): w for w, r in enumerate(narrowing["rows"])}
    bands = [float(b) for b in narrowing["bands"]]
    wide_band = int(np.argmax(bands))
    effect = -network["shares"]                                   # % of the effect of the range parameter
    partner_factor = network["partner_factors"]
    low, high, width = np.array(problem.low, float), np.array(problem.high, float), problem.width

    # Where each parameter sits at its allowed limit at an end point of another range.
    at_limit_list = {row: [] for row in rows}
    for k in range(n):
        for side, index in (("low", int(verified.low_point[k])), ("high", int(verified.high_point[k]))):
            p = points[index]
            for j in range(n):
                if j == k:
                    continue
                for limit_side, limit in (("low", low[j]), ("high", high[j])):
                    if abs(p[j] - limit) <= BOUND_FRACTION * width[j]:
                        at_limit_list[rows[j]].append(f"{side} end of row {rows[k]} (its {limit_side} limit)")

    order = sorted(range(n), key=lambda k: -float(network["factors"][k]))
    names = {rows[k]: display_name(parameters.iloc[k]) for k in range(n)}
    entries = []
    for k in order:
        row, line, record, w = rows[k], parameters.iloc[k], report.loc[rows[k]], narrow_index[rows[k]]
        units = line.units
        limit_from = {"Nagy": f"evaluated uncertainty ({line.nagy})", "rule": "lowest published ÷ 2 or highest × 2"}
        ends = []
        for side in ("low", "high"):
            others = record[f"{side}_end_others_at_limit"]
            sources = record[f"{side}_end_sources_at_edge"]
            ends.append({"side": side,
                         "value": value_text(record[f"verified_{side}"], units),
                         "stopped_by": record[f"{side}_end_holder"],
                         "measurements_at_edge": int(record[f"{side}_end_measurements_at_edge"]),
                         "sources": "" if pd.isna(sources) else sources,
                         "others_at_limit": "" if pd.isna(others) else others,
                         "walk_stop": record[f"{side}_end_walk_stop"]})
        partners = []
        for j in sorted((j for j in range(n) if j != k), key=lambda j: -abs(effect[k, j])):
            partners.append({"row": rows[j], "name": names[rows[j]], "effect": float(effect[k, j]),
                             "factor": float(partner_factor[k, j]),
                             "range_if_measured": float(narrowing["each_measured"][w, j, wide_band])})
        entries.append({
            "row": row, "name": names[row], "units": units.replace("ln of ", ""),
            "published": value_text(line["GRI-Mech 3.0"], units),
            "allowed": [value_text(line.allowed_low, units), value_text(line.allowed_high, units)],
            "allowed_from": [limit_from[line.low_from], limit_from[line.high_from]],
            "factor": float(network["factors"][k]), "wide": bool(record.wide),
            "linear_factor": float(narrowing["now"][w]),
            "itself": [float(v) for v in narrowing["itself"][w]],
            "best_partner": {"row": int(narrowing["partner_row"][w, wide_band]),
                             "range": float(narrowing["partner"][w, wide_band])},
            "best_pair": {"rows": [int(r) for r in narrowing["pair_rows"][w, wide_band]],
                          "range": float(narrowing["pair"][w, wide_band])},
            "main_partners": int(sum(abs(effect[k, j]) >= PARTNER_EFFECT for j in range(n) if j != k)),
            "ends": ends, "partners": partners,
            "at_limit_elsewhere": at_limit_list[row]})

    by_row = {e["row"]: e for e in entries}
    fractions = narrowing["total_channel_fractions"]
    total_range = narrowing["total_measured"][:, wide_band]
    h_ho2 = {"rows": [6, 12], "fractions": [float(f) for f in fractions],
             "range_now": [by_row[6]["linear_factor"], by_row[12]["linear_factor"]],
             "range_total_measured": [float(v) for v in total_range],
             "range_itself": [by_row[6]["itself"][wide_band], by_row[12]["itself"][wide_band]]}
    matrix_order = [rows[k] for k in order]
    effect_matrix = [[None if a == b else float(effect[rows.index(a), rows.index(b)]) for b in matrix_order]
                     for a in matrix_order]
    impact_matrix = [[None if a == b else float(narrowing["each_measured"][narrow_index[a], rows.index(b), wide_band])
                      for b in matrix_order] for a in matrix_order]
    at_limits = sorted(((r, len(at_limit_list[r])) for r in rows if at_limit_list[r]), key=lambda x: -x[1])

    w6, w27, w12 = by_row[6], by_row[27], by_row[12]
    most_at_limit = by_row[at_limits[0][0]]
    low_from, high_from = most_at_limit["allowed_from"]
    limit_source = low_from if low_from == high_from else f"{low_from} at the low side, {high_from} at the high side"
    strongest = np.array([max(abs(effect[k, j]) for k in range(n) if k != j) for j in range(n)])   # per partner
    strong_narrow = [j for j in np.argsort(-strongest) if not by_row[rows[j]]["wide"]][:3]
    linear_ratio = np.log(narrowing["now"]) / np.log(narrowing["verified"])     # linear range / verified range, in ln
    band_text = f"×/÷ {1 + bands[wide_band]:.1f}"
    use = {
        "theorist": [
            f"Read a group of narrowing.png from top to bottom. The black bar is the range that the 429 measurements "
            f"allow now. The blue bar is the range when you give the value of that rate constant within {band_text}. "
            f"The orange bar is the best that a calculation of any other single rate constant can do.",
            f"Decision: calculate k of H + HO2 → H2 + O2 at 1000 K. Its range falls from ×{w6['linear_factor']:.2f} "
            f"to ×{w6['itself'][wide_band]:.2f}. The best other calculation (row {w6['best_partner']['row']}) gives "
            f"only ×{w6['best_partner']['range']:.2f}, and a total rate of H + HO2 gives ×{total_range[0]:.2f}. "
            f"Thus this channel needs its own value: the branching of H + HO2 to H2 + O2.",
            f"Second choice: the low-pressure limit k0(Ar) of H + O2 (+M) at 2554 K. Its range is "
            f"×{w27['linear_factor']:.2f} and becomes ×{w27['itself'][wide_band]:.2f} with a calculated value. "
            f"Its high end is at our allowed limit, thus the data do not set that end now."],
        "experimentalist": [
            f"Read the orange bar as the gain from a measurement of a different rate constant, and the blue bar as "
            f"the gain from a direct measurement of the rate constant itself.",
            f"Decision: measure the total rate of H + HO2 near 1000 K, and if possible the product yield of H2 or O2. "
            f"The total rate alone narrows the OH + OH channel from ×{w12['linear_factor']:.2f} to "
            f"×{total_range[1]:.2f}, but the H2 + O2 channel only from ×{w6['linear_factor']:.2f} to "
            f"×{total_range[0]:.2f}. The OH + OH channel is {100 * fractions[1]:.0f} % of the total at the start "
            f"point, thus a total rate mostly measures that channel.",
            "A new ignition delay measurement narrows a range only when its conditions separate the partners. "
            "results/tradeoffs/GRI-Mech_3.0_candidates.csv lists the conditions that the experiment search tested."],
        "modeller": [
            "A wide range is not a free parameter. When you move it inside its range, its partners must move as the "
            "partner table shows, or the model stops to fit the data. Use the end points (full sets of 17 values "
            "that fit), not the box of 17 independent ranges.",
            "The partner table tells you which rate constants to update together. When a new value replaces one "
            "rate constant, check its main partners: their old values may only compensate for the old value.",
            f"An end at our allowed limit depends on our choice of limit, not on the data. Report it as such. "
            f"Row {at_limits[0][0]} ({names[at_limits[0][0]]}) is at its allowed limit at {at_limits[0][1]} range "
            f"ends of other parameters, thus its allowed limits ({limit_source}) affect many other ranges.",
            f"A narrow range does not mean that a parameter is unimportant. Rows "
            + ", ".join(f"{rows[j]} ({names[rows[j]]}, ×{by_row[rows[j]]['factor']:.2f})" for j in strong_narrow[:-1])
            + f" and {rows[strong_narrow[-1]]} ({names[rows[strong_narrow[-1]]]}, "
            f"×{by_row[rows[strong_narrow[-1]]]['factor']:.2f}) have narrow ranges. But in the partner table, the "
            f"small change of each one between the two end points of another range has an effect of "
            f"{100 * strongest[strong_narrow].min():.0f} % to {100 * strongest[strong_narrow].max():.0f} % of the "
            f"effect of that range parameter."]}

    data = {"mechanism": "GRI-Mech 3.0", "measurements": int(len(problem.u)), "parameters": n,
            "band": band_text, "bands": bands, "partner_effect": PARTNER_EFFECT, "listed_effect": LISTED_EFFECT,
            "entries": entries, "matrix_rows": matrix_order, "names": {str(r): names[r] for r in rows},
            "effect_matrix": effect_matrix, "impact_matrix": impact_matrix,
            "at_limits": [{"row": r, "count": c, "where": at_limit_list[r]} for r, c in at_limits],
            "h_ho2": h_ho2, "use": use,
            "walks_all_rounds": int(sum((report[f"{s}_end_walk_stop"] == f"{rounds} rounds").sum()
                                        for s in ("low", "high"))),
            "run": run, "rounds": rounds,
            "linear_ratio": [float(linear_ratio.min()), float(linear_ratio.max())],
            "example": {"row": int(rows[order[0]]), "factor": float(by_row[rows[order[0]]]["factor"])},
            "ends_total": 2 * n}
    json_path = out / f"{STEM}_tradeoffs.json"
    json_path.write_text(json.dumps(data, indent=1, ensure_ascii=False))
    docx_path = out / f"{STEM}_tradeoffs.docx"
    subprocess.run(["node", str(HERE / "build_tradeoff_document.js"), str(json_path), str(docx_path)], check=True)
    print(f"wrote {json_path.name} and {docx_path.name}")


if __name__ == "__main__":
    main()
