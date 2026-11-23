"""This script puts the evaluated uncertainties of the 22 rates on one scale and compares them with our rule
of step 4.

It reads priors/evaluated_uncertainty.csv (one row per rate, source and statement, with the quote and the page) and
results/parameters/parameters.csv. Every statement becomes Delta log10 k: a factor F gives log10 F, and f (Nagy 2015)
and Delta log k (Baulch) are already log10. Our rule (lowest own k / 2 to highest own k * 2) is not centred on one
value, thus we compare widths: its half-width is (rule_high - rule_low) / 2 / ln 10 at each anchor.
A statement covers the measured range when its temperature range includes 835 to 2554 K. A statement without a
temperature range is marked "no T".
This script writes priors/summary.csv.
usage: python priors/compare_priors.py   (from k_ranges/)
"""
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
PARAMETERS = HERE.parent / "results" / "parameters" / "parameters.csv"
T_MEASURED = (835.0, 2554.0)
SOURCES = ["B05", "N15", "B92", "TH86", "FF1"]


def dlog10k(row):
    """Return (low, high) of the statement in Delta log10 k."""
    if row.scale == "factor":
        return np.log10(row.value_low), np.log10(row.value_high)
    return row.value_low, row.value_high


def describe(rows):
    """Return one text cell for each source, 'low-high (T range, direction)', with * when the statement
    covers 835-2554 K."""
    parts = []
    for row in rows.itertuples():
        low, high = dlog10k(row)
        value = f"{low:.2f}" if np.isclose(low, high) else f"{low:.2f}-{high:.2f}"
        if np.isnan(row.T_low_K):
            span = "no T"
        else:
            span = f"{row.T_low_K:.0f}-{'' if np.isnan(row.T_high_K) else f'{row.T_high_K:.0f}'} K"
            if row.T_low_K <= T_MEASURED[0] and (np.isnan(row.T_high_K) or row.T_high_K >= T_MEASURED[1]):
                span += " *"
        parts.append(f"{value} ({span}{', rev' if row.direction == 'reverse' else ''})")
    return "; ".join(parts)


def main():
    table = pd.read_csv(HERE / "evaluated_uncertainty.csv")
    parameters = pd.read_csv(PARAMETERS)
    rows = []
    for (rate, key, kind), group in table.groupby(["rate", "key", "kind"], sort=True):
        ours = parameters[(parameters.key == key) & (parameters.kind == kind)]
        half = (ours.rule_high - ours.rule_low) / 2 / np.log(10)
        row = {"rate": rate, "key": key, "kind": kind,
               "our_rule_half_width": f"{half.min():.2f}-{half.max():.2f}"}
        for source in SOURCES:
            row[source] = describe(group[group.source == source])
        covering = [s for s in SOURCES if "*" in row[s]]
        row["covers_835_2554_K"] = ", ".join(covering) or "none"
        rows.append(row)
    summary = pd.DataFrame(rows)
    summary.to_csv(HERE / "summary.csv", index=False)
    with pd.option_context("display.max_colwidth", 60, "display.width", 250):
        print(summary[["rate", "key", "kind", "our_rule_half_width", "B05", "N15", "covers_835_2554_K"]]
              .to_string(index=False))
    print("\nDelta log10 k: k / 10^d to k * 10^d. * = the statement covers 835-2554 K. rev = evaluated in the reverse "
          "direction. Full rows with quotes and pages: priors/evaluated_uncertainty.csv")


if __name__ == "__main__":
    main()
