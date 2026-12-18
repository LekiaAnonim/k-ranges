"""Draw why the verified ranges of GRI-Mech 3.0 are wide: each parameter alone against the parameter with its partners.

One line for each of the 17 active parameters, sorted by the verified range:
- the circle is the range when the other 16 parameters stay at the start point (alone, linear model of
  tradeoffs/combinations.py, ends checked by direct simulation in tradeoffs/experiment_search.py);
- the diamond is the verified range of step 9, where the other parameters move with it.
A range is given as (high value - low value) / low value, in %, on a log axis. The factor between the two is how much
the trade-offs open the range. The right column gives the row of the main partner: the parameter whose change between the two
end points cancels the largest part of the effect of the parameter on the measurements (largest positive share in
tradeoffs/partner_report.py).

All numbers come from results/tradeoffs/GRI-Mech_3.0_combinations.npz and GRI-Mech_3.0_partner_network.npz.
Run: python -m figures.why_wide   (from k_ranges)
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.lines
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path.home() / ".claude/skills/prosper-plots/assets"))
from prosper_style import COLOURS, MM, check_figure, save, use_prosper_style

from figures.narrowing import NAME
from tradeoffs import combinations

HERE = Path(__file__).resolve().parent
STEM = "GRI-Mech_3.0"
ALONE, TOGETHER = COLOURS["black"], COLOURS["blue"]
WIDTH_MM, LEFT_MM, AXIS_MM, ROW_MM, TOP_MM, BOTTOM_MM = 180, 73, 80, 8.0, 30, 24


def main():
    use_prosper_style()
    saved = np.load(combinations.OUT / f"{STEM}_combinations.npz", allow_pickle=True)
    report = np.load(combinations.OUT / f"{STEM}_partner_network.npz")
    rows = [int(r) for r in saved["rows"]]
    assert rows == [int(r) for r in report["rows"]]
    alone = np.exp((saved["alone"][:, 1] - saved["alone"][:, 0]) * saved["width"]) - 1
    together = np.exp(saved["verified_width"] * saved["width"]) - 1
    shares = report["shares"].copy()
    np.fill_diagonal(shares, -np.inf)
    partner = np.argmax(shares, axis=1)

    order = np.argsort(-together)
    n = len(rows)
    plot_mm = n * ROW_MM
    height_mm = plot_mm + TOP_MM + BOTTOM_MM
    fig = plt.figure(figsize=(WIDTH_MM * MM, height_mm * MM))
    axis = fig.add_axes((LEFT_MM / WIDTH_MM, BOTTOM_MM / height_mm, AXIS_MM / WIDTH_MM, plot_mm / height_mm))
    y = np.arange(n)[::-1]
    for position, k in zip(y, order):
        axis.plot([alone[k] * 100, together[k] * 100], [position, position], color="black", lw=3.0, zorder=2)
        axis.plot(alone[k] * 100, position, "o", color=ALONE, ms=10, zorder=3)
        axis.plot(together[k] * 100, position, "D", color=TOGETHER, mec="black", mew=1.2, ms=11, zorder=3)
        j = partner[k]
        axis.text(1.10, position, f"{rows[j]}", transform=axis.get_yaxis_transform(), fontsize=15,
                  fontweight="bold", va="center", ha="center")
    axis.set_xscale("log")
    axis.set_xlim(0.003, 1500)
    assert alone.min() * 100 > 0.003 and together.max() * 100 < 1500
    axis.set_xticks([0.01, 0.1, 1, 10, 100, 1000])
    axis.set_xticklabels(["0.01", "0.1", "1", "10", "100", "1000"])
    axis.tick_params(axis="x", which="both", top=False)
    axis.set_yticks(y)
    axis.set_yticklabels([f"{rows[k]}  {NAME[rows[k]]}" for k in order], fontsize=13)
    axis.tick_params(axis="y", which="both", length=0)
    axis.set_ylim(-0.6, n - 0.4)
    axis.set_xlabel("range: (high − low) / low (%)")
    axis.text(1.10, n - 0.3, "main\npartner\n(row)", transform=axis.get_yaxis_transform(), fontsize=14,
              fontweight="bold", va="bottom", ha="center")
    handles = [matplotlib.lines.Line2D([], [], color=ALONE, marker="o", ms=10, lw=0,
                                       label="alone: the other 16 parameters stay at the start point"),
               matplotlib.lines.Line2D([], [], color=TOGETHER, marker="D", mec="black", mew=1.2, ms=11, lw=0,
                                       label="verified: the other parameters move with it")]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.01, 1.0), frameon=False, fontsize=15,
               handletextpad=0.3, labelspacing=0.3)

    for problem in check_figure(fig, min_text_pt=12):
        print(f"why_wide: {problem}")
    save(fig, HERE / "why_wide")
    plt.close(fig)
    factor = np.log1p(together) / np.log1p(alone)
    for k in order:
        print(f"row {rows[k]:3d}: alone {alone[k] * 100:7.2f} %, verified {together[k] * 100:7.1f} %, "
              f"ln-width factor {factor[k]:6.1f}, main partner row {rows[partner[k]]} "
              f"(share {report['shares'][k, partner[k]]:+.2f})")


if __name__ == "__main__":
    main()
