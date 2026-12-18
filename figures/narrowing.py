"""Draw what a new direct measurement would do to each wide verified range of GRI-Mech 3.0.

One group of bars for each wide range (a high value of 1.5 times the low value or more), from the widest at the top.
A bar gives the range as high value / low value, on a log axis, from the linear model of tradeoffs/narrowing.py:
- now: no new measurement; the diamond is the verified range of step 9;
- best partner measured: the one other parameter whose direct measurement narrows the range most;
- itself measured: a direct measurement of the parameter itself.
A measurement keeps its parameter within x/ 1.2 of the value at the start point (the bar) or within x/ 1.1 (the
black tick). The note of a group says when an end of the verified range is at our allowed limit and not set by the
data (from tradeoffs/partner_report.py: the end point is within 1 % of the allowed width from the limit).

All numbers come from results/tradeoffs/GRI-Mech_3.0_narrowing.npz (tradeoffs/narrowing.py) and
GRI-Mech_3.0_partner_network.npz (tradeoffs/partner_report.py).
Run: python -m figures.narrowing   (from k_ranges)
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path.home() / ".claude/skills/prosper-plots/assets"))
from prosper_style import COLOURS, MM, check_figure, save, use_prosper_style

from tradeoffs import combinations

HERE = Path(__file__).resolve().parent
STEM = "GRI-Mech_3.0"
NAME = {0: "H+H2O2→H2+HO2, k 1000 K", 1: "H+H2O2→H2+HO2, k 1437 K", 6: "H+HO2→H2+O2, k 1000 K",
        12: "H+HO2→OH+OH, k 1000 K", 13: "H+HO2→OH+OH, k 1437 K", 25: "H+O2(+M), k0(Ar) 1000 K",
        26: "H+O2(+M), k0(Ar) 1437 K", 27: "H+O2(+M), k0(Ar) 2554 K", 31: "H+O2(+M), H2/Ar",
        32: "H+O2(+M), H2O/Ar", 33: "H+O2(+M), N2/Ar", 34: "H+O2(+M), O2/Ar", 35: "H+O2→O+OH, k 1000 K",
        36: "H+O2→O+OH, k 1437 K", 37: "H+O2→O+OH, k 2554 K", 38: "H2+O→H+OH, k 1000 K",
        67: "H2O2(+M)→2OH, k0 1000 K"}
BARS = (("now", COLOURS["black"], None), ("partner", COLOURS["vermilion"], "//"), ("itself", COLOURS["blue"], None))
HEADER_MM, BAR_MM, GAP_MM = 8.0, 7.0, 3.0
WIDTH_MM, LEFT_MM, TOP_MM, BOTTOM_MM = 180, 74, 2, 34


def main():
    use_prosper_style()
    data = np.load(combinations.OUT / f"{STEM}_narrowing.npz")
    report = np.load(combinations.OUT / f"{STEM}_partner_network.npz", allow_pickle=True)
    verified_holders = {int(r): h for r, h in zip(report["rows"], report["holders"])}
    keep = data["wide"]
    data = {key: (data[key][keep] if key in ("rows", "verified", "now", "own_limit", "itself", "partner",
                                             "partner_row", "pair", "pair_rows") else data[key]) for key in data.files}
    rows, bands = [int(r) for r in data["rows"]], data["bands"]
    wide_band, narrow_band = int(np.argmax(bands)), int(np.argmin(bands))
    group_mm = HEADER_MM + len(BARS) * BAR_MM + GAP_MM
    plot_mm = len(rows) * group_mm
    height_mm = plot_mm + TOP_MM + BOTTOM_MM
    fig = plt.figure(figsize=(WIDTH_MM * MM, height_mm * MM))
    axis = fig.add_axes((LEFT_MM / WIDTH_MM, BOTTOM_MM / height_mm, 1 - LEFT_MM / WIDTH_MM - 0.02,
                         plot_mm / height_mm))
    axis.set_xscale("log")
    axis.set_xlim(1.0, 10.0)
    axis.set_ylim(plot_mm, 0)

    ticks, labels = [], []
    for g, row in enumerate(rows):
        top = g * group_mm
        holders = verified_holders[row]
        limits = [side for side, holder in zip(("low", "high"), holders) if holder == "its own allowed bound"]
        note = f"{' and '.join(limits)} end: at our allowed limit, not set by the data" if limits else ""
        axis_mm = WIDTH_MM * (1 - LEFT_MM / WIDTH_MM - 0.02)
        axis.text(-(LEFT_MM - 2) / axis_mm, top + HEADER_MM * 0.6, NAME[row], ha="left", va="center",
                  fontsize=12, fontweight="bold", transform=axis.get_yaxis_transform())
        axis.text(1.03, top + HEADER_MM * 0.6, note, ha="left", va="center", fontsize=11)
        partner = int(data["partner_row"][g, wide_band])
        values = {"now": data["now"][g], "partner": data["partner"][g, wide_band], "itself": data["itself"][g, wide_band]}
        narrow = {"partner": data["partner"][g, narrow_band], "itself": data["itself"][g, narrow_band]}
        names = {"now": "no new measurement", "partner": f"measure {NAME[partner]}", "itself": "measure the parameter itself"}
        for b, (key, colour, hatch) in enumerate(BARS):
            y = top + HEADER_MM + (b + 0.5) * BAR_MM
            axis.barh(y, values[key] - 1, left=1, height=BAR_MM * 0.78, color="white" if hatch else colour,
                      edgecolor=colour, hatch=hatch, lw=2, zorder=2)
            if key in narrow:
                axis.plot([narrow[key]] * 2, [y - 0.39 * BAR_MM, y + 0.39 * BAR_MM], color="black", lw=3, zorder=3)
            else:
                axis.plot(data["verified"][g], y, marker="D", ms=8, mfc="white", mec="black", mew=2, zorder=4)
            axis.text(values[key] * 1.04, y, f"× {values[key]:.2f}", ha="left", va="center", fontsize=11,
                      fontweight="bold" if key == "now" else None)
            ticks.append(y)
            labels.append(names[key])
        if g:
            axis.axhline(top, color="black", lw=1.2)

    axis.set_yticks(ticks)
    axis.set_yticklabels(labels, fontsize=11)
    axis.tick_params(axis="y", length=0)
    axis.tick_params(axis="x", which="both", top=False)
    axis.set_xticks([1, 1.5, 2, 3, 5, 7, 10])
    axis.set_xticks([], minor=True)
    axis.set_xticklabels(["1", "1.5", "2", "3", "5", "7", "10"])
    axis.set_xlabel("range: high value / low value")
    handles = [plt.Line2D([], [], marker="D", ms=8, mfc="white", mec="black", mew=2, lw=0,
                          label="verified range (step 9)"),
               plt.Line2D([], [], color="black", lw=3,
                          label=f"measured to x/ {1 + bands[narrow_band]:.1f} (bar: x/ {1 + bands[wide_band]:.1f})")]
    fig.legend(handles=handles, loc="lower center", ncol=2, fontsize=11, frameon=False, bbox_to_anchor=(0.5, 0.0))
    for problem in check_figure(fig, min_text_pt=11):
        if "thinner than" not in problem:
            print("narrowing:", problem)
    save(fig, HERE / "narrowing")
    print(f"{len(rows)} wide ranges; figure {WIDTH_MM} x {height_mm:.0f} mm")


if __name__ == "__main__":
    main()
