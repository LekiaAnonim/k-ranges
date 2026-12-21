"""Draw two GRI-Mech 3.0 models that fit the same 429 measurements but give different delays at a new condition.

The two models are the two end points of the widest verified range, row 6 (H + HO2 -> H2 + O2, k at 1000 K). Each end
point is a full set of the 17 active parameters (step 9, results/minimal_new_walk/GRI-Mech_3.0_verified_points.npz).
(a) The miss of each of the 429 measurements, divided by its uncertainty u, against temperature, for both models.
    A point fits when the value is between -1 and 1.
(b) The value of each active parameter in the high-end model divided by its value in the low-end model, for the
    parameters that change by more than CHANGE_SHOWN.
(c) The delay of both models (and of the start point) against temperature at the pressure, equivalence ratio and bath
    gas where the two models differ most (tradeoffs/two_models.py). The bar is the error bar of a new measurement,
    ln tau +/- U_NEW, placed at the geometric mean of the two predictions: it cannot contain both.

All numbers come from results/tradeoffs/GRI-Mech_3.0_two_models.npz, results/minimal_new_walk/GRI-Mech_3.0_verified*
and the group problem of minimal/walk_to_corners.py.
Run: python -m figures.two_models   (from k_ranges)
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
from minimal import walk_to_corners
from tradeoffs import combinations, experiment_search

HERE = Path(__file__).resolve().parent
STEM = "GRI-Mech_3.0"
LOW, HIGH, START = COLOURS["blue"], COLOURS["vermilion"], COLOURS["black"]
CHANGE_SHOWN = 0.10                     # panel (b) shows the parameters that change by more than 10 %


def main():
    use_prosper_style()
    data = np.load(combinations.OUT / f"{STEM}_two_models.npz")
    problem, _ = walk_to_corners.group_problem(combinations.MECHANISM, combinations.NEW_WALK)
    miss = np.load(combinations.NEW_WALK / f"{STEM}_verified_points.npz")["miss"]
    rows = [int(r) for r in problem.rows]
    row, k = int(data["row"]), int(data["parameter"])
    _, low_index, high_index = (int(i) for i in data["point_index"])
    points, u_new = data["points"], float(data["u_new"])
    low_name = f"low end of row {row} (point {low_index})"
    high_name = f"high end of row {row} (point {high_index})"

    # the parameters that differ, for panel (b); the figure grows with their number
    ratio = np.exp(points[2] - points[1])
    shown = [j for j in np.argsort(-np.abs(np.log(ratio))) if abs(np.log(ratio[j])) > np.log(1 + CHANGE_SHOWN)]
    bar_mm = 6.0
    bars_mm = bar_mm * (len(shown) + 1)                      # half a bar step of space above and below the bars
    height_mm = 98 + bars_mm + 28 + 64 + 24                  # panels (a) and (b), panel (c), the x label of (c)
    fig = plt.figure(figsize=(180 * MM, height_mm * MM))

    def axes_at(left_mm, top_mm, width_mm, tall_mm):
        """Return new axes at a position given in mm from the left and from the top of the figure."""
        return fig.add_axes((left_mm / 180, 1 - (top_mm + tall_mm) / height_mm, width_mm / 180, tall_mm / height_mm))

    def title(axis, text):
        """Write a panel title at the left edge of the figure, above the axes."""
        axis.text(-axis.get_position().x0 / axis.get_position().width + 0.01 / axis.get_position().width, 1.04,
                  text, transform=axis.transAxes, fontsize=17, fontweight="bold", ha="left", va="bottom")

    handles = [matplotlib.lines.Line2D([], [], color=LOW, lw=4.0, marker="o", ms=8, label=low_name),
               matplotlib.lines.Line2D([], [], color=HIGH, lw=4.0, ls="--", marker="^", ms=9, label=high_name),
               matplotlib.lines.Line2D([], [], color=START, lw=2.5, ls=":", label="start point")]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.01, 1.0), ncol=1, frameon=False, fontsize=15,
               handlelength=3.0, labelspacing=0.3)

    # (a) both models fit all measurements
    axis = axes_at(32, 36, 143, 34)
    temperature = problem.measurements.temperature_K.to_numpy()
    low_ratio, high_ratio = miss[low_index] / problem.u, miss[high_index] / problem.u
    assert np.all(np.abs(low_ratio) <= 1) and np.all(np.abs(high_ratio) <= 1)
    axis.axhspan(-1, 1, color="#E8E8E8", zorder=0)
    for level in (-1, 1):
        axis.axhline(level, color="black", lw=2.5, ls="--")
    axis.plot(temperature, low_ratio, "o", color=LOW, ms=4, mew=0, alpha=0.9, rasterized=True)
    axis.plot(temperature, high_ratio, "^", color="none", mec=HIGH, ms=5, mew=1.0, rasterized=True)
    axis.set_xlim(980, 1980)
    axis.set_ylim(-1.3, 1.3)
    axis.set_yticks([-1, 0, 1])
    axis.set_xlabel("temperature of the measurement (K)")
    axis.set_ylabel("miss / u")
    title(axis, f"(a) both models fit all {len(temperature)} measurements: |miss| / u ≤ 1")

    # (b) the parameters that differ
    axis = axes_at(88, 98, 87, bars_mm)
    y = np.arange(len(shown))[::-1]
    for position, j in zip(y, shown):
        up = ratio[j] > 1
        axis.barh(position, np.log10(ratio[j]), height=0.7, color=HIGH if up else LOW, edgecolor="black", lw=1.2,
                  hatch=None if up else "//")
        text = f"×{ratio[j]:.2f}" if up else f"÷{1 / ratio[j]:.2f}"
        axis.text(np.log10(ratio[j]) + (0.03 if up else -0.03), position, text, va="center",
                  ha="left" if up else "right", fontsize=14, fontweight="bold")
    axis.axvline(0, color="black", lw=2.2)
    axis.set_yticks(y)
    axis.set_yticklabels([f"{rows[j]}  {NAME[rows[j]]}" for j in shown], fontsize=14)
    axis.tick_params(axis="y", which="both", length=0)
    # room for the bar labels: 0.45 decades beyond the longest bar on each side
    left = min(np.log10(0.25), np.log10(ratio[shown].min()) - 0.45)
    right = max(np.log10(22), np.log10(ratio[shown].max()) + 0.45)
    ticks = [t for t in (0.125, 0.25, 0.5, 1, 2, 4, 8, 16) if left + 0.1 < np.log10(t) < right - 0.1]
    axis.set_xticks(np.log10(ticks))
    axis.set_xticklabels([f"{t:g}" for t in ticks])
    axis.set_xticks([], minor=True)
    axis.set_xlim(left, right)
    axis.set_ylim(-1.0, len(shown))
    axis.set_xlabel("high end / low end", labelpad=2)
    title(axis, f"(b) the {len(shown)} parameters that differ by more than {CHANGE_SHOWN:.0%}")

    # (c) the delays at the best new condition
    axis = axes_at(32, 98 + bars_mm + 28, 143, 64)
    temperatures, delay_ms = data["temperatures_K"], np.exp(data["ln_tau"]) * 1e3
    longest_ms = experiment_search.LONGEST_DELAY_S * 1e3
    axis.axhspan(longest_ms, 200, facecolor="white", edgecolor="black", hatch="//", lw=0, zorder=0)
    axis.text(1300, 25, f"delay above {longest_ms:g} ms: hard to measure", ha="right", va="center", fontsize=14,
              fontweight="bold", bbox=dict(facecolor="white", edgecolor="none", pad=1.5))
    axis.plot(temperatures, delay_ms[0], color=START, lw=2.5, ls=":")
    axis.plot(temperatures, delay_ms[1], color=LOW, lw=4.0, marker="o", ms=7)
    axis.plot(temperatures, delay_ms[2], color=HIGH, lw=4.0, ls="--", marker="^", ms=8)
    best = float(data["best_temperature_K"])
    j = int(np.flatnonzero(temperatures == best)[0])
    middle = np.sqrt(delay_ms[1, j] * delay_ms[2, j])
    bar_x = best
    axis.errorbar(bar_x, middle, yerr=[[middle * (1 - np.exp(-u_new))], [middle * (np.exp(u_new) - 1)]],
                  fmt="s", color="black", ms=7, lw=3.0, capsize=7, capthick=3.0, zorder=6)
    axis.annotate(f"a new measurement at {best:.0f} K, ln τ ± {u_new:g}:\nits error bar cannot reach both curves",
                  xy=(bar_x, middle * np.exp(-u_new)), xytext=(955, 0.2), fontsize=14, fontweight="bold",
                  ha="left", va="center", arrowprops=dict(arrowstyle="-|>", color="black", lw=2.0))
    separations = np.abs(data["ln_tau"][2] - data["ln_tau"][1]) / (2 * u_new)
    above = temperatures[separations > 1]
    axis.set_yscale("log")
    axis.set_ylim(0.08, 120)
    axis.set_xlim(940, 1310)
    axis.set_yticks([0.1, 1, 10, 100])
    axis.set_yticklabels(["0.1", "1", "10", "100"])
    axis.set_xlabel("temperature (K)")
    axis.set_ylabel("delay (ms)")
    condition = f"{float(data['pressure_atm']):g} atm, φ = {float(data['phi']):g}, {data['bath']}"
    title(axis, f"(c) delay of both models at a new condition: {condition}")

    for problem_text in check_figure(fig, min_text_pt=12):
        print(f"two_models: {problem_text}")
    save(fig, HERE / "two_models")
    plt.close(fig)
    print(f"separation above 1 at {above.min():.0f} K to {above.max():.0f} K; at {best:.0f} K: low end "
          f"{delay_ms[1, j]:.2f} ms, high end {delay_ms[2, j]:.2f} ms, separation {separations[j]:.2f}")


if __name__ == "__main__":
    main()
