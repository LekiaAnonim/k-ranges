"""Draw where one new ignition-delay measurement would make the verified ranges of GRI-Mech 3.0 narrower.

The test. For parameter k and a condition c, the two end points of the verified range of k (step 9) predict two
delays. Each end point is a full set of the 17 active parameters that fits all 429 measurements. A new measurement at c
reads one value with the error bar ln tau +/- U_NEW (U_NEW = 0.2, so the bar is 2 U_NEW = 0.4 wide in ln tau). The
separation is the gap between the two predictions divided by the width of the bar:
    separation = |ln tau_c(high end) - ln tau_c(low end)| / (2 U_NEW).
When the separation is above 1, no measured value is within the error bar of both predictions. Thus the measurement
shows that at least one end point does not fit, whatever value it reads: that end of the range is ruled out, and the
range becomes narrower. How much narrower is not known from this test; a new walk with the new measurement gives it.
When the separation is below 1, one measured value can agree with both end points, and the range can stay as it is.

1. where_to_measure: a worked example of the test for the widest range (row 6) at its best condition, and for each
   parameter (in the order of figure why_wide) the largest separation over the candidate conditions of
   tradeoffs/experiment_search.py whose delay at the start point is between 10 us and 10 ms (bar, with the condition),
   and the largest separation over the 429 existing measurements if they were measured again with U_NEW (dot).
2. where_to_measure_map: for each temperature and pressure, in Ar and in N2, the number of verified ranges that one
   new measurement there makes narrower (separation above 1), the largest number over the three equivalence ratios.
   Hatched cells have no condition with a delay between 10 us and 10 ms. Black dots: the 429 existing measurements in
   the same bath gas. Each grid temperature has a column of the same width; a measurement between two grid
   temperatures is placed linearly inside its cell.

The ln tau of the candidate conditions at the verified end points are rows of y in
results/tradeoffs/GRI-Mech_3.0_experiment_search.npz (every verified end point is one of its test points). The
existing separations come from the misses of results/minimal_new_walk/GRI-Mech_3.0_verified_points.npz.
Run: python -m figures.where_to_measure   (from k_ranges)
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.colors
import matplotlib.lines
import matplotlib.patches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path.home() / ".claude/skills/prosper-plots/assets"))
from prosper_style import COLOURS, MM, check_figure, save, use_prosper_style

from figures.narrowing import NAME
from figures.tradeoffs import cell_edges
from minimal import walk_to_corners
from tradeoffs import combinations, experiment_search

HERE = Path(__file__).resolve().parent
STEM = "GRI-Mech_3.0"
NEW, EXISTING = COLOURS["blue"], COLOURS["black"]
LOW_END, HIGH_END = COLOURS["blue"], COLOURS["vermilion"]       # the same as figures/two_models.py
EXAMPLE_ROW = 6
WIDTH_MM = 180
BAR_MM = 6.0
PRESSURE_LIMITS_ATM = (0.2, 150.0)       # wider than the candidate grid: some existing measurements are at 0.25 atm


def load():
    """Return the data of both figures."""
    search = np.load(combinations.OUT / f"{STEM}_experiment_search.npz", allow_pickle=True)
    saved = np.load(combinations.OUT / f"{STEM}_combinations.npz", allow_pickle=True)
    verified = pd.read_csv(combinations.NEW_WALK / f"{STEM}_verified.csv")
    verified_file = np.load(combinations.NEW_WALK / f"{STEM}_verified_points.npz")
    problem, _ = walk_to_corners.group_problem(combinations.MECHANISM, combinations.NEW_WALK)
    assert np.allclose(verified_file["point"], search["test_points"][:len(verified_file["point"])])
    u_new = float(search["u_new"])
    low, high = verified.low_point.to_numpy(), verified.high_point.to_numpy()
    y = search["y"]
    separation = np.abs(y[high] - y[low]).T / (2 * u_new)                 # conditions x parameters
    separation[~search["possible"]] = np.nan
    miss = verified_file["miss"]
    existing = np.nanmax(np.abs(miss[high] - miss[low]) / (2 * u_new), axis=1)
    order = np.argsort(-(saved["verified_width"] * saved["width"]))
    return dict(search=search, problem=problem, rows=[int(r) for r in problem.rows], u_new=u_new, low=low,
                high=high, separation=separation, existing=existing, order=order)


def condition_text(search, i):
    """Return a short description of candidate condition i."""
    return (f"{search['temperature_K'][i]:.0f} K, {search['pressure_atm'][i]:g} atm, φ {search['phi'][i]:g}, "
            f"{search['bath'][i]}")


def draw_worked_example(fig, axis, data):
    """Draw the test for the example row at its best condition on the axis, with the text below it."""
    search, rows, u_new = data["search"], data["rows"], data["u_new"]
    k = rows.index(EXAMPLE_ROW)
    best = int(np.nanargmax(data["separation"][:, k]))
    low_ms = np.exp(search["y"][data["low"][k], best]) * 1e3
    high_ms = np.exp(search["y"][data["high"][k], best]) * 1e3
    gap = np.log(high_ms / low_ms)
    middle = np.sqrt(low_ms * high_ms)
    assert abs(gap / (2 * u_new) - data["separation"][best, k]) < 1e-12

    axis.set_xscale("log")
    axis.set_xlim(3.0, 26)
    axis.set_ylim(-0.75, 2.2)
    axis.plot(low_ms, 1.0, "o", color=LOW_END, ms=13, zorder=4)
    axis.plot(high_ms, 1.0, "^", color=HIGH_END, ms=14, zorder=4)
    axis.text(low_ms / 1.04, 1.0, f"low end\npredicts {low_ms:.2f} ms", color=LOW_END, fontsize=13,
              fontweight="bold", ha="right", va="center")
    axis.text(high_ms * 1.04, 1.0, f"high end\npredicts {high_ms:.2f} ms", color=HIGH_END, fontsize=13,
              fontweight="bold", ha="left", va="center")
    axis.annotate("", xy=(high_ms / 1.03, 1.0), xytext=(low_ms * 1.03, 1.0),
                  arrowprops=dict(arrowstyle="<|-|>", color="black", lw=2.0, mutation_scale=16))
    axis.text(middle, 1.55, f"gap = ln({high_ms:.2f} / {low_ms:.2f}) = {gap:.2f}", fontsize=13, ha="center",
              va="bottom", fontweight="bold")
    axis.errorbar(middle, 0.0, xerr=[[middle * (1 - np.exp(-u_new))], [middle * (np.exp(u_new) - 1)]], fmt="s",
                  color="black", ms=7, lw=3.0, capsize=8, capthick=3.0)
    axis.text(middle * np.exp(-u_new) / 1.04, 0.0, f"error bar of a new measurement:\nln τ ± {u_new:g} "
              f"(width {2 * u_new:g})", fontsize=13, ha="right", va="center")
    axis.set_xticks([3, 5, 7, 10, 15, 20])
    axis.set_xticklabels(["3", "5", "7", "10", "15", "20"])
    axis.set_xticks([], minor=True)
    axis.set_yticks([])
    axis.tick_params(axis="x", which="both", top=False)
    for side in ("left", "right", "top"):
        axis.spines[side].set_visible(False)
    axis.set_xlabel("delay (ms)", labelpad=2)
    return best, gap


def draw_ranges(data):
    """Draw the worked example and the best separation for each parameter."""
    search, rows, order = data["search"], data["rows"], data["order"]
    separation, existing, u_new = data["separation"], data["existing"], data["u_new"]
    n = len(rows)
    key_mm, legend_mm, title_mm = 116, 14, 10
    top_mm = key_mm + legend_mm + title_mm
    height_mm = top_mm + BAR_MM * n + 26
    fig = plt.figure(figsize=(WIDTH_MM * MM, height_mm * MM))

    def axes_at(left_mm, top_of_axes_mm, width_mm, tall_mm):
        """Return new axes at a position given in mm from the left and from the top of the figure."""
        return fig.add_axes((left_mm / WIDTH_MM, 1 - (top_of_axes_mm + tall_mm) / height_mm, width_mm / WIDTH_MM,
                             tall_mm / height_mm))

    k = rows.index(EXAMPLE_ROW)
    best = int(np.nanargmax(separation[:, k]))
    fig.text(0.01, 1 - 2 / height_mm, "How to read the separation", fontsize=15, fontweight="bold", va="top")
    fig.text(0.01, 1 - 10 / height_mm, f"Example: row {EXAMPLE_ROW} ({NAME[EXAMPLE_ROW]}) at "
             f"{condition_text(search, best)}.\nBoth end points fit all 429 measurements. "
             f"At this new condition they predict:", fontsize=13, va="top", linespacing=1.3)
    best, gap = draw_worked_example(fig, axes_at(12, 26, 160, 36), data)
    value = gap / (2 * u_new)
    lines = [f"separation = gap / width of the error bar = {gap:.2f} / {2 * u_new:g} = {value:.2f}",
             "Above 1: whatever value the new measurement reads, its error bar cannot",
             "reach both predictions. Thus one end point (or both) does not fit: that end",
             f"of the range is ruled out, and the range of row {EXAMPLE_ROW} becomes narrower.",
             "Below 1: one measured value can fit both end points, and the range can stay."]
    fig.text(0.01, 1 - 78 / height_mm, "\n".join(lines), fontsize=13, va="top", linespacing=1.3)
    fig.add_artist(matplotlib.lines.Line2D([0.01, 0.99], [1 - (key_mm - 3) / height_mm] * 2, color="black",
                                           lw=1.5))

    handles = [matplotlib.patches.Patch(facecolor=NEW, edgecolor="black",
                                        label="best new condition (written at the right)"),
               matplotlib.lines.Line2D([], [], color=EXISTING, marker="o", ms=9, lw=0,
                                       label=f"best existing condition, measured again with ln τ ± {u_new:g}")]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.01, 1 - key_mm / height_mm), ncol=1,
               frameon=False, fontsize=13, labelspacing=0.3)
    fig.text(0.01, 1 - (key_mm + legend_mm + 1) / height_mm, "Largest separation for each range", fontsize=15,
             fontweight="bold", va="top")

    axis = axes_at(73, top_mm, 50, BAR_MM * n)
    positions = np.arange(n)[::-1]
    for position, j in zip(positions, order):
        i = int(np.nanargmax(separation[:, j]))
        axis.barh(position, separation[i, j], height=0.62, color=NEW, edgecolor="black", lw=1.2, zorder=2)
        axis.text(1.04, position, condition_text(search, i), transform=axis.get_yaxis_transform(), va="center",
                  ha="left", fontsize=12)
        axis.plot(existing[j], position, "o", color=EXISTING, ms=9, mec="white", mew=1.0, zorder=3)
    axis.axvline(1.0, color="black", lw=2.5, ls="--", zorder=1)
    axis.text(1.52, n - 4.5, "one end\nruled out", fontsize=13, fontweight="bold", ha="center", va="center")
    axis.set_xlim(0, 2.0)
    assert np.nanmax(separation) < 2.0 and existing.max() < 2.0
    axis.set_ylim(-0.6, n - 0.4)
    axis.set_yticks(positions)
    axis.set_yticklabels([f"{rows[j]}  {NAME[rows[j]]}" for j in order], fontsize=13)
    axis.tick_params(axis="y", which="both", length=0)
    axis.tick_params(axis="x", which="both", top=False)
    axis.set_xticks([0, 0.5, 1, 1.5, 2])
    axis.set_xticklabels(["0", "", "1", "", "2"])
    axis.set_xlabel("separation")
    axis.text(1.04, n - 0.45, "best new condition", transform=axis.get_yaxis_transform(), fontsize=13,
              fontweight="bold", va="bottom", ha="left")
    finish(fig, "where_to_measure")


def draw_map(data):
    """Draw the number of ranges that one new measurement makes narrower, for each condition."""
    search, problem, separation = data["search"], data["problem"], data["separation"]
    temperatures = np.array(experiment_search.TEMPERATURES_K, dtype=float)
    pressures = np.array(experiment_search.PRESSURES_ATM, dtype=float)
    t_edges, p_edges = cell_edges(temperatures), cell_edges(pressures, log=True)
    column_edges = np.arange(len(temperatures) + 1) - 0.5           # one equal-width column per grid temperature

    def column_of(temperature):
        """Return the x position of a temperature: linear inside each cell of the temperature grid."""
        return np.interp(temperature, t_edges, column_edges)

    narrowed = np.nansum(separation > 1, axis=1)
    measured = problem.measurements
    measured_bath = measured.mixture.apply(lambda text: "N2" if '"N2"' in text else "Ar")
    largest = int(narrowed.max())
    colour_map = matplotlib.colors.LinearSegmentedColormap.from_list("narrowed", ["white", COLOURS["sky"]])
    height_mm = 120
    fig = plt.figure(figsize=(WIDTH_MM * MM, height_mm * MM))
    fig.text(0.01, 1 - 2 / height_mm, "Number of ranges that one new measurement makes narrower",
             fontsize=15, fontweight="bold", va="top")
    fig.text(0.01, 1 - 10 / height_mm, "Ranges with a separation above 1 at this condition; best of φ = 0.5, 1, 2.\n"
             "Hatched: the delay is outside 10 µs to 10 ms. Dots: the existing measurements.", fontsize=13, va="top",
             linespacing=1.3)
    summary = {}
    for column, bath in enumerate(experiment_search.BATH_GASES):
        axis = fig.add_axes(((29 + column * 79) / WIDTH_MM, 26 / height_mm, 66 / WIDTH_MM, 62 / height_mm))
        count = np.full((len(pressures), len(temperatures)), np.nan)
        for i in np.flatnonzero((search["bath"] == bath) & search["possible"]):
            a = int(np.flatnonzero(pressures == search["pressure_atm"][i])[0])
            b = int(np.flatnonzero(temperatures == search["temperature_K"][i])[0])
            count[a, b] = np.nanmax([count[a, b], narrowed[i]])
        axis.pcolormesh(column_edges, p_edges, count, cmap=colour_map, vmin=0, vmax=largest, edgecolors="black",
                        lw=0.6)
        for a in range(len(pressures)):
            for b in range(len(temperatures)):
                box = (column_edges[b], p_edges[a]), 1.0, p_edges[a + 1] - p_edges[a]
                if np.isnan(count[a, b]):
                    axis.add_patch(matplotlib.patches.Rectangle(*box, facecolor="white", edgecolor="black",
                                                                hatch="//", lw=0.6))
                elif count[a, b] > 0:
                    axis.text(b, np.sqrt(p_edges[a] * p_edges[a + 1]), f"{count[a, b]:.0f}", ha="center",
                              va="center", fontsize=14, fontweight="bold", color="black")
        here = measured[measured_bath == bath]
        axis.plot(column_of(here.temperature_K), here.pressure_Pa / experiment_search.ATM, "o", color="black",
                  ms=3.5, mec="white", mew=0.5, zorder=5)
        assert here.temperature_K.between(t_edges[0], t_edges[-1]).all()
        assert (here.pressure_Pa / experiment_search.ATM).between(*PRESSURE_LIMITS_ATM).all()
        axis.set_yscale("log")
        axis.set_xlim(column_edges[0], column_edges[-1])
        axis.set_ylim(*PRESSURE_LIMITS_ATM)
        axis.set_yticks([0.3, 1, 3, 10, 30, 100])
        axis.set_yticklabels(["0.3", "1", "3", "10", "30", "100"] if column == 0 else [])
        axis.minorticks_off()
        axis.tick_params(which="both", direction="out", top=False, right=False)
        labelled = [0, 4, 8]
        axis.set_xticks(np.arange(len(temperatures)))
        axis.set_xticklabels([f"{t:.0f}" if j in labelled else "" for j, t in enumerate(temperatures)])
        axis.set_xlabel("temperature (K), grid")
        if column == 0:
            axis.set_ylabel("pressure (atm)")
        axis.set_title(f"{bath} bath, existing n = {len(here)}", fontsize=14, fontweight="bold")
        summary[bath] = (int(np.nanmax(count)), np.argwhere(count == np.nanmax(count)))
    finish(fig, "where_to_measure_map")
    for bath, (most, cells) in summary.items():
        print(f"{bath}: at most {most} ranges made narrower, at "
              + "; ".join(f"{temperatures[b]:.0f} K {pressures[a]:g} atm" for a, b in cells))


def finish(fig, name):
    """Check the figure, save it as PDF and PNG and close it."""
    for problem_text in check_figure(fig, min_text_pt=12):
        print(f"{name}: {problem_text}")
    save(fig, HERE / name)
    plt.close(fig)


def main():
    use_prosper_style()
    data = load()
    draw_ranges(data)
    draw_map(data)
    search, rows, separation, existing = data["search"], data["rows"], data["separation"], data["existing"]
    for k in data["order"]:
        best = int(np.nanargmax(separation[:, k]))
        print(f"row {rows[k]:3d}: new {separation[best, k]:.2f} at {condition_text(search, best)} "
              f"(tau {search['delay_s'][best] * 1e3:.2f} ms); existing {existing[k]:.2f}")


if __name__ == "__main__":
    main()
