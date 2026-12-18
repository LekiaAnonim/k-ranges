"""Draw where a new ignition-delay measurement would cut the verified ranges of GRI-Mech 3.0.

For parameter k and a condition c, the two end points of the verified range of k (step 9) predict two delays. The
separation is |ln tau_c(high end) - ln tau_c(low end)| / (2 U_NEW): the distance between the two predictions in widths
of the error bar of a new measurement (ln tau +/- U_NEW, U_NEW = 0.2). A separation above 1 means that no measured value
agrees with both end points, so the measurement must remove one end of the range.
(a) For each parameter (in the order of figure why_wide): the largest separation over the candidate conditions of
    tradeoffs/experiment_search.py whose delay at the start point is between 10 us and 10 ms (bar, with the
    condition), and the largest separation over the 429 existing measurements if they were measured again with U_NEW
    (circle).
(b) For each temperature and pressure, in Ar and in N2: the number of verified ranges that a measurement there cuts
    (separation above 1), the largest number over the three equivalence ratios. Hatched cells have no condition with a
    delay between 10 us and 10 ms. Black dots: the 429 existing measurements in the same bath gas. Each grid
    temperature has a column of the same width; a measurement between two grid temperatures is placed linearly
    inside its cell.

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
WIDTH_MM, HEIGHT_MM = 180, 268
BAR_MM = 6.4
PRESSURE_LIMITS_ATM = (0.2, 150.0)       # wider than the candidate grid: some existing measurements are at 0.25 atm


def main():
    use_prosper_style()
    search = np.load(combinations.OUT / f"{STEM}_experiment_search.npz", allow_pickle=True)
    saved = np.load(combinations.OUT / f"{STEM}_combinations.npz", allow_pickle=True)
    verified = pd.read_csv(combinations.NEW_WALK / f"{STEM}_verified.csv")
    verified_file = np.load(combinations.NEW_WALK / f"{STEM}_verified_points.npz")
    problem, _ = walk_to_corners.group_problem(combinations.MECHANISM, combinations.NEW_WALK)
    assert np.allclose(verified_file["point"], search["test_points"][:len(verified_file["point"])])
    rows = [int(r) for r in problem.rows]
    u_new = float(search["u_new"])
    low, high = verified.low_point.to_numpy(), verified.high_point.to_numpy()
    y = search["y"]
    separation = np.abs(y[high] - y[low]).T / (2 * u_new)                 # conditions x parameters
    possible = search["possible"]
    separation[~possible] = np.nan
    miss = verified_file["miss"]
    existing = np.nanmax(np.abs(miss[high] - miss[low]) / (2 * u_new), axis=1)
    together = saved["verified_width"] * saved["width"]
    order = np.argsort(-together)

    fig = plt.figure(figsize=(WIDTH_MM * MM, HEIGHT_MM * MM))

    def axes_at(left_mm, top_mm, width_mm, tall_mm):
        """Return new axes at a position given in mm from the left and from the top of the figure."""
        return fig.add_axes((left_mm / WIDTH_MM, 1 - (top_mm + tall_mm) / HEIGHT_MM, width_mm / WIDTH_MM,
                             tall_mm / HEIGHT_MM))

    # (a) the best separation for each parameter
    n = len(rows)
    axis = axes_at(73, 34, 50, BAR_MM * n)
    positions = np.arange(n)[::-1]
    for position, k in zip(positions, order):
        best = int(np.nanargmax(separation[:, k]))
        value = separation[best, k]
        axis.barh(position, value, height=0.62, color=NEW, edgecolor="black", lw=1.2, zorder=2)
        condition = (f"{search['temperature_K'][best]:.0f} K, {search['pressure_atm'][best]:g} atm, "
                     f"φ {search['phi'][best]:g}, {search['bath'][best]}")
        axis.text(1.04, position, condition, transform=axis.get_yaxis_transform(), va="center", ha="left",
                  fontsize=12)
        axis.plot(existing[k], position, "o", color=EXISTING, ms=9, mec="white", mew=1.0, zorder=3)
    axis.axvline(1.0, color="black", lw=2.5, ls="--", zorder=1)
    axis.set_xlim(0, 2.0)
    assert np.nanmax(separation) < 2.0 and existing.max() < 2.0
    axis.set_ylim(-0.6, n - 0.4)
    axis.set_yticks(positions)
    axis.set_yticklabels([f"{rows[k]}  {NAME[rows[k]]}" for k in order], fontsize=13)
    axis.tick_params(axis="y", which="both", length=0)
    axis.tick_params(axis="x", which="both", top=False)
    axis.set_xticks([0, 0.5, 1, 1.5, 2])
    axis.set_xticklabels(["0", "", "1", "", "2"])
    axis.set_xlabel("separation of the two predictions\n(widths of the error bar)")
    axis.text(1.0, n - 0.45, "must cut →", fontsize=13, fontweight="bold", va="bottom", ha="left")
    axis.text(1.04, n - 0.45, "best new condition", transform=axis.get_yaxis_transform(), fontsize=13,
              fontweight="bold", va="bottom", ha="left")
    handles = [matplotlib.patches.Patch(facecolor=NEW, edgecolor="black", label="best new condition"),
               matplotlib.lines.Line2D([], [], color=EXISTING, marker="o", ms=9, lw=0,
                                       label="best existing measurement, measured again")]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.01, 1.0), ncol=1, frameon=False, fontsize=14,
               labelspacing=0.3)
    fig.text(0.01, 1 - 24 / HEIGHT_MM, "(a) separation of the two predictions of each range", fontsize=17,
             fontweight="bold", va="bottom")

    # (b) the number of ranges that each condition cuts
    temperatures = np.array(experiment_search.TEMPERATURES_K, dtype=float)
    pressures = np.array(experiment_search.PRESSURES_ATM, dtype=float)
    t_edges, p_edges = cell_edges(temperatures), cell_edges(pressures, log=True)
    column_edges = np.arange(len(temperatures) + 1) - 0.5           # one equal-width column per grid temperature

    def column_of(temperature):
        """Return the x position of a temperature: linear inside each cell of the temperature grid."""
        return np.interp(temperature, t_edges, column_edges)

    cuts = np.nansum(separation > 1, axis=1)
    measured = problem.measurements
    measured_bath = measured.mixture.apply(lambda text: "N2" if '"N2"' in text else "Ar")
    largest = int(cuts.max())
    colour_map = matplotlib.colors.LinearSegmentedColormap.from_list("cuts", ["white", COLOURS["sky"]])
    top_mm = 34 + BAR_MM * n + 44
    summary = {}
    for column, bath in enumerate(experiment_search.BATH_GASES):
        axis = axes_at(29 + column * 79, top_mm, 66, 58)
        count = np.full((len(pressures), len(temperatures)), np.nan)
        for i in np.flatnonzero((search["bath"] == bath) & possible):
            a = int(np.flatnonzero(pressures == search["pressure_atm"][i])[0])
            b = int(np.flatnonzero(temperatures == search["temperature_K"][i])[0])
            count[a, b] = np.nanmax([count[a, b], cuts[i]])
        axis.pcolormesh(column_edges, p_edges, count, cmap=colour_map, vmin=0, vmax=largest, edgecolors="black", lw=0.6)
        for a in range(len(pressures)):
            for b in range(len(temperatures)):
                box = (column_edges[b], p_edges[a]), 1.0, p_edges[a + 1] - p_edges[a]
                if np.isnan(count[a, b]):
                    axis.add_patch(matplotlib.patches.Rectangle(*box, facecolor="white", edgecolor="black",
                                                                hatch="//", lw=0.6))
                elif count[a, b] > 0:
                    x = b
                    axis.text(x, np.sqrt(p_edges[a] * p_edges[a + 1]), f"{count[a, b]:.0f}", ha="center",
                              va="center", fontsize=14, fontweight="bold",
                              color="black")
        here = measured[measured_bath == bath]
        axis.plot(column_of(here.temperature_K), here.pressure_Pa / experiment_search.ATM, "o", color="black", ms=3.5,
                  mec="white", mew=0.5, zorder=5)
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
        axis.set_title(f"{bath} bath, n = {len(here)}", fontsize=15, fontweight="bold")
        summary[bath] = (int(np.nanmax(count)), np.argwhere(count == np.nanmax(count)))
        if column == 0:
            axis.text(-0.3, 1.16, "(b) number of ranges that one new measurement cuts", transform=axis.transAxes,
                      fontsize=17, fontweight="bold")

    for problem_text in check_figure(fig, min_text_pt=12):
        print(f"where_to_measure: {problem_text}")
    save(fig, HERE / "where_to_measure")
    plt.close(fig)
    for k in order:
        best = int(np.nanargmax(separation[:, k]))
        print(f"row {rows[k]:3d}: new {separation[best, k]:.2f} at {search['temperature_K'][best]:.0f} K "
              f"{search['pressure_atm'][best]:g} atm phi {search['phi'][best]:g} {search['bath'][best]} "
              f"(tau {search['delay_s'][best] * 1e3:.2f} ms); existing {existing[k]:.2f}")
    for bath, (most, cells) in summary.items():
        print(f"{bath}: at most {most} ranges cut, at "
              + "; ".join(f"{temperatures[b]:.0f} K {pressures[a]:g} atm" for a, b in cells))


if __name__ == "__main__":
    main()
