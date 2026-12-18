"""Draw the combinations of parameters of the GRI-Mech 3.0 group and one cut of the feasible set.

1. tradeoff_combinations: the 17 combinations of parameters of tradeoffs/combinations.py, from the most fixed (left) to
   the most open (right). A column is one combination; the colour of a cell is the part of each parameter in it (blue
   up, vermilion down). The bars below give the known spread of F along each combination, as a fraction of the
   allowed width. A pair trade-off is a column with two strong cells; a larger trade-off has more.
2. tradeoff_cut_rows_12_35: the known points of F in the plane of rows 12 and 35. (a) The colour is ln tau of the best
   condition for both rows, predicted at each point. (b) The points that still fit when the new measurement reads the
   value of the start point; the other points are grey.

The figures that replace the former alone-and-together, experiment-map and existing-and-new figures are
figures/why_wide.py, figures/two_models.py and figures/where_to_measure.py.

All numbers come from results/tradeoffs/GRI-Mech_3.0_combinations.npz and GRI-Mech_3.0_experiment_search.npz.
Run: python -m figures.tradeoffs   (from k_ranges)
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.colors
import matplotlib.patches
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path.home() / ".claude/skills/prosper-plots/assets"))
from prosper_style import ANNOT_PT, COLOURS, MM, check_figure, save, use_prosper_style

from tradeoffs import combinations, experiment_search

HERE = Path(__file__).resolve().parent
STEM = "GRI-Mech_3.0"
EXISTING = COLOURS["grey_points"]
UP_DOWN = matplotlib.colors.LinearSegmentedColormap.from_list(
    "down_up", [COLOURS["vermilion"], "white", COLOURS["blue"]])
TARGET_ROWS = experiment_search.TARGET_ROWS


def short_label(saved, k):
    """Return the row, the reaction, the quantity and the temperature of active parameter k."""
    reaction = saved["keys"][k].replace("<=>", "→").replace(" ", "")
    kind = saved["kinds"][k].replace("ln ", "")
    anchor = saved["anchors"][k]
    temperature = "" if np.isnan(anchor) else f" {anchor:.0f} K"
    return f"{saved['rows'][k]}  {reaction}  {kind}{temperature}"


def finish(fig, name, min_text_pt=12):
    """Check the figure, save it as PDF and PNG and close it."""
    for problem in check_figure(fig, min_text_pt=min_text_pt):
        print(f"{name}: {problem}")
    save(fig, HERE / name)
    plt.close(fig)


def draw_combinations(saved):
    """Draw the figure of the combinations."""
    directions, spread, sigma = saved["directions"], saved["known_spread"], saved["sigma"]
    n = len(saved["rows"])
    fig = plt.figure(figsize=(180 * MM, 200 * MM))
    grid = fig.add_gridspec(2, 2, height_ratios=(3.2, 1.0), width_ratios=(1.0, 0.04), hspace=0.08, wspace=0.04,
                            left=0.43, right=0.93, top=0.93, bottom=0.1)
    matrix_axis = fig.add_subplot(grid[0, 0])
    bar_axis = fig.add_subplot(grid[1, 0], sharex=matrix_axis)
    colour_axis = fig.add_subplot(grid[0, 1])
    image = matrix_axis.imshow(directions.T, cmap=UP_DOWN, vmin=-1, vmax=1, aspect="auto",
                               extent=(-0.5, n - 0.5, n - 0.5, -0.5))
    for edge in np.arange(-0.5, n, 1.0):
        matrix_axis.axhline(edge, color="white", lw=0.8)
        matrix_axis.axvline(edge, color="white", lw=0.8)
    matrix_axis.set_yticks(range(n))
    matrix_axis.set_yticklabels([short_label(saved, k) for k in range(n)], fontsize=12)
    matrix_axis.tick_params(axis="both", which="both", length=0)
    matrix_axis.tick_params(axis="x", labelbottom=False)
    matrix_axis.set_title("fixed by the data   →   left open", fontsize=16)
    colour = fig.colorbar(image, cax=colour_axis)
    colour.set_label("part of each parameter (down ← → up)", fontsize=13)
    colour.ax.tick_params(labelsize=12)
    open_from = int(np.argmax(sigma < experiment_search.OPEN_SIGMA))
    bar_axis.bar(range(n), spread, width=0.7, color=[COLOURS["blue"] if m >= open_from else COLOURS["black"]
                                                    for m in range(n)], edgecolor="black", lw=1.0)
    bar_axis.set_yscale("log")
    bar_axis.set_ylim(3e-3, 1.5)
    bar_axis.set_yticks([0.01, 0.1, 1])
    bar_axis.set_yticklabels(["0.01", "0.1", "1"])
    bar_axis.set_xticks(range(n))
    bar_axis.set_xticklabels([str(m) for m in range(n)], fontsize=12, rotation=90)
    bar_axis.set_xlabel("combination (singular direction)", fontsize=14)
    bar_axis.set_ylabel("spread of F", fontsize=14)
    bar_axis.tick_params(axis="y", labelsize=12)
    bar_axis.axvline(open_from - 0.5, color="black", lw=2.2, ls="--")
    bar_axis.text(open_from - 0.3, 1.0, "open", fontsize=13, fontweight="bold", va="top", color=COLOURS["blue"])
    finish(fig, "tradeoff_combinations")


def cell_edges(values, log=False):
    """Return the edges of cells centred on the sorted grid values."""
    values = np.log(values) if log else np.asarray(values, dtype=float)
    middle = (values[1:] + values[:-1]) / 2
    edges = np.concatenate([[values[0] - (middle[0] - values[0])], middle, [values[-1] + (values[-1] - middle[-1])]])
    return np.exp(edges) if log else edges


def possible_conditions(search):
    """Return a flag for each candidate condition: True when its delay at the start point can be measured."""
    delay = search["delay_s"]
    return (delay >= experiment_search.SHORTEST_DELAY_S) & (delay <= experiment_search.LONGEST_DELAY_S)


def draw_cut(saved, search):
    """Draw the cut figure and return the condition that it uses."""
    rows = list(saved["rows"])
    a, b = rows.index(TARGET_ROWS[0]), rows.index(TARGET_ROWS[1])
    both = np.min(search["parameter_score"][search["chosen"]][:, [a, b]], axis=1)
    j = int(np.argmax(both))
    i = int(search["chosen"][j])
    y = search["y_known"][:, j]
    known = saved["known"]
    finite = np.isfinite(y)
    start_index = int(np.flatnonzero(np.all(known == saved["start"], axis=1))[0])
    survivors = np.abs(y - y[start_index]) <= search["u_new"]
    verified = known.min(axis=0), known.max(axis=0)
    fig, axes = plt.subplots(1, 2, figsize=(180 * MM, 95 * MM), sharex=True, sharey=True)
    order = np.argsort(y[finite])
    shown = known[finite][order]
    points = axes[0].scatter(shown[:, a], shown[:, b], c=np.exp(y[finite][order]) * 1e3, s=22,
                             cmap="viridis", edgecolors="none", rasterized=True)
    axes[1].scatter(known[~survivors, a], known[~survivors, b], s=14, color=EXISTING, edgecolors="none",
                    rasterized=True)
    axes[1].scatter(known[survivors, a], known[survivors, b], s=22, color="black", edgecolors="none",
                    rasterized=True)
    axes[1].text(0.06, 0.33, f"black: still fit ({int(survivors.sum())})", transform=axes[1].transAxes, fontsize=13,
                 fontweight="bold", color="black")
    axes[1].text(0.06, 0.23, f"grey: rejected ({int((~survivors).sum())})", transform=axes[1].transAxes, fontsize=13,
                 fontweight="bold", color="black")
    for axis in axes:
        axis.add_patch(matplotlib.patches.Rectangle((verified[0][a], verified[0][b]), verified[1][a] - verified[0][a],
                                                    verified[1][b] - verified[0][b], fill=False, ls="--", lw=2.0,
                                                    edgecolor="black"))
        axis.set_xlabel(f"row {TARGET_ROWS[0]}: ln k")
    axes[0].set_ylabel(f"row {TARGET_ROWS[1]}: ln k")
    axes[0].text(0.05, 0.05, "(a)", transform=axes[0].transAxes, fontsize=ANNOT_PT, fontweight="bold")
    axes[1].text(0.05, 0.05, "(b)", transform=axes[1].transAxes, fontsize=ANNOT_PT, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 0.88, 1))
    colour = fig.colorbar(points, cax=fig.add_axes((0.89, 0.2, 0.02, 0.7)))
    colour.set_label("predicted delay (ms)", fontsize=14)
    finish(fig, "tradeoff_cut_rows_12_35")
    return i, survivors


def main():
    use_prosper_style()
    saved = np.load(combinations.OUT / f"{STEM}_combinations.npz", allow_pickle=True)
    search_path = combinations.OUT / f"{STEM}_experiment_search.npz"
    search = np.load(search_path, allow_pickle=True) if search_path.exists() else None
    draw_combinations(saved)
    if search is None:
        print("no experiment search yet: the cut figure is not drawn")
        return
    i, survivors = draw_cut(saved, search)
    print(f"cut figure: {search['temperature_K'][i]:.0f} K, {search['pressure_atm'][i]:g} atm, phi "
          f"{search['phi'][i]:g}, {search['bath'][i]}; {int(survivors.sum())} of {len(survivors)} known points still "
          f"fit when the measurement reads the start-point value")


if __name__ == "__main__":
    main()
