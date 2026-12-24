"""Draw the grid of the measurements that are on the edge of their uncertainty at the ends of the verified ranges.

Each end of a verified range (step 9) is a point of the feasible set F, where every measurement of the group fits:
|miss_i| <= u_i, with miss_i = ln tau_simulated - ln tau_measured. At that point, some measurements are on the edge of
their uncertainty: |miss_i| / u_i >= EDGE (0.98). The walk stopped there because a further step would move one of these
measurements outside. Thus these measurements are the candidates that set the end.

The grid has one column for each active parameter, split in two halves: the left half is the low end of its verified
range, and the right half is the high end. It has one row for each measurement that is on the edge at MOST_ENDS_SHOWN
ends or more, in the order of temperature. A filled half means that the measurement is on the edge at that end:
  - vermilion with hatch: the simulated delay is longer than the measured delay by u_i (the model ignites too slowly);
  - blue: the simulated delay is shorter by u_i (the model ignites too fast).
The bar on the right gives the number of ends at which each measurement is on the edge.

Being on the edge is a fact of direct simulation. It does not prove that the measurement holds the end: an end of n
parameters is held by at most n walls in the linear model, and a measurement can be on its edge at a point without
limiting that direction. The dual values of a linear program at the end give the walls that hold it
(minimal/direction_walk.holding_measurements); that needs the slopes at each end.

All numbers come from result files:
- results/minimal_widen/<stem>_verified.csv: the verified ranges and the point of each end;
- results/minimal_widen/<stem>_verified_points.npz: the misses of the group at each verified point;
- results/minimal_widen/<stem>_group.npz: the measurements of the group;
- results/measurements.csv and results/parameters/parameters.csv: the measurements and the parameters.

Run (from k_ranges): python -m figures.range_holders [STEM]   (default: GRI-Mech_3.0)
It writes figures/range_holders_<stem>.pdf, .png and _caption.txt.
"""
import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

sys.path.insert(0, str(Path.home() / ".claude/skills/prosper-plots/assets"))
from prosper_style import COLOURS, MM, check_figure, save, use_prosper_style  # noqa: E402

HERE = Path(__file__).resolve().parent
RESULTS = HERE.parent / "results"
OUT = RESULTS / "minimal_widen"
EDGE = 0.98                       # |miss| / u at or above this value is on the edge of the uncertainty
MOST_ENDS_SHOWN = 10              # a measurement gets its own row when it is on the edge at this many ends or more
SLOW = COLOURS["vermilion"]       # simulated delay longer than measured: the model ignites too slowly
FAST = COLOURS["blue"]            # simulated delay shorter than measured: the model ignites too fast
LABEL_PT = 15                     # the grid has 34 columns; 15 pt is the largest size that fits
FORMULA = {"H2O2": "H$_2$O$_2$", "HO2": "HO$_2$", "H2O": "H$_2$O", "H2": "H$_2$", "O2": "O$_2$", "N2": "N$_2$"}


def formula(text):
    """Return text with the species in subscript form. The pattern tries the longest names first, thus H2O2 does not
    become H2 followed by O2."""
    pattern = "|".join(sorted(FORMULA, key=len, reverse=True))
    return re.sub(pattern, lambda found: FORMULA[found.group()], text)


def parameter_label(key, kind, anchor):
    """Return a short label of one parameter: the reaction, the kind and the anchor temperature in K."""
    reactants, products = (side.strip() for side in key.split("<=>"))
    if key == "H2O2 <=> OH + OH":
        reaction = "H2O2(+M)"
    elif kind != "ln k":
        reaction = reactants.replace(" ", "") + "(+M)"
    else:
        reaction = reactants.replace(" ", "") + "\u2192" + products.replace(" ", "")
    if kind == "ln k":
        return formula(f"{reaction} {anchor:.0f}")
    if "/" in kind:
        collider = kind.split("(")[1].split(")")[0]
        return formula(f"{reaction} k$_0$ {collider}/Ar")
    if kind.startswith("ln k0("):
        return formula(f"{reaction} k$_0$ {anchor:.0f}")
    return formula(f"{reaction} F$_{{cent}}$ {anchor:.0f}")


def measurement_label(row):
    """Return the label of one measurement row: first author, year, temperature and pressure."""
    author, year = row.source.rsplit("_", 1)
    return f"{author} {year}  {row.temperature_K:.0f} K  {row.pressure_Pa / 101325:.1f} atm"


def edge_table(stem):
    """Return the parameters (with their labels), the measurements of the group, and Z (ends x measurements, the miss
    over u at the point of each end). The ends are in the order (parameter 0 low, parameter 0 high, ...)."""
    parameters = pd.read_csv(RESULTS / "parameters" / "parameters.csv")
    measurements = pd.read_csv(RESULTS / "measurements.csv")
    group = np.load(OUT / f"{stem}_group.npz")
    rows = group["measurement_rows"][group["group"].astype(bool)]
    verified = pd.read_csv(OUT / f"{stem}_verified.csv", keep_default_na=False)
    points = np.load(OUT / f"{stem}_verified_points.npz")
    u = measurements.uncertainty_2sigma.to_numpy()[rows]
    ends = [int(verified[f"{side}_point"][i]) for i in range(len(verified)) for side in ("low", "high")]
    Z = points["miss"][ends] / u
    labels = [parameter_label(r.key, r.kind, parameters.anchor_K[r.parameter_row]) for r in verified.itertuples()]
    return verified.assign(label=labels), measurements.iloc[rows].reset_index(drop=True), Z


def draw(stem):
    use_prosper_style()
    verified, group, Z = edge_table(stem)
    on_edge = np.abs(Z) >= EDGE
    held = on_edge.sum(0)
    shown = np.flatnonzero(held >= MOST_ENDS_SHOWN)
    shown = shown[np.argsort(group.temperature_K.to_numpy()[shown], kind="stable")]
    others = np.flatnonzero((held >= 1) & (held < MOST_ENDS_SHOWN))
    n_parameters, n_rows, n_ends = len(verified), len(shown), Z.shape[0]

    # the layout in mm: row labels on the left, the grid, the bar on the right, the column labels above the grid
    label_width, cell_width, row_height, header, bottom = 95.0, 3.6, 5.4, 60.0, 18.0
    bar_width, gap = 26.0, 3.0
    width = label_width + n_ends * cell_width + gap + bar_width + 4.0
    height = bottom + n_rows * row_height + header
    figure = plt.figure(figsize=(width * MM, height * MM))
    def box(left, lower, w, h):
        return [left / width, lower / height, w / width, h / height]
    grid = figure.add_axes(box(label_width, bottom, n_ends * cell_width, n_rows * row_height))
    bars = figure.add_axes(box(label_width + n_ends * cell_width + gap, bottom, bar_width, n_rows * row_height),
                           sharey=grid)
    for r, i in enumerate(shown):
        for e in range(n_ends):
            if not on_edge[e, i]:
                continue
            slow = Z[e, i] > 0
            grid.add_patch(Rectangle((e, r), 1, 1, facecolor=SLOW if slow else FAST, edgecolor="black", lw=0.8,
                                     hatch="///" if slow else None, zorder=2))
    for x in range(0, n_ends + 1, 2):
        grid.axvline(x, color="black", lw=1.6, zorder=3)
    for x in range(1, n_ends, 2):
        grid.axvline(x, color="#BBBBBB", lw=0.8, zorder=1)
    for y in range(n_rows + 1):
        grid.axhline(y, color="#BBBBBB", lw=0.8, zorder=1)
    grid.set_xlim(0, n_ends)
    grid.set_ylim(n_rows, 0)
    grid.set_xticks(np.arange(n_parameters) * 2 + 1)
    grid.set_xticklabels(verified.label, rotation=90, fontsize=LABEL_PT)
    grid.xaxis.tick_top()
    grid.tick_params(axis="x", length=0, pad=6, bottom=False, top=True, labelbottom=False, labeltop=True)
    grid.set_yticks(np.arange(n_rows) + 0.5)
    grid.set_yticklabels([measurement_label(group.iloc[i]) for i in shown], fontsize=LABEL_PT)
    grid.tick_params(axis="y", length=0, left=False, right=False)
    for spine in grid.spines.values():
        spine.set_linewidth(2.2)

    bars.barh(np.arange(n_rows) + 0.5, held[shown], height=0.7, color="black")
    bars.set_xlim(0, n_ends)
    bars.set_xticks([0, n_ends])
    bars.tick_params(axis="y", left=False, right=False, labelleft=False)
    bars.set_xlabel(f"Ends (of {n_ends})", fontsize=LABEL_PT)

    # the key, in the free space above the row labels
    key_axis = figure.add_axes(box(2.0, bottom + n_rows * row_height + 4.0, label_width - 8.0, header - 6.0))
    key_axis.axis("off")
    key_axis.set_xlim(0, 1)
    key_axis.set_ylim(0, 1)
    entries = ((SLOW, "///", "Model too slow: simulated\ndelay longer by u"),
               (FAST, None, "Model too fast: simulated\ndelay shorter by u"))
    for (colour, hatch, text), y in zip(entries, (0.80, 0.47)):
        key_axis.add_patch(Rectangle((0.0, y - 0.09), 0.08, 0.18, facecolor=colour, edgecolor="black", hatch=hatch))
        key_axis.text(0.11, y, text, va="center", fontsize=LABEL_PT)
    key_axis.text(0.0, 0.10, "Column halves: low end | high end", va="center", fontsize=LABEL_PT)

    problems = [p for p in check_figure(figure) if "thinner than the 2.2 pt frame" not in p]
    for problem in problems:
        print(problem)
    name = HERE / f"range_holders_{stem.replace('.', '_')}"
    save(figure, str(name))
    caption = (f"Measurements on the edge of their uncertainty (|miss|/u >= {EDGE}) at the ends of the verified ranges "
               f"of {stem.replace('_', ' ')} (results/minimal_widen, after step 9.2). Rows: the {n_rows} measurements "
               f"that are on the edge at {MOST_ENDS_SHOWN} or more of the {n_ends} ends, in the order of temperature. "
               f"{len(others)} more measurements are on the edge at 1 to {MOST_ENDS_SHOWN - 1} ends; "
               f"{int((held == 0).sum())} of the {len(group)} measurements of the group are never on the edge. "
               f"Every end has {on_edge.sum(1).min()} to {on_edge.sum(1).max()} measurements on the edge "
               f"(median {int(np.median(on_edge.sum(1)))}). Column labels give the anchor temperature in K. On the "
               f"edge does not prove that the measurement holds the end; the dual values at the end do "
               f"(minimal/direction_walk.py).")
    Path(f"{name}_caption.txt").write_text(caption + "\n")
    print(caption)


if __name__ == "__main__":
    draw(sys.argv[1] if len(sys.argv) > 1 else "GRI-Mech_3.0")
