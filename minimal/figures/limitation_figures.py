"""The figures of the limitations of the minimal code (minimal/README.md, "Limitations").

Each figure shows one limitation with the result files of a run. Most figures use the hand-worked example: two
parameters (ln k0(Ar) of H + O2 + M and ln k of H + O2 <=> O + OH, both at 1000 K) and three measurements (A, B and C).
With two parameters, the feasible set F (the points where every measurement of the group fits) is an area on a map.
The maps come from direct simulation (limitation_data.py): a 61 x 61 grid over the allowed box, and a 41 x 41 grid
over a small window where F is thinner than a step of the 61 x 61 grid. Each square of colour on a map is one point
of the grid where direct simulation gives the fit. The figures draw the result of each step of the minimal code on
these maps.

The colours have one meaning in every figure (ROLE):
  - sky squares: F, from direct simulation;
  - vermilion: the result of the minimal code;
  - black: the reference (the full walk, or the largest group);
  - purple, dashed: the region of step 10;
  - orange: the set where the quadratics of step 10 say that the group fits.

Every number on a figure and in its caption comes from a result file. The script writes each figure as PDF and PNG to
minimal/figures/, the captions to minimal/figures/captions.md, and the numbers and captions to
minimal/figures/limitation_numbers.json (for build_limitations_deck.js).
run (from k_ranges): python -m minimal.figures.limitation_figures
"""
import json
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
import yaml

matplotlib.use("Agg")
import matplotlib.pyplot as plt                                      # noqa: E402
from matplotlib.colors import ListedColormap                          # noqa: E402
from matplotlib.lines import Line2D                                   # noqa: E402
from matplotlib.patches import Ellipse, FancyArrowPatch, Patch, Rectangle  # noqa: E402

sys.path.insert(0, str(Path.home() / ".claude/skills/prosper-plots/assets"))
from prosper_style import (ANNOT_PT, COLOURS, MM, OUTLINE_PT, check_figure, save,  # noqa: E402
                           use_prosper_style)

K_RANGES = Path(__file__).resolve().parents[2]
# the laptop results; the cluster run of 2026-12-10 moved them from results to results1
RESULTS = K_RANGES / "results1"
TEST = RESULTS / "minimal_test"
DATA = TEST / "limitation_figures"
STAGES = TEST / "walk_stages"
FIXED = TEST / "hand_grid_start_fixed_walk"
FIGURES = Path(__file__).resolve().parent
MEASUREMENTS = RESULTS / "measurements.csv"
LABELS = "ABC"
PARAMETER_ROWS = [25, 35]
MEASUREMENT_ROWS = [262, 542, 214]
STEMS = {"Burke H2": "Burke_H2", "Glarborg 2018": "Glarborg_2018", "GRI-Mech 3.0": "GRI-Mech_3.0"}
SHORT = {"Burke H2": "Burke", "Glarborg 2018": "Glarborg", "GRI-Mech 3.0": "GRI"}
ROLE = {"F": COLOURS["sky"], "F_edge": COLOURS["blue"], "minimal": COLOURS["vermilion"], "reference": COLOURS["black"],
        "region": COLOURS["purple"], "surrogate": COLOURS["orange"], "other": COLOURS["grey_points"]}
X_LABEL = r"ln $k_0$(Ar), H + O$_2$ + M"
Y_LABEL = r"ln $k$, H + O$_2$ $\rightarrow$ O + OH"
STAGE_DIRS = ["walk_0_none", "walk_1_margin", "walk_2_bisection", "walk_3_central"]
LINE = OUTLINE_PT * 0.75
captions = []
numbers = {}


# --- the maps -------------------------------------------------------------------------------------------------------

def grid_map(name, kind="fine"):
    """Return the axes of a map (kind "fine" or "zoom") and the miss in uncertainties (ln k0, ln k, measurement)."""
    saved = np.load(DATA / f"{kind}_map_{STEMS[name]}.npz")
    return saved["a"], saved["b"], saved["miss"]


def fit_mask(miss, members):
    """Return True at each map point where every measurement of members (letters) fits."""
    columns = [LABELS.index(letter) for letter in members]
    return np.all(np.abs(miss[:, :, columns]) <= 1, axis=2)


def draw_cells(ax, a, b, mask, colour, alpha=1.0, z=1):
    """Draw one square of colour at each map point where mask is True. mask is (ln k0, ln k)."""
    ax.pcolormesh(a, b, np.ma.masked_where(~mask.T, np.ones(mask.T.shape)), cmap=ListedColormap([colour]),
                  shading="nearest", alpha=alpha, rasterized=True, zorder=z)


def axes_labels(ax, x=True, y=True):
    if x:
        ax.set_xlabel(X_LABEL)
    if y:
        ax.set_ylabel(Y_LABEL)


def label(ax, x, y, text, colour, ha="left", va="center", backing=True, size=ANNOT_PT):
    """Write a bold direct label in the colour of its series, with a white backing."""
    box = dict(facecolor="white", edgecolor="none", pad=1.5, alpha=0.9) if backing else None
    ax.text(x, y, text, color=colour, fontsize=size, fontweight="bold", ha=ha, va=va, bbox=box, zorder=7)


def draw_box(ax, low, high, colour, style, width=LINE, z=4):
    ax.add_patch(Rectangle(low, *(high - low), fill=False, edgecolor=colour, linestyle=style, linewidth=width,
                           zorder=z))


def finish(fig, stem, caption):
    """Check the figure, save it, and keep its caption."""
    for problem in check_figure(fig):
        print(f"{stem}: {problem}")
    save(fig, str(FIGURES / stem))
    plt.close(fig)
    captions.append((stem, caption))


def uncertainties():
    """Return u (2 sigma) of measurements A, B and C."""
    rows = np.load(TEST / "hand" / "Burke_H2_group.npz")["measurement_rows"]
    return pd.read_csv(MEASUREMENTS).uncertainty_2sigma.to_numpy()[rows]


def verified_box(path):
    """Return the low and high corner of the verified ranges (ln k0, ln k) of a verified.csv or proven.csv file."""
    table = pd.read_csv(path)
    return table.verified_low.to_numpy(), table.verified_high.to_numpy()


def full_walk(name):
    """Return the low and high ends of the full walk (ln k0, ln k) on the hand-worked example."""
    table = pd.read_csv(STAGES / "full_walk_reference" / "hand_check.csv").query("mechanism == @name")
    return table.walked_low.to_numpy(), table.walked_high.to_numpy()


def panel_title(ax, letter, text):
    """Write the title of a panel above its top left corner: (a) and what the panel shows."""
    ax.set_title(f"({letter}) {text}" if letter else text, loc="left", fontsize=ANNOT_PT, fontweight="bold",
                 color="black")


def area(colour, text, alpha=1.0, hatch=None):
    """Return the key entry of an area of colour."""
    return Patch(facecolor=colour, alpha=alpha, hatch=hatch, edgecolor="black" if hatch else "none", label=text)


def mark(marker, colour, text):
    """Return the key entry of a marker."""
    return Line2D([], [], marker=marker, color=colour, markeredgecolor="black", markersize=13, linestyle="",
                  label=text)


def line_key(colour, style, text):
    """Return the key entry of a line."""
    return Line2D([], [], color=colour, linestyle=style, linewidth=LINE, label=text)


def add_key(fig, handles, ncol, title=None):
    """Put the key of the symbols below the panels of a figure."""
    fig.legend(handles=handles, loc="outside lower center", ncol=ncol, frameon=False, fontsize=ANNOT_PT,
               title=title if title is not None else UNITS, title_fontsize=ANNOT_PT, handlelength=2.0,
               columnspacing=1.2, borderaxespad=0.2, labelspacing=0.3, handletextpad=0.6)


def units_note():
    """Return the units and the temperature of the two parameters, from the parameters table of step 4."""
    table = pd.read_csv(RESULTS / "parameters" / "parameters.csv").loc[PARAMETER_ROWS]
    words = {"ln of cm6/mol2/s": r"cm$^6$ mol$^{-2}$ s$^{-1}$", "ln of cm3/mol/s": r"cm$^3$ mol$^{-1}$ s$^{-1}$"}
    k0, k = (words[units] for units in table.units)
    kelvin = set(table.anchor_K)
    if len(kelvin) != 1:
        raise ValueError(f"the two parameters have different anchors: {kelvin}")
    return rf"$k_0$ in {k0}, $k$ in {k}, both at {kelvin.pop():g} K"


UNITS = units_note()


# --- limitation 1: the group ----------------------------------------------------------------------------------------

def limitation_group():
    fig, axes = plt.subplots(1, 2, figsize=(180 * MM, 160 * MM))
    windows = {"Burke H2": ((34.6636, 35.45), (23.95, 24.68)), "GRI-Mech 3.0": (None, None)}
    places = {"Burke H2": {"best": (34.68, 24.00, "left"), "found": (35.40, 24.10, "right"),
                           "trial": (34.80, 24.42, "left")},
              "GRI-Mech 3.0": {"best": (35.20, 25.05, "right"), "found": (36.20, 25.20, "right"),
                               "trial": (36.20, 24.15, "right")}}
    notes = []
    for letter, ax, name, best, found in (("a", axes[0], "Burke H2", "ABC", "BC"),
                                          ("b", axes[1], "GRI-Mech 3.0", "AB", "C")):
        a, b, miss = grid_map(name)
        best_mask = fit_mask(miss, best)
        found_only = fit_mask(miss, found) & ~best_mask
        draw_cells(ax, a, b, found_only, ROLE["minimal"], alpha=0.35)
        draw_cells(ax, a, b, best_mask, ROLE["F"])
        search = pd.read_csv(DATA / f"search_{STEMS[name]}.csv")
        start = np.load(TEST / "hand" / f"{STEMS[name]}_group.npz")["start"]
        published = search.iloc[0][["before_ln_k0", "before_ln_k"]].to_numpy(float)
        rejected = search[~search.kept]
        ax.plot(rejected.trial_ln_k0, rejected.trial_ln_k, "X", color=ROLE["minimal"], markersize=15,
                markeredgecolor="black", markeredgewidth=1.2, zorder=5)
        for _, step in search[search.kept].iterrows():
            ax.add_patch(FancyArrowPatch((step.before_ln_k0, step.before_ln_k), (step.trial_ln_k0, step.trial_ln_k),
                                         arrowstyle="-|>", mutation_scale=24, color=ROLE["minimal"], linewidth=LINE,
                                         shrinkA=10, shrinkB=14, zorder=5))
        ax.plot(*published, "s", color=ROLE["reference"], markersize=14, zorder=6)
        ax.plot(*start, "o", color=ROLE["minimal"], markersize=13, markeredgecolor="black", markeredgewidth=1.5,
                zorder=7)
        (xa, xb), (ya, yb) = windows[name] if windows[name][0] else ((a[0], a[-1]), (b[0], b[-1]))
        ax.set_xlim(xa, xb)
        ax.set_ylim(ya, yb)
        panel_title(ax, letter, name)
        worst = rejected.loc[(rejected.predicted - rejected.direct).idxmax()]
        numbers[f"group {name}"] = {"best": best, "found": found, "predicted": int(worst.predicted),
                                    "direct": int(worst.direct), "rejected": len(rejected)}
        notes.append(f"{name}: the largest group of the map is {best}; the search stops at {found}. In its "
                     f"{len(rejected)} rejected rounds, the linear model predicted "
                     f"{', '.join(map(str, rejected.predicted))} measurements and direct simulation gave "
                     f"{', '.join(map(str, rejected.direct))}.")
        p = places[name]
        label(ax, p["best"][0], p["best"][1], f"{', '.join(best)} fit", ROLE["F_edge"], ha=p["best"][2])
        label(ax, p["found"][0], p["found"][1], f"only {', '.join(found)} fit", ROLE["minimal"], ha=p["found"][2])
        trial = f"trial step: predicted {worst.predicted},\ndirect simulation {worst.direct}"
        label(ax, p["trial"][0], p["trial"][1], trial, ROLE["minimal"], ha=p["trial"][2])
        axes_labels(ax, y=ax is axes[0])
    add_key(fig, [area(ROLE["F"], "largest group fits"),
                  area(ROLE["minimal"], "only the found group fits", alpha=0.35),
                  mark("s", ROLE["reference"], "published point (start)"),
                  mark("X", ROLE["minimal"], "rejected trial step"),
                  line_key(ROLE["minimal"], "-", "kept step"),
                  mark("o", ROLE["minimal"], "end of the search")], ncol=2)
    finish(fig, "limitation_1_group",
           "The search of step 8, part 1 stops at a group that is too small. Sky squares: the points of the map "
           "where the largest group fits (direct simulation, 61 x 61 points). Pale vermilion squares: the points "
           "where only the group of the minimal code fits. Black square: the published point. Arrow: the kept step. "
           "Circle: the end of the search. Crosses: trial steps that the search rejected. Panel (a) shows a "
           "part of the allowed box. " + " ".join(notes) + " Files: results1/minimal_test/limitation_figures/"
           "search_*.csv and fine_map_*.npz, and results1/minimal_test/hand/*_group.npz.")


# --- limitation 2: measurements on the edge -------------------------------------------------------------------------

def limitation_edge():
    saved = np.load(TEST / "gri_from_step_8a" / "GRI-Mech_3.0_group.npz")
    u = pd.read_csv(MEASUREMENTS).uncertainty_2sigma.to_numpy()[saved["measurement_rows"]]
    ratio = np.abs(saved["miss"][saved["group"]]) / u[saved["group"]]
    edge = 0.99
    on_edge = int((ratio > edge).sum())
    numbers["edge"] = {"group": int(len(ratio)), "measurements": int(len(saved["miss"])), "on_edge": on_edge,
                       "limit": edge, "largest": float(ratio.max())}
    fig, ax = plt.subplots(figsize=(180 * MM, 125 * MM))
    bins = np.linspace(0, 1, 51)
    ax.hist(ratio[ratio <= edge], bins=bins, color=ROLE["F"], edgecolor=ROLE["F_edge"], linewidth=1.2)
    ax.hist(ratio[ratio > edge], bins=bins, color=ROLE["minimal"], edgecolor="black", hatch="//", linewidth=1.2)
    ax.set_xlim(0, 1.0)
    ax.set_ylim(0, 23)
    ax.set_xlabel(r"|miss| / $u$ at the start point of the walk")
    ax.set_ylabel("Measurements")
    panel_title(ax, None, f"GRI-Mech 3.0, laptop test, group of {len(ratio)} measurements")
    label(ax, 0.975, 18.5, f"{on_edge} measurements\nabove {edge} u", ROLE["minimal"], ha="right")
    ax.add_patch(FancyArrowPatch((0.97, 16.4), (0.993, 10.6), arrowstyle="-|>", mutation_scale=22,
                                 color=ROLE["minimal"], linewidth=LINE, zorder=6))
    add_key(fig, [area(ROLE["F"], f"|miss| / u up to {edge}"),
                  area(ROLE["minimal"], f"above {edge}: on the edge", hatch="//")], ncol=2,
            title=r"miss = ln $\tau_{\rm sim}$ $-$ ln $\tau_{\rm meas}$;  u: the 2$\sigma$ uncertainty" + "\n"
                  + r"a measurement fits when |miss| / u $\leq$ 1")
    finish(fig, "limitation_2_edge",
           f"At the start point of the walk, some measurements of the group are on the edge of their uncertainty. "
           f"GRI-Mech 3.0, laptop test, the group of the full step 8a ({len(ratio)} of {len(saved['miss'])} "
           f"measurements). {on_edge} measurements are above {edge} u (largest {ratio.max():.4f} u). A step of the "
           f"walk that moves one of them a little outward is rejected. "
           f"File: results1/minimal_test/gri_from_step_8a/GRI-Mech_3.0_group.npz.")


# --- limitation 3: the walk stops short (fixed) ---------------------------------------------------------------------

def limitation_walk():
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(180 * MM, 160 * MM), gridspec_kw={"width_ratios": [1.1, 1]})
    name = "GRI-Mech 3.0"
    a, b, miss = grid_map(name)
    draw_cells(ax, a, b, fit_mask(miss, "AB"), ROLE["F"])
    full_low, full_high = full_walk(name)
    for x in (full_low[0], full_high[0]):
        ax.axvline(x, color=ROLE["reference"], linestyle=":", linewidth=LINE, zorder=3)
    before = np.load(STAGES / "walk_0_none" / "hand" / "GRI-Mech_3.0_corners.npz")["corner"]
    after = np.load(STAGES / "walk_3_central" / "hand" / "GRI-Mech_3.0_corners.npz")["corner"]
    ax.plot(after[:, 0], after[:, 1], "o", color=ROLE["F_edge"], markersize=15, markeredgecolor="black",
            markeredgewidth=1.5, zorder=5)
    ax.plot(before[:, 0], before[:, 1], "X", color=ROLE["minimal"], markersize=16, markeredgecolor="black",
            markeredgewidth=1.2, zorder=6)
    ax.set_xlim(34.62, 36.0)
    ax.set_ylim(24.10, 25.38)
    axes_labels(ax)
    panel_title(ax, "a", "Hand-worked example")
    label(ax, 34.95, 24.30, "stage 0 corner", ROLE["minimal"])
    label(ax, 34.70, 24.13, "stage 3 corner", ROLE["F_edge"], va="bottom")
    before_box = verified_box(STAGES / "walk_0_none" / "hand" / "GRI-Mech_3.0_verified.csv")
    after_box = verified_box(STAGES / "walk_3_central" / "hand" / "GRI-Mech_3.0_verified.csv")
    shortfall_before = np.max(np.r_[before_box[0] - full_low, full_high - before_box[1]])
    shortfall_after = np.max(np.r_[after_box[0] - full_low, full_high - after_box[1]])

    reference = pd.read_csv(STAGES / "full_walk_reference" / "GRI-Mech_3.0_walked.csv")
    full_width = (reference.walked_high - reference.walked_low).to_numpy()
    medians = []
    for x, stage in enumerate(STAGE_DIRS):
        low, high = verified_box(STAGES / stage / "gri" / "GRI-Mech_3.0_verified.csv")
        ratio = (high - low) / full_width
        medians.append(float(np.median(ratio)))
        jitter = np.linspace(-0.2, 0.2, len(ratio))
        fixed = stage == STAGE_DIRS[-1]
        bx.plot(x + jitter, ratio, "o" if fixed else "X", color=ROLE["F_edge"] if fixed else ROLE["minimal"],
                markersize=11, markeredgecolor="black", markeredgewidth=0.9)
        bx.plot([x - 0.32, x + 0.32], [medians[-1]] * 2, color="black", linewidth=LINE)
    bx.axhline(1, color=ROLE["reference"], linestyle=":", linewidth=LINE)
    bx.set_xticks(range(4), ["0", "1", "2", "3"])
    bx.set_xlim(-0.5, 3.5)
    bx.set_xlabel("Stage of the fix")
    bx.set_ylabel("Width / full-walk width")
    bx.set_ylim(0, 1.15)
    panel_title(bx, "b", f"Laptop test, n = {len(full_width)}")
    numbers["walk"] = {"shortfall_before": float(shortfall_before), "shortfall_after": float(shortfall_after),
                       "medians": medians}
    add_key(fig, [area(ROLE["F"], "F: A and B fit"),
                  line_key(ROLE["reference"], ":", "full walk"),
                  mark("X", ROLE["minimal"], "stages 0 to 2"),
                  mark("o", ROLE["F_edge"], "stage 3"),
                  line_key("black", "-", "(b) median")], ncol=3,
            title=f"GRI-Mech 3.0. Stage 0: no addition; 1: curvature margin;\n2: 1 + bisection; "
                  f"3: 2 + central differences\n{UNITS}")
    finish(fig, "limitation_3_walk",
           "The walk stopped short of the corners; three additions fixed it (2026-12-04). (a) GRI-Mech 3.0 on the "
           "hand-worked example, the group AB of the grid. Sky squares: F from direct simulation. Dotted lines: the "
           "low and high end of ln k0(Ar) of the full walk. Crosses: the corners of the walk without additions "
           f"(stage 0); its largest shortfall is {shortfall_before:.3f}. Circles: the corners of stage 3 (margin, "
           f"bisection and central differences); its largest shortfall is {shortfall_after:.4f}. (b) GRI-Mech 3.0 "
           "in the laptop test, 10 active parameters and the group of the full step 8a. Each mark is the verified "
           "width of one parameter divided by the width of the full walk; the bar is the median ("
           + ", ".join(f"stage {i}: {m:.3f}" for i, m in enumerate(medians)) + "). Files: "
           "results1/minimal_test/walk_stages/.")


# --- limitation 4: the cost of the walk -----------------------------------------------------------------------------

def cost_model(n, group):
    """Return the cost model of the walk: the simulations of each measurement in each round, split into the slopes and
    the rest, from the stage 2 (forward slopes, n simulations of each measurement) and the stage 3 (central slopes, 2n)
    runs of the laptop test, and the estimate for the active parameters of the cluster run of step 7.
    With the same rounds in the two stages, stage 3 - stage 2 = n x share, where share is the fraction of rounds with
    new slopes. The rest (the trial step and bisection) is stage 3 - 2n x share. The estimate keeps the share, the rest,
    the rounds of each walk and the size of the group of the laptop test: it is not a measurement."""
    per_round = {}
    for stage in ("walk_2_bisection", "walk_3_central"):
        saved = np.load(STAGES / stage / "gri" / "GRI-Mech_3.0_corners.npz")
        per_round[stage] = float(saved["simulations"].sum() / saved["rounds"].sum() / group)
        rounds = int(saved["rounds"].sum())
    share = (per_round["walk_3_central"] - per_round["walk_2_bisection"]) / n
    rest = per_round["walk_3_central"] - 2 * n * share
    walks = 2 * n
    rounds_per_walk = rounds / walks
    job_file = yaml.safe_load((FIGURES.parent / "jobs" / "hydrogen.yaml").read_text())
    radius, tolerance = float(job_file["walk"]["first_radius"]), float(job_file["walk"]["end_tolerance"])
    bisection = int(np.ceil(np.log2(radius / tolerance)))

    def model(active):
        return 2 * active * rounds_per_walk * (2 * active * share + rest) * group

    cluster = json.loads((DATA / "cluster_step7_job12423054.json").read_text())
    seconds = sum(m["step_7_seconds"] for m in cluster["mechanisms"].values())
    runs = sum(m["step_7_simulations"] for m in cluster["mechanisms"].values())
    wall = seconds / runs
    estimate = {name: {"active": m["active"], "simulations": model(m["active"]),
                       "days": model(m["active"]) * wall / 86400} for name, m in cluster["mechanisms"].items()}
    return {"n": int(n), "group": int(group), "walks": walks, "rounds_per_walk": rounds_per_walk,
            "per_round_stage_2": per_round["walk_2_bisection"], "per_round_stage_3": per_round["walk_3_central"],
            "share": share, "rest": rest, "slopes_per_round": 2 * n * share, "laptop_model": model(n),
            "first_radius": radius, "end_tolerance": tolerance, "bisection_simulations": bisection,
            "cluster_cores": cluster["cores"], "wall_seconds_per_simulation": wall, "cluster": estimate}


def limitation_cost():
    counts = {f"stage {i}": int(np.load(STAGES / s / "gri" / "GRI-Mech_3.0_corners.npz")["simulations"].sum())
              for i, s in enumerate(STAGE_DIRS)}
    reference = pd.read_csv(STAGES / "full_walk_reference" / "GRI-Mech_3.0_walked.csv")
    counts["full walk"] = int(reference.walked_low_simulations.sum() + reference.walked_high_simulations.sum())
    corners = np.load(STAGES / "walk_3_central" / "gri" / "GRI-Mech_3.0_corners.npz")
    n, group = corners["corner"].shape[1], corners["miss"].shape[1]
    rounds = int(corners["rounds"].sum())
    per_round = counts["stage 3"] / rounds / group
    numbers["cost"] = {"n": int(n), "group": int(group), "rounds": rounds, "stage_3": counts["stage 3"],
                       "stage_0": counts["stage 0"], "full_walk": counts["full walk"], "per_round": per_round}
    numbers["cost_model"] = cost_model(n, group)
    fig, ax = plt.subplots(figsize=(180 * MM, 115 * MM))
    names = list(counts)
    ticks = ["minimal, stage 0:\nno addition", "minimal, stage 1:\ncurvature margin", "minimal, stage 2:\n+ bisection",
             "minimal, stage 3:\n+ central differences", "full walk\n(full code)"]
    colours = [ROLE["minimal"]] * 3 + [ROLE["F_edge"], ROLE["reference"]]
    hatches = ["//", "//", "//", "", ""]
    bars = ax.barh(range(len(names)), [counts[key] / 1e3 for key in names], color=colours, hatch=hatches,
                   edgecolor="black", linewidth=1.5)
    for bar, key in zip(bars, names):
        ax.text(bar.get_width() + 12, bar.get_y() + bar.get_height() / 2, f"{counts[key]:,}", va="center",
                fontsize=ANNOT_PT, fontweight="bold")
    ax.set_yticks(range(len(names)), ticks, fontsize=ANNOT_PT)
    ax.invert_yaxis()
    ax.set_xlim(0, max(counts.values()) / 1e3 * 1.35)
    ax.set_xlabel("Direct simulations (thousands)")
    panel_title(ax, None, f"GRI-Mech 3.0, laptop test: n = {n} parameters,\n{2 * n} walks, "
                          f"group of {group} measurements")
    finish(fig, "limitation_4_cost",
           f"The walk is expensive. GRI-Mech 3.0, laptop test: n = {n} active parameters, a group of {group} "
           f"measurements, {2 * n} walks. The minimal walk of stage 3 used {counts['stage 3']:,} direct simulations "
           f"in {rounds} rounds, {per_round:.1f} for each measurement in each round. Each new point needs central "
           f"slopes: 2n simulations of each measurement of the group. Thus the cost grows about as n squared (2n "
           f"walks, each with slopes of 2n simulations). Files: results1/minimal_test/walk_stages/*/gri/"
           f"GRI-Mech_3.0_corners.npz and full_walk_reference/GRI-Mech_3.0_walked.csv. The README gives 21,000 direct "
           f"simulations for the end-targeted active learning prototype; no result file of that run exists, thus it "
           f"is not plotted.")


# --- limitation 5: nothing tests beyond a verified end --------------------------------------------------------------

def limitation_beyond():
    name = "GRI-Mech 3.0"
    a, b, miss = grid_map(name, "zoom")
    check = np.load(RESULTS / "verified_ranges_check" / "grid_GRI-Mech_3.0.npz")
    grid_fits = np.all(np.abs(check["miss"][:, :, :2]) <= 1, axis=2)
    before_box = verified_box(STAGES / "walk_0_none" / "hand" / "GRI-Mech_3.0_verified.csv")
    full_low, _ = full_walk(name)
    verified_low, walk_low = float(before_box[0][0]), float(full_low[0])
    ga, gb = np.meshgrid(check["a"], check["b"], indexing="ij")
    grid_low = float(ga[grid_fits].min())
    fits = fit_mask(miss, "AB")
    past = int((fits & (a[:, None] < verified_low)).sum())
    numbers["beyond"] = {"verified_low": verified_low, "full_low": walk_low, "gap": verified_low - walk_low,
                         "grid_low": grid_low, "past": past}
    fig, ax = plt.subplots(figsize=(180 * MM, 140 * MM))
    draw_cells(ax, a, b, fits, ROLE["F"])
    inside = (ga >= a[0]) & (ga <= a[-1]) & (gb >= b[0]) & (gb <= b[-1])
    ax.plot(ga[inside & ~grid_fits], gb[inside & ~grid_fits], "o", color="white", markeredgecolor="black",
            markersize=11, markeredgewidth=2, zorder=4)
    ax.plot(ga[inside & grid_fits], gb[inside & grid_fits], "o", color="black", markersize=11, zorder=4)
    ax.axvline(verified_low, color=ROLE["minimal"], linestyle="--", linewidth=LINE, zorder=5)
    ax.axvline(walk_low, color=ROLE["reference"], linestyle=":", linewidth=LINE, zorder=5)
    ax.add_patch(FancyArrowPatch((walk_low, 24.185), (verified_low, 24.185), arrowstyle="<|-|>", mutation_scale=20,
                                 color=ROLE["F_edge"], linewidth=LINE, zorder=6))
    label(ax, (walk_low + verified_low) / 2, 24.172, f"{verified_low - walk_low:.3f}: F goes on, untested",
          ROLE["F_edge"], ha="center", va="top")
    ax.set_xlim(a[0], a[-1])
    ax.set_ylim(b[0], b[-1])
    axes_labels(ax)
    panel_title(ax, None, "GRI-Mech 3.0, group AB, walk of stage 0 (no addition)")
    add_key(fig, [area(ROLE["F"], "F: A and B fit"),
                  line_key(ROLE["minimal"], "--", "verified low end"),
                  mark("o", "black", "grid point: group fits"),
                  line_key(ROLE["reference"], ":", "full-walk low end"),
                  mark("o", "white", "grid point: does not fit")], ncol=2, title=UNITS)
    finish(fig, "limitation_5_beyond",
           f"Nothing tests how far F goes past a verified end. GRI-Mech 3.0 on the hand-worked example, group AB, the "
           f"walk without the additions of limitation 3 (stage 0). Sky squares: F from direct simulation on a 41 x 41 "
           f"grid of this window. The verified low end of ln k0(Ar) is {verified_low:.4f} (dashed line); F goes on "
           f"to {walk_low:.4f}, the end of the full walk (dotted line), {verified_low - walk_low:.3f} further; "
           f"{past} squares of F are past the verified end. Circles: the check grid (steps "
           f"{check['a'][1] - check['a'][0]:.3f} and {check['b'][1] - check['b'][0]:.3f}); black where the group "
           f"fits. Its lowest fitting point is at {grid_low:.4f}, inside the verified range, thus the check reports a "
           f"shortfall of 0. Files: results1/minimal_test/walk_stages/walk_0_none/hand, full_walk_reference/"
           f"hand_check.csv, results1/verified_ranges_check/grid_GRI-Mech_3.0.npz and "
           f"results1/minimal_test/limitation_figures/zoom_map_GRI-Mech_3.0.npz.")


# --- step 10: the quadratics, the bound and the region --------------------------------------------------------------

def quadratic_on_map(region, a, b, i):
    """Return the quadratic of measurement i of the region file on a map, and the region mask (ln k0, ln k)."""
    ga, gb = np.meshgrid(a, b, indexing="ij")
    w = np.stack([(ga - region["middle"][0]) / region["half"][0], (gb - region["middle"][1]) / region["half"][1]], -1)
    value = region["c"][i] + w @ region["b"][i] + np.einsum("...j,jk,...k->...", w, region["A"][i], w)
    return value, np.all(np.abs(w) <= 1, axis=-1)


def surrogate_fits(region, a, b, group, u):
    """Return True at each map point inside the region where every quadratic of the group is within u + epsilon."""
    mask = np.ones((len(a), len(b)), dtype=bool)
    for j, i in enumerate(np.flatnonzero(group)):
        value, inside = quadratic_on_map(region, a, b, j)
        mask &= inside & (np.abs(value) <= u[i] + region["epsilon"][j])
    return mask


def limitation_quadratic():
    name, stem = "GRI-Mech 3.0", "GRI-Mech_3.0"
    region = np.load(FIXED / f"{stem}_region.npz")
    a, b, miss = grid_map(name)
    u = uncertainties()
    i = 0                                                    # measurement A, the first of the group AB
    value, inside = quadratic_on_map(region, a, b, i)
    error = np.where(inside, np.abs(value - miss[:, :, i] * u[i]) / u[i], np.nan)
    epsilon = float(region["epsilon"][i] / u[i])
    largest = float(np.nanmax(error))
    held = region["held_back"]
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(180 * MM, 140 * MM), gridspec_kw={"width_ratios": [1.5, 1]})
    mesh = ax.pcolormesh(a, b, error.T, cmap="cividis", shading="nearest", rasterized=True)
    ax.contour(a, b, (error.T > epsilon).astype(float), levels=[0.5], colors=[ROLE["minimal"]], linewidths=LINE)
    points = region["middle"] + region["half"] * region["w"]
    ax.plot(points[~held, 0], points[~held, 1], "o", color="white", markeredgecolor="black", markersize=10,
            markeredgewidth=1.5)
    ax.plot(points[held, 0], points[held, 1], "D", color=ROLE["minimal"], markeredgecolor="white", markersize=11)
    low, high = region["middle"] - region["half"], region["middle"] + region["half"]
    ax.set_xlim(low[0], min(high[0], a[-1]))
    ax.set_ylim(low[1], min(high[1], b[-1]))
    axes_labels(ax)
    panel_title(ax, "a", "Measurement A")
    bar = fig.colorbar(mesh, ax=ax, pad=0.02, aspect=14)
    bar.set_label("Error of the quadratic / u")
    bar.outline.set_linewidth(2.2)

    values = []
    for other, other_stem in STEMS.items():
        r = np.load(FIXED / f"{other_stem}_region.npz")
        group = np.load(FIXED / f"{other_stem}_group.npz")["group"]
        values.append(float(np.max(r["epsilon"] / u[group])))
    numbers["quadratic"] = {"largest_error": largest, "epsilon_A": epsilon, "held_back": int(held.sum()),
                            "fitted": int((~held).sum()), "largest_epsilon": dict(zip(STEMS, values))}
    bx.barh(range(3), values, color=[ROLE["F_edge"], ROLE["F_edge"], ROLE["minimal"]], hatch=["", "", "//"],
            edgecolor="black", linewidth=1.5)
    for y, v in enumerate(values):
        bx.text(v + 0.5, y, f"{v:.2f}", ha="left", va="center", fontsize=ANNOT_PT, fontweight="bold")
    bx.set_yticks(range(3), [k.replace(" ", "\n", 1) for k in STEMS], fontsize=ANNOT_PT)
    bx.invert_yaxis()
    bx.set_xlabel(r"Largest $\varepsilon$ / u")
    bx.set_xlim(0, max(values) * 1.7)
    panel_title(bx, "b", "All three")
    add_key(fig, [mark("o", "white", "point of the fit"),
                  mark("D", ROLE["minimal"], "held-back point"),
                  line_key(ROLE["minimal"], "-", rf"(a) error = $\varepsilon$ ({epsilon:.2f} u)")], ncol=2,
            title="GRI-Mech 3.0 after the walk fix, group AB\n" + r"$\varepsilon$: the largest error at the "
                  "held-back points\n" + UNITS)
    finish(fig, "limitation_6_quadratic",
           f"One quadratic is not accurate over the whole region of step 10. (a) GRI-Mech 3.0 on the hand-worked "
           f"example after the walk fix, measurement A. Colour: the error of its quadratic against direct simulation "
           f"(61 x 61 map) in the region, in uncertainties; largest {largest:.2f} u. White circles: the "
           f"{int((~held).sum())} points of the fit. Vermilion diamonds: the {int(held.sum())} held-back points; "
           f"epsilon is their largest error, {epsilon:.2f} u. The vermilion line encloses the points where the error "
           f"is larger than epsilon. (b) The largest epsilon / u of each mechanism (" + ", ".join(
               f"{other} {v:.3f}" for other, v in zip(STEMS, values))
           + "). File: results1/minimal_test/hand_grid_start_fixed_walk/*_region.npz.")


def limitation_false_bound():
    name, stem = "GRI-Mech 3.0", "GRI-Mech_3.0"
    region = np.load(FIXED / f"{stem}_region.npz")
    proven = pd.read_csv(FIXED / f"{stem}_proven.csv")
    corners = np.load(FIXED / f"{stem}_corners.npz")["corner"]
    check = pd.read_csv(FIXED / "check_on_grid.csv").query("mechanism == @name")
    group = np.load(FIXED / f"{stem}_group.npz")["group"]
    u = uncertainties()
    bound = float(proven.proven_low.iloc[1])
    lowest = corners[np.argmin(corners[:, 1])]
    fit_past = int(check.fit_beyond_proven_low.iloc[1])
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(180 * MM, 150 * MM), gridspec_kw={"width_ratios": [1, 1]})
    below = {}
    for axis, kind in ((ax, "fine"), (bx, "zoom")):
        a, b, miss = grid_map(name, kind)
        fits = fit_mask(miss, "AB")
        draw_cells(axis, a, b, surrogate_fits(region, a, b, group, u), ROLE["surrogate"], alpha=0.45, z=1)
        draw_cells(axis, a, b, fits, ROLE["F"], z=2)
        axis.axhline(bound, color=ROLE["minimal"], linewidth=OUTLINE_PT, zorder=5)
        axis.plot(*lowest, "o", color=ROLE["minimal"], markersize=15, markeredgecolor="black", markeredgewidth=2,
                  zorder=6)
        axis.set_xlim(a[0], a[-1])
        axis.set_ylim(b[0], b[-1])
        below[kind] = int((fits & (b[None, :] < bound)).sum())
    low, high = region["middle"] - region["half"], region["middle"] + region["half"]
    draw_box(ax, low, high, ROLE["region"], "--")
    draw_box(ax, np.array([bx.get_xlim()[0], bx.get_ylim()[0]]), np.array([bx.get_xlim()[1], bx.get_ylim()[1]]),
             "black", "-", width=2.2, z=6)
    axes_labels(ax)
    axes_labels(bx, y=False)
    panel_title(ax, "a", "The region of step 10")
    panel_title(bx, "b", "The black box of (a)")
    label(bx, 34.94, bound + 0.008, f"proven low end: {bound:.4f}", ROLE["minimal"], ha="right", va="bottom")
    label(bx, lowest[0] + 0.012, lowest[1] - 0.006, f"verified corner:\nln k = {lowest[1]:.4f}", ROLE["minimal"],
          va="top")
    numbers["false_bound"] = {"bound": bound, "corner": float(lowest[1]), "fit_past": fit_past,
                              "zoom_below": below["zoom"]}
    add_key(fig, [area(ROLE["F"], "F: A and B fit"),
                  area(ROLE["surrogate"], "quadratics: A and B fit", alpha=0.45),
                  line_key(ROLE["minimal"], "-", "proven low end of ln k"),
                  mark("o", ROLE["minimal"], "verified corner (fits)"),
                  line_key(ROLE["region"], "--", "region of step 10"),
                  line_key("black", "-", "window of (b)")], ncol=2,
            title="GRI-Mech 3.0 after the walk fix, group AB\n" + UNITS)
    finish(fig, "limitation_7_false_bound",
           f"A proven bound can be false. GRI-Mech 3.0 on the hand-worked example after the walk fix, group AB. Sky "
           f"squares: F from direct simulation. Orange squares: the points inside the region (dashed purple box) "
           f"where the quadratics of step 10 say that the group fits (|quadratic| <= u + epsilon). Step 10 gives the "
           f"low end of ln k as {bound:.4f} (vermilion line). The black box in (a) is the window of (b) (41 x 41 "
           f"points). The walk verified a corner at ln k = {lowest[1]:.4f} by direct simulation, below this "
           f"bound; {below['zoom']} squares of F in the window are below the bound, and check 4 finds {fit_past} "
           f"points that fit 0.01 below it. The quadratics are wrong there by more than epsilon (limitation 6), thus "
           f"the relaxation removes points that fit. Files: results1/minimal_test/hand_grid_start_fixed_walk/"
           f"GRI-Mech_3.0_proven.csv, _region.npz, _corners.npz and check_on_grid.csv, and "
           f"results1/minimal_test/limitation_figures/fine_map_GRI-Mech_3.0.npz and zoom_map_GRI-Mech_3.0.npz.")


def limitation_region():
    name, stem = "Glarborg 2018", "Glarborg_2018"
    proven = pd.read_csv(TEST / "hand_grid_start" / f"{stem}_proven.csv")
    full_low, full_high = full_walk(name)
    low, high = proven.region_low.to_numpy(), proven.region_high.to_numpy()
    verified_low, verified_high = proven.verified_low.to_numpy(), proven.verified_high.to_numpy()
    za, zb, zoom_miss = grid_map(name, "zoom")
    zoom_fits = fit_mask(zoom_miss, "ABC")
    outside = int((zoom_fits & (za[:, None] > high[0])).sum())
    numbers["region"] = {"verified_high": float(verified_high[0]), "region_high": float(high[0]),
                         "full_high": float(full_high[0]), "outside": outside,
                         "region_low": [float(v) for v in low], "region_high_both": [float(v) for v in high],
                         "verified_low": [float(v) for v in verified_low],
                         "verified_high_both": [float(v) for v in verified_high]}
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(180 * MM, 160 * MM), gridspec_kw={"width_ratios": [1, 1.25]})
    a, b, miss = grid_map(name)
    draw_cells(ax, a, b, fit_mask(miss, "ABC"), ROLE["F"])
    draw_box(ax, verified_low, verified_high, ROLE["minimal"], "-", width=LINE)
    draw_box(ax, low, high, ROLE["region"], "--", width=LINE)
    draw_box(ax, np.array([za[0], zb[0]]), np.array([za[-1], zb[-1]]), "black", "-", width=2.2, z=6)
    ax.set_xlim(34.62, 35.12)
    ax.set_ylim(23.98, 24.42)
    axes_labels(ax)
    panel_title(ax, "a", "The region of step 10")
    draw_cells(bx, za, zb, zoom_fits, ROLE["F"])
    bx.axvline(high[0], color=ROLE["region"], linestyle="--", linewidth=OUTLINE_PT, zorder=4)
    bx.axvline(verified_high[0], color=ROLE["minimal"], linewidth=LINE, zorder=4)
    bx.axvline(full_high[0], color=ROLE["reference"], linestyle=":", linewidth=LINE, zorder=4)
    bx.set_xlim(za[0], za[-1])
    bx.set_ylim(zb[0], zb[-1])
    bx.set_xticks([34.85, 34.90, 34.95])
    axes_labels(bx, y=False)
    panel_title(bx, "b", "The black box of (a)")
    label(bx, 34.955, 24.215, f"F crosses the face:\n{outside} squares past it", ROLE["F_edge"], ha="center")
    add_key(fig, [area(ROLE["F"], "F: A, B and C fit"),
                  line_key(ROLE["minimal"], "-", f"verified ranges (high end {verified_high[0]:.4f})"),
                  line_key(ROLE["region"], "--", f"region of step 10 (high face {high[0]:.4f})"),
                  line_key(ROLE["reference"], ":", f"full-walk high end {full_high[0]:.4f}"),
                  line_key("black", "-", "window of (b)")], ncol=1,
            title="Glarborg 2018, group ABC, walk before the fix.\nRegion: centred on the verified ranges, "
                  "1.5 times as wide,\ncut at the allowed limits.\n" + UNITS)
    finish(fig, "limitation_8_region",
           f"The region of step 10 is too small when the walk stops short. Glarborg 2018 on the hand-worked example, "
           f"group ABC, the walk before the fix of limitation 3. The region is the box where step 10 samples, fits the "
           f"quadratics and finds the bounds: its centre is the middle of the verified ranges, its half-width is 1.5 "
           f"times half the verified width, and it is cut at the allowed limits. (a) Sky squares: F from direct "
           f"simulation (61 x 61 map). Vermilion box: the verified ranges, ln k0(Ar) {verified_low[0]:.4f} to "
           f"{verified_high[0]:.4f} and ln k {verified_low[1]:.4f} to {verified_high[1]:.4f}. Dashed purple box: the "
           f"region, ln k0(Ar) {low[0]:.4f} to {high[0]:.4f} and ln k {low[1]:.4f} to {high[1]:.4f}. (b) The black "
           f"box of (a) on a 41 x 41 grid. The dotted line is the high end of the full walk, {full_high[0]:.4f}. "
           f"{outside} squares of F are past the high face of the region. Step 10 finds that the face fails, thus no "
           f"range of this mechanism is proven. Files: results1/minimal_test/hand_grid_start/Glarborg_2018_proven.csv "
           f"and results1/minimal_test/limitation_figures/fine_map_Glarborg_2018.npz and zoom_map_Glarborg_2018.npz.")


# --- limitation 3, its cause: the curvature of ln tau ---------------------------------------------------------------

def limitation_curvature():
    saved = np.load(DATA / "curvature_step.npz")
    f, u = saved["fraction"], saved["u"]
    direct, forward, central = saved["direct"] / u, saved["linear"] / u, saved["central"] / u
    letters = [LABELS[MEASUREMENT_ROWS.index(int(r))] for r in saved["measurement_rows"]]
    edge_one = int(np.argmax(np.abs(forward[-1])))
    other = 1 - edge_one
    fits_all = np.all(np.abs(direct) <= 1, axis=1)
    last = float(f[np.flatnonzero(fits_all)[-1]])
    job_file = yaml.safe_load((FIGURES.parent / "jobs" / "hydrogen.yaml").read_text())
    step_ln = float(job_file["sensitivities"]["step_ln"])
    bend = float(np.max(np.abs(direct[:, edge_one] - (direct[0, edge_one] + f * (direct[-1, edge_one]
                                                                                 - direct[0, edge_one])))))
    numbers["curvature"] = {"edge_measurement": letters[edge_one], "other": letters[other], "step_ln": step_ln,
                            "radius": float(saved["radius"]), "last_fitting_fraction": last, "bend": bend,
                            "end": {kind: [float(v) for v in values[-1]] for kind, values in
                                    (("direct", direct), ("forward", forward), ("central", central))}}
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(180 * MM, 160 * MM))
    for axis, i, (low, high) in ((ax, edge_one, (0.99, 1.035)), (bx, other, (-1.05, 0.1))):
        if high > 1:
            axis.axhspan(1, high, color=ROLE["minimal"], alpha=0.15, zorder=0)
            axis.axhline(1, color="black", linewidth=2.2, zorder=1)
        if low < -1:
            axis.axhspan(low, -1, color=ROLE["minimal"], alpha=0.15, zorder=0)
            axis.axhline(-1, color="black", linewidth=2.2, zorder=1)
        axis.plot(f, forward[:, i], color=ROLE["minimal"], linestyle="--", linewidth=OUTLINE_PT, zorder=3)
        axis.plot(f, central[:, i], color=ROLE["F_edge"], linestyle="-.", linewidth=OUTLINE_PT, zorder=3)
        axis.plot(f, direct[:, i], color=ROLE["reference"], linewidth=LINE, marker="o", markersize=7, zorder=4)
        axis.set_xlim(0, 1)
        axis.set_ylim(low, high)
        axis.set_xlabel("Position along the step")
    ax.set_ylabel("miss / u")
    ax.axvline(last, color="black", linestyle=":", linewidth=LINE, zorder=2)
    label(ax, last + 0.03, 1.0325, f"B leaves its uncertainty\nafter {last:.2f} of the step", "black", va="top")
    label(ax, 0.97, forward[-1, edge_one] - 0.0015, f"forward: {forward[-1, edge_one]:.3f}", ROLE["minimal"],
          ha="right", va="top")
    label(ax, 0.97, 1.010, f"direct: {direct[-1, edge_one]:.3f}", "black", ha="right", va="top")
    label(bx, 0.97, forward[-1, other] + 0.03, f"forward: {forward[-1, other]:.2f}", ROLE["minimal"], ha="right",
          va="bottom")
    label(bx, 0.97, -0.12, f"direct: {direct[-1, other]:.2f}", "black", ha="right", va="bottom")
    panel_title(ax, "a", f"Measurement {letters[edge_one]}: on its edge")
    panel_title(bx, "b", f"Measurement {letters[other]}")
    add_key(fig, [line_key(ROLE["reference"], "-", "direct simulation"),
                  line_key(ROLE["minimal"], "--", "linear model, forward slopes (stage 0)"),
                  line_key(ROLE["F_edge"], "-.", "linear model, central slopes (stage 3)"),
                  area(ROLE["minimal"], "outside the uncertainty: does not fit", alpha=0.15)], ncol=1,
            title=f"GRI-Mech 3.0, group AB: one step of the stage 0 walk,\nfrom the point where it stopped. "
                  f"The program keeps {letters[edge_one]}\non its edge in the linear model. Slopes: steps of "
                  f"h = {step_ln:g} in ln k.")
    finish(fig, "limitation_3_curvature",
           f"Why the stage 0 walk stopped short. GRI-Mech 3.0 on the hand-worked example, group AB. From the point "
           f"where the walk without additions stopped (the low corner of ln k0(Ar)), its linear program gives a step "
           f"with a trust radius of {float(saved['radius']):g} of the allowed width. The program keeps measurement "
           f"{letters[edge_one]} exactly on its edge in the linear model with forward-difference slopes "
           f"({forward[-1, edge_one]:.3f} at the end of the step). Direct simulation ({len(f)} points, black) gives "
           f"{direct[-1, edge_one]:.3f}: {letters[edge_one]} leaves its uncertainty after {last:.2f} of the step, "
           f"thus the walk rejects the step. Along the step, direct simulation is almost a straight line (largest "
           f"distance from the straight line {bend:.4f} u). The error is in the slope: a forward difference with a "
           f"step of h = {step_ln:g} in ln k has an error of about the curvature of ln tau times h / 2. The linear "
           f"model with central-difference slopes (stage 3, blue) gives {central[-1, edge_one]:.3f} for "
           f"{letters[edge_one]} and {central[-1, other]:.2f} for {letters[other]}, close to direct simulation "
           f"({direct[-1, other]:.2f}); the forward slopes give {forward[-1, other]:.2f} for {letters[other]}. File: "
           f"results1/minimal_test/limitation_figures/curvature_step.npz.")


# --- limitation 9: a separate part of F (schematic) -----------------------------------------------------------------

def limitation_island():
    fig, ax = plt.subplots(figsize=(180 * MM, 112 * MM))
    ax.add_patch(Rectangle((0, 0), 10, 6, fill=False, edgecolor="black", linewidth=OUTLINE_PT))
    ax.add_patch(Ellipse((3.2, 2.8), 3.6, 2.2, angle=25, facecolor=ROLE["F"], edgecolor=ROLE["F_edge"],
                         linewidth=LINE))
    ax.add_patch(Rectangle((1.0, 1.2), 4.4, 3.2, fill=False, edgecolor=ROLE["region"], linestyle="--",
                           linewidth=LINE))
    ax.add_patch(Ellipse((8.0, 4.6), 1.5, 0.9, angle=-15, facecolor="none", edgecolor=ROLE["F_edge"], hatch="//",
                         linestyle="--", linewidth=LINE))
    ax.plot(3.2, 2.8, "o", color=ROLE["minimal"], markersize=15, markeredgecolor="black", markeredgewidth=1.5)
    label(ax, 3.2, 2.35, "start point", ROLE["minimal"], ha="center", va="top", backing=False)
    label(ax, 3.2, 3.25, "F", ROLE["F_edge"], ha="center", va="bottom", backing=False)
    label(ax, 1.1, 4.55, "region of step 10: every face passes", ROLE["region"], va="bottom", backing=False)
    label(ax, 8.0, 3.85, "another part of F?\nno step looks here", ROLE["F_edge"], ha="center", va="top",
          backing=False)
    label(ax, 9.85, 0.2, "allowed box of the parameters", "black", ha="right", va="bottom", backing=False)
    ax.set_xlim(-0.3, 10.3)
    ax.set_ylim(-0.3, 6.3)
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)
    panel_title(ax, None, "Schematic, no data: a map of two parameters")
    finish(fig, "limitation_9_island",
           "A schematic, with no data. The face test of step 10 shows that the part of F that contains the start "
           "point stays in the region. It cannot show that no other part of F exists in the allowed box. No run "
           "has shown such a part yet; the full code has the same limitation (step 10b, not written).")


def write_outputs():
    lines = ["# The figures of the limitations", "",
             "Written by `minimal/figures/limitation_figures.py`. Do not edit the numbers by hand.", ""]
    for stem, text in captions:
        lines += [f"## {stem}", "", f"![{stem}]({stem}.png)", "", text, ""]
    (FIGURES / "captions.md").write_text("\n".join(lines))
    (FIGURES / "limitation_numbers.json").write_text(json.dumps({"numbers": numbers, "captions": dict(captions)},
                                                                indent=1))


def main():
    use_prosper_style()
    for make in (limitation_group, limitation_edge, limitation_curvature, limitation_walk, limitation_cost,
                 limitation_beyond,
                 limitation_quadratic, limitation_false_bound, limitation_region, limitation_island):
        make()
    write_outputs()


if __name__ == "__main__":
    main()
