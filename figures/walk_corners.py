"""Draw the corner walk of step 8.2 for GRI-Mech 3.0: where each walk starts, how far it pushes its parameter, and
the shape that it walks in.

The shape is the feasible set F: the points of the active parameters where every measurement of the group fits,
|miss_i| <= u_i. Each measurement gives two walls (miss_i = +u_i and miss_i = -u_i), and the allowed range of each
parameter gives two flat walls. F is the region inside all these walls. The low corner of parameter k is the point
of F with the smallest p_k that the walk finds, and the high corner is the point with the largest p_k.

1. walk_corners_overview: one row for each active parameter. The horizontal axis is the position in the allowed
   range, from 0 (allowed low) to 1 (allowed high). Each bar goes from the start point of step 8.1 to the corner of
   one walk (laptop run, 12 rounds). A walk that has not ended yet has no bar.
2. walk_one_path: the walk of one parameter and side. Panel (a) projects every tested point on the walked parameter
   and on the parameter that the walk moved most (as a part of its allowed width). Panel (b) gives the largest
   |miss| / u of the group at each tested point. A tested point is the point of one direct simulation of the whole
   group (a step of the linear programs or a bisection point); the slope simulations are not shown.
3. walk_corner_shape: a cut through F at the corner, in the plane of the same two parameters. The other parameters
   stay at their corner values. The misses in the plane come from the linear model of the last slopes of the walk
   (central differences, saved in the walk file); the figure needs no new simulations. The script prints the error
   of this linear model at the tested points of the walk.
4. walk_projection_rows_<k>_<j>: the start point and the corners of all walks, on the plane of two parameters. The
   dashed rectangle is the pair of verified ranges. A ring marks the point that sets each side of the rectangle; a
   label names its walk when it is a different walk. The arrows give the net move of each walk, not its path.
5. walk_planes_rows_<a>_<b>_<c>: the three planes of three parameters, as a corner plot. Each tested point of a walk
   where the group fits is a known point of F. F itself cannot be drawn: a linear model at the start point misses
   the real corners by up to 0.6 u.
6. walk_3d_rows_<a>_<b>_<c>: the shadow of F on the three parameters as a solid: the convex hull of the known points
   of F. F has shallow dents between these points (checks/check_feasible_set_convex.py), so parts of the solid are
   just outside F.

All numbers come from result files:
- results/minimal_new_walk/GRI-Mech_3.0_group.npz: the start point and the group (a copy of the file of step 8.1);
- results/minimal_new_walk/GRI-Mech_3.0_walks/parameter_<k>_<side>.npz: every simulation of each walk.

Run: python -m figures.walk_corners [PARAMETER_INDEX SIDE]   (from k_ranges; default: 0 low)
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.colors
import matplotlib.patches
import matplotlib.ticker
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path.home() / ".claude/skills/prosper-plots/assets"))
from prosper_style import ANNOT_PT, COLOURS, CURVE_PT, MM, OUTLINE_PT, check_figure, save, use_prosper_style

from minimal import job, walk_to_corners

MECHANISM = "GRI-Mech 3.0"
HERE = Path(__file__).resolve().parent
NEW_WALK = job.RESULTS / "minimal_new_walk"
START = COLOURS["black"]
CORNER = COLOURS["blue"]
FITS = COLOURS["green"]
REJECTED = COLOURS["vermilion"]
# the cut of figure 3 spans this part of the allowed width on each side of the corner
CUT_HALF_WIDTH = 0.06


def label(problem, k):
    """Return a short name of active parameter k: the reaction, the quantity and its temperature."""
    entry = problem.parameters.loc[problem.rows[k]]
    reaction = entry["key"].replace("<=>", "→").replace(" ", "")
    kind = entry["kind"].replace("ln ", "")
    temperature = "" if np.isnan(entry["anchor_K"]) else f", {entry['anchor_K']:.0f} K"
    return f"{reaction}  {kind}{temperature}"


def axis_name(problem, k):
    """Return the axis title of active parameter k: its row and its quantity."""
    return f"row {problem.rows[k]}: {problem.parameters.loc[problem.rows[k], 'kind']}"


def walk_file(problem, k, side):
    """Return the result file of the walk of parameter k and side."""
    return NEW_WALK / f"{problem.stem}_walks" / f"parameter_{k}_{side}.npz"


def corner_of(problem, k, side):
    """Return the corner of the walk of parameter k and side, or None when the walk has not ended."""
    path = walk_file(problem, k, side)
    return np.load(path)["corner"] if path.exists() else None


def draw_overview(problem, start):
    """Draw figure 1 and return the number of walks that have ended."""
    n = len(problem.rows)
    position = lambda k, value: (value - problem.low[k]) / problem.width[k]
    fig, axis = plt.subplots(figsize=(180 * MM, 200 * MM))
    ended = 0
    for k in range(n):
        y = n - 1 - k
        axis.barh(y, 1.0, left=0.0, height=0.7, color="white", edgecolor="black", lw=1.5, zorder=1)
        for side in ("low", "high"):
            corner = corner_of(problem, k, side)
            if corner is None:
                continue
            ended += 1
            begin, end = sorted((position(k, start[k]), position(k, corner[k])))
            axis.barh(y, max(end - begin, 0.004), left=begin, height=0.4, color=CORNER, edgecolor="black", lw=1.0,
                      zorder=2)
        axis.plot(position(k, start[k]), y, "o", color=START, ms=9, mec="white", mew=1.0, zorder=4)
    axis.set_yticks(range(n))
    axis.set_yticklabels([label(problem, k) for k in range(n - 1, -1, -1)], fontsize=12)
    axis.set_xlim(-0.02, 1.02)
    axis.set_ylim(-0.8, n - 0.2)
    axis.set_xticks([0, 0.25, 0.5, 0.75, 1])
    axis.set_xticklabels(["allowed\nlow", "0.25", "0.5", "0.75", "allowed\nhigh"])
    axis.set_xlabel("position in the allowed range")
    axis.tick_params(axis="y", which="both", length=0)
    handles = [plt.Line2D([], [], color=START, lw=0, marker="o", ms=10, label="start point (step 8.1)"),
               matplotlib.patches.Patch(facecolor=CORNER, edgecolor="black",
                                        label="walk from the start point to each corner")]
    fig.legend(handles=handles, loc="upper left", ncol=1, frameon=False, fontsize=ANNOT_PT,
               bbox_to_anchor=(0.02, 1.0))
    fig.tight_layout(rect=(0, 0, 1, 0.9))
    for problem_found in check_figure(fig, min_text_pt=12):
        print("overview:", problem_found)
    save(fig, HERE / "walk_corners_overview")
    plt.close(fig)
    return ended


def tested_points(walk):
    """Return the points and misses of the calls of problem.misses with one point: the tested steps and the
    bisection points of the walk, in their order."""
    calls = walk["call"]
    single = [c for c in np.unique(calls) if np.sum(calls == c) == 1]
    index = np.array([np.flatnonzero(calls == c)[0] for c in single], dtype=int)
    return walk["points"][index], walk["misses"][index]


def most_moved(problem, start, corner, k):
    """Return the parameter other than k that moved most from the start point to the corner, as a part of its
    allowed width."""
    moved = np.abs(corner - start) / problem.width
    moved[k] = -1
    return int(np.argmax(moved))


def draw_one_path(problem, start, k, side):
    """Draw figure 2 for parameter k and side and return the numbers of its caption."""
    walk = np.load(walk_file(problem, k, side))
    points, misses = tested_points(walk)
    largest = np.nanmax(np.abs(misses) / problem.u, axis=1)
    fits = largest <= 1
    j = most_moved(problem, start, walk["corner"], k)
    fig, (left, right) = plt.subplots(1, 2, figsize=(180 * MM, 125 * MM), gridspec_kw={"width_ratios": [1.25, 1]})
    accepted = np.vstack([start[None, :], points[fits]])
    left.plot(accepted[:, k], accepted[:, j], color=FITS, lw=OUTLINE_PT, marker="o", ms=8, mec="black", zorder=3)
    left.plot(points[~fits, k], points[~fits, j], "x", color=REJECTED, ms=14, mew=4, zorder=4)
    left.plot(start[k], start[j], "o", color=START, ms=14, zorder=5)
    left.plot(walk["corner"][k], walk["corner"][j], "*", color=CORNER, ms=24, mec="black", zorder=6)
    left.set_xlabel(axis_name(problem, k))
    left.set_ylabel(axis_name(problem, j))
    handles = [plt.Line2D([], [], color=START, lw=0, marker="o", ms=12, label="start point"),
               plt.Line2D([], [], color=CORNER, lw=0, marker="*", ms=20, mec="black", label="corner"),
               plt.Line2D([], [], color=FITS, lw=OUTLINE_PT, marker="o", ms=8, mec="black",
                          label="accepted step (group fits)"),
               plt.Line2D([], [], color=REJECTED, lw=0, marker="x", ms=12, mew=4, label="rejected step")]
    fig.legend(handles=handles, loc="upper center", ncol=2, frameon=False, fontsize=ANNOT_PT,
               bbox_to_anchor=(0.5, 1.0))
    number = np.arange(1, len(points) + 1)
    right.axhspan(0, 1, color=FITS, alpha=0.18, lw=0, zorder=0)
    right.axhline(1, color=FITS, lw=CURVE_PT, ls="--", zorder=1)
    right.plot(number[fits], largest[fits], "o", color=FITS, ms=10, mec="black", zorder=3)
    right.plot(number[~fits], largest[~fits], "x", color=REJECTED, ms=14, mew=4, zorder=4)
    right.set_ylim(0.95, max(1.02, float(np.max(largest)) + 0.01))
    right.set_xlabel("tested point")
    right.set_ylabel("largest |miss| / u")
    right.text(0.97, 0.06, "fits", color=FITS, transform=right.transAxes, ha="right", fontsize=ANNOT_PT,
               fontweight="bold")
    for axis, letter in ((left, "(a)"), (right, "(b)")):
        axis.text(-0.02, 1.06, letter, transform=axis.transAxes, ha="right", fontsize=ANNOT_PT, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.84))
    for problem_found in check_figure(fig):
        print("one path:", problem_found)
    save(fig, HERE / f"walk_one_path_parameter_{k}_{side}")
    plt.close(fig)
    return {"parameter_row": int(problem.rows[k]), "side": side, "other_row": int(problem.rows[j]),
            "start": float(start[k]), "corner": float(walk["corner"][k]),
            "moved_over_width": float((walk["corner"][k] - start[k]) / problem.width[k]),
            "other_moved_over_width": float((walk["corner"][j] - start[j]) / problem.width[j]),
            "tested": len(points), "rejected": int(np.sum(~fits)), "rounds": int(walk["rounds"]),
            "simulations": int(walk["simulations"]), "reason": str(walk["reason"])}


def last_linear_model(walk):
    """Return the base point, the misses at the base point and the slopes S (measurements x parameters) of the last
    central differences of a walk. A slope call has two points for each parameter, base + h_j e_j and base - h_j e_j;
    the base point is the single point of the call before it."""
    calls, points, misses = walk["call"], walk["points"], walk["misses"]
    n = points.shape[1]
    last = [c for c in np.unique(calls) if np.sum(calls == c) == 2 * n][-1]
    base_index = np.flatnonzero(calls == last - 1)[0]
    base = points[base_index]
    plus, minus = {}, {}
    for i in np.flatnonzero(calls == last):
        step = points[i] - base
        moved = np.flatnonzero(np.abs(step) > 0)
        if len(moved) != 1:
            raise ValueError(f"a slope point moves {len(moved)} parameters, not one")
        (plus if step[moved[0]] > 0 else minus)[int(moved[0])] = i
    S = np.column_stack([(misses[plus[j]] - misses[minus[j]]) / (points[plus[j], j] - points[minus[j], j])
                         for j in range(n)])
    return base, misses[base_index], S


def short_name(problem, i):
    """Return the data file of group measurement i without its extension, and its datapoint index."""
    entry = problem.measurements.iloc[i]
    return f"{entry['file'].removesuffix('.yaml')} #{entry['index']}"


def draw_corner_shape(problem, start, k, side):
    """Draw figure 3 for parameter k and side and return the numbers of its caption."""
    walk = np.load(walk_file(problem, k, side))
    corner = walk["corner"]
    j = most_moved(problem, start, corner, k)
    base, base_miss, S = last_linear_model(walk)
    points, misses = tested_points(walk)
    errors = [(float(np.max(np.abs((point - base) / problem.width))),
               float(np.max(np.abs(base_miss + S @ (point - base) - miss) / problem.u)))
              for point, miss in zip(points, misses)]
    near = [error for distance, error in errors if distance <= CUT_HALF_WIDTH]

    miss_at_corner = base_miss + S @ (corner - base)

    def cut(x, y):
        """Return the grid of the plane of p_k and p_j (every other parameter at its corner value), the linear
        misses, the largest |miss| / u, the measurement that gives it, and the points of F."""
        X, Y = np.meshgrid(x, y)
        grid_miss = (miss_at_corner[None, None, :] + (X - corner[k])[..., None] * S[:, k]
                     + (Y - corner[j])[..., None] * S[:, j])
        ratio = np.abs(grid_miss) / problem.u
        inside_box = (X >= problem.low[k]) & (X <= problem.high[k]) & (Y >= problem.low[j]) & (Y <= problem.high[j])
        return X, Y, grid_miss, ratio.max(axis=2), ratio.argmax(axis=2), (ratio.max(axis=2) <= 1) & inside_box

    # a first wide grid finds the part of the plane that holds F; the second grid zooms on it
    half_k, half_j = CUT_HALF_WIDTH * problem.width[k], CUT_HALF_WIDTH * problem.width[j]
    X, Y, _, _, _, feasible = cut(np.linspace(corner[k] - half_k, corner[k] + half_k, 801),
                                  np.linspace(corner[j] - half_j, corner[j] + half_j, 801))
    x_low, x_high = X[feasible].min(), X[feasible].max()
    y_low, y_high = Y[feasible].min(), Y[feasible].max()
    pad_x, pad_y = 0.5 * (x_high - x_low), 0.5 * (y_high - y_low)
    x = np.linspace(x_low - pad_x, x_high + pad_x, 601)
    y = np.linspace(y_low - pad_y, y_high + pad_y, 601)
    X, Y, grid_miss, largest, holder, feasible = cut(x, y)

    # the measurements that hold the edge of the cut: the holder at grid points of F next to a point outside F
    edge = feasible & ~(np.roll(feasible, 1, 0) & np.roll(feasible, -1, 0) & np.roll(feasible, 1, 1)
                        & np.roll(feasible, -1, 1))
    edge[[0, -1], :] = False
    edge[:, [0, -1]] = False
    edge &= largest > 0.97
    holders, counts = np.unique(holder[edge], return_counts=True)
    order = np.argsort(counts)[::-1]
    walls = [int(holders[i]) for i in order if counts[i] >= 5][:3]

    fig, axis = plt.subplots(figsize=(180 * MM, 150 * MM))
    axis.contourf(X, Y, feasible.astype(float), levels=[0.5, 1.5], colors=[FITS], alpha=0.3, zorder=1)
    axis.contour(X, Y, feasible.astype(float), levels=[0.5], colors="black", linewidths=OUTLINE_PT, zorder=3)
    styles = ["--", ":", "-."]
    wall_handles = []
    for wall, style in zip(walls, styles):
        line = miss_at_corner[wall] + (X - corner[k]) * S[wall, k] + (Y - corner[j]) * S[wall, j]
        level = problem.u[wall] if np.median(np.sign(grid_miss[..., wall][edge & (holder == wall)])) > 0 \
            else -problem.u[wall]
        axis.contour(X, Y, line, levels=[level], colors=[COLOURS["vermilion"]], linewidths=CURVE_PT,
                     linestyles=[style], zorder=2)
        sign = "+" if level > 0 else "−"
        wall_handles.append(plt.Line2D([], [], color=COLOURS["vermilion"], lw=CURVE_PT, ls=style,
                                       label=f"miss = {sign}u: {short_name(problem, wall)}"))
    if y[0] <= problem.high[j] <= y[-1]:
        axis.axhline(problem.high[j], color="black", lw=CURVE_PT, ls=(0, (1, 1.5)), zorder=2)
        wall_handles.append(plt.Line2D([], [], color="black", lw=CURVE_PT, ls=(0, (1, 1.5)),
                                       label=f"allowed high of row {problem.rows[j]}"))
    axis.plot(corner[k], corner[j], "*", color=CORNER, ms=26, mec="black", zorder=6)
    leftmost = X[feasible].min() if side == "low" else X[feasible].max()
    axis.text(0.03, 0.05, "outside F:\na measurement\ndoes not fit", transform=axis.transAxes, ha="left",
              va="bottom", fontsize=ANNOT_PT, fontweight="bold", color="black")
    axis.set_xlabel(axis_name(problem, k))
    axis.set_ylabel(axis_name(problem, j))
    axis.set_xlim(x[0], x[-1])
    axis.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(4))
    axis.set_ylim(y[0], y[-1])
    handles = [matplotlib.patches.Patch(facecolor=matplotlib.colors.to_rgba(FITS, 0.3), edgecolor="black", lw=2.2,
                                        label="F: all 429 measurements fit"),
               plt.Line2D([], [], color=CORNER, lw=0, marker="*", ms=20, mec="black", label="corner")] + wall_handles
    fig.legend(handles=handles, loc="upper left", ncol=1, frameon=False, fontsize=14, bbox_to_anchor=(0.02, 1.0))
    fig.tight_layout(rect=(0, 0, 1, 0.66))
    for problem_found in check_figure(fig, min_text_pt=14):
        print("corner shape:", problem_found)
    save(fig, HERE / f"walk_corner_shape_parameter_{k}_{side}")
    plt.close(fig)
    corner_ratio = np.abs(walk["corner_miss"]) / problem.u
    at_box = [int(problem.rows[i]) for i in range(len(corner))
              if min(corner[i] - problem.low[i], problem.high[i] - corner[i]) < 0.01 * problem.width[i]]
    return {"walls_in_plane": [short_name(problem, w) for w in walls],
            "measurements_within_0.98u_at_corner": int(np.sum(corner_ratio >= 0.98)),
            "rows_at_an_allowed_end_at_corner": at_box, "active_parameters": len(corner),
            "extreme_of_cut": float(leftmost), "cut_x": (float(x[0]), float(x[-1])),
            "cut_y": (float(y[0]), float(y[-1])), "corner": float(corner[k]),
            "largest_linear_error_over_u_within_cut": max(near) if near else None,
            "linear_error_over_u_by_distance": [(round(d, 3), round(e, 4)) for d, e in errors]}


def walk_name(problem, i, side):
    """Return the name of the walk of parameter i and side, for example "row 0 low walk"."""
    return f"row {problem.rows[i]} {side} walk"


def end_setters(problem, points, names, own, axis_index):
    """Return the indices of the points that set the low end and the high end of parameter axis_index.

    The end is the smallest (or largest) value over the points. When more points have this value (for example at an
    allowed limit), the corner of the walk of this parameter and side is taken; else the first point."""
    setters = []
    for side, extreme in (("low", points[:, axis_index].min()), ("high", points[:, axis_index].max())):
        at_end = np.flatnonzero(np.abs(points[:, axis_index] - extreme) <= 1e-9)
        preferred = [n for n in at_end if names[n] == own(axis_index, side)]
        setters.append(preferred[0] if preferred else at_end[0])
    return setters


def draw_projection(problem, start, k, j):
    """Draw figure 4: the start point and the corners of all walks, projected on the plane of parameters k and j,
    and return the numbers of its caption.

    Each corner is a point where all measurements of the group fit. The verified range of a parameter goes from its
    smallest to its largest value over the start point and these corners, so the dashed rectangle is the pair of
    verified ranges of p_k and p_j. The four corners of the walks of p_k and p_j are coloured stars, with a straight
    arrow from the start point (the net move of the walk, not its path). The corners of the other walks are grey
    points. A ring marks the point that sets each side of the rectangle, and a label names its walk when it is not
    the walk of that parameter and side."""
    walks = {(i, side): np.load(walk_file(problem, i, side)) for i in range(len(problem.rows))
             for side in ("low", "high") if walk_file(problem, i, side).exists()}
    colour_of = {k: CORNER, j: COLOURS["purple"]}
    names, points = ["start point"], [start]
    for (i, side), walk in walks.items():
        if np.nanmax(np.abs(walk["corner_miss"]) / problem.u) <= 1:
            names.append(walk_name(problem, i, side))
            points.append(walk["corner"])
    points = np.array(points)
    fig, axis = plt.subplots(figsize=(180 * MM, 150 * MM))
    others = [n for n, name in enumerate(names)
              if n > 0 and not any(name.startswith(f"row {problem.rows[i]} ") for i in colour_of)]
    axis.plot(points[others, k], points[others, j], "o", color=COLOURS["grey_points"], ms=9, mec="black", mew=1.0,
              zorder=3)
    low_k, high_k = points[:, k].min(), points[:, k].max()
    low_j, high_j = points[:, j].min(), points[:, j].max()
    span_k, span_j = high_k - low_k, high_j - low_j
    for i, colour in colour_of.items():
        for side in ("low", "high"):
            if (i, side) not in walks:
                continue
            corner = walks[(i, side)]["corner"]
            axis.annotate("", xy=(corner[k], corner[j]), xytext=(start[k], start[j]),
                          arrowprops=dict(arrowstyle="-|>", color=colour, lw=CURVE_PT, mutation_scale=22,
                                          shrinkA=8, shrinkB=14), zorder=4)
            axis.plot(corner[k], corner[j], "*", color=colour, ms=26, mec="black", zorder=6)
    axis.add_patch(matplotlib.patches.Rectangle((low_k, low_j), span_k, span_j, fill=False, edgecolor="black",
                                                lw=CURVE_PT, ls="--", zorder=5))
    axis.plot(start[k], start[j], "o", color=START, ms=15, mec="white", mew=1.0, zorder=7)
    # the point that sets each side of the rectangle
    own = lambda index, side: walk_name(problem, index, side)
    setters = {}
    for index in (k, j):
        for side, n in zip(("low", "high"), end_setters(problem, points, names, own, index)):
            setters[(index, side)] = n
            axis.plot(points[n, k], points[n, j], "o", ms=30, mfc="none", mec="black", mew=2.5, zorder=8)
    # direct labels: above a corner at the top of the rectangle, else to its right; the label of a point from
    # another walk goes below it
    label_style = dict(fontsize=ANNOT_PT, fontweight="bold", zorder=9,
                       bbox=dict(boxstyle="square,pad=0.1", fc="white", ec="none"))
    for i, colour in colour_of.items():
        for side in ("low", "high"):
            corner = walks[(i, side)]["corner"]
            if corner[j] >= high_j - 0.05 * span_j:
                left_half = corner[k] < low_k + 0.5 * span_k
                place = dict(xytext=(-14 if left_half else 0, 24), ha="left" if left_half else "center",
                             va="bottom")
            else:
                place = dict(xytext=(28, 4), ha="left", va="bottom")
            axis.annotate(walk_name(problem, i, side), xy=(corner[k], corner[j]), textcoords="offset points",
                          color=colour, **place, **label_style)
    for (index, side), n in setters.items():
        if names[n] != own(index, side):
            axis.annotate(f"{names[n]}:\n{side} end of row {problem.rows[index]}",
                          xy=(points[n, k], points[n, j]), xytext=(28, -4), textcoords="offset points", ha="left",
                          va="top", color="black", **label_style)
    view_k = (low_k - 0.12 * span_k, high_k + 0.85 * span_k)
    view_j = (low_j - 0.40 * span_j, high_j + 0.50 * span_j)
    allowed_drawn = False
    for value in (problem.low[k], problem.high[k]):
        if view_k[0] <= value <= view_k[1]:
            axis.axvline(value, color="black", lw=CURVE_PT, ls=(0, (1, 1.5)), zorder=1)
            allowed_drawn = True
    for value in (problem.low[j], problem.high[j]):
        if view_j[0] <= value <= view_j[1]:
            axis.axhline(value, color="black", lw=CURVE_PT, ls=(0, (1, 1.5)), zorder=1)
            allowed_drawn = True
    axis.set_xlim(*view_k)
    axis.set_ylim(*view_j)
    assert ((points[:, k] >= view_k[0]) & (points[:, k] <= view_k[1])).all()
    assert ((points[:, j] >= view_j[0]) & (points[:, j] <= view_j[1])).all()
    axis.set_xlabel(axis_name(problem, k))
    axis.set_ylabel(axis_name(problem, j))
    handles = [plt.Line2D([], [], color=START, lw=0, marker="o", ms=12, label="start point (step 8.1)"),
               plt.Line2D([], [], color=COLOURS["grey_points"], lw=0, marker="o", ms=9, mec="black",
                          label=f"corners of the other {len(others)} walks"),
               plt.Line2D([], [], color="black", lw=0, marker="o", ms=20, mfc="none", mew=2.5,
                          label="point that sets a side of the rectangle"),
               matplotlib.patches.Patch(fill=False, edgecolor="black", lw=CURVE_PT, ls="--",
                                        label=f"verified ranges of rows {problem.rows[k]} and {problem.rows[j]}")]
    if allowed_drawn:
        handles.append(plt.Line2D([], [], color="black", lw=CURVE_PT, ls=(0, (1, 1.5)), label="allowed limit"))
    fig.legend(handles=handles, loc="upper left", ncol=1, frameon=False, fontsize=14, bbox_to_anchor=(0.02, 1.0))
    fig.tight_layout(rect=(0, 0, 1, 0.70))
    for problem_found in check_figure(fig, min_text_pt=14):
        print("projection:", problem_found)
    save(fig, HERE / f"walk_projection_rows_{problem.rows[k]}_{problem.rows[j]}")
    plt.close(fig)
    at_high_k = int((np.abs(points[1:, k] - problem.high[k]) <= 1e-9).sum())
    return {"walks": len(walks), "corners_that_fit": len(points) - 1,
            f"row_{problem.rows[k]}_range": (float(low_k), float(high_k)),
            f"row_{problem.rows[j]}_range": (float(low_j), float(high_j)),
            f"row_{problem.rows[k]}_allowed": (float(problem.low[k]), float(problem.high[k])),
            f"row_{problem.rows[j]}_allowed": (float(problem.low[j]), float(problem.high[j])),
            "sides_set_by": {f"row {problem.rows[i]} {s}": names[n] for (i, s), n in setters.items()},
            f"corners_at_allowed_high_of_row_{problem.rows[k]}": at_high_k}


def draw_three_planes(problem, start, axes_rows):
    """Draw figure 5: all walks and the known points of F on three parameters, as a corner plot of their three
    planes, and return the numbers of its caption.

    F cannot be drawn as a solid. It has 17 dimensions, and a linear model at the start point misses the real corners
    by up to 0.6 u. So the figure shows only points from direct simulation. Each tested point of a walk where all
    measurements of the group fit is a point of F (small green points); together they show where F is known to be.
    The corners of the walks of the three parameters are coloured triangles (down: low walk, up: high walk). The
    corners of the other walks are grey points. The dashed rectangle in each plane gives the verified ranges of its
    two parameters; a dotted line is an allowed limit inside the view."""
    rows = list(problem.rows)
    index = [rows.index(r) for r in axes_rows]
    colours = [CORNER, COLOURS["purple"], COLOURS["orange"]]
    known, corners, grey, own = [start], [start], [], []
    for i in range(len(rows)):
        for side in ("low", "high"):
            walk = np.load(walk_file(problem, i, side))
            points, misses = tested_points(walk)
            known.extend(points[np.nanmax(np.abs(misses) / problem.u, axis=1) <= 1])
            if np.nanmax(np.abs(walk["corner_miss"]) / problem.u) <= 1:
                corners.append(walk["corner"])
                if i in index:
                    own.append((index.index(i), side, walk["corner"]))
                else:
                    grey.append(walk["corner"])
    known, corners, grey = np.array(known), np.array(corners), np.array(grey)
    low, high = corners.min(axis=0), corners.max(axis=0)
    span = high - low
    view = {i: (low[i] - 0.12 * span[i], high[i] + 0.12 * span[i]) for i in index}
    fig, grid = plt.subplots(2, 2, figsize=(180 * MM, 180 * MM), gridspec_kw=dict(hspace=0.08, wspace=0.08))
    pairs = {(0, 0): (index[0], index[1]), (1, 0): (index[0], index[2]), (1, 1): (index[1], index[2])}
    for (r, c), (x, y) in pairs.items():
        axis = grid[r, c]
        axis.scatter(known[:, x], known[:, y], s=14, color=FITS, alpha=0.45, lw=0, rasterized=True, zorder=2)
        axis.scatter(grey[:, x], grey[:, y], s=55, color=COLOURS["grey_points"], edgecolor="black", lw=1.0, zorder=3)
        for which, side, corner in own:
            axis.scatter(corner[x], corner[y], marker="v" if side == "low" else "^", s=260, color=colours[which],
                         edgecolor="black", lw=1.5, zorder=5)
        axis.scatter(start[x], start[y], s=150, color=START, edgecolor="white", lw=1.0, zorder=6)
        axis.add_patch(matplotlib.patches.Rectangle((low[x], low[y]), span[x], span[y], fill=False,
                                                    edgecolor="black", lw=CURVE_PT * 0.8, ls="--", zorder=4))
        for value in (problem.low[x], problem.high[x]):
            if view[x][0] <= value <= view[x][1]:
                axis.axvline(value, color="black", lw=2.5, ls=(0, (1, 1.5)), zorder=1)
        for value in (problem.low[y], problem.high[y]):
            if view[y][0] <= value <= view[y][1]:
                axis.axhline(value, color="black", lw=2.5, ls=(0, (1, 1.5)), zorder=1)
        axis.set_xlim(*view[x])
        axis.set_ylim(*view[y])
        axis.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(3))
        axis.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(3))
        if r == 1:
            axis.set_xlabel(f"row {rows[x]}: ln k")
        else:
            axis.tick_params(labelbottom=False)
        if c == 0:
            axis.set_ylabel(f"row {rows[y]}: ln k")
        else:
            axis.tick_params(labelleft=False)
    for i in index:
        assert ((known[:, i] >= view[i][0]) & (known[:, i] <= view[i][1])).all()
    grid[0, 1].axis("off")
    handles = [plt.Line2D([], [], color=START, lw=0, marker="o", ms=12, label="start point"),
               plt.Line2D([], [], color=FITS, lw=0, marker="o", ms=8, alpha=0.7,
                          label=f"tested points that fit\n(known points of F, {len(known) - 1})")]
    handles += [plt.Line2D([], [], color=colours[w], lw=0, marker="^", ms=15, mec="black",
                           label=f"corners of row {axes_rows[w]}") for w in range(3)]
    handles += [plt.Line2D([], [], color="black", lw=0, marker="v", ms=15, mfc="white", label="low walk"),
                plt.Line2D([], [], color="black", lw=0, marker="^", ms=15, mfc="white", label="high walk"),
                plt.Line2D([], [], color=COLOURS["grey_points"], lw=0, marker="o", ms=9, mec="black",
                           label=f"corners of the other {len(grey)} walks"),
                matplotlib.patches.Patch(fill=False, edgecolor="black", lw=CURVE_PT * 0.8, ls="--",
                                         label="verified ranges"),
                plt.Line2D([], [], color="black", lw=2.5, ls=(0, (1, 1.5)), label="allowed limit")]
    grid[0, 1].legend(handles=handles, loc="center left", frameon=False, fontsize=14, handletextpad=0.5,
                      bbox_to_anchor=(0.02, 0.5))
    fig.subplots_adjust(left=0.15, right=0.98, bottom=0.10, top=0.98)
    for problem_found in check_figure(fig, min_text_pt=14):
        print("three planes:", problem_found)
    save(fig, HERE / ("walk_planes_rows_" + "_".join(str(r) for r in axes_rows)))
    plt.close(fig)
    return {"known_points_of_F": len(known) - 1,
            "verified": {int(rows[i]): (round(float(low[i]), 4), round(float(high[i]), 4)) for i in index}}


def draw_walks_3d(problem, start, axes_rows, elevation=25, azimuth=35, out=None):
    """Draw figure 6: the shadow of F on three parameters as a solid, and return the numbers of its caption.

    The solid is the convex hull of the known points of F (the start point, the tested points of all walks where the
    group fits, and the corners), on the three parameters. The hull of the points on three parameters is the shadow
    of their hull in all parameters. It is the shadow of F only where F has no dents between the known points.
    checks/check_feasible_set_convex.py found shallow dents: 21 of 30 midpoints of corner pairs and 6 of 30 midpoints
    of random pairs do not fit, with a largest |miss| / u of at most 1.06. So parts of the solid are just outside F. Each face of the solid is shaded by its angle to a
    light from the upper left, to show the shape. The corners of the walks of the three parameters are coloured
    triangles (down: low walk, up: high walk); the dashed box gives the verified ranges."""
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    from scipy.spatial import ConvexHull
    rows = list(problem.rows)
    a, b, c = (rows.index(r) for r in axes_rows)
    colours = [CORNER, COLOURS["purple"], COLOURS["orange"]]
    known, corners, own = [start], [start], []
    for i in range(len(rows)):
        for side in ("low", "high"):
            walk = np.load(walk_file(problem, i, side))
            points, misses = tested_points(walk)
            known.extend(points[np.nanmax(np.abs(misses) / problem.u, axis=1) <= 1])
            if np.nanmax(np.abs(walk["corner_miss"]) / problem.u) <= 1:
                known.append(walk["corner"])
                corners.append(walk["corner"])
                if i in (a, b, c):
                    own.append(((a, b, c).index(i), side, walk["corner"]))
    known, corners = np.unique(np.array(known), axis=0), np.array(corners)
    low, high = corners.min(axis=0), corners.max(axis=0)
    span = high - low
    view = {i: (low[i] - 0.10 * span[i], high[i] + 0.10 * span[i]) for i in (a, b, c)}
    # the hull in units of the view, so that the shading does not depend on the units of the axes
    scaled = np.column_stack([(known[:, i] - view[i][0]) / (view[i][1] - view[i][0]) for i in (a, b, c)])
    hull = ConvexHull(scaled)
    fig = plt.figure(figsize=(180 * MM, 175 * MM))
    axis = fig.add_axes((-0.02, 0.0, 0.96, 0.86), projection="3d")
    axis.computed_zorder = False
    original = known[:, [a, b, c]]
    light = np.array([-0.5, -0.4, 0.75]) / np.linalg.norm([-0.5, -0.4, 0.75])
    triangles, shades = [], []
    for simplex, equation in zip(hull.simplices, hull.equations):
        triangles.append(original[simplex])
        brightness = 0.55 + 0.45 * max(float(equation[:3] @ light), 0.0)
        shades.append(matplotlib.colors.to_rgba(FITS) * np.array([brightness, brightness, brightness, 1]))
    solid = Poly3DCollection(triangles, facecolors=[(*s[:3], 0.55) for s in shades], edgecolor=(0, 0, 0, 0.12),
                             lw=0.4)
    axis.add_collection3d(solid)
    for fixed in ((0, low[b], low[c]), (0, low[b], high[c]), (0, high[b], low[c]), (0, high[b], high[c])):
        axis.plot([low[a], high[a]], [fixed[1]] * 2, [fixed[2]] * 2, color="black", lw=2.5, ls="--")
    for x in (low[a], high[a]):
        for z in (low[c], high[c]):
            axis.plot([x, x], [low[b], high[b]], [z, z], color="black", lw=2.5, ls="--")
        for y in (low[b], high[b]):
            axis.plot([x, x], [y, y], [low[c], high[c]], color="black", lw=2.5, ls="--")
    for which, side, corner in own:
        axis.scatter(corner[a], corner[b], corner[c], marker="v" if side == "low" else "^", s=300,
                     color=colours[which], edgecolor="black", lw=1.5, depthshade=False)
    axis.scatter(start[a], start[b], start[c], s=170, color=START, edgecolor="white", lw=1.0, depthshade=False)
    axis.set_xlim(*view[a])
    axis.set_ylim(*view[b])
    axis.set_zlim(*view[c])
    for setter, i in ((axis.set_xlabel, a), (axis.set_ylabel, b), (axis.set_zlabel, c)):
        setter(f"row {rows[i]}: ln k", labelpad=24)
    for along in (axis.xaxis, axis.yaxis, axis.zaxis):
        along.set_major_locator(matplotlib.ticker.MaxNLocator(3))
        along.pane.fill = False
        along.pane.set_edgecolor("black")
        along.pane.set_linewidth(1.5)
        along._axinfo["grid"]["linewidth"] = 0
    axis.tick_params(labelsize=15, pad=8)
    axis.view_init(elev=elevation, azim=azimuth)
    axis.set_box_aspect((1, 1, 0.9), zoom=0.86)
    handles = [matplotlib.patches.Patch(facecolor=matplotlib.colors.to_rgba(FITS, 0.55), edgecolor="black",
                                        label=f"hull of the known points of F ({len(known)})"),
               plt.Line2D([], [], color="black", lw=2.5, ls="--", label="verified ranges"),
               plt.Line2D([], [], color=START, lw=0, marker="o", ms=12, label="start point")]
    handles += [plt.Line2D([], [], color=colours[w], lw=0, marker="^", ms=15, mec="black",
                           label=f"corners of row {axes_rows[w]}") for w in range(3)]
    handles += [plt.Line2D([], [], color="black", lw=0, marker="v", ms=15, mfc="white", label="low walk  "),
                plt.Line2D([], [], color="black", lw=0, marker="^", ms=15, mfc="white", label="high walk")]
    fig.legend(handles=handles, loc="upper left", ncol=2, frameon=False, fontsize=14, bbox_to_anchor=(0.01, 1.0),
               columnspacing=1.2, handletextpad=0.4)
    save(fig, out or HERE / ("walk_3d_rows_" + "_".join(str(r) for r in axes_rows)))
    plt.close(fig)
    return {"known_points_of_F": len(known), "hull_vertices": len(hull.vertices)}


def main():
    use_prosper_style()
    problem, start = walk_to_corners.group_problem(MECHANISM, NEW_WALK)
    k, side = (int(sys.argv[1]), sys.argv[2]) if len(sys.argv) > 2 else (0, "low")
    print(f"{draw_overview(problem, start)} of {2 * len(problem.rows)} walks have ended")
    print(draw_one_path(problem, start, k, side))
    print(draw_corner_shape(problem, start, k, side))
    rows = list(problem.rows)
    print(draw_projection(problem, start, rows.index(0), rows.index(12)))
    print(draw_three_planes(problem, start, (0, 12, 35)))
    print(draw_walks_3d(problem, start, (0, 12, 35)))


if __name__ == "__main__":
    main()
