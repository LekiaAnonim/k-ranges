"""This script works the whole k_ranges workflow on a small example, and writes the content of the
hand-worked deck (build_hand_example.js reads it).

The example: two parameters (a = the change of ln k0(Ar) of H + O2 + M and b = the change of ln k of
H + O2 <=> O + OH, both at the 1000 K anchor), three measurements (A, B, C), and the three mechanisms. All other
parameters stay at their published values. Every number comes from the result files of steps 1 to 7 or from a direct
simulation with simulate.py. Each slide gives the question of the step, the solution with every formula and its
numbers, the tables, and for each figure the numbers that it draws.
The steps use the code of the workflow where the code is short (start_point.largest_group, middle_of_group,
group_extents, ridge_region; surrogate.hit_and_run, fit, evaluate). In the example, the linear model uses the step-7
sensitivities at the published point in every step; the full workflow computes new sensitivities at each point.
This script writes deck/hand_example/deck.json, deck/hand_example/simulations.json (the direct simulations, kept so a
new run does not simulate again) and the figures fig_*.png.
usage: python hand_example_numbers.py   (from k_ranges/deck)
"""
import itertools
import json
import math
import re
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch
import pandas as pd
from scipy.optimize import linprog, minimize
from scipy.stats import ks_2samp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(Path.home() / ".claude/skills/prosper-plots/assets"))
import box_samples                                   # noqa: E402
from checks import check_surrogate                   # noqa: E402
from minimal import core  # noqa: E402
from minimal import fit_test  # noqa: E402
from minimal import parameter_space as space  # noqa: E402
from standard import region  # noqa: E402
from minimal import sensitivities as sens  # noqa: E402
from minimal import simulate  # noqa: E402
from standard import start_point  # noqa: E402
from standard import surrogate  # noqa: E402
from prosper_style import COLOURS, MM, OUTLINE_PT, ANNOT_PT, save, use_prosper_style   # noqa: E402

OUT = HERE / "hand_example"
ROWS = {"a": 25, "b": 35}                            # parameters.csv: ln k0(Ar) of H + O2 + M, ln k of H + O2 <=> O + OH
MEASUREMENTS = {"A": 262, "B": 542, "C": 214}        # rows of results/measurements.csv
LABELS = list(MEASUREMENTS)
NAMES = list(core.MECHANISMS)
SHORT = {"Burke H2": "Burke", "Glarborg 2018": "Glarborg", "GRI-Mech 3.0": "GRI"}
DETAIL = "Burke H2"                                  # the mechanism that each worked solution uses
CONFLICT = "GRI-Mech 3.0"                            # the mechanism whose group leaves a measurement out
EXAMPLE_ANCHOR_CHANGE = [0.3, 0.0, 0.0]              # the change of ln k at the three anchors in the step-4 example
COLOUR = {"A": COLOURS["vermilion"], "B": COLOURS["blue"], "C": COLOURS["green"],
          "Burke H2": COLOURS["black"], "Glarborg 2018": COLOURS["purple"], "GRI-Mech 3.0": COLOURS["orange"]}
STYLE = {"Burke H2": "-", "Glarborg 2018": "--", "GRI-Mech 3.0": ":"}
MARKER = {"Burke H2": "o", "Glarborg 2018": "s", "GRI-Mech 3.0": "^"}
FIGURE_SIZE = (160 * MM, 128 * MM)
WIDE_FIGURE_SIZE = (250 * MM, 120 * MM)                # two panels: the whole box and a zoom
STRIP_ZOOM = 0.12                                    # half-width of the zoom on a strip (in a and b)
TINY = 1e-9
GRID_POINTS = 21                                     # direct simulations along each side of the box
GRID_WORKERS = 2
LINE_POINTS = 25                                     # direct simulations along the line b = 0
ROUNDS_PER_SLIDE = 10                                # rows of a table of rounds on one slide
LINE_VIEW = 10                                       # miss/u shown from -10 to 25 in the line figure
BOX_MARGIN = 0.12                                    # the figures show a little more than the box, so its frame is seen
RANDOM_POINTS_2D = 200                               # random points of the box in the two-parameter example
RANDOM_SEED = 7
SECONDS_PER_YEAR = 365.25 * 86400
RANDOM_POINTS_REAL = box_samples.POINTS               # random points of each mechanism in the real data
LINEAR_SAMPLES = 1_000_000                           # random points of the box scored by the linear model (real data)
LINEAR_CHUNK = 50_000
TEST_DIR = core.HERE / "results" / "start_point_test"
COUNT_GREYS = ["white", "#DDDDDD", "#999999"]        # grid cells where 0, 1 or 2 measurements fit; 3 is marked in blue
SIGNIFICANCE = 0.05                                  # p below this: the parameter decides the fit (Kolmogorov-Smirnov)
MIN_SPLIT = 5                                        # a measurement is tested when it fits and misses at this many points
EXAMPLE_ROWS = 6                                     # rows of an example table that fit on a slide with its figure
SHOWN_POINTS = 8                                     # rows of the small piece of the real data
SHOWN_SHARE = (0.2, 0.8)                             # columns: measurements that fit at this share of the points
REQUIRED_SHOWN = 5                                   # columns of the fixed combination in the small piece
WALK_VIEW = ((-0.76, -0.64), (0.08, 0.1))             # the part of the box that the walk panels show
DIRECTION_LENGTH = 0.1                               # length of an arrow that shows only a direction (in a, b)
LABEL_ROOM = 0.30                                    # share of the figure side that a label beside an arrow needs
BOX_PAD = 0.03                                       # the view of a round figure ends this far outside the box
ROUND_MARGIN = 0.17                                  # space around the point and its step in a round figure
ROUND_SMALLEST = 0.45                                # the smallest side of a round figure (in a, b)
DIRECTION_SHARE = 0.16                               # length of a direction arrow, as a share of the figure side
WALK_ZOOM = 0.075                                     # half-width of the zoom on the last round of the walk
SAME_SPOT = 1e-3                                     # a try this close to the current point is "the same spot"
READOUTS = (1, 50, 100, 200)                         # list lengths marked on the curve of points that fit a list
OFTEN = 0.10                                         # "fits often": at this share of the random points or more
SURFACE_VIEW = (24, -125)                            # elevation and azimuth of the 3-D views of the miss of A
SURFACE_GREY = "#DDDDDD"                             # faces of a miss surface where the measurement does not fit
SURFACE_ZOOM = 0.3                                   # half-width of the 3-D zoom on the published point (in a, b)
RANGE_PAD = 1.6                                      # the delay axis shows this factor beyond the bands and delays
RANGE_PAD_Y = 0.12                                   # the parameter axes show this share of the range beyond its ends
CUT_DISTANCES = np.linspace(-0.05, 0.25, 13)         # distances along the downhill direction of A (direct cut)
PLANE_POINTS = 120                                   # points along each side for drawing the flat plane (a formula)


def fmt(x, digits=3):
    """Return x with a real minus sign."""
    text = f"{x:.{digits}f}"
    return text.replace("-", "−")


def power_of_ten(x):
    """Return x as 'm × 10^e' with one decimal of m and a superscript e: 6.8 × 10¹⁹."""
    x = float(x)
    exponent = int(np.floor(np.log10(x)))
    superscript = str(exponent).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"{x / 10 ** exponent:.1f} × 10{superscript}"


def signed(x, digits=3):
    """Return x with an explicit sign (+ or −)."""
    return ("+" if x >= 0 else "−") + f"{abs(x):.{digits}f}"


def miss_u(x, digits=2):
    """Return a miss in units of u with a sign. When the rounded value would show 1 (the edge of the band) and the
    miss is not exactly 1, more digits are given, so the reader sees if the measurement is just inside or just outside
    its band (+0.9997 fits, +1.00001 does not)."""
    while digits < 7 and round(abs(x), digits) == 1 and abs(x) != 1:
        digits += 1
    return signed(x, digits)


def term(coefficient, variable, digits=3, first=False):
    """Return 'coefficient variable' as a term of a sum: '9.566 a', '− 9.119 b'."""
    if first:
        return f"{fmt(coefficient, digits)} {variable}"
    return f"{'−' if coefficient < 0 else '+'} {abs(coefficient):.{digits}f} {variable}"


def cramer(row1, row2):
    """Solve [row1; row2] (each [p, q, r] for p a + q b = r) by Cramer's rule. Return (a, b) and the text."""
    (p1, q1, r1), (p2, q2, r2) = row1, row2
    det = p1 * q2 - p2 * q1
    a, b = (r1 * q2 - r2 * q1) / det, (p1 * r2 - p2 * r1) / det
    text = (f"det = {fmt(p1)}×{fmt(q2)} − {fmt(p2)}×{fmt(q1)} = {fmt(det, 4)};  "
            f"a = ({fmt(r1)}×{fmt(q2)} − {fmt(r2)}×{fmt(q1)}) / det = {fmt(a, 4)};  "
            f"b = ({fmt(p1)}×{fmt(r2)} − {fmt(p2)}×{fmt(r1)}) / det = {fmt(b, 4)}")
    return np.array([a, b]), text


class Simulations:
    """Direct simulations of A, B and C, kept in simulations.json by mechanism and point."""

    def __init__(self, parameters, measurements):
        self.parameters, self.measurements = parameters, measurements
        self.path = OUT / "simulations.json"
        self.saved = json.loads(self.path.read_text()) if self.path.exists() else {}
        self.models = {}

    def ln_tau(self, name, step):
        """Return ln tau of A, B and C at a step (a, b) from the published point of a mechanism."""
        key = f"{name}|{step[0]:.12f}|{step[1]:.12f}"
        if key not in self.saved:
            if name not in self.models:
                self.models[name] = simulate.Mechanism(name, self.parameters)
            model = self.models[name]
            point = self.parameters.loc[self.parameters[name].notna(), name].copy()
            point[ROWS["a"]] += step[0]
            point[ROWS["b"]] += step[1]
            model.set_point(point)
            self.saved[key] = [float(np.log(model.ignition_delay(self.measurements.loc[i])[0]))
                               for i in MEASUREMENTS.values()]
            self.path.write_text(json.dumps(self.saved))
        return np.array(self.saved[key])


def grid_ln_tau(name, steps):
    """Return ln tau of A, B and C at each step (a, b) from the published point of a mechanism (one process)."""
    parameters = pd.read_csv(space.OUT / "parameters.csv")
    measurements = pd.read_csv(core.MEASUREMENTS)
    model = simulate.Mechanism(name, parameters)
    published = parameters.loc[parameters[name].notna(), name]
    found = []
    for step in steps:
        point = published.copy()
        point[ROWS["a"]] += step[0]
        point[ROWS["b"]] += step[1]
        model.set_point(point)
        found.append([float(np.log(model.ignition_delay(measurements.loc[i])[0])) for i in MEASUREMENTS.values()])
    return found


def direct_grid(name, low, high):
    """Return the axes a, b and ln tau (a, b, measurement) of direct simulations on a grid over the box of a
    mechanism. The grid is kept in hand_example/grid_<mechanism>.npz, so a new run does not simulate again."""
    path = OUT / f"grid_{core.core_file(name).stem}.npz"
    a, b = np.linspace(low[0], high[0], GRID_POINTS), np.linspace(low[1], high[1], GRID_POINTS)
    if path.exists():
        saved = np.load(path)
        if np.allclose(saved["a"], a) and np.allclose(saved["b"], b):
            return a, b, saved["ln_tau"]
    steps = [(x, y) for x in a for y in b]
    chunks = [steps[k::GRID_WORKERS * 4] for k in range(GRID_WORKERS * 4)]
    with ProcessPoolExecutor(max_workers=GRID_WORKERS) as pool:
        parts = list(pool.map(grid_ln_tau, [name] * len(chunks), chunks))
    ln_tau = np.empty((len(steps), len(MEASUREMENTS)))
    for k, part in enumerate(parts):
        ln_tau[k::GRID_WORKERS * 4] = part
    ln_tau = ln_tau.reshape(len(a), len(b), len(MEASUREMENTS))
    np.savez(path, a=a, b=b, ln_tau=ln_tau)
    return a, b, ln_tau


def shrinking_fraction(name):
    """Return the fraction of LINEAR_SAMPLES uniform random points of the allowed box (step-8a laptop test) that fit the
    first k members of the group of a mechanism at once, for k = 0, 1, 2, ... The members come in the order that keeps
    the most points at each k. The linear model at the step-8a start point scores the points. The list ends at the
    first k where no point is left, or at the size of the group."""
    stem = core.core_file(name).stem
    group = pd.read_csv(TEST_DIR / "group.csv")
    start = pd.read_csv(TEST_DIR / "start_point.csv")
    start = start[start.mechanism == name]
    S = np.load(TEST_DIR / f"sensitivities_{stem}.npz")["start_S"]
    members = group[f"in_group {name}"].to_numpy()
    miss, S, u = group[f"miss {name}"].to_numpy()[members], S[members], group.uncertainty_2sigma.to_numpy()[members]
    low, high = (start.allowed_low - start.start).to_numpy(), (start.allowed_high - start.start).to_numpy()
    rng = np.random.default_rng(RANDOM_SEED)
    fit = np.empty((LINEAR_SAMPLES, len(u)), dtype=bool)
    for k in range(0, LINEAR_SAMPLES, LINEAR_CHUNK):
        step = low + (high - low) * rng.random((min(LINEAR_CHUNK, LINEAR_SAMPLES - k), len(low)))
        fit[k:k + len(step)] = np.abs(miss + step @ S.T) <= u
    alive, remaining, fractions = np.arange(LINEAR_SAMPLES), list(range(len(u))), [1.0]
    while remaining and len(alive):
        counts = np.zeros(len(remaining), dtype=np.int64)
        for k in range(0, len(alive), LINEAR_CHUNK):
            counts += fit[alive[k:k + LINEAR_CHUNK]][:, remaining].sum(axis=0)
        best = remaining.pop(int(np.argmax(counts)))
        alive = alive[fit[alive, best]]
        fractions.append(len(alive) / LINEAR_SAMPLES)
    return np.array(fractions), int(members.sum())


def pull(miss, S_row, u_i):
    """Return the shortest move (a, b) that brings a measurement to the nearest edge of its strip, predicted with its
    sensitivities S_row: along +S_row when the miss is negative (the delay must get longer), along −S_row when it is
    positive. Zero when the measurement fits."""
    if abs(miss) <= u_i:
        return np.zeros(2)
    return -np.sign(miss) * (abs(miss) - u_i) * S_row / (S_row @ S_row)


def polygon_of(halfplanes, low, high):
    """Return the corners of {x: G x <= h} inside the box [low, high] (2-D), by cutting the box with each half-plane."""
    corners = [np.array(p) for p in ((low[0], low[1]), (high[0], low[1]), (high[0], high[1]), (low[0], high[1]))]
    for g, h in halfplanes:
        kept = []
        for k in range(len(corners)):
            p, q = corners[k], corners[(k + 1) % len(corners)]
            fp, fq = g @ p - h, g @ q - h
            if fp <= TINY:
                kept.append(p)
            if fp * fq < 0:
                kept.append(p + (q - p) * fp / (fp - fq))
        corners = kept
        if not corners:
            break
    return np.array(corners)


def strip_halfplanes(miss, S, u, rows):
    """Return the half-planes of |miss_i + S_i . x| <= u_i for the rows."""
    return [(S[i], u[i] - miss[i]) for i in rows] + [(-S[i], u[i] + miss[i]) for i in rows]


def binding_text(miss, S, u, rows, low, high, x, bound_word="allowed value"):
    """Return the two conditions that hold with equality at the corner x, as rows [p, q, r] and their names."""
    found = []
    for i in rows:
        for sign, edge in ((1, "high"), (-1, "low")):
            value = S[i] @ x
            target = (u[i] - miss[i]) if sign == 1 else (-u[i] - miss[i])
            if abs(value - target) < 1e-7:
                found.append(([S[i, 0], S[i, 1], target], f"{LABELS[i]} at its {edge} edge"))
    for k, name in enumerate("ab"):
        for bound, word in ((low[k], "lowest"), (high[k], "highest")):
            if abs(x[k] - bound) < 1e-7:
                row = [1.0, 0.0, bound] if k == 0 else [0.0, 1.0, bound]
                found.append((row, f"{name} at its {word} {bound_word}"))
    return found[:2]


def strips_figure(path, miss, S, u, low, high, shade_rows=None, points=(), polygon=None, zoom=None, extra=None):
    """Draw the strip of each measurement in the plane (a, b), the allowed box, the set that fits the shaded rows,
    and marked points. Return the rows of the 'drawn' table: each edge line and where it meets the box."""
    use_prosper_style()
    fig, ax = plt.subplots(figsize=FIGURE_SIZE)
    lo, hi = (low - BOX_MARGIN * (high - low), high + BOX_MARGIN * (high - low)) if zoom is None else zoom
    a = np.linspace(lo[0] - 1, hi[0] + 1, 800)
    drawn = []
    for i, label in enumerate(LABELS):
        for edge, style in ((-1, "-"), (1, "-")):
            target = edge * u[i] - miss[i]
            ax.plot(a, (target - S[i, 0] * a) / S[i, 1], color=COLOUR[label], lw=OUTLINE_PT, ls=style,
                    label=label if edge == -1 else None)
            b_at = [(target - S[i, 0] * x) / S[i, 1] for x in (low[0], high[0])]
            drawn.append([f"{label} {'low' if edge < 0 else 'high'} edge",
                          f"{term(S[i, 0], 'a', first=True)} {term(S[i, 1], 'b')} = {fmt(target)}",
                          f"({fmt(low[0])}, {fmt(b_at[0])}) and ({fmt(high[0])}, {fmt(b_at[1])})"])
    if shade_rows is not None:
        corners = polygon_of(strip_halfplanes(miss, S, u, shade_rows), low, high) if polygon is None else polygon
        if len(corners):
            ax.fill(corners[:, 0], corners[:, 1], color=COLOURS["black"], alpha=0.35, lw=0)
    ax.plot([low[0], high[0], high[0], low[0], low[0]], [low[1], low[1], high[1], high[1], low[1]],
            color=COLOURS["black"], lw=OUTLINE_PT + 2)
    drawn.append(["allowed box", f"{fmt(low[0])} ≤ a ≤ {fmt(high[0])};  {fmt(low[1])} ≤ b ≤ {fmt(high[1])}", "black frame"])
    for x, marker, text in points:
        ax.plot(*x, marker, color=COLOURS["black"], ms=14, mew=3, mfc="white" if marker == "o" else None, zorder=5)
        drawn.append([text, f"a = {fmt(x[0], 4)}, b = {fmt(x[1], 4)}", "marker " + ("circle" if marker == "o" else "cross")])
    if extra is not None:
        extra(ax, drawn)
    ax.set_xlim(lo[0], hi[0])
    ax.set_ylim(lo[1], hi[1])
    ax.set_xlabel("a = change of ln k0(Ar)")
    ax.set_ylabel("b = change of ln k")
    ax.legend(loc="best", frameon=True, framealpha=1.0, edgecolor="white")
    save(fig, str(path.with_suffix("")))
    plt.close(fig)
    return drawn


def halfplanes_about(point, misses, S, u, rows, factor=1.0):
    """Return the half-planes of |misses_i + S_i . (x - point)| <= factor u_i in absolute (a, b) for the rows: the
    linear model made at point."""
    return ([(S[i], factor * u[i] - misses[i] + S[i] @ point) for i in rows]
            + [(-S[i], factor * u[i] + misses[i] - S[i] @ point) for i in rows])


def relaxed_program(miss, S, u, low, high, radius, fixed):
    """Solve the program of start_point.largest_group with each switch y_i free between 0 and 1 (the relaxation), except
    the switches in fixed (index -> 0 or 1). Return (objective, y, step, e), or None when no step satisfies it."""
    count, n = S.shape
    step_low, step_high = np.maximum(low, -radius), np.minimum(high, radius)
    big = np.abs(miss) + np.abs(S) @ np.maximum(np.abs(step_low), np.abs(step_high))
    weight = 1.0 / (1.0 + np.sum(big / u))
    zeros = np.zeros((count, count))
    a_ub = np.vstack([np.hstack([S, zeros, -np.diag(u)]), np.hstack([-S, zeros, -np.diag(u)]),
                      np.hstack([np.zeros((count, n)), np.diag(big), np.diag(u)])])
    b_ub = np.concatenate([u - miss, u + miss, big])
    bounds = (list(zip(step_low, step_high)) + [(fixed.get(i, 0), fixed.get(i, 1)) for i in range(count)]
              + [(0, None)] * count)
    result = linprog(np.r_[np.zeros(n), -np.ones(count), weight * np.ones(count)], A_ub=a_ub, b_ub=b_ub,
                     bounds=bounds, method="highs")
    if not result.success:
        return None
    return -result.fun, result.x[n:n + count], result.x[:n], result.x[n + count:]


def branch_and_bound(miss, S, u, low, high, radius):
    """Return the nodes of a plain branch and bound on the switches: solve the relaxation; if a switch is between 0 and
    1, make two branches (that switch 1, then 0); drop a branch whose relaxation cannot beat the best whole answer."""
    nodes, best = [], [-np.inf]

    def visit(fixed, parent, depth):
        node = {"id": len(nodes), "parent": parent, "fixed": dict(fixed), "depth": depth}
        nodes.append(node)
        found = relaxed_program(miss, S, u, low, high, radius, fixed)
        if found is None:
            node["status"] = "no point fits these switches"
            return
        node.update(zip(("bound", "y", "step", "e"), found))
        if node["bound"] <= best[0] + 1e-9:
            node["status"] = f"bound ≤ best {best[0]:.3f}: dropped"
            return
        fraction = np.abs(node["y"] - np.round(node["y"]))
        if fraction.max() < 1e-7:
            best[0] = node["bound"]
            node["status"] = "all switches 0 or 1: new best"
            return
        i = int(np.argmax(fraction))
        node["status"] = f"y_{LABELS[i]} = {node['y'][i]:.3f}: split on y_{LABELS[i]}"
        for value in (1, 0):
            visit({**fixed, i: value}, node["id"], depth + 1)

    visit({}, None, 0)
    return nodes


def tree_figure(path, nodes):
    """Draw the branch-and-bound tree: one box per node with its fixed switches, its bound and what happened."""
    use_prosper_style()
    fig, ax = plt.subplots(figsize=(250 * MM, 128 * MM))
    x, leaves = {}, [0]

    def position(node_id):
        children = [n["id"] for n in nodes if n["parent"] == node_id]
        if children:
            x[node_id] = float(np.mean([position(c) for c in children]))
        else:
            x[node_id], leaves[0] = leaves[0], leaves[0] + 1
        return x[node_id]

    position(0)
    depth = max(n["depth"] for n in nodes)
    for n in nodes:
        if n["parent"] is not None:
            p = nodes[n["parent"]]
            ax.plot([x[p["id"]], x[n["id"]]], [-p["depth"], -n["depth"]], color=COLOURS["black"], lw=3, zorder=1)
            ax.text((x[p["id"]] + x[n["id"]]) / 2, -(p["depth"] + n["depth"]) / 2,
                    f"y_{LABELS[[k for k in n['fixed'] if k not in p['fixed']][0]]} = "
                    f"{n['fixed'][[k for k in n['fixed'] if k not in p['fixed']][0]]}",
                    ha="center", va="center", fontsize=15, fontweight="bold",
                    bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none"), zorder=3)
    for n in nodes:
        if "bound" in n:
            text = (f"node {n['id'] + 1}\nbound {n['bound']:.3f}\ny = (" + ", ".join(f"{v:.2f}" for v in n["y"]) + ")")
        else:
            text = f"node {n['id'] + 1}\nno point"
        best = "new best" in n["status"]
        colour = COLOURS["black"] if best or "split" in n["status"] else COLOURS["vermilion"]
        ax.text(x[n["id"]], -n["depth"], text, ha="center", va="center", fontsize=14, color=colour,
                fontweight="bold" if best else "normal",
                bbox=dict(boxstyle="round,pad=0.35", fc="white", ec=colour, lw=4 if best else 2.5), zorder=4)
    ax.set_xlim(min(x.values()) - 0.7, max(x.values()) + 0.7)
    ax.set_ylim(-depth - 0.5, 0.5)
    ax.axis("off")
    save(fig, str(path.with_suffix("")))
    plt.close(fig)


def arrow(ax, start, vector, colour, text, offset=(0, 0)):
    """Draw an arrow from start along vector with a bold label at its tip."""
    ax.annotate("", xy=start + vector, xytext=start,
                arrowprops=dict(arrowstyle="-|>", color=colour, lw=4, mutation_scale=28), zorder=6)
    ax.text(*(start + vector + np.array(offset)), text, color=colour, fontsize=ANNOT_PT, fontweight="bold",
            ha="center", va="center", bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none"), zorder=7)


def tag(ax, xy, text, colour=None, fontsize=ANNOT_PT, **options):
    """Write a bold label with a white backing."""
    ax.text(*xy, text, color=colour or COLOURS["black"], fontsize=fontsize, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none"), zorder=7, **options)


def box_frame(ax, low, high, lw=None):
    """Draw the allowed box as a thick black frame."""
    ax.plot([low[0], high[0], high[0], low[0], low[0]], [low[1], low[1], high[1], high[1], low[1]],
            color=COLOURS["black"], lw=lw or OUTLINE_PT + 2, zorder=5)


def surface_axes(fig, position, z_label):
    """Return a 3-D axes for a miss surface: white panes with black edges, no grid, the view from the low corner of a
    and b (where the walk goes)."""
    ax = fig.add_subplot(position, projection="3d")
    for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
        axis.pane.set_facecolor("white")
        axis.pane.set_edgecolor(COLOURS["black"])
        axis.line.set_linewidth(2)
    ax.grid(False)
    ax.set_xlabel("a", labelpad=12)
    ax.set_ylabel("b", labelpad=12)
    ax.set_zlabel(z_label, labelpad=12)
    ax.tick_params(labelsize=13)
    ax.view_init(elev=SURFACE_VIEW[0], azim=SURFACE_VIEW[1])
    return ax


def band_faces(Z, colour):
    """Return the face colours of a miss surface: the colour where the measurement fits (|miss/u| <= 1), light grey
    elsewhere."""
    fits = np.array(matplotlib.colors.to_rgba(colour))
    misses = np.array(matplotlib.colors.to_rgba(SURFACE_GREY))
    return np.where((np.abs(Z) <= 1)[..., None], fits[None, None, :], misses[None, None, :])


def band_outline(ax, low, high):
    """Draw the two levels miss = −u and miss = +u over the box as dashed rectangles."""
    for level in (-1, 1):
        ax.plot([low[0], high[0], high[0], low[0], low[0]], [low[1], low[1], high[1], high[1], low[1]], level,
                color=COLOURS["black"], lw=2, ls="--", zorder=4)


def tag3d(ax, xyz, text, colour=None, fontsize=15, **options):
    """Write a bold label with a white backing at a point of a 3-D axes."""
    ax.text(*xyz, text, color=colour or COLOURS["black"], fontsize=fontsize, fontweight="bold", zorder=10,
            bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.9), **options)


class Deck:
    """The slides: each one a dict with a step, a title, a question, lines, a table, a figure and its drawn table."""

    def __init__(self):
        self.slides = []

    def add(self, step, title, question, lines=(), table=None, figure=None, drawn=None, notes="", full=False):
        """Add a slide. With full=True the figure fills the slide, and the lines and the drawn table follow on a
        second slide."""
        self.slides.append({"step": step, "title": title, "question": question, "lines": list(lines),
                            "table": table, "figure": figure, "drawn": drawn, "notes": notes, "full": full})


STORY = [
    # what we have: the measurements, the box, the misses at the published point
    "The k_ranges workflow", "The steps", "Step 1. The three measurements", "Step 1. The measurement uncertainty",
    "Step 4. The parameters and the allowed box", "Step 4. Ranges and boxes",
    "Step 4. The allowed box of each mechanism",
    "Step 4. The change of ln k(T)", "Steps 5 and 6.", "Steps 4 to 6.",
    # part 1: sample the box (direct simulation only)
    "Part 1.", "Box sampling. 200 random points", "Box sampling. An even grid", "Box sampling. Where does each measurement fit?",
    "Box sampling. Which parameter decides the fit? (two", "Box sampling. Which parameter decides the fit? (real",
    "Box sampling. What the samples report", "Box sampling. Can we read the k range", "Box sampling. A point's own set",
    "Step 8a. What is a group?",
    "Box sampling. Each point fits its own combination", "Box sampling. Which points fit each combination", "Box sampling. Many measurements fit", "Box sampling. What goes wrong",
    # part 2: the walk to the group; each tool when the walk needs it
    "Part 2.", "Step 8a. The miss of A in 3-D: a height", "Step 8a. The miss of A in 3-D: downhill",
    "Step 8a. The miss of A in 3-D: the strip", "Step 8a. The walk, round", "Step 8a. The walk, all rounds",
    "Step 8a. The walk, the miss in each round", "Step 7. Sensitivities", "Step 7. Why a linear model?",
    "Step 7. The miss of A in 3-D",

    "Step 7. One measurement is a strip", "Step 7. The three strips", "Step 8a. The walk, action 3",
    "Step 8a. Where the pairs meet", "Step 8a. The linear model against direct", "Step 8a. The mixed-integer program",
    "Step 8a. The trust radius", "Step 8a. Branch and bound", "Step 8a. The rounds of the search,",
    "Step 8a. Why new S", "Step 8a. The rounds of the search:", "Step 8a. The walk on the real data",
    "Step 8a on the real data", "Step 8a. How small", "Step 8a. Edges, corners",
    # part 3: from the group to the k range
    "Part 3.", "From the group to the k range", "Step 8a. Why a ridge region?", "Step 8a. The ridge, step 1",
    "Step 8a. The ridge, step 2", "Step 8a. The ridge region", "Step 8b. One hit-and-run", "Step 8b. The quadratic",
    "Step 9. One end", "Step 9. The verified", "Step 10.", "Step 11.", "Step 12.",
    # appendix
    "B2BDC and k_ranges", "Why not the B2BDC notebook", "Sources. The parts", "Sources. Kinetics"]


def story_position(slide):
    """Return the place of a slide in the story (STORY). A slide that STORY does not name stops the script, so no
    slide is lost or misplaced without notice."""
    for place, start in enumerate(STORY):
        if slide["title"].startswith(start):
            return place
    raise RuntimeError(f"STORY does not name the slide '{slide['title']}'")


def head(text):
    return {"kind": "head", "text": text}


def say(text, colour=None):
    return {"kind": "text", "text": text, "colour": colour}


def eq(text, colour=None):
    return {"kind": "eq", "text": text, "colour": colour}


def main():
    OUT.mkdir(exist_ok=True)
    measurements = pd.read_csv(core.MEASUREMENTS)
    parameters = pd.read_csv(space.OUT / "parameters.csv")
    runs = Simulations(parameters, measurements)
    rows = list(MEASUREMENTS.values())
    u = measurements.uncertainty_2sigma.to_numpy()[rows]
    sigma = measurements.sigma_relative.to_numpy()[rows]
    tau = measurements.delay_s.to_numpy()[rows]
    deck = Deck()

    # ---- the data of each mechanism ------------------------------------------------------------------------------
    model = {}
    for name in NAMES:
        stem = core.core_file(name).stem
        data = np.load(sens.OUT / f"{stem}.npz")
        position = {row: j for j, row in enumerate(data["parameter_rows"])}
        step6 = pd.read_csv(core.HERE / "results" / "fit_test" / f"{stem}.csv", index_col="row")
        published = parameters.loc[[ROWS["a"], ROWS["b"]], name].to_numpy()
        model[name] = {
            "published": published,
            "tau_sim": step6.simulated_s.to_numpy()[rows],
            "S": data["central"][[position[ROWS["a"]], position[ROWS["b"]]]][:, rows].T,
            "forward": data["forward"][[position[ROWS["a"]], position[ROWS["b"]]]][:, rows].T,
            "backward": data["backward"][[position[ROWS["a"]], position[ROWS["b"]]]][:, rows].T,
            "h": data["steps"][[position[ROWS["a"]], position[ROWS["b"]]]],
            "low": parameters.loc[[ROWS["a"], ROWS["b"]], "allowed_low"].to_numpy() - published,
            "high": parameters.loc[[ROWS["a"], ROWS["b"]], "allowed_high"].to_numpy() - published}
        model[name]["miss"] = np.log(model[name]["tau_sim"] / tau)
    pa, pb = parameters.loc[ROWS["a"]], parameters.loc[ROWS["b"]]
    allowed_low = np.array([pa.allowed_low, pb.allowed_low])
    allowed_high = np.array([pa.allowed_high, pb.allowed_high])
    width = allowed_high - allowed_low

    # ---- 0. title and step map --------------------------------------------------------------------------------------
    deck.add("0", "The k_ranges workflow, step by step",
             "For each reaction: which values of its rate constant let a mechanism fit the measurements?", [
                 say("The example is small enough to follow every number, and it uses the real code and data:"),
                 say("two parameters: a = change of ln k0(Ar) of H + O2 + M, b = change of ln k of H + O2 → O + OH, both "
                     "at 1000 K;"),
                 say("three measurements A, B, C; three mechanisms: Burke H2, Glarborg 2018, GRI-Mech 3.0;"),
                 say("all other parameters stay at their published values."),
                 say("Each step has the same three parts: the question, the solution with every number, and the tables "
                     "and figures with the numbers they show.")])
    step_map = [["1", "measurements.py", "the data and the uncertainty u of each measurement"],
                ["4", "parameter_space.py", "the parameters, the allowed box, the change of ln k(T)"],
                ["5–6", "simulate.py, fit_test.py", "the simulated delay and the miss at the published point"],
                ["7", "sensitivities.py", "S = d ln τ / d parameter, and the active parameters"],
                ["8a", "start_point.py", "the group: the most measurements that fit together; start point; ridge region"],
                ["8b", "surrogate.py", "samples in the ridge region (hit-and-run), one quadratic per measurement"],
                ["9", "verified_ranges.py", "the lowest and highest value that fits the group, checked directly"],
                ["10", "proven_ranges.py", "the outer bound with the surrogate error added"],
                ["11", "combine.py", "the overlap of the mechanisms"],
                ["12", "report.py", "the ranges, the groups, and every measurement outside a group"]]
    deck.add("0", "The steps", "What does each step give?",
             table={"header": ["Step", "Code", "What it gives"], "rows": step_map})

    # ---- 1. the data --------------------------------------------------------------------------------------------------
    table = []
    for k, (label, i) in enumerate(MEASUREMENTS.items()):
        m = measurements.loc[i]
        mixture = ", ".join(f"{s} {v:g}" for s, v in json.loads(m.mixture).items())
        table.append([label, m.source.replace("_", " "), f"{m.temperature_K:.0f}", f"{m.pressure_Pa / 1e5:.2f}",
                      mixture, f"{m.signal_target} {m.signal_type}", f"{tau[k] * 1e3:.3f}", f"{sigma[k]:.2f}"])
    deck.add("1", "Step 1. The three measurements", "What did each experiment measure?",
             [say("Each row is one shock-tube ignition delay from its data file. σ is the relative standard deviation "
                  "of the delay in the file.")],
             table={"header": ["", "Source", "T (K)", "p (bar)", "Mixture (mole fraction)", "Signal", "τ (ms)", "σ"],
                    "rows": table, "colours": LABELS})
    deck.add("1", "Step 1. The measurement uncertainty u", "How far may a simulated delay be from the measured one?",
             [say("A delay fits within two standard deviations: τ_sim / τ_meas ≤ 1 + 2σ. In ln τ this is"),
              eq("u = ln(1 + 2σ)")] +
             [eq(f"{label}:  u = ln(1 + 2 × {sigma[k]:.2f}) = ln({1 + 2 * sigma[k]:.2f}) = {u[k]:.4f}", label)
              for k, label in enumerate(LABELS)] +
             [say("A measurement fits when |miss| ≤ u, with miss = ln τ_sim − ln τ_meas.")])

    # ---- 4. the parameters and the allowed box ------------------------------------------------------------------------
    table = [[name] + [f"{model[name]['published'][k]:.4f}" for k in range(2)] for name in NAMES]
    lines = [say("A parameter is the ln of one rate constant at one anchor temperature, in the direction of its key."),
             say(f"a: {pa.key}, {pa.kind}, {pa.anchor_K:.0f} K ({pa.units});  b: {pb.key}, {pb.kind}, "
                 f"{pb.anchor_K:.0f} K ({pb.units})."),
             head("The allowed range (our rule, and the Nagy 2015 range where it exists):"),
             eq("rule: lowest published − ln 2  to  highest published + ln 2;  allowed = rule ∪ Nagy")]
    for k, (p, name_of) in enumerate(((pa, "a"), (pb, "b"))):
        values = [model[n]["published"][k] for n in NAMES]
        lines.append(eq(f"{name_of}: {fmt(min(values), 4)} − 0.6931 = {fmt(p.rule_low, 4)};  "
                        f"{fmt(max(values), 4)} + 0.6931 = {fmt(p.rule_high, 4)}"))
        if pd.isna(p.nagy_low):
            lines.append(eq(f"   no Nagy range → allowed {fmt(p.allowed_low, 4)} to {fmt(p.allowed_high, 4)}"))
        else:
            lines.append(eq(f"   Nagy {fmt(p.nagy_low, 4)} to {fmt(p.nagy_high, 4)} → allowed "
                            f"min = {fmt(p.allowed_low, 4)}, max = {fmt(p.allowed_high, 4)}"))
    lines.append(say("Below, a and b are changes from each mechanism's own value, so each mechanism has its own box: "
                     "low = allowed low − published, high = allowed high − published."))
    deck.add("4", "Step 4. The parameters and the allowed box", "Which values may a and b take?", lines,
             table={"header": ["Mechanism", "published ln k0(Ar)", "published ln k"], "rows": table})

    # ---- 4. the allowed range of each parameter and the box of each mechanism (no measurements) -----------------------
    use_prosper_style()
    fig, panels = plt.subplots(1, 2, figsize=(300 * MM, 150 * MM))
    box_rows = []
    for j, (ax, p, name_of, y_label) in enumerate(zip(panels, (pa, pb), "ab",
                                                      ("ln k0(Ar) of H + O2 + M", "ln k of H + O2 = O + OH"))):
        values = np.array([model[n]["published"][j] for n in NAMES])
        lowest = [SHORT[n] for n, v in zip(NAMES, values) if np.isclose(v, values.min())]
        highest = [SHORT[n] for n, v in zip(NAMES, values) if np.isclose(v, values.max())]
        span_y = p.allowed_high - p.allowed_low
        ax.axhspan(p.allowed_low, p.allowed_high, color=COLOURS["grey_points"], alpha=0.18, lw=0, zorder=0)
        for edge in (p.allowed_low, p.allowed_high):
            ax.axhline(edge, color=COLOURS["black"], lw=3.5, zorder=2)
        ends = {"high": (p.allowed_high, f"high end {p.allowed_high:.3f}\n= {' = '.join(highest)} + ln 2", "bottom"),
                "low": (p.allowed_low, f"low end {p.allowed_low:.3f}\n= {' = '.join(lowest)} − ln 2", "top")}
        if not pd.isna(p.nagy_low):
            if p.nagy_high > p.rule_high:
                ends["high"] = (p.allowed_high, f"high end {p.allowed_high:.3f} (Nagy 2015)", "bottom")
            if p.nagy_low < p.rule_low:
                ends["low"] = (p.allowed_low, f"low end {p.allowed_low:.3f} (Nagy 2015)", "top")
        for value, text, side in ends.values():
            tag(ax, (-0.65, value + (0.02 if side == "bottom" else -0.02) * span_y), text, va=side, fontsize=14)
        for i, n in enumerate(NAMES):
            value = values[i]
            for end in (p.allowed_low, p.allowed_high):
                ax.annotate("", xy=(i, end), xytext=(i, value), zorder=4,
                            arrowprops=dict(arrowstyle="-|>", color=COLOUR[n], lw=3.5, mutation_scale=24,
                                            shrinkA=0, shrinkB=0))
                ax.text(i + 0.07, (value + end) / 2, signed(end - value, 3), fontsize=15, fontweight="bold",
                        color=COLOUR[n], va="center", ha="left")
            ax.plot(i, value, MARKER[n], color=COLOUR[n], mec=COLOURS["black"], mew=1.5, ms=16, zorder=6)
            tag(ax, (i - 0.09, value), f"{value:.3f}", ha="right", va="center", fontsize=14)
            box_rows.append([name_of, SHORT[n], f"{value:.4f}", signed(p.allowed_low - value, 4),
                             signed(p.allowed_high - value, 4)])
        if not pd.isna(p.nagy_low):
            nagy_x = len(NAMES) - 0.35
            ax.plot([nagy_x, nagy_x], [p.nagy_low, p.nagy_high], color=COLOURS["black"], lw=3, ls=":", zorder=3)
            for end in (p.nagy_low, p.nagy_high):
                ax.plot([nagy_x - 0.06, nagy_x + 0.06], [end, end], color=COLOURS["black"], lw=3, zorder=3)
            tag(ax, (nagy_x - 0.08, (p.nagy_low + p.nagy_high) / 2), "Nagy 2015", ha="right", va="center",
                fontsize=14, rotation=90)
        ax.set_xlim(-0.7, len(NAMES) - 0.2)
        ax.set_ylim(p.allowed_low - 0.18 * span_y, p.allowed_high + 0.18 * span_y)
        ax.set_xticks(range(len(NAMES)), [SHORT[n] for n in NAMES])
        ax.set_ylabel(y_label, fontsize=17)
        ax.set_title(f"{name_of}: {p.anchor_K:.0f} K ({p.units})", fontsize=16)
    save(fig, str(OUT / "fig_box_ranges"))
    plt.close(fig)
    lines = [say("Each panel is one parameter. The grey strip between the two thick lines is its allowed range. The "
                 "range is the same for the three mechanisms (step 4):"),
             eq("allowed = (lowest published − ln 2  to  highest published + ln 2)  ∪  Nagy 2015 range")]
    for p, name_of in ((pa, "a"), (pb, "b")):
        nagy = ("no Nagy range" if pd.isna(p.nagy_low) else
                f"Nagy {p.nagy_low:.3f} to {p.nagy_high:.3f} lies inside the rule, so it changes nothing"
                if p.nagy_low >= p.rule_low and p.nagy_high <= p.rule_high else
                f"Nagy {p.nagy_low:.3f} to {p.nagy_high:.3f} widens the range")
        lines.append(eq(f"{name_of}: {p.rule_low:.3f} to {p.rule_high:.3f}; {nagy}"))
    lines += [say("The markers are the published values. The arrows go from each published value to the two ends of "
                  "the range: that is the box of the mechanism, as a change from its own value (the a and b of the "
                  "later slides)."),
              say("ln 2 means a factor of 2 in k. A mechanism whose value is the lowest can go down by exactly ln 2 "
                  "= 0.693 and up by more; the others can go down by more than 0.693.", "A")]
    deck.add("4", "Step 4. Ranges and boxes",
             "How far may each mechanism move each parameter, down and up?", lines, figure="fig_box_ranges.png",
             full=True, drawn={"header": ["Parameter", "Mechanism", "Published", "Down to low end", "Up to high end"],
                               "rows": box_rows},
             notes="parameters.csv: rule_low, rule_high, nagy_low, nagy_high, allowed_low, allowed_high and the "
                   "published column of each mechanism.")
    table = [[name, f"{fmt(model[name]['low'][0])} to {fmt(model[name]['high'][0])}",
              f"{fmt(model[name]['low'][1])} to {fmt(model[name]['high'][1])}"] for name in NAMES]
    burke = model[DETAIL]
    use_prosper_style()
    fig, ax = plt.subplots(figsize=FIGURE_SIZE)
    blo, bhi = burke["low"], burke["high"]
    ax.fill([blo[0], bhi[0], bhi[0], blo[0]], [blo[1], blo[1], bhi[1], bhi[1]], color=COLOURS["blue"], alpha=0.12, lw=0)
    box_frame(ax, blo, bhi)
    ax.plot(0, 0, "o", color=COLOURS["black"], ms=14, mfc="white", mew=3, zorder=8)
    tag(ax, (0.04, 0.06), "published point (0, 0)")
    tag(ax, (blo[0], 0.35), f"left wall\na = {fmt(blo[0])}", ha="center", va="center")
    tag(ax, (bhi[0], -0.35), f"right wall\na = {fmt(bhi[0])}", ha="center", va="center")
    tag(ax, (0.45, blo[1]), f"bottom wall: b = {fmt(blo[1])}", ha="center", va="center")
    tag(ax, (-0.25, bhi[1]), f"top wall: b = {fmt(bhi[1])}", ha="center", va="center")
    span = bhi - blo
    ax.set_xlim(blo[0] - BOX_MARGIN * span[0], bhi[0] + BOX_MARGIN * span[0])
    ax.set_ylim(blo[1] - BOX_MARGIN * span[1], bhi[1] + BOX_MARGIN * span[1])
    ax.set_xlabel("a = change of ln k0(Ar)")
    ax.set_ylabel("b = change of ln k")
    save(fig, str(OUT / "fig_box"))
    plt.close(fig)
    deck.add("4", "Step 4. The allowed box of each mechanism", "What is the box, and what are the limits of a and b?",
             [say("The box is the set of all points (a, b) that step 4 allows: each parameter between its allowed low and "
                  "its allowed high value. It is the shaded rectangle with the thick frame."),
              say("The plot area is a little larger than the box, so the frame is seen. Later figures use the same frame."),
              say("a and b are changes from the mechanism's own published value, so the published point is (0, 0), and "
                  "the walls are the allowed values minus the published value:"),
              eq(f"{SHORT[DETAIL]} a: {fmt(pa.allowed_low, 4)} − {fmt(burke['published'][0], 4)} = {fmt(burke['low'][0], 4)};  "
                 f"{fmt(pa.allowed_high, 4)} − {fmt(burke['published'][0], 4)} = {fmt(burke['high'][0], 4)}"),
              eq(f"{SHORT[DETAIL]} b: {fmt(pb.allowed_low, 4)} − {fmt(burke['published'][1], 4)} = {fmt(burke['low'][1], 4)};  "
                 f"{fmt(pb.allowed_high, 4)} − {fmt(burke['published'][1], 4)} = {fmt(burke['high'][1], 4)}"),
              say("Every range of the workflow lies inside the box. An end of a range on a wall comes from our allowed "
                  "range, not from the data, and the report says so."),
              say("The other mechanisms use the same subtraction with their own published values (table).")],
             table={"header": ["Mechanism", "a (change)", "b (change)"], "rows": table}, figure="fig_box.png",
             drawn={"header": ["Drawn", "Values", "Where"],
                    "rows": [["left and right walls", f"a = {fmt(blo[0], 4)} and a = {fmt(bhi[0], 4)}", "thick frame"],
                             ["bottom and top walls", f"b = {fmt(blo[1], 4)} and b = {fmt(bhi[1], 4)}", "thick frame"],
                             ["published point", "(0, 0)", "white circle"]]})

    anchors = np.sort(parameters.anchor_K.round(6).unique())
    change = np.array(EXAMPLE_ANCHOR_CHANGE)
    d_alpha, d_n, d_eps = space.arrhenius_offset(anchors, change)
    use_prosper_style()
    fig, ax = plt.subplots(figsize=FIGURE_SIZE)
    t = np.linspace(900, 3000, 400)
    ax.axhline(0, color=COLOURS["black"], lw=2)
    ax.plot(t, d_alpha + d_n * np.log(t) - d_eps / t, color=COLOURS["black"], lw=OUTLINE_PT)
    ax.plot(anchors, change, "o", color=COLOURS["vermilion"], ms=14, zorder=5)
    ax.set_xlabel("T (K)")
    ax.set_ylabel("change of ln k")
    save(fig, str(OUT / "fig_anchor_change"))
    plt.close(fig)
    lines = [say("Between and beyond the anchors, the change of ln k has the Arrhenius form:"),
             eq("Δln k(T) = Δα + Δn ln T − Δε / T"),
             say("It is the exact difference of two Arrhenius expressions: Δα = ln(A′/A), Δn = n′ − n, "
                 "Δε = (Ea′ − Ea)/R. Three anchor values give three equations:")]
    for T, c in zip(anchors, change):
        lines.append(eq(f"Δα + Δn × {np.log(T):.4f} − Δε / {T:.1f} = {c:.1f}"))
    lines += [eq(f"→ Δα = {fmt(d_alpha, 4)},  Δn = {fmt(d_n, 4)},  Δε = {fmt(d_eps, 1)} K"),
              say("Check, at each anchor:")]
    for T, c in zip(anchors, change):
        lines.append(eq(f"{fmt(d_alpha, 4)} {term(d_n, '', 4)}× {np.log(T):.4f} {'+' if d_eps < 0 else '−'} "
                        f"{abs(d_eps):.1f} / {T:.1f} = {d_alpha + d_n * np.log(T) - d_eps / T:.4f}"))
    drawn = [["anchors", ", ".join(f"{T:.1f} K" for T in anchors), "circles at " + ", ".join(f"{c:.1f}" for c in change)],
             ["curve", f"{fmt(d_alpha, 3)} {term(d_n, 'ln T')} {'+' if d_eps < 0 else '−'} {abs(d_eps):.1f}/T",
              f"900 to 3000 K; at 3000 K: {d_alpha + d_n * np.log(3000) - d_eps / 3000:.3f}"]]
    deck.add("4", "Step 4. The change of ln k(T) through the anchors",
             "How does a change at one anchor change ln k at every temperature?", lines, figure="fig_anchor_change.png",
             drawn={"header": ["Drawn", "Values", "Where"], "rows": drawn},
             notes="parameter_space.arrhenius_offset solves the same 3 × 3 system. Cantera then uses A′ = A e^Δα, "
                   "n′ = n + Δn, Ea′ = Ea + R Δε.")

    # ---- 5–6. simulated delays and misses --------------------------------------------------------------------------------
    table = []
    for name in NAMES:
        m = model[name]
        table.append([name] + [f"{m['tau_sim'][k] * 1e3:.3f} ms;  {fmt(m['miss'][k])};  {fmt(m['miss'][k] / u[k], 2)} u"
                               for k in range(3)])
    lines = [eq("miss = ln(τ_sim / τ_meas);  in u: miss / u")]
    for k, label in enumerate(LABELS):
        lines.append(eq(f"{label} ({SHORT[DETAIL]}): ln({burke['tau_sim'][k] * 1e3:.3f} / {tau[k] * 1e3:.3f}) = "
                        f"{fmt(burke['miss'][k], 4)};  / {u[k]:.4f} = {fmt(burke['miss'][k] / u[k], 2)} u", label))
    lines.append(say("At the published values, A misses by 6 to 15 u in every mechanism: no mechanism fits all three "
                     "as published."))
    deck.add("5–6", "Steps 5 and 6. The simulated delay and the miss", "How far is each mechanism from each measurement?",
             lines, table={"header": ["Mechanism", "A: τ_sim; miss; miss/u", "B", "C"], "rows": table})

    # ---- 4 to 6 on one figure: the allowed ranges (horizontal strips) and the measurement bands (vertical strips) ------
    use_prosper_style()
    fig = plt.figure(figsize=(300 * MM, 170 * MM))
    grid = fig.add_gridspec(2, 2, width_ratios=[4, 1.4], hspace=0.08, wspace=0.04)
    band_low, band_high = tau * np.exp(-u) * 1e3, tau * np.exp(u) * 1e3          # ms
    delays = np.concatenate([band_low, band_high] + [model[n]["tau_sim"] * 1e3 for n in NAMES])
    x_view = (delays.min() / RANGE_PAD, delays.max() * RANGE_PAD)
    ruler_rows = []
    main_axes = []
    for j, (p, name_of, y_label) in enumerate(((pa, "a", "ln k0(Ar)\nH + O2 + M"), (pb, "b", "ln k\nH + O2 = O + OH"))):
        ax = fig.add_subplot(grid[j, 0], sharex=main_axes[0] if main_axes else None)
        ruler = fig.add_subplot(grid[j, 1], sharey=ax)
        main_axes.append(ax)
        span_y = p.allowed_high - p.allowed_low
        for target in (ax, ruler):
            target.axhspan(p.allowed_low, p.allowed_high, color=COLOURS["grey_points"], alpha=0.18, lw=0, zorder=0)
            for edge in (p.allowed_low, p.allowed_high):
                target.axhline(edge, color=COLOURS["black"], lw=3, zorder=2)
        for k, label in enumerate(LABELS):
            ax.axvspan(band_low[k], band_high[k], color=COLOUR[label], alpha=0.35, lw=0, zorder=1)
            ax.axvline(tau[k] * 1e3, color=COLOUR[label], lw=2, zorder=1)
        for n in NAMES:
            value = model[n]["published"][j]
            ax.axhline(value, color=COLOUR[n], ls=STYLE[n], lw=7 if STYLE[n] == "-" else 3.5, zorder=3)
            ax.plot(model[n]["tau_sim"] * 1e3, [value] * 3, MARKER[n], color=COLOUR[n], mec=COLOURS["black"], mew=1.5,
                    ms=13, zorder=5)
        tag(ax, (x_view[0] * 1.05, p.allowed_high - 0.03 * span_y),
            f"allowed range of {name_of}: {p.allowed_low:.3f} to {p.allowed_high:.3f}", va="top", fontsize=14)
        ax.set_xscale("log")
        ax.set_xlim(*x_view)
        ax.set_ylim(p.allowed_low - RANGE_PAD_Y * span_y, p.allowed_high + RANGE_PAD_Y * span_y)
        ax.set_ylabel(y_label, fontsize=17)
        ax.tick_params(labelsize=14)
        # the ruler: the box of each mechanism, from its published value down and up to the ends of the range
        for i, n in enumerate(NAMES):
            value = model[n]["published"][j]
            ruler.plot([i, i], [p.allowed_low, p.allowed_high], color=COLOURS["black"], lw=2.5, zorder=3)
            ruler.plot(i, value, MARKER[n], color=COLOUR[n], mec=COLOURS["black"], mew=1.5, ms=13, zorder=5)
            ruler.text(i + 0.08, (value + p.allowed_high) / 2, f"+{p.allowed_high - value:.3f}", fontsize=13,
                       fontweight="bold", va="center", rotation=90)
            ruler.text(i + 0.08, (value + p.allowed_low) / 2, f"−{value - p.allowed_low:.3f}", fontsize=13,
                       fontweight="bold", va="center", rotation=90)
            ruler_rows.append([name_of, n, f"{value:.4f}", f"{p.allowed_low - value:+.3f} to {p.allowed_high - value:+.3f}"])
        ruler.set_xlim(-0.5, len(NAMES) - 0.5)
        ruler.set_xticks(range(len(NAMES)), [SHORT[n] for n in NAMES] if j == 1 else [""] * len(NAMES), fontsize=13)
        ruler.tick_params(labelleft=False, labelsize=13)
        if j == 0:
            ruler.set_title("box of each mechanism", fontsize=15)
    main_axes[0].tick_params(labelbottom=False)
    for k, label in enumerate(LABELS):
        main_axes[0].text(tau[k] * 1e3, main_axes[0].get_ylim()[1], f" {label}", color=COLOUR[label], fontsize=18,
                          fontweight="bold", ha="center", va="bottom")
    main_axes[1].set_xlabel("ignition delay τ (ms)")
    main_axes[1].xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    handles = [plt.Line2D([], [], color=COLOUR[n], ls=STYLE[n], lw=3.5, marker=MARKER[n], mec=COLOURS["black"], ms=11,
                          label=f"{SHORT[n]}: published value; τ it simulates") for n in NAMES]
    handles += [Patch(fc=COLOURS["grey_points"], alpha=0.35, ec=COLOURS["black"], label="allowed range"),
                Patch(fc=COLOURS["grey_points"], alpha=0.6, label="τ_meas × e^(±u): fits (colour of A, B, C)")]
    fig.legend(handles=handles, loc="outside lower center", ncol=3, frameon=False, fontsize=13)
    save(fig, str(OUT / "fig_ranges_bands"))
    plt.close(fig)
    lines = [say("Up: the parameters. Each grey horizontal strip is the allowed range of one parameter (step 4). The "
                 "range is the same for the three mechanisms. The coloured lines are the published values."),
             eq(f"a = {pa.kind} of {pa.key} at {pa.anchor_K:.0f} K ({pa.units}): {pa.allowed_low:.4f} to "
                f"{pa.allowed_high:.4f}"),
             eq(f"b = {pb.kind} of {pb.key} at {pb.anchor_K:.0f} K ({pb.units}): {pb.allowed_low:.4f} to "
                f"{pb.allowed_high:.4f}"),
             say("Right: the box of each mechanism is the same range, measured from its own published value: how far "
                 "the parameter may go down and up."
                 + (" Burke and Glarborg have the same published ln k0(Ar)."
                    if np.isclose(model[NAMES[0]]["published"][0], model[NAMES[1]]["published"][0]) else "")),
             say("Across: the measurements. Each coloured vertical strip is one measured delay with its band "
                 "τ_meas × e^(±u) (step 1). A simulated delay inside the strip fits; the miss is how far outside it lies."),
             say("Markers: the delay that each mechanism simulates at its published values (steps 5 and 6). They sit at "
                 "the height of the published value in each panel; each delay depends on a and b together.")]
    for k, label in enumerate(LABELS):
        lines.append(eq(f"{label}: band {band_low[k]:.3f} to {band_high[k]:.3f} ms; simulated "
                        + ", ".join(f"{SHORT[n]} {model[n]['tau_sim'][k] * 1e3:.3f} ({signed(model[n]['miss'][k] / u[k], 1)} u)"
                                    for n in NAMES), label))
    deck.add("5–6", "Steps 4 to 6. Ranges and delay bands",
             "Where may the parameters go, and where must the delays land?", lines, figure="fig_ranges_bands.png",
             full=True, drawn={"header": ["Parameter", "Mechanism", "Published", "Box (change)"], "rows": ruler_rows},
             notes="parameters.csv (allowed_low, allowed_high, the published columns); measurements.csv (delay_s, "
                   "uncertainty_2sigma); fit_test results (simulated_s at the published values).")

    # ---- 7. sensitivities ---------------------------------------------------------------------------------------------
    lines = [eq("S = [ln τ(p + h) − ln τ(p − h)] / (2h),  h = " + f"{burke['h'][0]:.2f}")]
    k = 0
    for j, name_of in enumerate("ab"):
        ln0 = np.log(burke["tau_sim"][k])
        up, down = ln0 + burke["h"][j] * burke["forward"][k, j], ln0 - burke["h"][j] * burke["backward"][k, j]
        lines.append(eq(f"A, {name_of}: ln({np.exp(up) * 1e3:.4f}×10⁻³ s) = {fmt(up, 5)},  ln({np.exp(down) * 1e3:.4f}×10⁻³ s) "
                        f"= {fmt(down, 5)} → ({fmt(up, 5)} − ({fmt(down, 5)})) / {2 * burke['h'][j]:.2f} = "
                        f"{fmt(burke['S'][k, j])}", "A"))
    lines += [say(f"τ is in seconds. In milliseconds each ln τ is larger by ln 1000 = {np.log(1000):.4f} "
                  f"(ln 9.8070 = {np.log(9.8070):.4f}), and the difference, so S, does not change."),
              head("linear_change = |S| × allowed width / u  (active when > 0.1):"),
              eq(f"a at A: {burke['S'][0, 0]:.3f} × {width[0]:.4f} / {u[0]:.4f} = "
                 f"{abs(burke['S'][0, 0]) * width[0] / u[0]:.1f}", "A")]
    table = []
    for name in NAMES:
        m = model[name]
        table.append([name] + [f"{fmt(m['S'][k, 0])}, {fmt(m['S'][k, 1])}" for k in range(3)])
    table.append(["linear_change (Burke)"] + [f"{abs(burke['S'][k, 0]) * width[0] / u[k]:.1f}, "
                                              f"{abs(burke['S'][k, 1]) * width[1] / u[k]:.1f}" for k in range(3)])
    deck.add("7", "Step 7. Sensitivities", "How much does each delay move when a or b moves?", lines,
             table={"header": ["", "A: S_a, S_b", "B: S_a, S_b", "C: S_a, S_b"], "rows": table},
             notes="sensitivities.py: central differences at the published point; h = 0.05 in ln k. "
                   "Both parameters are active at all three measurements (linear_change > 0.1).")

    # ---- why a linear model, and one strip ------------------------------------------------------------------------------
    line_a = np.linspace(burke["low"][0], burke["high"][0], LINE_POINTS)
    line_direct = np.array([runs.ln_tau(DETAIL, np.array([x, 0.0])) for x in line_a]) - np.log(tau)
    line_linear = burke["miss"][None, :] + line_a[:, None] * burke["S"][None, :, 0]
    use_prosper_style()
    fig, ax = plt.subplots(figsize=FIGURE_SIZE)
    ax.axhspan(-1, 1, color=COLOURS["grey_points"], alpha=0.25, lw=0)
    for k, name_of in enumerate(LABELS):
        ax.plot(line_a, line_direct[:, k] / u[k], color=COLOUR[name_of], lw=OUTLINE_PT, label=f"{name_of} direct")
        ax.plot(line_a, line_linear[:, k] / u[k], color=COLOUR[name_of], lw=3, ls="--", label=f"{name_of} linear")
    ax.axvline(0, color=COLOURS["black"], lw=1.5, ls=":")
    tag(ax, (line_a[0] + 0.05, 1.6), "grey band: −u ≤ miss ≤ +u (fits)", va="bottom")
    ax.set_xlim(line_a[0], line_a[-1])
    ax.set_ylim(-LINE_VIEW, 2.5 * LINE_VIEW)
    ax.set_xlabel("a = change of ln k0(Ar)   (b = 0)")
    ax.set_ylabel("miss / u")
    ax.legend(loc="best", ncol=2, frameon=True, framealpha=1.0, edgecolor="white", fontsize=13)
    save(fig, str(OUT / "fig_linear_line"))
    plt.close(fig)
    error = np.abs(line_direct - line_linear) / u[None, :]
    at = {x: int(np.argmin(np.abs(line_a - x))) for x in (-start_point.FIRST_RADIUS, start_point.FIRST_RADIUS)}
    lines = [head("Why a straight-line (linear) model?"),
             say("Step 8a must find which measurements can fit at one point. That needs the miss at very many points "
                 "(a, b). One direct simulation of A, B and C takes about 2 s here; the real problem has "
                 "650 measurements and 66 to 73 parameters."),
             say("The linear model uses the sensitivities S of step 7:"),
             eq("miss(a, b) ≈ miss_pub + S_a a + S_b b"),
             say("It costs nothing to evaluate, and it turns each test −u ≤ miss ≤ +u into two straight lines. Then a "
                 "solver can search all groups at once (step 8a)."),
             say("The cost: it is a tangent at the published point. The figure follows a at b = 0: solid = direct "
                 "simulation, dashed = linear model."),
             eq(f"A at a = {fmt(line_a[at[-start_point.FIRST_RADIUS]], 2)}: direct "
                f"{fmt(line_direct[at[-start_point.FIRST_RADIUS], 0] / u[0], 2)} u, linear "
                f"{fmt(line_linear[at[-start_point.FIRST_RADIUS], 0] / u[0], 2)} u", "A"),
             eq(f"A at a = {fmt(line_a[0], 2)}: direct {fmt(line_direct[0, 0] / u[0], 2)} u, linear "
                f"{fmt(line_linear[0, 0] / u[0], 2)} u", "A"),
             say("A (1005 K, 3.9 bar) is near the second explosion limit, so its delay bends strongly. Therefore every "
                 "point that the linear model proposes is simulated directly, and new S are made at each new point.")]
    drawn = [[f"{l} direct", f"{LINE_POINTS} direct simulations, a = {fmt(line_a[0], 3)} to {fmt(line_a[-1], 3)}",
              f"solid; miss/u from {fmt(line_direct[:, k].min() / u[k], 2)} to {fmt(line_direct[:, k].max() / u[k], 2)}"]
             for k, l in enumerate(LABELS)]
    drawn += [[f"{l} linear", f"{fmt(burke['miss'][k] / u[k], 2)} {term(burke['S'][k, 0] / u[k], 'a', 2)} (in u)",
               f"dashed; largest |direct − linear| = {error[:, k].max():.2f} u"] for k, l in enumerate(LABELS)]
    drawn.append(["band", "−1 ≤ miss/u ≤ 1", "grey"])
    deck.add("7", f"Step 7. Why a linear model? ({SHORT[DETAIL]})",
             "Why do we replace the simulation by a straight-line formula, and where does it fail?", lines,
             figure="fig_linear_line.png", drawn={"header": ["Drawn", "Values", "Where"], "rows": drawn},
             notes="Direct simulations with simulate.py (kept in simulations.json); the linear model uses the central S "
                   "of step 7.")

    grid_a, grid_b, grid_ln = direct_grid(DETAIL, burke["low"], burke["high"])
    grid_miss = (grid_ln - np.log(tau)[None, None, :]) / u[None, None, :]
    k = 0
    low_line = (-u[k] - burke["miss"][k], "low edge: miss_A = −u")
    high_line = (u[k] - burke["miss"][k], "high edge: miss_A = +u")
    use_prosper_style()
    fig, (ax_box, ax) = plt.subplots(1, 2, figsize=WIDE_FIGURE_SIZE)
    strip = polygon_of(strip_halfplanes(burke["miss"], burke["S"], u, [k]), burke["low"], burke["high"])
    span = burke["high"] - burke["low"]
    xs = np.linspace(burke["low"][0] - span[0], burke["high"][0] + span[0], 400)
    inside_a = burke["low"][0] + 0.35 * span[0]
    inside = np.array([inside_a, (-burke["miss"][k] - burke["S"][k, 0] * inside_a) / burke["S"][k, 1]])
    half_view = STRIP_ZOOM * np.ones(2)
    for axis, zoomed in ((ax_box, False), (ax, True)):
        axis.fill(strip[:, 0], strip[:, 1], color=COLOUR["A"], alpha=0.3, lw=0)
        for target, _ in (low_line, high_line):
            axis.plot(xs, (target - burke["S"][k, 0] * xs) / burke["S"][k, 1], color=COLOUR["A"],
                      lw=OUTLINE_PT if zoomed else 2.5)
        axis.contour(grid_a, grid_b, grid_miss[:, :, k].T, levels=[-1, 1], colors=[COLOUR["A"]], linewidths=3,
                     linestyles="--")
        axis.plot(*inside, "o", color=COLOURS["black"], ms=12 if zoomed else 8, zorder=8)
        axis.set_xlabel("a = change of ln k0(Ar)")
    box_frame(ax_box, burke["low"], burke["high"])
    view = np.array([inside - half_view, inside + half_view])
    ax_box.plot([view[0, 0], view[1, 0], view[1, 0], view[0, 0], view[0, 0]],
                [view[0, 1], view[0, 1], view[1, 1], view[1, 1], view[0, 1]], color=COLOURS["blue"], lw=3)
    ax_box.plot(0, 0, "X", color=COLOURS["black"], ms=13, zorder=8)
    tag(ax_box, (0.06, 0.04), "(0, 0)")
    tag(ax_box, (view[1, 0] + 0.03, view[0, 1] - 0.12), "zoom", colour=COLOURS["blue"])
    ax_box.set_xlim(burke["low"][0] - BOX_MARGIN * span[0], burke["high"][0] + BOX_MARGIN * span[0])
    ax_box.set_ylim(burke["low"][1] - BOX_MARGIN * span[1], burke["high"][1] + BOX_MARGIN * span[1])
    ax_box.set_ylabel("b = change of ln k")
    ax_box.set_title("the whole box", fontsize=16)
    for (target, text), (along, place) in ((low_line, (-0.5, (0.42, 0.88))), (high_line, (0.5, (0.62, 0.12)))):
        a_text = inside[0] + along * half_view[0]
        b_text = (target - burke["S"][k, 0] * a_text) / burke["S"][k, 1]
        ax.annotate(text, xy=(a_text, b_text), xytext=place, textcoords="axes fraction",
                    color=COLOUR["A"], fontsize=ANNOT_PT, fontweight="bold", ha="center", va="center",
                    arrowprops=dict(arrowstyle="-|>", color=COLOUR["A"], lw=2.5),
                    bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none"), zorder=7)
    tag(ax, inside + np.array([0.08, -0.06]) * half_view, "P")
    ax.plot([], [], color=COLOUR["A"], lw=OUTLINE_PT, label="linear edges")
    ax.plot([], [], color=COLOUR["A"], lw=3, ls="--", label="direct edges")
    ax.legend(loc="lower right", frameon=True, framealpha=1.0, edgecolor="white", fontsize=13)
    ax.set_xlim(view[0, 0], view[1, 0])
    ax.set_ylim(view[0, 1], view[1, 1])
    for spine in ax.spines.values():
        spine.set_edgecolor(COLOURS["blue"])
    ax.set_title("zoom (blue square)", fontsize=16)
    save(fig, str(OUT / "fig_strip_A"))
    plt.close(fig)
    p_linear = burke["miss"][k] + burke["S"][k] @ inside
    p_direct = runs.ln_tau(DETAIL, inside)[k] - np.log(tau[k])
    lines = [say("In Part 1 the random points where A fits formed a band across the box: the strip of A. With S we "
                 "can draw that strip without random points: A fits where −u ≤ miss_A ≤ +u."),
             say("Low edge: the line where miss_A = −u (the simulated delay is shorter than the measured one by u). "
                 "High edge: the line where miss_A = +u. Put miss_A = miss_pub + S_a a + S_b b on each edge:"),
             eq(f"low edge:  {term(burke['S'][k, 0], 'a', first=True)} {term(burke['S'][k, 1], 'b')} = −u − miss_pub = "
                f"−{u[k]:.3f} − {fmt(burke['miss'][k])} = {fmt(low_line[0])}", "A"),
             eq(f"high edge: {term(burke['S'][k, 0], 'a', first=True)} {term(burke['S'][k, 1], 'b')} = u − miss_pub = "
                f"{u[k]:.3f} − {fmt(burke['miss'][k])} = {fmt(high_line[0])}", "A"),
             say("Between the two parallel edges is the strip of A. Only its part inside the box is allowed (shaded)."),
             say(f"P = ({fmt(inside[0], 3)}, {fmt(inside[1], 3)}) is on the middle line of the strip: linear miss "
                 f"{fmt(p_linear / u[k], 2)} u, direct {fmt(p_direct / u[k], 2)} u. The published point misses A by "
                 f"{fmt(burke['miss'][k] / u[k], 2)} u: it is far outside the strip."),
             say(f"Dashed: the same two edges from direct simulation on a {GRID_POINTS} × {GRID_POINTS} grid in the box. "
                 "They bend: the linear edges are good near the strip and wrong far from (0, 0).")]
    drawn = [["A low edge (linear)", f"{term(burke['S'][k, 0], 'a', first=True)} {term(burke['S'][k, 1], 'b')} = {fmt(low_line[0])}", "solid"],
             ["A high edge (linear)", f"{term(burke['S'][k, 0], 'a', first=True)} {term(burke['S'][k, 1], 'b')} = {fmt(high_line[0])}", "solid"],
             ["A edges (direct)", f"miss_A/u = −1 and +1 on {GRID_POINTS * GRID_POINTS} grid points", "dashed"],
             ["strip in the box", "; ".join(f"({fmt(c[0], 2)}, {fmt(c[1], 2)})" for c in strip), "shaded (corners)"],
             ["P", f"({fmt(inside[0], 4)}, {fmt(inside[1], 4)})", "black dot"]]
    deck.add("7", f"Step 7. One measurement is a strip (A, {SHORT[DETAIL]})",
             "Where are the low edge and the high edge of a measurement, and which points fit it?", lines,
             figure="fig_strip_A.png", drawn={"header": ["Drawn", "Line or point", "Style"], "rows": drawn},
             notes="The grid is kept in hand_example/grid_<mechanism>.npz (direct_grid).")

    # ---- the linear model: strips ---------------------------------------------------------------------------------------
    lines = [say("Near the published point:  miss(a, b) = miss_pub + S_a a + S_b b."),
             say("The test −u ≤ miss ≤ u becomes a strip between two parallel lines:"),
             eq("−u − miss_pub ≤ S_a a + S_b b ≤ u − miss_pub")]
    for k, label in enumerate(LABELS):
        lines.append(eq(f"{label}: −{u[k]:.3f} − ({fmt(burke['miss'][k])}) = {fmt(-u[k] - burke['miss'][k])};  "
                        f"{u[k]:.3f} − ({fmt(burke['miss'][k])}) = {fmt(u[k] - burke['miss'][k])}", label))
    for k, label in enumerate(LABELS):
        lines.append(eq(f"{label}: {fmt(-u[k] - burke['miss'][k])} ≤ {term(burke['S'][k, 0], 'a', first=True)} "
                        f"{term(burke['S'][k, 1], 'b')} ≤ {fmt(u[k] - burke['miss'][k])}", label))
    drawn = strips_figure(OUT / "fig_strips_burke.png", burke["miss"], burke["S"], u, burke["low"], burke["high"],
                          shade_rows=[0, 1, 2])
    deck.add("7", f"Step 7. The three strips ({SHORT[DETAIL]})",
             "Which (a, b) fit A, B and C at once?", lines, figure="fig_strips_burke.png",
             drawn={"header": ["Drawn", "Line", "Two points (a, b) on the line, at the left and right walls of the box"], "rows": drawn},
             notes="Grey: the points that fit A, B and C. The edges are the lines S_a a + S_b b = −u − miss_pub and "
                   "= u − miss_pub.")

    # ---- 8a. the group ----------------------------------------------------------------------------------------------------
    gri = model[CONFLICT]
    ln_meas = np.log(tau)
    marker_name = {"o": "circles", "s": "squares", "^": "triangles"}

    # the search of start_point.py, on the example: rounds of the program, each checked by direct simulation
    def forward_S(name, values, base):
        h = sens.STEP_LN
        return np.column_stack([(runs.ln_tau(name, values + h * np.eye(2)[j]) - base) / h for j in range(2)])

    def fit_count(misses):
        return int((np.abs(misses) <= u).sum())

    search = {}
    for name in NAMES:
        m = model[name]
        values = np.zeros(2)
        current = runs.ln_tau(name, values) - ln_meas
        count, total = fit_count(current), fit_test.excess(current, u)
        radius, S, log, first_program = start_point.FIRST_RADIUS, m["S"], [], None
        published_misses, path = current.copy(), []
        for round_number in range(1, start_point.MOST_ROUNDS + 1):
            if count == len(u):            # every measurement fits: the total excess is 0, so no step can be better
                break
            if round_number > 1:
                S = forward_S(name, values, current + ln_meas)
            kept = False
            while radius >= start_point.SMALLEST_RADIUS:
                step, group, predicted, gap = start_point.largest_group(current, S, u, m["low"] - values,
                                                                        m["high"] - values, radius)
                if first_program is None:
                    first_program = (current.copy(), S.copy(), radius, step, group)
                trial = values + step
                trial_misses = runs.ln_tau(name, trial) - ln_meas
                trial_count, trial_total = fit_count(trial_misses), fit_test.excess(trial_misses, u)
                kept = trial_count > count or (trial_count == count and trial_total < total)
                path.append({"round": round_number, "radius": radius, "from": values.copy(),
                             "from_misses": current.copy(), "S": S.copy(), "trial": trial,
                             "trial_misses": trial_misses, "count": trial_count, "was": count, "kept": kept})
                why = ("more fit" if trial_count > count else "same count, smaller excess" if kept else
                       "fewer fit" if trial_count < count else "same count, excess not smaller")
                log.append([str(round_number), f"{radius:.3f}", "".join(l for l, g in zip(LABELS, group) if g) or "none",
                            f"({fmt(trial[0])}, {fmt(trial[1])})", ", ".join(miss_u(v, 3) for v in trial_misses / u),
                            f"{trial_count} (was {count}); {trial_total:.3f}", ("kept: " if kept else "not kept: ") + why])
                if kept:
                    radius = min(start_point.LARGEST_RADIUS, 2 * radius) if trial_count >= predicted else radius
                    break
                radius /= 2
            if not kept:
                break
            small = trial_count == count and (total - trial_total) < start_point.STOP_CHANGE * total
            values, current, count, total = trial, trial_misses, trial_count, trial_total
            if small:
                break
        S_end = forward_S(name, values, current + ln_meas)
        group = np.abs(current) <= u
        mid_low, mid_high = np.maximum(m["low"] - values, -radius), np.minimum(m["high"] - values, radius)
        mid_step, margin = start_point.middle_of_group(current[group], S_end[group], u[group], mid_low, mid_high)
        middle = values + mid_step
        middle_misses = runs.ln_tau(name, middle) - ln_meas
        keeps = bool((np.abs(middle_misses[group]) <= u[group]).all())
        search[name] = {"log": log, "path": path, "published_misses": published_misses, "all_fit": count == len(u),
                        "first": first_program, "corner": values, "corner_misses": current, "S_end": S_end,
                        "middle": middle, "margin": margin, "middle_linear": current + S_end @ mid_step,
                        "middle_misses": middle_misses, "keeps": keeps, "radius": radius,
                        "middle_box": (values + mid_low, values + mid_high)}
        start = middle if keeps else values
        start_misses = middle_misses if keeps else current
        search[name].update({"start": start, "start_misses": start_misses,
                             "S_start": forward_S(name, start, start_misses + ln_meas) if keeps else S_end,
                             "group": np.abs(start_misses) <= u})
    groups = {n: search[n]["group"] for n in NAMES}
    middles = {n: search[n]["start"] for n in NAMES}
    start_miss = {n: search[n]["start_misses"] for n in NAMES}
    found = "".join(l for l, g in zip(LABELS, groups[CONFLICT]) if g)

    # ==== PART 1. Sample the allowed box (direct simulation only; no linear model) =========================================
    bk = model[DETAIL]
    span = bk["high"] - bk["low"]
    rng = np.random.default_rng(RANDOM_SEED)
    random_steps = bk["low"] + (bk["high"] - bk["low"]) * rng.random((RANDOM_POINTS_2D, 2))
    random_miss = np.array([runs.ln_tau(DETAIL, s) - ln_meas for s in random_steps])
    random_fit = np.abs(random_miss) <= u
    random_count = random_fit.sum(axis=1)
    random_set = np.array(["".join(l for l, f in zip(LABELS, row) if f) or "none" for row in random_fit])
    bk_a, bk_b, bk_ln = direct_grid(DETAIL, bk["low"], bk["high"])
    bk_fit = np.abs(bk_ln - ln_meas[None, None, :]) <= u[None, None, :]
    bk_all = bk_fit.all(axis=2)
    points_all_fit = int(bk_all.sum())

    def plane(ax, ylabel=True):
        box_frame(ax, bk["low"], bk["high"])
        ax.set_xlim(bk["low"][0] - BOX_MARGIN * span[0], bk["high"][0] + BOX_MARGIN * span[0])
        ax.set_ylim(bk["low"][1] - BOX_MARGIN * span[1], bk["high"][1] + BOX_MARGIN * span[1])
        ax.set_xlabel("a = change of ln k0(Ar)")
        if ylabel:
            ax.set_ylabel("b = change of ln k")

    deck.add("8a", "Part 1. Sample the allowed box", "We know only the box: what do random points of it tell us?",
             [say("Up to here we have the measurements, their uncertainty u, the allowed box of each mechanism, and the "
                  "miss of each mechanism at its published point. Nothing more."),
              say("The most direct idea: take many points of the box, simulate the delays at each point, and see which "
                  "measurements fit there and which parameter values make them fit."),
              say("Part 1 does this with direct simulation only: first with the two parameters (a, b) and the three "
                  "measurements A, B and C, then with the real 650 measurements."),
              say("At the end of Part 1 we see what this approach cannot give, and why. Part 2 then gives a method "
                  "that can.", "A")])

    # --- 1. the samples and the set that fits at each one
    set_order = ["none"] + [s for size in (1, 2, 3) for s in ("".join(c) for c in itertools.combinations(LABELS, size))]
    use_prosper_style()
    fig, ax = plt.subplots(figsize=FIGURE_SIZE)
    for name_of_set in set_order:
        chosen = random_steps[random_set == name_of_set]
        if not len(chosen):
            continue
        if name_of_set == "none":
            style = dict(marker="o", ms=5, color=COLOURS["grey_points"])
        elif len(name_of_set) == 1:
            style = dict(marker="o", ms=11, color=COLOUR[name_of_set], mec=COLOURS["black"], mew=1)
        elif len(name_of_set) == 2:
            style = dict(marker="s", ms=12, color=COLOURS["black"])
        else:
            style = dict(marker="*", ms=26, color=COLOURS["black"], mec="white", mew=1.5)
        ax.plot(chosen[:, 0], chosen[:, 1], ls="none", zorder=4 + len(name_of_set),
                label=f"{'no measurement' if name_of_set == 'none' else name_of_set} fits: {len(chosen)}", **style)
        if name_of_set != "none" and len(name_of_set) >= 2:
            for point in chosen:
                ax.text(*(point + np.array([0.04, 0.03])), name_of_set, fontsize=14, fontweight="bold", zorder=9,
                        bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none"))
    plane(ax)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=3, frameon=False, fontsize=12)
    save(fig, str(OUT / "fig_samples_2d"))
    plt.close(fig)
    shown = np.argsort(-random_count, kind="stable")[:EXAMPLE_ROWS]
    counts_text = ", ".join(f"{'none' if s == 'none' else s} {int((random_set == s).sum())}" for s in set_order
                            if (random_set == s).any())
    deck.add("8a", f"Box sampling. {RANDOM_POINTS_2D} random points of the box ({SHORT[DETAIL]})",
             "At each random point (a, b), which measurements fit?",
             [say(f"{RANDOM_POINTS_2D} points, uniform at random in the allowed box of {SHORT[DETAIL]}. At each point we "
                  "simulate A, B and C directly and compute each miss. A measurement fits when |miss| ≤ u."),
              say("Each point is one choice of the parameters, and it fits its own set of measurements. Number of "
                  "points by the set that fits:"),
              eq(counts_text),
              say(f"The table gives the {EXAMPLE_ROWS} points where the most measurements fit: the parameter values (a, b) of "
                  "the point, and the miss of each measurement in units of its u."),
              say(f"Only {int((random_count == 3).sum())} of {RANDOM_POINTS_2D} points fits all three. Half of the "
                  "points fit nothing." if (random_count == 0).sum() * 2 >= RANDOM_POINTS_2D else
                  f"Only {int((random_count == 3).sum())} of {RANDOM_POINTS_2D} points fit all three.", "A")],
             table={"header": ["Point", "a", "b", "miss/u: A", "B", "C", "Fits"],
                    "rows": [[str(i + 1), fmt(random_steps[i, 0]), fmt(random_steps[i, 1])]
                             + [signed(v, 2) for v in random_miss[i] / u] + [random_set[i]] for i in shown]},
             figure="fig_samples_2d.png",
             drawn={"header": ["Drawn", "Values", "Style"],
                    "rows": [[f"points where {s} fit{'s' if len(s) == 1 else ''}" if s != "none" else
                              "points where nothing fits", str(int((random_set == s).sum())),
                              "small grey dot" if s == "none" else "circle in the colour of " + s if len(s) == 1 else
                              "black square, labelled" if len(s) == 2 else "black star, labelled"]
                             for s in set_order if (random_set == s).any()]},
             notes=f"Uniform random points (seed {RANDOM_SEED}); each is simulated with simulate.py and kept in "
                   "simulations.json.")

    # --- 1b. a second way to sample: an even grid
    grid_steps = np.array([(x, y) for x in bk_a for y in bk_b])
    grid_fit = bk_fit.reshape(-1, 3)
    grid_set = np.array(["".join(l for l, f in zip(LABELS, row) if f) or "none" for row in grid_fit])
    use_prosper_style()
    fig, ax = plt.subplots(figsize=FIGURE_SIZE)
    for name_of_set in set_order:
        chosen = grid_steps[grid_set == name_of_set]
        if not len(chosen):
            continue
        if name_of_set == "none":
            style = dict(marker="o", ms=4, color=COLOURS["grey_points"])
        elif len(name_of_set) == 1:
            style = dict(marker="o", ms=8, color=COLOUR[name_of_set], mec=COLOURS["black"], mew=0.8)
        elif len(name_of_set) == 2:
            style = dict(marker="s", ms=9, color=COLOURS["black"])
        else:
            style = dict(marker="*", ms=22, color=COLOURS["black"], mec="white", mew=1.5)
        ax.plot(chosen[:, 0], chosen[:, 1], ls="none", zorder=4 + len(name_of_set),
                label=f"{'no measurement' if name_of_set == 'none' else name_of_set} fits: {len(chosen)}", **style)
    for k, name_of in enumerate(LABELS):
        ax.contour(bk_a, bk_b, (bk_ln[:, :, k] - ln_meas[k]).T / u[k], levels=[-1, 1], colors=[COLOUR[name_of]],
                   linewidths=3, linestyles="dashed", zorder=12)
    plane(ax)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=3, frameon=False, fontsize=12)
    save(fig, str(OUT / "fig_grid_2d"))
    plt.close(fig)
    grid_counts = ", ".join(f"{s} {int((grid_set == s).sum())}" for s in set_order if (grid_set == s).any())
    test_parameters = len(np.load(box_samples.sample_file(DETAIL))["rows"])
    test_seconds = float(np.sum(np.load(box_samples.sample_file(DETAIL))["batch_seconds"])) / RANDOM_POINTS_REAL
    grid_size = GRID_POINTS ** test_parameters
    deck.add("8a", f"Box sampling. An even grid instead of random points ({SHORT[DETAIL]})",
             "Does an even grid show more than random points?",
             [say(f"A second way to sample the box: an even grid. Take {GRID_POINTS} values of a, at equal steps from "
                  f"its lowest to its highest allowed value, and {GRID_POINTS} values of b the same way. Every pair is a "
                  f"point: {GRID_POINTS} × {GRID_POINTS} = {bk_all.size} points, each simulated directly."),
              say("Number of grid points by the set that fits:"),
              eq(grid_counts),
              say("The grid covers the box evenly, so between neighbouring points we can find where each miss crosses "
                  "−u and +u. These lines are the dashed curves, in the colour of each measurement: inside its two "
                  "curves a measurement fits."),
              say(f"Here too few points fit all three: {points_all_fit} of {bk_all.size} = "
                  f"{points_all_fit / bk_all.size:.1%} of the box."),
              say(f"The grid grows fast: with n parameters it has {GRID_POINTS}ⁿ points. With the {test_parameters} "
                  f"parameters of the real test: {GRID_POINTS}^{test_parameters} = {power_of_ten(grid_size)} points; at "
                  f"{test_seconds:.0f} s each, {power_of_ten(grid_size * test_seconds / SECONDS_PER_YEAR)} years. A grid works only with two "
                  "or three parameters; this deck uses it to draw the two-parameter example.", "A")],
             figure="fig_grid_2d.png",
             drawn={"header": ["Drawn", "Values", "Style"],
                    "rows": [[f"grid points where {s} fit{'s' if len(s) == 1 else ''}" if s != "none" else
                              "grid points where nothing fits", str(int((grid_set == s).sum())),
                              "small grey dot" if s == "none" else "circle in the colour of " + s if len(s) == 1 else
                              "black square" if len(s) == 2 else "black star"]
                             for s in set_order if (grid_set == s).any()]
                    + [[f"{l}: edges", "miss/u = −1 and +1 between grid points", f"dashed, colour of {l}"] for l in LABELS]},
             notes="direct_grid simulates the grid with simulate.py and keeps it in hand_example/grid_<mechanism>.npz. The "
                   "time per point of the real test comes from deck/box_samples.py.")

    # --- 2. where each measurement fits: the values of a and b at its fitting points
    use_prosper_style()
    fig, axes = plt.subplots(1, 3, figsize=WIDE_FIGURE_SIZE, sharey=True)
    band_rows, band_lines = [], []
    for k, (ax, name_of) in enumerate(zip(axes, LABELS)):
        fits_k = random_fit[:, k]
        ax.plot(random_steps[~fits_k, 0], random_steps[~fits_k, 1], "o", ms=4, color=COLOURS["grey_points"], ls="none")
        ax.plot(random_steps[fits_k, 0], random_steps[fits_k, 1], "o", ms=10, color=COLOUR[name_of],
                mec=COLOURS["black"], mew=1, ls="none", zorder=5)
        ax.contour(bk_a, bk_b, (bk_ln[:, :, k] - ln_meas[k]).T / u[k], levels=[-1, 1], colors=[COLOURS["black"]],
                   linewidths=2.5, linestyles="dashed", zorder=4)
        plane(ax, ylabel=(k == 0))
        ax.set_title(f"{name_of} fits at {int(fits_k.sum())} of {RANDOM_POINTS_2D}", fontsize=16)
        a_fit, b_fit = random_steps[fits_k, 0], random_steps[fits_k, 1]
        together = np.corrcoef(a_fit, b_fit)[0, 1] if fits_k.sum() > 2 else np.nan
        band_rows.append([name_of, str(int(fits_k.sum())), f"{fmt(a_fit.min())} to {fmt(a_fit.max())}",
                          f"{fmt(b_fit.min())} to {fmt(b_fit.max())}", f"{together:.2f}"])
        band_lines.append(eq(f"{name_of}: fits at {int(fits_k.sum())} points; there a = {fmt(a_fit.min())} to "
                             f"{fmt(a_fit.max())}, b = {fmt(b_fit.min())} to {fmt(b_fit.max())}", name_of))
    save(fig, str(OUT / "fig_fit_bands"))
    plt.close(fig)
    rise = all(float(r[-1]) > 0 for r in band_rows)
    narrowest = LABELS[int(np.argmin(random_fit.sum(axis=0)))]
    deck.add("8a", f"Box sampling. Where does each measurement fit? ({SHORT[DETAIL]})",
             "At which values of a and b does each measurement fit?",
             [say("Each panel shows the same random points. The coloured points are those where the measurement fits; "
                  "the grey points are those where it does not. This is answer (a): the parameter values at which "
                  "each measurement fits."),
              *band_lines,
              say("The fitting points of each measurement lie in a band across the box, not in a round patch. "
                  + ("Along each band, a and b rise together (correlation in the table): a larger a needs a larger b. "
                     if rise else "")
                  + "Thus no single value of a makes a measurement fit; a combination of a and b does."),
              say("We call this band the strip of the measurement. The dashed curves are its edges, miss = −u and +u, "
                  f"found on the even grid of the previous slide. {narrowest} fits at the fewest points: its strip is the "
                  "narrowest.", "A")],
             table={"header": ["Measurement", "Points where it fits", "a at those points", "b at those points",
                               "Correlation of a and b there"], "rows": band_rows},
             figure="fig_fit_bands.png",
             drawn={"header": ["Drawn", "Values", "Style"],
                    "rows": [[f"points where {l} fits", band_rows[k][1], f"circle in the colour of {l}"]
                             for k, l in enumerate(LABELS)]
                    + [["points where it does not fit", "the other points", "small grey dot"],
                       ["edges of the strip", "miss/u = −1 and +1 on the even grid", "black dashed curve"]]},
             notes="The correlation is the Pearson coefficient of a and b over the points where the measurement fits.")

    # --- 3. which parameter decides the fit (two parameters)
    separations = np.zeros((3, 2))
    p_values = np.zeros((3, 2))
    for k in range(3):
        for j in range(2):
            fits_k = random_fit[:, k]
            result = ks_2samp(random_steps[fits_k, j], random_steps[~fits_k, j])
            separations[k, j], p_values[k, j] = result.statistic, result.pvalue
    example = int(np.argmax(separations.max(axis=1)))
    example_parameter = int(np.argmax(separations[example]))
    use_prosper_style()
    fig, (ax_cdf, ax_bar) = plt.subplots(1, 2, figsize=WIDE_FIGURE_SIZE)
    fits_k = random_fit[:, example]
    for values, style, text in ((random_steps[fits_k, example_parameter], dict(color=COLOUR[LABELS[example]], ls="-"),
                                 f"{LABELS[example]} fits ({int(fits_k.sum())} points)"),
                                (random_steps[~fits_k, example_parameter], dict(color=COLOURS["black"], ls="--"),
                                 f"{LABELS[example]} does not fit ({int((~fits_k).sum())})")):
        ordered = np.sort(values)
        ax_cdf.step(ordered, np.arange(1, len(ordered) + 1) / len(ordered), where="post", lw=OUTLINE_PT, label=text,
                    **style)
    grid_values = np.linspace(bk["low"][example_parameter], bk["high"][example_parameter], 2001)
    cdf_fit = np.searchsorted(np.sort(random_steps[fits_k, example_parameter]), grid_values, side="right") / fits_k.sum()
    cdf_not = np.searchsorted(np.sort(random_steps[~fits_k, example_parameter]), grid_values, side="right") / (~fits_k).sum()
    widest = int(np.argmax(np.abs(cdf_fit - cdf_not)))
    ax_cdf.annotate("", xy=(grid_values[widest], cdf_fit[widest]), xytext=(grid_values[widest], cdf_not[widest]),
                    arrowprops=dict(arrowstyle="<->", color=COLOURS["black"], lw=3))
    tag(ax_cdf, (grid_values[widest] + 0.04, (cdf_fit[widest] + cdf_not[widest]) / 2),
        f"D = {separations[example, example_parameter]:.2f}", va="center")
    ax_cdf.set_xlabel(["a = change of ln k0(Ar)", "b = change of ln k"][example_parameter])
    ax_cdf.set_ylabel("share of the points below")
    ax_cdf.legend(loc="upper left", frameon=False, fontsize=12)
    positions = np.arange(3)
    for j, (hatch, name_of) in enumerate((("", "a"), ("//", "b"))):
        ax_bar.bar(positions + (j - 0.5) * 0.36, separations[:, j], width=0.34, color="white", edgecolor=COLOURS["black"],
                   lw=3, hatch=hatch, label=name_of)
        for k in range(3):
            if p_values[k, j] < SIGNIFICANCE:
                ax_bar.text(positions[k] + (j - 0.5) * 0.36, separations[k, j] + 0.02, "*", ha="center",
                            fontsize=22, fontweight="bold")
    ax_bar.set_xticks(positions, LABELS)
    ax_bar.set_ylim(0, 1.05)
    ax_bar.set_ylabel("separation D")
    ax_bar.legend(loc="upper right", frameon=False)
    save(fig, str(OUT / "fig_decide_2d"))
    plt.close(fig)
    decide_lines = [eq(f"{l}: D(a) = {separations[k, 0]:.2f} (p = {p_values[k, 0]:.1g}),  D(b) = {separations[k, 1]:.2f} "
                       f"(p = {p_values[k, 1]:.1g})", l) for k, l in enumerate(LABELS)]
    both = [l for k, l in enumerate(LABELS) if (p_values[k] < SIGNIFICANCE).all()]
    deck.add("8a", "Box sampling. Which parameter decides the fit? (two parameters)",
             "Is it a or b that makes a measurement fit?",
             [say("This is answer (b). For one measurement and one parameter, sort the values of the parameter at the "
                  "points where the measurement fits, and at the points where it does not. Left: the share of points "
                  "below each value, for the two sets."),
              say("If the parameter does not matter, the two curves lie on top of each other. If it decides the fit, "
                  "they are far apart. The largest vertical gap D measures this: 0 = no effect, 1 = this parameter "
                  "alone decides."),
              say(f"The test of Kolmogorov and Smirnov gives p: the chance of a gap this large if the parameter did not "
                  f"matter. A star marks p < {SIGNIFICANCE}."),
              *decide_lines,
              say((f"For {', '.join(both)}, both a and b matter: the strip is slanted, so a fit needs a and b in the "
                   "right combination." if both else "No measurement depends on both parameters at once."), "A")],
             figure="fig_decide_2d.png",
             drawn={"header": ["Measurement", "D(a); p", "D(b); p"],
                    "rows": [[l, f"{separations[k, 0]:.3f}; {p_values[k, 0]:.2g}", f"{separations[k, 1]:.3f}; "
                              f"{p_values[k, 1]:.2g}"] for k, l in enumerate(LABELS)]},
             notes="scipy.stats.ks_2samp on the values of a (or b) at the fitting and the other random points. "
                   f"Left: {LABELS[example]} and {'ab'[example_parameter]}, the pair with the largest D.")

    # --- 4. the real data: which parameter decides the fit, with 100 direct samples per mechanism
    group_file = pd.read_csv(TEST_DIR / "group.csv")
    u_all = group_file.uncertainty_2sigma.to_numpy()
    sources_all = group_file.source.to_numpy()
    group_size = {n: int(group_file[f"in_group {n}"].sum()) for n in NAMES}
    samples = {}
    for n in NAMES:
        saved = np.load(box_samples.sample_file(n))
        with np.errstate(invalid="ignore"):
            samples[n] = {"values": saved["values"], "rows": saved["rows"],
                          "fit": np.abs(saved["misses"]) <= u_all[None, :],
                          "seconds_per_point": float(np.sum(saved["batch_seconds"])) / len(saved["misses"]),
                          "workers": int(saved["workers"])}

    def parameter_label(row):
        p = parameters.loc[row]
        return f"{p.key.replace(' <=> ', ' = ')}, {p.kind}, {p.anchor_K:.0f} K"

    deciding = {}
    for n in NAMES:
        s = samples[n]
        limit = SIGNIFICANCE / len(s["rows"])                     # one test for each parameter: Bonferroni
        decided = np.full(s["fit"].shape[1], -1)
        tested = np.zeros(s["fit"].shape[1], dtype=bool)
        for i in range(s["fit"].shape[1]):
            fit_i = s["fit"][:, i]
            if min(fit_i.sum(), (~fit_i).sum()) < MIN_SPLIT:
                continue
            tested[i] = True
            results = [ks_2samp(s["values"][fit_i, j], s["values"][~fit_i, j]) for j in range(len(s["rows"]))]
            best = int(np.argmax([r.statistic for r in results]))
            if results[best].pvalue < limit:
                decided[i] = best
        deciding[n] = {"decided": decided, "tested": tested}
    d = deciding[DETAIL]
    rows_detail = samples[DETAIL]["rows"]
    count_by_parameter = np.bincount(d["decided"][d["decided"] >= 0], minlength=len(rows_detail))
    order = np.argsort(count_by_parameter)
    order = order[count_by_parameter[order] > 0]
    use_prosper_style()
    fig, ax = plt.subplots(figsize=(250 * MM, 120 * MM))
    ax.barh(np.arange(len(order)), count_by_parameter[order], color="white", edgecolor=COLOURS["black"], lw=3)
    ax.set_yticks(np.arange(len(order)), [parameter_label(rows_detail[j]) for j in order], fontsize=13)
    for y, j in enumerate(order):
        ax.text(count_by_parameter[j] + 2, y, str(count_by_parameter[j]), va="center", fontsize=14, fontweight="bold")
    ax.set_xlim(0, 1.15 * count_by_parameter.max())
    ax.set_xlabel("measurements whose fit this parameter decides")
    save(fig, str(OUT / "fig_decide_real"))
    plt.close(fig)
    parameter_counts = ", ".join(str(len(samples[n]["rows"])) + " in " + SHORT[n] for n in NAMES)
    lines = [say(f"The same test on the real data: {len(samples[DETAIL]['values'])} random points of the box per "
                 "mechanism, each a direct simulation of all 650 delays. The parameters are those of the laptop test "
                 f"of step 8a ({parameter_counts})."),
             say(f"A measurement is tested when it fits at {MIN_SPLIT} or more points and misses at {MIN_SPLIT} or more. "
                 "Its deciding parameter is the one with the largest D, if p is below "
                 f"{SIGNIFICANCE} / (number of parameters)."),
             say(f"The figure: {SHORT[DETAIL]}, the number of measurements that each parameter decides.")]
    for n in NAMES:
        dn = deciding[n]
        top = np.bincount(dn["decided"][dn["decided"] >= 0], minlength=len(samples[n]["rows"]))
        lines.append(eq(f"{SHORT[n]}: tested {int(dn['tested'].sum())}; one parameter decides {int((dn['decided'] >= 0).sum())}; "
                        f"most often: {parameter_label(samples[n]['rows'][int(np.argmax(top))])} ({int(top.max())})"))
    lines.append(say("A measurement that is tested but has no deciding parameter depends on several parameters "
                     "together, like the slanted strips of the two-parameter example.", "A"))
    deck.add("8a", "Box sampling. Which parameter decides the fit? (real data)",
             "With 650 measurements, which parameters decide which measurements fit?", lines,
             figure="fig_decide_real.png",
             table={"header": ["Mechanism", "Tested", "One parameter decides", "Several together", "Not tested"],
                    "rows": [[SHORT[n], str(int(deciding[n]["tested"].sum())), str(int((deciding[n]["decided"] >= 0).sum())),
                              str(int((deciding[n]["tested"] & (deciding[n]["decided"] < 0)).sum())),
                              str(int((~deciding[n]["tested"]).sum()))] for n in NAMES]},
             notes="deck/box_samples.py gives the samples; scipy.stats.ks_2samp for each measurement and parameter.")

    # --- 5. what the samples report on the real data
    use_prosper_style()
    fig, ax = plt.subplots(figsize=FIGURE_SIZE)
    jitter = np.random.default_rng(RANDOM_SEED)
    for row, n in enumerate(NAMES):
        c = samples[n]["fit"].sum(axis=1)
        ax.plot(c, row + jitter.uniform(-0.18, 0.18, len(c)), "o", color=COLOUR[n], ms=7, alpha=0.75)
    ax.set_yticks(range(len(NAMES)), [SHORT[n] for n in NAMES])
    ax.set_ylim(-0.6, len(NAMES) - 0.4)
    ax.set_xlim(0, len(u_all))
    ax.set_xlabel("measurements that fit at the point (of 650)")
    save(fig, str(OUT / "fig_samples_real"))
    plt.close(fig)
    source_rows = []
    for source in pd.unique(sources_all):
        rows_s = sources_all == source
        nowhere = [int((~samples[n]["fit"][:, rows_s].any(axis=0)).sum()) for n in NAMES]
        if sum(nowhere):
            source_rows.append([source.replace("_", " "), str(int(rows_s.sum()))] + [str(v) for v in nowhere])
    source_rows.sort(key=lambda r: -sum(int(v) for v in r[2:]))
    sources_shown = min(len(source_rows), EXAMPLE_ROWS)
    other_sources = len(source_rows) - sources_shown
    source_rows = source_rows[:sources_shown]
    lines = [say("Each dot is one random point: it is placed at the number of measurements that fit there."),
             *[eq(f"{SHORT[n]}: median {int(np.median(samples[n]['fit'].sum(axis=1)))}, best "
                  f"{int(samples[n]['fit'].sum(axis=1).max())} of 650; fit at no point: "
                  f"{int((~samples[n]['fit'].any(axis=0)).sum())}; fit at every point: "
                  f"{int(samples[n]['fit'].all(axis=0).sum())}") for n in NAMES],
             say(f"The table gives the {sources_shown} sources with the most measurements that fit at none of the "
                 f"{RANDOM_POINTS_REAL} points" + (f" ({other_sources} more sources have a few)" if other_sources else "")
                 + "."),
             say(f"This does not prove that no point of the box fits them. A measurement that fits in 1 % of the box "
                 f"is missed by all {RANDOM_POINTS_REAL} points with chance 0.99^{RANDOM_POINTS_REAL} = "
                 f"{0.99 ** RANDOM_POINTS_REAL:.0%}; and only the parameters of the laptop test move. The walk of Part 2 "
                 "agrees: of these measurements, it fits "
                 + ", ".join(f"{int((~samples[n]['fit'].any(axis=0) & group_file[f'in_group {n}'].to_numpy()).sum())} "
                             f"({SHORT[n]})" for n in NAMES) + " at its start point."),
             say("What the samples report is real: these are direct simulations. But each number is about one point "
                 "or one measurement at a time.", "A")]
    deck.add("8a", "Box sampling. What the samples report (real data)",
             "How many measurements fit at the random points, and which fit at none of them?", lines,
             figure="fig_samples_real.png",
             table={"header": ["Source", "Measurements"] + [f"Fit at no point: {SHORT[n]}" for n in NAMES],
                    "rows": source_rows},
             notes="deck/box_samples.py: 100 uniform points of the box of the step-8a laptop test for each mechanism.")

    # --- 6. can we read the k range off the samples?
    shown_sets = [s for s in ["A", "B", "C", "AB", "AC", "BC", "ABC"]
                  if np.all([random_fit[:, LABELS.index(c)] for c in s], axis=0).any()]
    use_prosper_style()
    fig, axes = plt.subplots(1, 2, figsize=WIDE_FIGURE_SIZE, sharey=True)
    range_rows = []
    for j, (ax, name_of) in enumerate(zip(axes, "ab")):
        ax.plot([bk["low"][j], bk["high"][j]], [len(shown_sets)] * 2, color=COLOURS["black"], lw=8,
                solid_capstyle="butt")
        for y, s in enumerate(shown_sets):
            chosen = np.all([random_fit[:, LABELS.index(c)] for c in s], axis=0)
            values = random_steps[chosen, j]
            ax.plot([values.min(), values.max()], [y, y], color=COLOURS["black"], lw=5, solid_capstyle="butt")
            ax.plot(values, [y] * len(values), "|", color=COLOURS["black"], ms=16, mew=2)
            if j == 0:
                range_rows.append([s, str(int(chosen.sum()))])
            range_rows[y].append(f"only {fmt(values.min())} (one point)" if len(values) == 1 else
                                 f"{fmt(values.min())} to {fmt(values.max())}")
        ax.set_yticks(range(len(shown_sets) + 1), [f"{s} fits" for s in shown_sets] + ["allowed"])
        ax.set_xlim(bk["low"][j] - 0.05, bk["high"][j] + 0.05)
        ax.set_xlabel(f"{name_of} = change of ln k" + ("0(Ar)" if j == 0 else ""))
    save(fig, str(OUT / "fig_sample_ranges"))
    plt.close(fig)
    deck.add("8a", f"Box sampling. Can we read the k range off the samples? ({SHORT[DETAIL]})",
             "Which values of a and b fit, according to the samples?",
             [say("For each set of measurements, the bar spans the values of a (left) and b (right) at the random "
                  "points that fit every measurement of the set. The ticks are the points."),
              say("One measurement alone leaves a wide range: many values of a fit A, if b is free to follow."),
              say(f"The values that fit A, B and C at once come from {int(random_fit.all(axis=1).sum())} point(s): one "
                  "point is not a range. To know the range we need many points where all three fit together, and "
                  f"they are only {points_all_fit / bk_all.size:.1%} of the box ({points_all_fit} of the {bk_all.size} direct grid "
                  "points)."),
              say("And if no point fits every measurement, which measurements must fit together? That is the next "
                  "question: the group.", "A")],
             figure="fig_sample_ranges.png",
             drawn={"header": ["Drawn", "Values", "Style"],
                    "rows": [["allowed range", f"a {fmt(bk['low'][0])} to {fmt(bk['high'][0])}; b {fmt(bk['low'][1])} "
                              f"to {fmt(bk['high'][1])}", "thick bar, top"]]
                    + [[f"{r[0]} fits", f"a {r[2]}; b {r[3]}", "bar and ticks"] for r in range_rows]},
             notes="The same random points as the earlier slides of Part 1.")

    # --- a point's own set (an outcome) and a required set (a rule chosen first)
    example_points = []
    for name_of_set in ("ABC", "AB", "B"):
        found_at = np.flatnonzero(random_set == name_of_set)
        if len(found_at):
            i = int(found_at[0])
            example_points.append(eq(f"point ({fmt(random_steps[i, 0])}, {fmt(random_steps[i, 1])}): misses/u "
                                     + ", ".join(f"{l} {signed(v, 2)}" for l, v in zip(LABELS, random_miss[i] / u))
                                     + f" → fits {'nothing' if name_of_set == 'none' else name_of_set}"))
    combo_counts = sorted(((s, int((random_set == s).sum())) for s in set_order if (random_set == s).any()),
                          key=lambda c: -c[1])
    use_prosper_style()
    fig, (ax_bar, ax_dots) = plt.subplots(2, 1, figsize=FIGURE_SIZE, sharex=True,
                                          gridspec_kw={"height_ratios": [3, 1.4]})
    positions = np.arange(len(combo_counts))
    ax_bar.bar(positions, [c for _, c in combo_counts], width=0.6, color="white", edgecolor=COLOURS["black"], lw=3)
    for x, (_, c) in zip(positions, combo_counts):
        ax_bar.text(x, c + 2, str(c), ha="center", va="bottom", fontsize=16, fontweight="bold")
    ax_bar.set_ylim(0, 1.2 * max(c for _, c in combo_counts))
    ax_bar.set_ylabel(f"points (of {RANDOM_POINTS_2D})")
    for x, (s, _) in zip(positions, combo_counts):
        members = [LABELS.index(c) for c in s if c in LABELS]
        if len(members) > 1:
            ax_dots.plot([x, x], [min(members), max(members)], color=COLOURS["black"], lw=4, zorder=1)
        for row, l in enumerate(LABELS):
            ax_dots.plot(x, row, "o", ms=18, zorder=2, color=COLOUR[l] if row in members else "#DDDDDD",
                         mec=COLOURS["black"] if row in members else "#DDDDDD", mew=2)
    ax_dots.set_yticks(range(len(LABELS)), LABELS)
    ax_dots.set_ylim(len(LABELS) - 0.4, -0.6)
    ax_dots.set_xticks(positions, ["none" if s == "none" else s for s, _ in combo_counts])
    ax_dots.set_xlabel("the combination that fits at the point")
    save(fig, str(OUT / "fig_combinations_2d"))
    plt.close(fig)
    deck.add("8a", f"Box sampling. A point's own set and a required set ({SHORT[DETAIL]})",
             "What is the difference between the set that a point fits and the set that must fit together?",
             [head("A point's own set: an outcome."),
              say("Simulate one point and look which measurements fit there. The set comes out of the point:"),
              *example_points,
              say(f"Each point reports its own set. The figure counts the points of each combination: "
                  f"{len(set(random_set))} combinations among the {RANDOM_POINTS_2D} points, and only "
                  f"{int((random_set == 'ABC').sum())} point for A, B and C together."),
              head("A required set: a rule that we choose first."),
              say("Choose a list of measurements, then keep only the points that fit every measurement of the list. The "
                  "range of a is the spread of a over the kept points. The table: each rule keeps other points and "
                  "gives another range."),
              say("So 'the range of a' has a meaning only after the required set is fixed, and the points cannot fix "
                  "it, because each point reports a different set. The group is the required set that we choose "
                  "(next slide).", "A")],
             table={"header": ["Required set: each kept point fits…", "Points kept (of 200)", "Range of a", "Range of b"],
                    "rows": range_rows},
             figure="fig_combinations_2d.png",
             drawn={"header": ["Combination", "Points"], "rows": [[s, str(c)] for s, c in combo_counts]},
             notes="The same random points as the earlier slides of Part 1. The figure is an UpSet plot: each bar is "
                   "one combination, and the dots below name its measurements.")

    # --- the group: the 8 sets of GRI, tested by direct simulation
    gri_a, gri_b, gri_ln = direct_grid(CONFLICT, gri["low"], gri["high"])
    gri_fits = np.abs(gri_ln - ln_meas[None, None, :]) <= u[None, None, :]
    set_rows = []
    for size in (3, 2, 1, 0):
        for subset in itertools.combinations(range(3), size):
            members = list(subset)
            direct = int(np.logical_and.reduce([gri_fits[:, :, i] for i in members]).sum()) if members else gri_fits[:, :, 0].size
            set_rows.append(["".join(LABELS[i] for i in members) or "empty set", str(size), str(direct)])
    largest = next(r for r in set_rows if int(r[2]) > 0)
    lines = [say("A group is a set of measurements that one point (a, b) fits all at once: |miss_i| ≤ u_i for each "
                 "member i."),
             say("Why we need it: a range has a meaning only for a required set (previous slide). As the required "
                 "set we take the largest set that fits at some point, because a left-out measurement is data that the "
                 "ranges do not use."),
             say(f"In {SHORT[DETAIL]}, A, B and C fit together (Part 1). In {SHORT[CONFLICT]}, the table tests all "
                 f"2³ = 8 sets on an even grid over the box of {SHORT[CONFLICT]}, built as on the grid slide "
                 f"({GRID_POINTS} × {GRID_POINTS} = {gri_fits[:, :, 0].size} points, each simulated directly):"),
             say(f"No grid point fits A, B and C; the largest set that fits is {largest[0]} ({largest[2]} grid points). "
                 "So the group of GRI leaves one measurement out, and the report gives its miss. No uncertainty is "
                 "changed.", "A"),
             say("With 650 measurements there are 2^650 ≈ 10^196 sets: no computer can test them one by one, and the "
                 "samples cannot show which one fits (next slide).")]
    deck.add("8a", f"Step 8a. What is a group? ({SHORT[CONFLICT]})",
             "If no point fits every measurement, which measurements must fit together?", lines,
             table={"header": ["Set", "Size", f"Grid points that fit all (of {gri_fits[:, :, 0].size}), direct"],
                    "rows": set_rows},
             notes="direct_grid: 21 × 21 direct simulations over the box of GRI.")

    # --- 7. what goes wrong with box sampling (real data, direct)
    use_prosper_style()
    fig, ax = plt.subplots(figsize=FIGURE_SIZE)
    sampling_facts = {}
    for n in NAMES:
        fit = samples[n]["fit"]
        alive, shares, remaining, picked = np.arange(len(fit)), [1.0], list(range(fit.shape[1])), []
        while len(alive) and remaining:
            counts = fit[alive][:, remaining].sum(axis=0)
            best = remaining.pop(int(np.argmax(counts)))
            picked.append(best)
            alive = alive[fit[alive, best]]
            shares.append(len(alive) / len(fit))
        left = np.round(np.array(shares) * len(fit)).astype(int)
        ax.step(np.arange(len(left)), left, where="post", color=COLOUR[n], ls=STYLE[n], lw=OUTLINE_PT, label=SHORT[n])
        often = np.flatnonzero(fit.mean(axis=0) >= OFTEN)
        together = fit[:, often].T.astype(int) @ fit[:, often].astype(int)
        best_point = int(np.argmax(fit.sum(axis=1)))
        sampling_facts[n] = {"distinct": len({r.tobytes() for r in np.packbits(fit, axis=1)}), "points": len(fit),
                             "never_together": int(np.triu(together == 0, 1).sum()), "left": left,
                             "last_two": int(np.flatnonzero(left >= 2)[-1]), "last_one": int(np.flatnonzero(left >= 1)[-1]),
                             "median": int(np.median(fit.sum(axis=1))), "best": int(fit.sum(axis=1).max()),
                             "share_best": int(fit[:, fit[best_point]].all(axis=1).sum()) - 1,
                             "seconds": samples[n]["seconds_per_point"], "workers": samples[n]["workers"],
                             "picked": picked}
    burke_facts = sampling_facts[DETAIL]
    for k in READOUTS:
        ax.plot(k, burke_facts["left"][k], "o", color=COLOURS["black"], ms=11, mfc="white", mew=3, zorder=6)
        tag(ax, (k + 8, burke_facts["left"][k] + 3), f"{k}: {burke_facts['left'][k]}")
    ax.set_xlabel("measurements in the list (all must fit)")
    ax.set_ylabel("random points that fit the whole list")
    ax.set_ylim(-3, len(samples[DETAIL]["fit"]) + 5)
    ax.legend(loc="upper right", frameon=False)
    save(fig, str(OUT / "fig_sampling_fails"))
    plt.close(fig)
    # a small, readable piece of the real data: a few points, one measurement of each source
    fit = samples[DETAIL]["fit"]
    share = fit.mean(axis=0)
    shown_columns = []
    for source in pd.unique(sources_all):
        candidates = np.flatnonzero((sources_all == source) & (share >= SHOWN_SHARE[0]) & (share <= SHOWN_SHARE[1]))
        if len(candidates):
            shown_columns.append(int(candidates[np.argmin(np.abs(share[candidates] - 0.5))]))
    piece = fit[:SHOWN_POINTS][:, shown_columns]
    required, alive = [], np.arange(len(fit))                  # the combination we fix: greedy over all 100 points
    for _ in range(REQUIRED_SHOWN):
        counts = [fit[alive, c].sum() if c not in required else -1 for c in shown_columns]
        required.append(shown_columns[int(np.argmax(counts))])
        alive = alive[fit[alive, required[-1]]]
    required_at = [shown_columns.index(c) for c in required]
    kept = piece[:, required_at].all(axis=1)
    use_prosper_style()
    fig, ax = plt.subplots(figsize=(170 * MM, 125 * MM))
    for j in required_at:
        ax.add_patch(plt.Rectangle((j, 0), 1, SHOWN_POINTS, color=COLOURS["blue"], alpha=0.25, lw=0, zorder=0))
    for i in range(SHOWN_POINTS):
        for j in range(len(shown_columns)):
            ax.add_patch(plt.Rectangle((j + 0.12, i + 0.12), 0.76, 0.76, zorder=2,
                                       facecolor=COLOURS["black"] if piece[i, j] else "white",
                                       edgecolor=COLOURS["black"], lw=1.5))
        ax.text(len(shown_columns) + 0.3, i + 0.5, f"{int(piece[i].sum())}", va="center", fontsize=17)
        ax.text(len(shown_columns) + 1.4, i + 0.5, "kept" if kept[i] else "out", va="center", fontsize=17,
                fontweight="bold", color=COLOURS["blue"] if kept[i] else COLOURS["vermilion"])
    ax.set_xlim(0, len(shown_columns) + 3.0)
    ax.text(len(shown_columns) + 0.3, -0.25, "fits", fontsize=15, fontweight="bold")
    ax.set_ylim(SHOWN_POINTS, 0)
    ax.set_xticks(np.arange(len(shown_columns)) + 0.5,
                  [f"{sources_all[c].replace('_', ' ')}, {group_file.temperature_K[c]:.0f} K" for c in shown_columns],
                  rotation=60, ha="left", fontsize=14)
    ax.xaxis.tick_top()
    ax.set_yticks(np.arange(SHOWN_POINTS) + 0.5, [f"point {i + 1}" for i in range(SHOWN_POINTS)], fontsize=17)
    ax.tick_params(length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)
    save(fig, str(OUT / "fig_fit_piece"))
    plt.close(fig)
    all_kept = int(fit[:, required].all(axis=1).sum())
    deck.add("8a", f"Box sampling. Each point fits its own combination ({SHORT[DETAIL]})",
             "Do the random points fit the same measurements, or each their own?",
             [say(f"A small piece of the real data: the first {SHOWN_POINTS} of the {len(fit)} random points (rows; each "
                  f"is a value for each of the {len(samples[DETAIL]['rows'])} parameters) and one measurement of each "
                  f"source (columns). Black: the measurement fits at that point."),
              say("1. Each row has its own pattern: the points fit "
                  + ", ".join(str(int(v)) for v in piece.sum(axis=1)) + f" of these {len(shown_columns)} measurements, "
                  "each point a different combination."),
              say(f"2. Fix a combination: the {REQUIRED_SHOWN} shaded columns. A point is kept only if it is black in "
                  f"every shaded column: {int(kept.sum())} of these {SHOWN_POINTS} points are kept."),
              *([say(f"Point {int(np.argmax(piece.sum(axis=1))) + 1} fits the most ({int(piece.sum(axis=1).max())} of "
                     f"{len(shown_columns)}), but it is out: fitting many measurements is not fitting the fixed ones.")]
                if not kept[int(np.argmax(piece.sum(axis=1)))] else []),
              say(f"3. Over all {len(fit)} points, {all_kept} fit these {REQUIRED_SHOWN} measurements together. The "
                  "longer the combination, the fewer points are kept (next slide): "
                  + "; ".join(f"{k} measurements → {burke_facts['left'][k]} points" for k in READOUTS if k > 1) + "."),
              say("So we first fix the combination (the group), and then select the points that fit all of it.", "A")],
             figure="fig_fit_piece.png",
             drawn={"header": ["Drawn", "Values", "Style"],
                    "rows": [["columns", "one measurement of each source that fits at "
                              f"{SHOWN_SHARE[0]:.0%} to {SHOWN_SHARE[1]:.0%} of the points (the one nearest 50 %)",
                              "labels at the top"],
                             ["fixed combination", ", ".join(f"{sources_all[c].replace('_', ' ')} "
                                                              f"{group_file.temperature_K[c]:.0f} K" for c in required),
                              "blue columns"],
                             ["fits", f"{int(piece.sum())} of {piece.size} cells", "black square"]]},
             notes="The combination is chosen greedily over all 100 points: each time the measurement that keeps the "
                   "most points. deck/box_samples.py gives the samples.")

    # every combination of the shown measurements, tested on all 100 points; the best combination of each size
    full = fit[:, shown_columns]
    combination_size, combination_points, best_members = [], [], {}
    for mask in range(1, 2 ** len(shown_columns)):
        members = [j for j in range(len(shown_columns)) if mask >> j & 1]
        points = int(full[:, members].all(axis=1).sum())
        combination_size.append(len(members))
        combination_points.append(points)
        if len(members) not in best_members or points > best_members[len(members)][1]:
            best_members[len(members)] = (members, points)
    combination_size, combination_points = np.array(combination_size), np.array(combination_points)
    sizes = np.arange(1, len(shown_columns) + 1)
    nested, alive = [], np.arange(len(fit))                    # nested combinations: each adds the measurement
    while len(nested) < len(shown_columns):                    # that keeps the most points
        remaining = [j for j in range(len(shown_columns)) if j not in nested]
        counts = [full[alive, j].sum() for j in remaining]
        nested.append(remaining[int(np.argmax(counts))])
        alive = alive[full[alive, nested[-1]]]
    reach = np.cumprod(full[:, nested], axis=1).sum(axis=1)    # the longest nested combination each point fits
    nested_points = [int((reach >= k).sum()) for k in sizes]
    groups_by_reach = [(k, np.flatnonzero(reach == k) + 1) for k in sizes[::-1] if (reach == k).any()]
    short_names = [f"{sources_all[c].replace('_', ' ')}, {group_file.temperature_K[c]:.0f} K" for c in shown_columns]
    use_prosper_style()
    fig, (ax_dots, ax_grid) = plt.subplots(2, 1, figsize=(250 * MM, 190 * MM), sharex=True,
                                          gridspec_kw={"height_ratios": [len(shown_columns), len(groups_by_reach) + 2.6]})
    for x in range(len(sizes)):
        members = nested[:x + 1]
        if len(members) > 1:
            ax_dots.plot([x + 0.5, x + 0.5], [min(members) + 0.5, max(members) + 0.5], color=COLOURS["black"], lw=3,
                         zorder=1)
        for row in range(len(shown_columns)):
            ax_dots.plot(x + 0.5, row + 0.5, "o", ms=9, zorder=2,
                         color=COLOURS["vermilion"] if row == nested[x] else COLOURS["black"] if row in members
                         else "#DDDDDD")
    ax_dots.set_ylim(len(shown_columns), 0)
    ax_dots.set_yticks(np.arange(len(shown_columns)) + 0.5, short_names, fontsize=12)
    ax_dots.set_title("combination: black dots; red: the one added", fontsize=14)
    row_labels = []
    for i, (k, points) in enumerate(groups_by_reach):
        for x in range(len(sizes)):
            ax_grid.add_patch(plt.Rectangle((x + 0.1, i + 0.12), 0.8, 0.76, zorder=2, edgecolor=COLOURS["black"],
                                            facecolor=COLOURS["black"] if x < k else "white", lw=1.5))
        row_labels.append(("point " if len(points) == 1 else "points ") + ", ".join(str(v) for v in points))
    none_row = len(groups_by_reach)
    for x in range(len(sizes)):
        ax_grid.add_patch(plt.Rectangle((x + 0.1, none_row + 0.12), 0.8, 0.76, zorder=2, edgecolor=COLOURS["black"],
                                        facecolor="white", lw=1.5))
    row_labels.append(f"the other {int((reach == 0).sum())} points")
    for x, count in enumerate(nested_points):
        ax_grid.text(x + 0.5, none_row + 1.7, str(count), ha="center", va="center", fontsize=15, fontweight="bold",
                     color=COLOURS["blue"])
    ax_grid.text(len(sizes) + 0.2, none_row + 1.7, f"of {len(fit)}", va="center", fontsize=14, fontweight="bold",
                 color=COLOURS["blue"])
    ax_grid.set_ylim(none_row + 2.4, 0)
    ax_grid.set_yticks(np.arange(none_row + 1) + 0.5, row_labels, fontsize=12)
    ax_grid.set_xlim(0, len(sizes) + 1.3)
    ax_grid.set_xticks(np.arange(len(sizes)) + 0.5, [str(k) for k in sizes], fontsize=14)
    ax_grid.set_xlabel("measurements in the combination")
    for axis in (ax_dots, ax_grid):
        axis.tick_params(length=0)
        for spine in axis.spines.values():
            spine.set_visible(False)
    save(fig, str(OUT / "fig_all_combinations"))
    plt.close(fig)
    best_text = "; ".join(f"{k}: {best_members[k][1]}" for k in (1, 5, 8, len(shown_columns)))
    deck.add("8a", f"Box sampling. Which points fit each combination? ({SHORT[DETAIL]})",
             "As a combination grows, which points still fit it?",
             [say(f"Each column is a combination of the {len(shown_columns)} measurements of the previous slide. "
                  "Column 1 has one measurement; each next column adds one more (red dot at the top), the one that "
                  "keeps the most points."),
              say(f"Each row is a group of the {len(fit)} random points, named by number. A black cell: these points fit "
                  "every measurement of that column's combination. Row by row, the points stop at a later column."),
              say("The blue numbers count the black cells of each column, that is, the points that fit the whole "
                  "combination:"),
              eq("; ".join(f"{k}: {nested_points[k - 1]}" for k in (1, 2, 5, 8, 10, len(shown_columns)))),
              say(f"Every point that fits a long combination also fits the shorter ones, but not the other way. Only "
                  f"points {', '.join(str(v) for v in groups_by_reach[0][1])} fit all {len(shown_columns)}."),
              say(f"A better choice of combination does not help much: the best of all {len(combination_size):,} "
                  f"combinations of each size keeps {best_text} points."),
              say("Thus a combination with many measurements is fitted by few random points, and with 650 measurements "
                  "by almost none (next slide). We must fix the combination first, and then search for points that fit "
                  "it.", "A")],
             figure="fig_all_combinations.png",
             drawn={"header": ["Column", "Measurement added", "Points that fit the combination",
                               "Best combination of this size (of all)"],
                    "rows": [[str(k), short_names[nested[k - 1]], str(nested_points[k - 1]), str(best_members[k][1])]
                             for k in sizes]},
             notes="The same 100 direct points. Each column keeps the earlier measurements and adds the one that keeps "
                   "the most points. The last column of the table tests all combinations of each size.", full=True)

    deck.add("8a", "Box sampling. Many measurements fit, but not the same ones",
             "How many random points fit the same list of measurements?",
             [say(f"Each random point fits many measurements: in {SHORT[DETAIL]} the median point fits "
                  f"{burke_facts['median']} of 650, the best {burke_facts['best']}. But a range needs many points that fit "
                  "the same measurements, all at once."),
              say("The figure counts them. Make a list of measurements, one at a time (each time the one that keeps the "
                  "most points), and count the random points that fit every measurement of the list:"),
              eq(f"{SHORT[DETAIL]}: " + "; ".join(f"{k} in the list → {burke_facts['left'][k]} points" for k in READOUTS)),
              say(f"From {burke_facts['last_two'] + 1} measurements on, at most one point fits the whole list "
                  f"({SHORT[DETAIL]}). The best point fits {burke_facts['best']} measurements, and {burke_facts['share_best']} "
                  "other points fit all of them."),
              say("Glarborg and GRI behave the same (curves): at most one point fits the whole list from "
                  + ", ".join(f"{f['last_two'] + 1} ({SHORT[n]})" for n, f in sampling_facts.items() if n != DETAIL)
                  + " measurements on."),
              say("So the samples give a range only for short lists, from a few points. Part 2 finds points where "
                  + ", ".join(f"{group_size[n]} ({SHORT[n]})" for n in NAMES) + " measurements fit together.", "A")],
             figure="fig_sampling_fails.png",
             drawn={"header": ["Mechanism", "Points that fit the whole list, by length of the list", "Style"],
                    "rows": [[SHORT[n], "; ".join(f"{k}: {f['left'][k]}" for k in READOUTS if k < len(f["left"]))
                              + f"; one point or none from {f['last_two'] + 1}", f"{STYLE[n]} line"]
                             for n, f in sampling_facts.items()]},
             notes="The same 100 direct points per mechanism as the earlier slides. The list is built greedily: each time "
                   "the measurement that keeps the most points.")
    lines = [say("1. Each point fits a different set: "
                 + ", ".join(f"{f['distinct']} different sets among {f['points']} points ({SHORT[n]})"
                             for n, f in sampling_facts.items()) + "."),
             say(f"2. Fitting separately is not fitting together. Pairs of measurements that each fit at {OFTEN:.0%} or "
                 "more of the points, but never at the same point: "
                 + ", ".join(f"{f['never_together']} ({SHORT[n]})" for n, f in sampling_facts.items()) + "."),
             say(f"3. Few points fit the same list: from {burke_facts['last_two'] + 1} measurements on, one point or none "
                 f"({SHORT[DETAIL]}, previous slide). One point is not a range."),
             say(f"4. The cost. One point = 650 delays = {burke_facts['seconds']:.0f} s on {burke_facts['workers']} "
                 f"processes ({SHORT[DETAIL]}, measured). {LINEAR_SAMPLES:,} points = "
                 f"{burke_facts['seconds'] * LINEAR_SAMPLES / 86400:.0f} days."),
             say(f"5. With two parameters, the points where all fit were {points_all_fit / bk_all.size:.1%} of the box, "
                 f"and 1 of {RANDOM_POINTS_2D} random points found them. Each more parameter that the data fix makes "
                 "this share smaller."),
             say("Box sampling waits for luck. Part 2 does not wait: it starts at one point and moves, step by step, "
                 "toward points where more measurements fit.", "A")]
    deck.add("8a", "Box sampling. What goes wrong", "Why can the samples not find the measurements that fit together?",
             lines, notes="Summary of Part 1.")

    # --- PART 2 divider and the linear view of how small the group's region is (shown after the walk)
    deck.add("8a", "Part 2. Walk to the group", "How do we find points where many measurements fit together?",
             [say("Box sampling waits for luck. The walk does not: it starts at the published point and moves, one step "
                  "at a time, to a nearby point where more measurements fit."),
              say("Each step needs a few new tools. Each tool appears when the walk needs it: the sensitivities S, the "
                  "linear model, the strip edges, the trust square, the solver, the direct check, and the middle."),
              say("The walk ends at a point where the most measurements fit together: their set is the group.", "A")])
    group_size_text = {n: group_size[n] for n in NAMES}
    fractions = {n: shrinking_fraction(n)[0] for n in NAMES}
    floor = 0.5 / LINEAR_SAMPLES
    use_prosper_style()
    fig, ax = plt.subplots(figsize=FIGURE_SIZE)
    for n in NAMES:
        f = fractions[n]
        positive = f > 0
        ax.plot(np.flatnonzero(positive), f[positive], color=COLOUR[n], ls=STYLE[n], lw=OUTLINE_PT, label=SHORT[n])
        if not positive[-1]:
            ax.plot(len(f) - 1, floor, "X", color=COLOUR[n], ms=16, mec="white", zorder=6)
    ax.set_yscale("log")
    ax.set_ylim(floor / 2, 1.5)
    ax.axhline(1 / LINEAR_SAMPLES, color=COLOURS["black"], lw=2, ls=":")
    ax.set_xlabel("group measurements required")
    ax.set_ylabel("share of the $10^6$ points left")
    ax.legend(loc="lower left", frameon=False)
    save(fig, str(OUT / "fig_group_share"))
    plt.close(fig)
    lines = [say("Part 1 showed, with 100 direct points, that random points cannot find the group. With the linear "
                 f"model we can score many more points: {LINEAR_SAMPLES:,} random points of the box, with the linear "
                 "model at the start point of the walk."),
             say("Keep the points where the first measurement of the group fits, then the points where the second "
                 "also fits, and so on (each time the measurement that keeps the most points). The share that is left:")]
    for n in NAMES:
        f = fractions[n]
        end = (f"0 after {len(f) - 1} of its {group_size_text[n]}" if f[-1] == 0 else
               f"{f[-1]:.1e} after all {group_size_text[n]}")
        lines.append(eq(f"{SHORT[n]}: 1 measurement {f[1]:.0%}; 50 together {f[min(50, len(f) - 1)]:.0%}; {end}"))
    lines.append(say("The walk found a point where the whole group fits. That part of the box is much smaller than "
                     "one millionth of it: random points cannot hit it.", "A"))
    deck.add("8a", "Step 8a. How small is the part of the box where the group fits? (linear model)",
             "Why did the random points of Part 1 never find the group?", lines, figure="fig_group_share.png",
             drawn={"header": ["Mechanism", "Group", "Curve ends at"],
                    "rows": [[SHORT[n], str(group_size_text[n]), f"k = {len(fractions[n]) - 1}"] for n in NAMES]},
             notes="shrinking_fraction in this script; results/start_point_test.")

    direct_counts = {n: samples[n]["fit"].sum(axis=1) for n in NAMES}

    # ---- 8a. the walk: from the published point, step by step (two parameters) -----------------------------------------
    sb = search[DETAIL]
    kept_path = [p for p in sb["path"] if p["kept"]]
    rounds_used = max(p["round"] for p in sb["path"])

    def fit_set(misses):
        return "".join(l for l, z in zip(LABELS, np.abs(misses) <= u) if z) or "nothing"

    worst = np.max(np.abs(bk_ln - ln_meas[None, None, :]) / u[None, None, :], axis=2)   # all fit where worst <= 1
    # ---- 8a. the miss of A in 3-D: height, downhill, strip and (step 7) the flat plane of the linear model ---------------
    first_try = sb["path"][0]
    published = first_try["from"]
    miss_A, S_A, u_A = first_try["from_misses"][0], first_try["S"][0], u[0]
    height_A = (bk_ln[:, :, 0] - ln_meas[0]) / u_A                    # miss of A / u on the direct grid
    grid_A, grid_B = np.meshgrid(bk_a, bk_b, indexing="ij")
    floor_A = np.floor(height_A.min()) - 2
    top_A = np.ceil(height_A.max())
    published_height = miss_A / u_A
    in_band = np.abs(height_A) <= 1
    a_colour = COLOUR["A"]

    def published_marker(ax, floor, label_shift):
        ax.plot([published[0]] * 2, [published[1]] * 2, [floor, published_height], color=COLOURS["black"], lw=2,
                ls=":", zorder=6)
        ax.plot(*published, floor, "o", color=COLOURS["black"], ms=9, zorder=6)
        ax.plot(*published, published_height, "o", color=COLOURS["black"], mfc="white", mew=3, ms=13, zorder=9)
        tag3d(ax, (published[0], published[1], published_height + label_shift),
              f"published point (0, 0)\nmiss = {signed(published_height, 2)} u")

    # slide 1: the miss as a height
    use_prosper_style()
    fig = plt.figure(figsize=(250 * MM, 150 * MM))
    ax = surface_axes(fig, 111, "miss of A / u")
    ax.plot_surface(grid_A, grid_B, height_A, facecolors=band_faces(height_A, a_colour), edgecolor=COLOURS["black"],
                    linewidth=0.3, shade=False, zorder=1)
    band_outline(ax, bk["low"], bk["high"])
    published_marker(ax, floor_A, 3)
    high_cell = np.unravel_index(np.argmax(height_A), height_A.shape)
    low_cell = np.unravel_index(np.argmin(height_A), height_A.shape)
    tag3d(ax, (bk_a[high_cell[0]], bk_b[high_cell[1]], height_A[high_cell] + 1), "delay too long\n(miss > +u)",
          ha="center", va="bottom")
    tag3d(ax, (bk_a[low_cell[0]], bk_b[low_cell[1]], height_A[low_cell] + 4), "delay too short\n(miss < −u)",
          ha="center", va="bottom")
    ax.set_zlim(floor_A, top_A)
    fig.legend(handles=[Patch(fc=a_colour, ec=COLOURS["black"], label="A fits: −u ≤ miss ≤ +u"),
                        Patch(fc=SURFACE_GREY, ec=COLOURS["black"], label="A does not fit"),
                        plt.Line2D([], [], color=COLOURS["black"], lw=2, ls="--", label="the levels −u and +u")],
               loc="upper center", ncol=3, frameon=False, fontsize=14)
    save(fig, str(OUT / "fig_A3d_height"))
    plt.close(fig)
    deck.add("8a", f"Step 8a. The miss of A in 3-D: a height over the box ({SHORT[DETAIL]})",
             "What does the miss of A look like over the whole allowed box?",
             [say("The floor is the allowed box of the two parameters a and b. Above each point (a, b) the height is "
                  "the miss of A at that point, in units of its uncertainty u:"),
              eq("height = miss / u = (ln τ_model(a, b) − ln τ_measured) / u", "A"),
              say(f"The surface comes from the {len(bk_a)} × {len(bk_b)} direct simulations of the grid (Part 1). "
                  f"It goes from {signed(height_A.min(), 1)} u to {signed(height_A.max(), 1)} u."),
              say("A fits where the height is between −1 and +1: between the two dashed levels. There the surface is "
                  f"coloured. That is {in_band.mean():.0%} of the grid points."),
              say(f"The published point stands at {signed(published_height, 2)} u: the delay of A is too long. To fit "
                  "A, the walk must go down to the coloured part of the surface.", "A")],
             figure="fig_A3d_height.png", full=True,
             drawn={"header": ["Drawn", "Values"],
                    "rows": [["surface", f"miss of A / u on the {len(bk_a)} × {len(bk_b)} direct grid"],
                             ["coloured faces", "|miss| ≤ u: A fits"],
                             ["dashed rectangles", "miss = −u and miss = +u"],
                             ["white circle", f"published point (0, 0): {signed(published_height, 2)} u"]]},
             notes="direct_grid() of this script; the same simulations as the grid of Part 1.")

    # slide 2: downhill, and how far (rise over run), with a direct cut along the downhill direction
    S_length = float(np.linalg.norm(S_A))
    downhill = -np.sign(miss_A) * S_A / S_length
    step_A = pull(miss_A, S_A, u_A)
    run_A = float(np.linalg.norm(step_A))
    rise_A = (abs(miss_A) - u_A) / u_A
    landing = published + step_A
    landing_height = (runs.ln_tau(DETAIL, landing)[0] - ln_meas[0]) / u_A
    cut = np.array([(runs.ln_tau(DETAIL, published + t * downhill)[0] - ln_meas[0]) / u_A for t in CUT_DISTANCES])
    use_prosper_style()
    fig = plt.figure(figsize=(320 * MM, 140 * MM))
    ax = surface_axes(fig, 121, "miss of A / u")
    window = (np.abs(bk_a - published[0]) <= SURFACE_ZOOM)[:, None] & (np.abs(bk_b - published[1]) <= SURFACE_ZOOM)[None, :]
    rows_in, cols_in = np.flatnonzero(window.any(axis=1)), np.flatnonzero(window.any(axis=0))
    zoom = np.ix_(rows_in, cols_in)
    zoom_floor = np.floor(height_A[zoom].min()) - 1
    ax.plot_surface(grid_A[zoom], grid_B[zoom], height_A[zoom], facecolors=band_faces(height_A[zoom], a_colour),
                    edgecolor=COLOURS["black"], linewidth=0.4, shade=False, alpha=0.75, zorder=1)
    band_outline(ax, (bk_a[rows_in[0]], bk_b[cols_in[0]]), (bk_a[rows_in[-1]], bk_b[cols_in[-1]]))
    ax.plot([published[0], landing[0]], [published[1], landing[1]], [published_height] * 2, color=COLOURS["black"],
            lw=4, zorder=8)
    ax.plot([landing[0]] * 2, [landing[1]] * 2, [published_height, 1], color=COLOURS["black"], lw=4, zorder=8)
    ax.plot([published[0], landing[0]], [published[1], landing[1]], [published_height, 1], color=a_colour, lw=4,
            ls="--", zorder=8)
    ax.plot(*landing, landing_height, "o", color=a_colour, mec=COLOURS["black"], ms=12, zorder=9)
    ax.plot([published[0], landing[0]], [published[1], landing[1]], [zoom_floor] * 2, color=COLOURS["black"], lw=4,
            zorder=8)
    tag3d(ax, (landing[0], landing[1], zoom_floor), "downhill\n= against S ", ha="right", va="top", fontsize=14)
    tag3d(ax, (published[0], published[1], published_height + 2), "published point", ha="left", va="bottom",
          fontsize=14)
    ax.plot([published[0]] * 2, [published[1]] * 2, [zoom_floor, published_height], color=COLOURS["black"], lw=2,
            ls=":")
    ax.plot(*published, published_height, "o", color=COLOURS["black"], mfc="white", mew=3, ms=13, zorder=9)
    ax.set_zlim(zoom_floor, np.ceil(height_A[zoom].max()))
    ax.set_title("near the published point", fontsize=17)
    ax2 = fig.add_subplot(122)
    ax2.axhspan(-1, 1, color=COLOURS["grey_points"], alpha=0.25, lw=0)
    ax2.plot(CUT_DISTANCES, cut, "o-", color=a_colour, lw=OUTLINE_PT, ms=9, label="direct simulation")
    ax2.plot(CUT_DISTANCES, published_height - (S_length / u_A) * CUT_DISTANCES, color=COLOURS["black"], lw=3,
             ls="--", label=f"slope |S| / u = {S_length / u_A:.1f} u per unit")
    ax2.plot([0, run_A], [published_height] * 2, color=COLOURS["black"], lw=4)
    ax2.plot([run_A] * 2, [published_height, 1], color=COLOURS["black"], lw=4)
    tag(ax2, (run_A / 2, published_height + 0.4), f"run {run_A:.3f}", ha="center", va="bottom", fontsize=15)
    tag(ax2, (run_A + 0.008, (published_height + 1) / 2), f"rise {rise_A:.2f} u", va="center", fontsize=15)
    tag(ax2, (CUT_DISTANCES[-1], 1.15), "A fits (−u to +u)", ha="right", va="bottom", fontsize=15)
    ax2.plot(run_A, landing_height, "o", color=a_colour, mec=COLOURS["black"], ms=13, zorder=8)
    ax2.set_xlabel("distance downhill from (0, 0)")
    ax2.set_ylabel("miss of A / u")
    ax2.set_xlim(CUT_DISTANCES[0], CUT_DISTANCES[-1])
    ax2.legend(loc="upper right", frameon=False, fontsize=14)
    ax2.set_title("the cut along the downhill direction", fontsize=17)
    fig.tight_layout()
    save(fig, str(OUT / "fig_A3d_downhill"))
    plt.close(fig)
    deck.add("8a", f"Step 8a. The miss of A in 3-D: downhill, and how far? ({SHORT[DETAIL]})",
             "Standing at the published point, which way and how far must the walk go to fit A?",
             [say("The sensitivities S of A are the slope of its surface at the published point: how much the height "
                  "changes per unit of a and per unit of b. S points uphill (the delay gets longer)."),
              eq(f"S of A = ({fmt(S_A[0], 3)}, {fmt(S_A[1], 3)});  |S| = {S_length:.3f};  slope |S| / u = "
                 f"{S_length / u_A:.1f} u per unit of distance", "A"),
              say(f"The miss is {signed(published_height, 2)} u: too high. So the walk goes downhill, against S. Downhill "
                  "is the steepest way down, so it reaches the band in the shortest distance."),
              say("How far: the height must drop by the rise, and the slope gives the drop per unit of distance. "
                  "Distance = rise over slope (right: the cut through the surface along the downhill direction):"),
              eq(f"rise = (|miss| − u) / u = {rise_A:.2f} u;  run = rise / (|S| / u) = (|miss| − u) / |S| = {run_A:.4f}",
                 "A"),
              say(f"The straight slope (dashed) is the prediction. The direct simulation at the end of the run gives "
                  f"{signed(landing_height, 2)} u, not +1.00 u: the surface bends. That is why the walk simulates "
                  "every point that it keeps, and measures S again at each new point.", "A")],
             figure="fig_A3d_downhill.png", full=True,
             drawn={"header": ["Drawn", "Values"],
                    "rows": [["left: surface", f"the direct grid within ±{SURFACE_ZOOM} of (0, 0)"],
                             ["black triangle", f"run {run_A:.4f} along −S; rise {rise_A:.2f} u"],
                             ["coloured dot", f"direct at ({fmt(landing[0], 4)}, {fmt(landing[1], 4)}): "
                                              f"{signed(landing_height, 2)} u"],
                             ["right: coloured line", f"{len(CUT_DISTANCES)} direct simulations, distance "
                                                      f"{fmt(CUT_DISTANCES[0], 2)} to {fmt(CUT_DISTANCES[-1], 2)}"],
                             ["right: dashed line", f"{signed(published_height, 2)} − {S_length / u_A:.1f} × distance"]]},
             notes="pull() of this script; S are the sensitivities of step 7 at the published point; the cut and the "
                   "landing point are direct simulations (simulations.json).")

    # slide 3: the strip is the shadow of the part of the surface inside the band
    use_prosper_style()
    fig = plt.figure(figsize=(250 * MM, 150 * MM))
    ax = surface_axes(fig, 111, "miss of A / u")
    ax.contourf(grid_A, grid_B, np.where(in_band, 1.0, 0.0), levels=[0.5, 1.5], zdir="z", offset=floor_A,
                colors=[a_colour], alpha=0.9)
    ax.contour(grid_A, grid_B, height_A, levels=[-1, 1], zdir="z", offset=floor_A, colors=[COLOURS["black"]],
               linewidths=2.5)
    ax.plot([bk["low"][0], bk["high"][0], bk["high"][0], bk["low"][0], bk["low"][0]],
            [bk["low"][1], bk["low"][1], bk["high"][1], bk["high"][1], bk["low"][1]], floor_A, color=COLOURS["black"],
            lw=3)
    ax.plot_surface(grid_A, grid_B, height_A, facecolors=band_faces(height_A, a_colour), edgecolor=COLOURS["black"],
                    linewidth=0.3, shade=False, alpha=0.8, zorder=1)
    band_outline(ax, bk["low"], bk["high"])
    published_marker(ax, floor_A, 3)
    strip_cell = np.argwhere(in_band)[len(np.argwhere(in_band)) // 2]
    tag3d(ax, (bk_a[strip_cell[0]], bk_b[strip_cell[1]], floor_A), "the strip of A:\nits shadow on the floor",
          colour=a_colour, ha="left", va="top")
    ax.set_zlim(floor_A, top_A)
    fig.legend(handles=[Patch(fc=a_colour, ec=COLOURS["black"], label="A fits (surface and its shadow)"),
                        plt.Line2D([], [], color=COLOURS["black"], lw=2.5, label="strip edges: miss = −u and +u"),
                        plt.Line2D([], [], color=COLOURS["black"], lw=3, label="the allowed box (floor)")],
               loc="upper center", ncol=3, frameon=False, fontsize=14)
    save(fig, str(OUT / "fig_A3d_strip"))
    plt.close(fig)
    deck.add("8a", f"Step 8a. The miss of A in 3-D: the strip ({SHORT[DETAIL]})",
             "Where do the strips of the flat maps come from?",
             [say("Look straight down on the surface. The coloured part (where A fits) casts a shadow on the floor. "
                  "That shadow is the strip of A: the points (a, b) where A fits."),
              say("Its two edges are where the surface crosses the levels +u and −u. Across the strip the surface is "
                  "steep, so the strip is narrow. Along the strip the height stays inside the band."),
              say(f"The published point is above the band ({signed(published_height, 2)} u), so its shadow lies "
                  "outside the strip."),
              say("The flat maps of the walk show the strips of A, B and C on one floor. Their overlap is where all "
                  "three fit: the target of the walk.", "A")],
             figure="fig_A3d_strip.png", full=True,
             drawn={"header": ["Drawn", "Values"],
                    "rows": [["surface", f"miss of A / u on the {len(bk_a)} × {len(bk_b)} direct grid"],
                             ["coloured floor", f"grid points where |miss| ≤ u ({int(in_band.sum())} of {in_band.size})"],
                             ["black lines on the floor", "miss = −u and miss = +u (contours of the grid)"]]},
             notes="direct_grid() of this script.")

    # slide 4 (step 7): the linear model is the flat plane that touches the surface at the published point
    fine_A, fine_B = np.meshgrid(np.linspace(bk["low"][0], bk["high"][0], PLANE_POINTS),
                                 np.linspace(bk["low"][1], bk["high"][1], PLANE_POINTS), indexing="ij")
    plane = (miss_A + S_A[0] * (fine_A - published[0]) + S_A[1] * (fine_B - published[1])) / u_A
    plane_shown = np.where((plane >= floor_A) & (plane <= top_A), plane, np.nan)
    compare = [(f"round {p['round']} point", p["trial"], p["trial_misses"][0] / u_A) for p in sb["path"] if p["kept"]]
    compare = [compare[0], compare[-1]]
    use_prosper_style()
    fig = plt.figure(figsize=(250 * MM, 150 * MM))
    ax = surface_axes(fig, 111, "miss of A / u")
    ax.plot_surface(grid_A, grid_B, height_A, color=a_colour, edgecolor=COLOURS["black"], linewidth=0.3, shade=False,
                    alpha=0.55, zorder=1)
    ax.plot_surface(fine_A, fine_B, plane_shown, color=COLOURS["black"], alpha=0.35, linewidth=0, shade=False,
                    zorder=3)
    published_marker(ax, floor_A, 3)
    compare_rows = []
    for label, point, direct in compare:
        linear = (miss_A + S_A @ (point - published)) / u_A
        ax.plot([point[0]] * 2, [point[1]] * 2, [linear, direct], color=COLOURS["black"], lw=4, zorder=8)
        ax.plot(*point, direct, "o", color=a_colour, mec=COLOURS["black"], ms=12, zorder=9)
        ax.plot(*point, linear, "s", color=COLOURS["black"], ms=11, zorder=9)
        tag3d(ax, (point[0], point[1], max(linear, direct) + 1), label, ha="right", va="bottom", fontsize=14)
        compare_rows.append([label, f"({fmt(point[0])}, {fmt(point[1])})", signed(direct, 2), signed(linear, 2),
                             f"{abs(direct - linear):.2f}"])
    ax.set_zlim(floor_A, top_A)
    fig.legend(handles=[Patch(fc=a_colour, ec=COLOURS["black"], alpha=0.55, label="direct simulation (grid)"),
                        Patch(fc=COLOURS["black"], alpha=0.35, label="linear model: the flat plane"),
                        plt.Line2D([], [], color=COLOURS["black"], lw=4, label="error at a point of the walk")],
               loc="upper center", ncol=3, frameon=False, fontsize=14)
    save(fig, str(OUT / "fig_A3d_plane"))
    plt.close(fig)
    deck.add("7", f"Step 7. The miss of A in 3-D: a flat plane ({SHORT[DETAIL]})",
             "What does the linear model replace the surface with, and where is it wrong?",
             [say("The linear model keeps only the slope S at one point. In 3-D it is the flat plane that touches the "
                  "surface at the published point (dark grey):"),
              eq(f"plane = (miss + S_a a + S_b b) / u = {signed(published_height, 2)} {term(S_A[0] / u_A, 'a', 1)} "
                 f"{term(S_A[1] / u_A, 'b', 1)}", "A"),
              say("Near the published point the plane and the surface agree. Further away the surface bends and the "
                  "plane does not. A plane has no edges inside the box, so above the top and below the bottom it is "
                  "not drawn."),
              say("At two points that the walk kept (circle: direct; square: plane; black bar: the error):")]
             + [eq(f"{label}: direct {signed(direct, 2)} u; plane {signed((miss_A + S_A @ (point - published)) / u_A, 2)}"
                   f" u", "A") for label, point, direct in compare]
             + [say("So the walk uses the plane only to choose where to look. It simulates each point directly and "
                    "makes a new plane (new S) at each new point.", "A")],
             figure="fig_A3d_plane.png", full=True,
             drawn={"header": ["Point", "(a, b)", "Direct miss/u", "Plane miss/u", "Error (u)"], "rows": compare_rows},
             notes="The plane uses the S of step 7 at the published point; the surface is the direct grid.")

    # one large figure and slide for each round of the walk
    target_cells = np.argwhere(worst <= 1)
    target_at = np.array([bk_a[target_cells[:, 0]].mean(), bk_b[target_cells[:, 1]].mean()])
    previous_S = None
    for round_number in range(1, rounds_used + 1):
        tries = [p for p in sb["path"] if p["round"] == round_number]
        here, here_misses, S_here = tries[0]["from"], tries[0]["from_misses"], tries[0]["S"]
        kept_try = next((p for p in tries if p["kept"]), None)
        stop = kept_try is None
        pulls = [pull(here_misses[k], S_here[k], u[k]) for k in range(3)]
        if stop:
            spots = np.vstack([here] + [p_try["trial"] for p_try in tries])
            centre = (spots.min(axis=0) + spots.max(axis=0)) / 2
            low, high = centre - WALK_ZOOM, centre + WALK_ZOOM
        else:
            spots = np.vstack([here, kept_try["trial"]])
            low = spots.min(axis=0) - ROUND_MARGIN
            high = spots.max(axis=0) + ROUND_MARGIN
            grow = np.maximum(ROUND_SMALLEST - (high - low), 0) / 2
            low, high = low - grow, high + grow
            # the view also holds the whole square in which the program may step (cut to the box), so its edges show
            low = np.minimum(low, np.maximum(here - kept_try["radius"], bk["low"]) - BOX_PAD)
            high = np.maximum(high, np.minimum(here + kept_try["radius"], bk["high"]) + BOX_PAD)
            outside = np.maximum(bk["low"] - BOX_PAD - low, 0)        # keep the view inside the box
            low, high = low + outside, high + outside
        scale = float(np.max(high - low))
        use_prosper_style()
        fig, ax = plt.subplots(figsize=(200 * MM, 150 * MM))
        if not stop:                       # the grid is too coarse to draw the edges inside the zoom of the last round
            ax.contourf(bk_a, bk_b, worst.T, levels=[0, 1], colors=[COLOURS["black"]], alpha=0.85, zorder=1)
            for k, name_of in enumerate(LABELS):
                ax.contour(bk_a, bk_b, (bk_ln[:, :, k] - ln_meas[k]).T / u[k], levels=[-1, 1],
                           colors=[COLOUR[name_of]], linewidths=3, linestyles="solid", zorder=2)
        box_frame(ax, bk["low"], bk["high"], lw=6)
        for p_try in tries:
            if p_try["kept"] or not stop:
                square_low = np.maximum(p_try["from"] - p_try["radius"], bk["low"])
                square_high = np.minimum(p_try["from"] + p_try["radius"], bk["high"])
                ax.add_patch(plt.Rectangle(square_low, *(square_high - square_low), fill=False, ls="--", lw=2.5,
                                           edgecolor=COLOURS["black"], zorder=3))
            if not p_try["kept"]:
                ax.plot(*p_try["trial"], "x", color=COLOURS["vermilion"], ms=16, mew=4, zorder=7)
                same = np.abs(p_try["trial"] - here).max() < SAME_SPOT
                if same:
                    edge = int(np.argmin(np.abs(np.abs(p_try["trial_misses"]) / u - 1)))
                    text = f"same spot: {LABELS[edge]} at {abs(p_try['trial_misses'][edge]) / u[edge]:.4f} u"
                else:
                    text = (f"fits {fit_set(p_try['trial_misses'])}, "
                            + ("not closer" if p_try["count"] == p_try["was"] else "fewer"))
                ax.text(p_try["trial"][0] - 0.02 * scale, p_try["trial"][1] - (0.04 * scale if same else 0), text,
                        ha="right", va="top" if same else "center", fontsize=14, fontweight="bold",
                        color=COLOURS["vermilion"], zorder=9, bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none"))
        if not stop:
            for k, name_of in enumerate(LABELS):
                Sa, Sb = S_here[k]
                if pulls[k].any():
                    direction = pulls[k] / np.linalg.norm(pulls[k])
                    tip = here + DIRECTION_SHARE * scale * direction
                    ax.annotate("", xy=tip, xytext=here, zorder=6,
                                arrowprops=dict(arrowstyle="-|>", color=COLOUR[name_of], lw=4.5, mutation_scale=26))
                    slow = here_misses[k] > 0
                    room = tip[0] - low[0] if direction[0] < 0 else high[0] - tip[0]
                    leftward = (direction[0] < 0) == (room > LABEL_ROOM * scale)
                    tag(ax, tip + 0.02 * scale * np.array([-1 if leftward else 1, np.sign(direction[1])]),
                        f"{name_of}: miss {miss_u(here_misses[k] / u[k])} u\n"
                        f"S = ({fmt(Sa, 2)}, {fmt(Sb, 2)})\nmove {'against' if slow else 'along'} S",
                        colour=COLOUR[name_of], fontsize=14, ha="right" if leftward else "left",
                        va="bottom" if direction[1] > 0 else "top")
            fitting = [k for k in range(3) if not pulls[k].any()]
            if fitting:
                ax.text(0.98, 0.03, "\n".join(
                    f"{LABELS[k]} fits: {miss_u(here_misses[k] / u[k])} u, S = ({fmt(S_here[k][0], 2)}, "
                    f"{fmt(S_here[k][1], 2)})" for k in fitting), transform=ax.transAxes, fontsize=14,
                    fontweight="bold", va="bottom", ha="right", zorder=10,
                    bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=COLOURS["black"], lw=1.5))
            ax.annotate("", xy=kept_try["trial"], xytext=here, zorder=7,
                        arrowprops=dict(arrowstyle="-|>", color=COLOURS["black"], lw=3.5, mutation_scale=22))
            ax.plot(*kept_try["trial"], "o", color=COLOURS["black"], ms=14, zorder=8)
            room_left = kept_try["trial"][0] - low[0] > 0.3 * scale
            tag(ax, kept_try["trial"] + scale * np.array([-0.03 if room_left else 0.03, -0.04]),
                f"the step it keeps:\nfits {fit_set(kept_try['trial_misses'])}", va="top",
                ha="right" if room_left else "left", fontsize=15)
        else:
            ax.plot(*sb["start"], "D", color=COLOURS["blue"], ms=16, mec="white", mew=1.5, zorder=9)
            tag(ax, sb["start"] + scale * np.array([0.04, 0.02]), "middle: the start point", va="bottom", fontsize=15,
                colour=COLOURS["blue"])
        ax.plot(*here, "o", color=COLOURS["black"], ms=16, mfc="white", mew=3.5, zorder=9)
        here_name = "published point" if round_number == 1 else "here"
        tag(ax, here + scale * np.array([0.03, -0.03 if stop else 0.02]), f"{here_name}: fits {fit_set(here_misses)}",
            va="top" if stop else "bottom", ha="left", fontsize=15)
        ax.set_xlim(low[0], high[0])
        ax.set_ylim(low[1], high[1])
        ax.locator_params(nbins=4)
        ax.set_xlabel("a = change of ln k0(Ar)")
        ax.set_ylabel("b = change of ln k")
        handles = ([plt.Line2D([], [], color=COLOUR[l], lw=3, label=f"{l}: edges of its strip") for l in LABELS]
                   + [Patch(fc=COLOURS["black"], label="target: A, B, C fit")] if not stop else [])
        handles += [plt.Line2D([], [], color=COLOURS["black"], lw=6, label="wall of the allowed box"),
                    plt.Line2D([], [], color=COLOURS["black"], lw=2.5, ls="--", label="how far it may step")]
        if stop:
            handles += [plt.Line2D([], [], marker="x", color=COLOURS["vermilion"], mew=3, ms=12, ls="none",
                                   label="tried, not kept")]
        ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=3, frameon=False,
                  fontsize=12)
        figure_name = f"fig_walk_round{round_number}"
        save(fig, str(OUT / figure_name))
        plt.close(fig)

        rows = [[str(n + 1), f"({fmt(p_try['trial'][0])}, {fmt(p_try['trial'][1])})", f"{p_try['radius']:.3f}",
                 ", ".join(miss_u(v) for v in p_try["trial_misses"] / u), fit_set(p_try["trial_misses"]),
                 ("kept: " if p_try["kept"] else "not kept: ")
                 + ("more fit" if p_try["count"] > p_try["was"] else "closer" if p_try["kept"]
                    else "fewer" if p_try["count"] < p_try["was"] else "not closer")]
                for n, p_try in enumerate(tries)]
        pull_lines = []
        for k, name_of in enumerate(LABELS):
            Sa, Sb = S_here[k]
            if pulls[k].any():
                slow = here_misses[k] > 0
                pull_lines.append(eq(f"{name_of}: miss {miss_u(here_misses[k] / u[k])} u (delay too "
                                     f"{'long' if slow else 'short'}); S = ({fmt(Sa)}, {fmt(Sb)}) → move "
                                     f"{'against' if slow else 'along'} S; predicted distance to its strip "
                                     f"{np.linalg.norm(pulls[k]):.3f}", name_of))
            else:
                pull_lines.append(eq(f"{name_of}: miss {miss_u(here_misses[k] / u[k])} u: it fits; the step must keep "
                                     f"it inside its strip; S = ({fmt(Sa)}, {fmt(Sb)})", name_of))
        if round_number == 1:
            lines = [say("At the published point the walk simulates A, B and C, and measures how each delay changes "
                         "when a or b moves a little: the sensitivities S = (change of ln τ per unit a, per unit b). S "
                         "points the way in which the delay gets longer."),
                     say("A step d = (Δa, Δb) changes a miss by about S · d = S_a Δa + S_b Δb. Too long a delay "
                         "(miss > 0): the miss must drop, S · d < 0, so move against S. Too short (miss < 0): move along "
                         "S. The strip edges run at right angles to S, so the shortest way to an edge is straight along "
                         "±S, where the miss changes by |S| per unit of distance. The miss must shrink by |miss| − u:"),
                     eq("distance = (|miss| − u) / |S|;   step = −sign(miss) × (|miss| − u) / |S|² × S")]
            k_example = int(np.argmax([np.linalg.norm(v) for v in pulls]))
            Sk, mk = S_here[k_example], here_misses[k_example]
            step_k = pulls[k_example]
            lines.append(eq(f"{LABELS[k_example]}: |S| = √({fmt(Sk[0])}² + {fmt(Sk[1])}²) = {np.linalg.norm(Sk):.3f}; "
                            f"|miss| − u = {abs(mk):.4f} − {u[k_example]:.4f} = {abs(mk) - u[k_example]:.4f}; distance "
                            f"{(abs(mk) - u[k_example]) / np.linalg.norm(Sk):.4f}; step ({fmt(step_k[0], 4)}, "
                            f"{fmt(step_k[1], 4)}); check: S · step = {Sk @ step_k:.4f}", LABELS[k_example]))
        elif stop:
            lines = [say(f"Round {round_number} (zoom; the grid is too coarse to draw the strip edges at this scale). "
                         f"Here {fit_set(here_misses)} fit. Each try is simulated directly. None fits more "
                         "measurements, and none fits the same number with a smaller total excess "
                         "Σ max(0, |miss|/u − 1), so the square shrinks after each try."),
                     say(f"When the square is smaller than {start_point.SMALLEST_RADIUS}, the walk stops. It then moves "
                         "to the middle of the target (blue diamond), so that every measurement fits with room to spare "
                         "(later slide).", "A")]
        else:
            change = "; ".join(f"{l}: ({fmt(previous_S[k][0], 2)}, {fmt(previous_S[k][1], 2)}) → "
                               f"({fmt(S_here[k][0], 2)}, {fmt(S_here[k][1], 2)})" for k, l in enumerate(LABELS))
            lines = [say(f"Round {round_number} starts at the point that round {round_number - 1} kept. The walk "
                         "measures S again here, because the delays bend and S changes from point to point:"),
                     eq(change)]
        if not stop:
            lines += pull_lines
            if round_number == 1:
                angle = np.degrees(np.arccos(np.clip(pulls[0] @ pulls[2] / (np.linalg.norm(pulls[0])
                                                                            * np.linalg.norm(pulls[2]) + 1e-30), -1, 1)))
                lines.append(say(f"The pulls of A and C point {angle:.0f}° apart: no single direction serves both. The "
                                 "walk does not follow one arrow. It looks inside the dashed square for the point that "
                                 "lies inside the most strips (how: later slides), and simulates it."))
            else:
                lines.append(say("Inside the dashed square the walk looks for the point that lies inside the most "
                                 "strips, and simulates it."))
            every_fits = kept_try["count"] == len(u)
            lines.append(say(f"The step it keeps fits {fit_set(kept_try['trial_misses'])} "
                             f"({kept_try['count']} of 3, was {kept_try['was']})"
                             + (": the same number, but closer to fitting." if kept_try["count"] == kept_try["was"]
                                else ".")
                             + (" Now every measurement fits. The total excess Σ max(0, |miss|/u − 1) is 0, so no "
                                "step can fit more or lower it, and the walk stops. It then moves to the middle, so "
                                "that every measurement fits with room to spare (later slide)." if every_fits
                                else " The next round starts there."), "A"))
        title = (f"Step 8a. The walk, round {round_number}: "
                 + ("which way to move?" if round_number == 1 else "stop" if stop
                    else f"{fit_set(here_misses)} → {fit_set(kept_try['trial_misses'])}") + f" ({SHORT[DETAIL]})")
        deck.add("8a", title, "Standing at the published point, how does the walk know which way to step?"
                 if round_number == 1 else "Why does the walk stop here?" if stop
                 else "From the kept point, which way now?", lines, figure=f"{figure_name}.png",
                 drawn={"header": ["Try", "Point (a, b)", "Square half-width", "Direct miss/u (A, B, C)", "Fits",
                                   "Result"], "rows": rows},
                 notes="pull() and fit_set() in this script; strip edges and the target come from the direct grid. The "
                       "pulls use the sensitivities S measured at the point (forward differences).", full=True)
        previous_S = S_here

    view_low, view_high = np.array(WALK_VIEW[0]), np.array(WALK_VIEW[1])
    use_prosper_style()
    fig, axes = plt.subplots(2, 3, figsize=(300 * MM, 180 * MM))
    story_rows = []
    for panel, ax in enumerate(axes.flat):
        round_number = panel + 1
        tries = [p for p in sb["path"] if p["round"] == round_number]
        if not tries:
            ax.axis("off")
            continue
        here, here_misses = tries[0]["from"], tries[0]["from_misses"]
        last = not any(p["kept"] for p in tries)                   # a round that keeps no step: the walk stops in it
        if last:
            spots = np.vstack([here] + [p_try["trial"] for p_try in tries])
            centre = (spots.min(axis=0) + spots.max(axis=0)) / 2
            low, high = centre - WALK_ZOOM, centre + WALK_ZOOM
        else:
            low, high = view_low, view_high
        if not last:                       # the grid is too coarse to draw the edges inside the zoom of the last round
            ax.contourf(bk_a, bk_b, worst.T, levels=[0, 1], colors=[COLOURS["black"]], alpha=0.85, zorder=1)
            for k, name_of in enumerate(LABELS):
                ax.contour(bk_a, bk_b, (bk_ln[:, :, k] - ln_meas[k]).T / u[k], levels=[-1, 1],
                           colors=[COLOUR[name_of]], linewidths=3, linestyles="solid", zorder=2)
        if round_number == 1:
            target_at = np.array([bk_a[np.argwhere(worst <= 1)[:, 0]].mean(), bk_b[np.argwhere(worst <= 1)[:, 1]].mean()])
            ax.annotate("target:\nA, B, C fit", xy=target_at, xytext=target_at + np.array([0.12, -0.17]), fontsize=14,
                        fontweight="bold", zorder=9, bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none"),
                        arrowprops=dict(arrowstyle="-|>", color=COLOURS["black"], lw=2.5))
        box_frame(ax, bk["low"], bk["high"], lw=5)
        if not last:
            for k, name_of in enumerate(LABELS):
                move = pull(here_misses[k], tries[0]["S"][k], u[k])
                if move.any():
                    move = DIRECTION_LENGTH * move / np.linalg.norm(move)
                    ax.annotate("", xy=here + move, xytext=here, zorder=5,
                                arrowprops=dict(arrowstyle="-|>", color=COLOUR[name_of], lw=3, mutation_scale=18))
        for p_try in tries:
            square_low = np.maximum(p_try["from"] - p_try["radius"], bk["low"])
            square_high = np.minimum(p_try["from"] + p_try["radius"], bk["high"])
            if p_try["kept"] or not last:
                ax.add_patch(plt.Rectangle(square_low, *(square_high - square_low), fill=False, ls="--", lw=2.5,
                                           edgecolor=COLOURS["black"], zorder=4))
            if p_try["kept"]:
                ax.annotate("", xy=p_try["trial"], xytext=here, zorder=6,
                            arrowprops=dict(arrowstyle="-|>", color=COLOURS["black"], lw=3.5, mutation_scale=22))
                ax.plot(*p_try["trial"], "o", color=COLOURS["black"], ms=13, zorder=7)
                tag(ax, p_try["trial"] + 0.06 * (high - low) * np.array([1, -1]), f"fits {fit_set(p_try['trial_misses'])}",
                    va="top", fontsize=14)
            else:
                ax.plot(*p_try["trial"], "x", color=COLOURS["vermilion"], ms=14, mew=3.5, zorder=7)
                if last and np.abs(p_try["trial"] - here).max() < SAME_SPOT:
                    edge = int(np.argmin(np.abs(np.abs(p_try["trial_misses"]) / u - 1)))
                    ax.text(p_try["trial"][0] - 0.004, p_try["trial"][1] - 0.006,
                            f"same spot: {LABELS[edge]} at {abs(p_try['trial_misses'][edge]) / u[edge]:.4f} u",
                            ha="right", va="top", fontsize=12, fontweight="bold", color=COLOURS["vermilion"],
                            zorder=9, bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none"))
                elif last:
                    ax.text(p_try["trial"][0] - 0.004, p_try["trial"][1],
                            f"fits {fit_set(p_try['trial_misses'])}, "
                            + ("not closer" if p_try["count"] == p_try["was"] else "fewer"),
                            ha="right", va="center", fontsize=13, fontweight="bold", color=COLOURS["vermilion"],
                            zorder=9, bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none"))
        ax.plot(*here, "o", color=COLOURS["black"], ms=15, mfc="white", mew=3.5, zorder=8)
        tag(ax, here + 0.06 * (high - low) * np.array([1, -1.5 if last else 1]), f"here: fits {fit_set(here_misses)}",
            fontsize=14)
        if round_number == rounds_used:
            ax.plot(*sb["start"], "D", color=COLOURS["blue"], ms=14, mec="white", mew=1.5, zorder=9)
        if last:
            title = f"round {round_number} (zoom): stop"
        else:
            kept_try = next(p for p in tries if p["kept"])
            title = (f"round {round_number}: {kept_try['was']} → {kept_try['count']} of 3 fit"
                     + (", closer" if kept_try["count"] == kept_try["was"] else "")
                     + ("; stop" if round_number == rounds_used else ""))
        ax.set_title(title, fontsize=15)
        ax.set_xlim(low[0], high[0])
        ax.set_ylim(low[1], high[1])
        ax.locator_params(nbins=3)
        ax.tick_params(labelsize=13)
        if panel >= 3:
            ax.set_xlabel("a = change of ln k0(Ar)", fontsize=15)
        if panel % 3 == 0:
            ax.set_ylabel("b = change of ln k", fontsize=15)
        for p_try in tries:
            story_rows.append([str(round_number), f"({fmt(p_try['from'][0])}, {fmt(p_try['from'][1])}): "
                               f"{fit_set(p_try['from_misses'])}", f"{p_try['radius']:.3f}",
                               f"({fmt(p_try['trial'][0])}, {fmt(p_try['trial'][1])}): {fit_set(p_try['trial_misses'])}",
                               "kept" if p_try["kept"] else "not kept"])
    handles = [plt.Line2D([], [], color=COLOUR[l], lw=3, label=f"{l}: edges of its strip") for l in LABELS]
    handles += [Patch(fc=COLOURS["black"], label="A, B and C all fit"),
                plt.Line2D([], [], marker="o", color=COLOURS["black"], mfc="white", mew=3, ms=12, ls="none",
                           label="where the walk stands"),
                plt.Line2D([], [], color=COLOURS["black"], lw=2.5, ls="--", label="how far it may step"),
                plt.Line2D([], [], color=COLOURS["grey_points"], lw=3, marker=">", ms=9,
                           label="pull of a measurement (colour)"),
                plt.Line2D([], [], marker="o", color=COLOURS["black"], ms=11, ls="none", label="the step it keeps"),
                plt.Line2D([], [], marker="x", color=COLOURS["vermilion"], mew=3, ms=12, ls="none",
                           label="tried, not kept"),
                plt.Line2D([], [], marker="D", color=COLOURS["blue"], ms=11, ls="none", label="middle: the start point")]
    fig.legend(handles=handles, loc="outside lower center", ncol=4, frameon=False, fontsize=12)
    save(fig, str(OUT / "fig_walk"))
    plt.close(fig)
    lines = [say("The walk, one round per panel. The coloured lines are the edges of each strip (Part 1): inside its "
                 "two lines a measurement fits. Black: the small part of the box where A, B and C all fit, the target."),
             say("In each round the walk does four things:"),
             say("1. It stands at one point and simulates it (white circle). Round 1 starts at the published point (0, 0)."),
             say("2. It measures there how each delay changes with a and b (S), and draws the pull of each "
                 "measurement that does not fit (coloured arrow, previous slide). The dashed square is how far it may "
                 "step in this round (why: later slides)."),
             say("3. It picks the point of the square where it expects the most measurements to fit (how: later "
                 "slides), simulates it, and keeps it if more measurements fit there, or the same number closer to "
                 "fitting (black dot and arrow). Otherwise it makes the square smaller and tries again (red cross)."),
             say("4. The kept point is where the next round stands."),
             eq(f"{SHORT[DETAIL]}: " + " → ".join(fit_set(m) for m in [sb["published_misses"]]
                                              + [p["trial_misses"] for p in kept_path])),
             say((f"After round {rounds_used} all three fit. The total excess Σ max(0, |miss|/u − 1) is then 0, so no "
                  "step can fit more or lower it, and the walk stops." if sb["all_fit"] else
                  f"Round {rounds_used} (zoom; the grid is too coarse to draw the edges there): no try is better, so "
                  "the walk stops.") + " It then moves to the middle of the target (blue diamond), so that every "
                 "measurement fits with room to spare (later slide)."),
             say(f"Cost: {len(sb['path'])} tried points and {2 * (rounds_used - 1)} points to look around, each 3 "
                 f"delays. The {RANDOM_POINTS_2D} random points of Part 1 found the target at "
                 f"{int((random_count == 3).sum())} point.", "A")]
    deck.add("8a", f"Step 8a. The walk, all rounds ({SHORT[DETAIL]})",
             "How does the walk reach the part of the box where A, B and C all fit?", lines, figure="fig_walk.png",
             drawn={"header": ["Round", "Stands at: fits", "Square half-width", "Tried point: fits", "Result"],
                    "rows": story_rows},
             notes="The same rules as start_point.search, on the two-parameter example. Strip edges and the black "
                   "target come from the direct grid.", full=True)

    # ---- 8a. the miss of A, B and C after each round of the walk ------------------------------------------------------
    end_name = "middle" if sb["keeps"] else "end"
    stages = [("published", sb["published_misses"])] + [(str(p["round"]), p["trial_misses"]) for p in kept_path]
    stages.append((end_name, sb["start_misses"]))
    stage_misses = np.array([m for _, m in stages]) / u[None, :]
    markers = {"A": "o", "B": "s", "C": "^"}
    use_prosper_style()
    fig, ax = plt.subplots(figsize=FIGURE_SIZE)
    ax.axhspan(-1, 1, color=COLOURS["grey_points"], alpha=0.25, lw=0)
    x = np.arange(len(stages))
    for k, name_of in enumerate(LABELS):
        ax.plot(x, stage_misses[:, k], marker=markers[name_of], color=COLOUR[name_of], lw=OUTLINE_PT, ms=13,
                mec=COLOURS["black"], zorder=4)
        tag(ax, (x[-1] + 0.15, stage_misses[-1, k]), name_of, colour=COLOUR[name_of], va="center", fontsize=17)
    tag(ax, (x[-1] + 0.5, stage_misses.max()), "grey band: fits\n−u ≤ miss ≤ +u", ha="right", va="top",
        fontsize=15)
    ax.set_xticks(x, [s for s, _ in stages])
    ax.set_xlim(-0.3, x[-1] + 0.7)
    ax.set_xlabel("after round")
    ax.set_ylabel("miss / u (direct)")
    save(fig, str(OUT / "fig_walk_misses"))
    plt.close(fig)
    lines = [say("The same walk, read as numbers: the miss of each measurement (direct simulation) at the published "
                 "point and at the point that each round kept. Grey: the band where a measurement fits."),
             say("The walk keeps a step when more measurements fit, or the same number fit and the misses outside "
                 "the band get smaller:")]
    for k, name_of in enumerate(LABELS):
        lines.append(eq(f"{name_of}: " + " → ".join(miss_u(v) for v in stage_misses[:, k]), name_of))
    edge = int(np.argmax(np.abs(stage_misses[-2])))
    inside = np.abs(stage_misses) <= 1
    for j in range(1, len(stages) - 1):
        left_out = [LABELS[k] for k in range(3) if inside[j - 1, k] and not inside[j, k]]
        came_in = [LABELS[k] for k in range(3) if inside[j, k] and not inside[j - 1, k]]
        if left_out:
            lines.append(say(f"Round {stages[j][0]}: {', '.join(came_in) or 'nothing'} comes in, but "
                             f"{', '.join(left_out)} goes out (" + ", ".join(f"{l} {miss_u(stage_misses[j, LABELS.index(l)])} u"
                                                             for l in left_out) + "). The number that fits stays the "
                             "same, and the miss outside the band is smaller, so the walk keeps the step."))
    lines += [say(f"After round {kept_path[-1]['round']} all three fit, but {LABELS[edge]} sits at "
                  f"{miss_u(stage_misses[-2, edge])} u: on the edge of its band."),
              say(f"The {end_name} moves toward the centre of the part of the box where all three fit: "
                  + ", ".join(f"{l} {miss_u(v)} u" for l, v in zip(LABELS, stage_misses[-1]))
                  + f". Every measurement is now at least {1 - np.abs(stage_misses[-1]).max():.2f} u inside its band "
                  "(the margin t, later slide).", "A")]
    deck.add("8a", f"Step 8a. The walk, the miss in each round ({SHORT[DETAIL]})",
             "How does each step change the miss of A, B and C?", lines, figure="fig_walk_misses.png",
             drawn={"header": ["After round"] + [f"{l}: miss/u" for l in LABELS] + ["Fit"],
                    "rows": [[s] + [miss_u(v) for v in stage_misses[j]] + [fit_set(m)]
                             for j, (s, m) in enumerate(stages)]},
             notes="The direct misses of the search (start_point rules) on the two-parameter example.")

    # ---- 8a. action 3 of the walk: the predicted misses of the moves in each direction --------------------------------
    first = sb["path"][0]
    here, r0, S_here = first["from"], first["radius"], first["S"]
    directions = [np.array([np.cos(t), np.sin(t)]) for t in np.deg2rad(np.arange(0, 360, 45))]
    moves = [np.clip(r0 * d / np.abs(d).max(), bk["low"] - here, bk["high"] - here) for d in directions]
    candidates = [(here + mv, f"move {k + 1}", d) for k, (mv, d) in enumerate(zip(moves, directions))]
    candidates.append((first["trial"], "solver's point", None))

    def predicted_at(point):
        return first["from_misses"] + S_here @ (point - here)

    def move_label(point, title):
        values = predicted_at(point)
        fit_now = np.abs(values) <= u
        rows_text = [f"{l} {signed(v / u[k], 2)} {'fits' if fit_now[k] else 'out'}" for k, (l, v) in
                     enumerate(zip(LABELS, values))]
        return f"{title}: {int(fit_now.sum())} fit\n" + "\n".join(rows_text), int(fit_now.sum())

    use_prosper_style()
    fig, ax = plt.subplots(figsize=(200 * MM, 170 * MM))
    view = 2.7 * r0
    xs = np.linspace(here[0] - view, here[0] + view, 200)
    for k, name_of in enumerate(LABELS):
        for edge in (-1, 1):
            target = edge * u[k] - first["from_misses"][k] + S_here[k] @ here
            ax.plot(xs, (target - S_here[k, 0] * xs) / S_here[k, 1], color=COLOUR[name_of], lw=2.5,
                    label=f"{name_of} strip edges (linear)" if edge < 0 else None, zorder=2)
    square = np.array([[-1, -1], [1, -1], [1, 1], [-1, 1], [-1, -1]]) * r0 + here
    ax.plot(square[:, 0], square[:, 1], color=COLOURS["black"], lw=3, ls="--", label=f"trust square, r = {r0:.1f}",
            zorder=3)
    move_rows = []
    for point, title, d in candidates:
        text, n_fit = move_label(point, title)
        is_solver = d is None
        ax.annotate("", xy=point, xytext=here, arrowprops=dict(arrowstyle="-|>", color=COLOURS["black"],
                                                               lw=4 if is_solver else 2, mutation_scale=22), zorder=4)
        ax.plot(*point, "*" if is_solver else "o", color=COLOURS["black"], ms=22 if is_solver else 10,
                mfc=COLOURS["black"] if is_solver else "white", mew=2, zorder=6)
        if is_solver:
            where = np.array([point[0] + 0.05, here[1] - view - 0.1])
            ax.annotate("", xy=point, xytext=where + np.array([0.0, 0.14]), zorder=6,
                        arrowprops=dict(arrowstyle="-|>", color=COLOURS["black"], lw=2.5, ls="--", mutation_scale=20))
        else:
            where = point + 0.62 * r0 * d / np.abs(d).max()
        ax.text(*where, text, ha="center", va="center", fontsize=13, fontweight="bold" if is_solver else "normal",
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=COLOURS["black"], lw=3 if is_solver else 1.5),
                zorder=7)
        move_rows.append([title, f"({fmt(point[0])}, {fmt(point[1])})",
                          ", ".join(signed(v / u[k], 2) for k, v in enumerate(predicted_at(point))), str(n_fit)])
    ax.plot(*here, "X", color=COLOURS["black"], ms=16, zorder=8)
    tag(ax, here + np.array([0.04, 0.05]), "now")
    box_frame(ax, bk["low"], bk["high"])
    ax.set_xlim(here[0] - view, here[0] + view)
    ax.set_ylim(here[1] - view - 0.27, here[1] + view)
    ax.set_xlabel("a = change of ln k0(Ar)")
    ax.set_ylabel("b = change of ln k")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2, frameon=False, fontsize=12)
    save(fig, str(OUT / "fig_moves"))
    plt.close(fig)
    now_text, now_fit = move_label(here, "now")
    lines = [say(f"Action 3 of the walk, {SHORT[DETAIL]}, round 1. The current point is the published point (cross). "
                 f"Here {now_fit} of 3 fit."),
             say("For a move to any point p, the linear model predicts the miss of each measurement from S:"),
             eq("predicted miss_i(p) = miss_i(now) + S_i · (p − now);  i fits when |predicted miss_i| ≤ u_i"),
             say("Each label gives, for one move, the predicted miss/u of A, B and C and whether each fits. A move fits "
                 "a measurement when the point is between the two edges of its strip (coloured lines)."),
             say(f"The figure shows 8 moves to the edge of the trust square (r = {r0:.1f}). The solver does not test "
                 "moves one by one: it searches every point of the square at once (the mixed-integer program, slides "
                 "below) and returns the point inside the most strips (star)."),
             say("The star is only a prediction. Action 4 simulates it directly: " + ", ".join(
                 f"{l} {signed(v / u[k], 2)}" for k, (l, v) in enumerate(zip(LABELS, first["trial_misses"])))
                 + f" → {first['count']} fit (was {first['was']}); "
                 + sb["log"][0][-1] + " (total excess = Σ max(0, |miss_i|/u_i − 1), next slides).", "A")]
    deck.add("8a", f"Step 8a. The walk, action 3: which move fits the most? ({SHORT[DETAIL]}, round 1)",
             "From the current point, what does each move predict for A, B and C?", lines, figure="fig_moves.png",
             drawn={"header": ["Move", "Point (a, b)", "Predicted miss/u (A, B, C)", "Fit"], "rows": move_rows},
             notes="The moves go in 8 directions to the edge of the trust square, cut to the box. The solver's point "
                   "is the answer of start_point.largest_group in round 1.")

    # ---- 8a. the walk on the real data -----------------------------------------------------------------------------------
    use_prosper_style()
    fig, ax = plt.subplots(figsize=FIGURE_SIZE)
    histories = {}
    for n in NAMES:
        history = np.load(TEST_DIR / f"state_{core.core_file(n).stem}.npz")["history"]
        histories[n] = history
        steps_x = np.arange(len(history))
        ax.plot(steps_x, history, color=COLOUR[n], ls=STYLE[n], lw=OUTLINE_PT, marker="o", ms=8, label=SHORT[n])
        ax.plot(len(history), group_size[n], "D", color=COLOUR[n], ms=12, zorder=6)
        if n in direct_counts:
            ax.axhline(direct_counts[n].max(), color=COLOUR[n], ls=STYLE[n], lw=2)
    ax.set_xlabel("kept step (0 = published; diamond = middle)")
    ax.set_ylabel("measurements that fit (of 650)")
    ax.legend(loc="lower right", frameon=False)
    save(fig, str(OUT / "fig_walk_real"))
    plt.close(fig)
    lines = [say("The same walk on the real data (laptop test). Each kept step is a point that fits more measurements in "
                 "direct simulation, or the same number with misses closer to u.")]
    for n in NAMES:
        best = f"; best random point {int(direct_counts[n].max())} ({len(direct_counts[n])} points)" if n in direct_counts else ""
        lines.append(eq(f"{SHORT[n]}: " + " → ".join(str(int(c)) for c in histories[n]) + f" → middle {group_size[n]}{best}"))
    lines.append(say("Each kept step costs one point simulation for each moving parameter (to measure S) and the tried "
                     "points. Each point simulation is 650 delays."))
    if direct_counts:
        lines += [say("The thin horizontal lines are the best random points of the earlier slide. The walk passes them at "
                  "kept step " + ", ".join(
                      f"{int(np.argmax(histories[n] > direct_counts[n].max()))} ({SHORT[n]})"
                      if (histories[n] > direct_counts[n].max()).any() else f"none ({SHORT[n]})"
                      for n in NAMES if n in direct_counts) + ".", "A")]
    deck.add("8a", "Step 8a. The walk on the real data (laptop test)",
             "Does the walk do better than random points with 650 measurements?", lines, figure="fig_walk_real.png",
             drawn={"header": ["Drawn", "Values", "Style"],
                    "rows": [[SHORT[n], " → ".join(str(int(c)) for c in histories[n]) + f"; middle {group_size[n]}",
                              f"{STYLE[n]} line, circles; diamond"] for n in NAMES]
                    + [[f"best random point, {SHORT[n]}", str(int(direct_counts[n].max())), f"thin {STYLE[n]} line"]
                       for n in NAMES if n in direct_counts]},
             notes="results/start_point_test/state_<mechanism>.npz (history) and group.csv; deck/box_samples.py.")

    # the pairs of GRI in the linear model: the whole parallelograms and their corners
    pair_rows, parallelograms = [], {}
    for (i, j) in ((0, 1), (0, 2), (1, 2)):
        corners = []
        for ei, ej in ((-1, -1), (-1, 1), (1, 1), (1, -1)):              # the order around the parallelogram
            x, _ = cramer([gri["S"][i, 0], gri["S"][i, 1], ei * u[i] - gri["miss"][i]],
                          [gri["S"][j, 0], gri["S"][j, 1], ej * u[j] - gri["miss"][j]])
            corners.append(x)
        corners = np.array(corners)
        parallelograms[LABELS[i] + LABELS[j]] = corners
        inside = polygon_of(strip_halfplanes(gri["miss"], gri["S"], u, [i, j]), gri["low"], gri["high"])
        verdict = "yes: part lies in the box" if len(inside) else "no: all of it is outside the box"
        pair_rows.append([LABELS[i] + LABELS[j], "; ".join(f"({fmt(c[0], 2)}, {fmt(c[1], 2)})" for c in corners),
                          f"{fmt(corners[:, 0].min(), 2)} to {fmt(corners[:, 0].max(), 2)}", verdict])
    x, text = cramer([gri["S"][0, 0], gri["S"][0, 1], -u[0] - gri["miss"][0]],
                     [gri["S"][1, 0], gri["S"][1, 1], -u[1] - gri["miss"][1]])
    use_prosper_style()
    fig, ax = plt.subplots(figsize=FIGURE_SIZE)
    pair_style = dict(zip(parallelograms, (("-", "o", (0.9, -0.9)), ("--", "s", (1.1, -0.5)), (":", "^", (0.9, -0.9)))))
    for pair, corners in parallelograms.items():
        line_style, marker, offset = pair_style[pair]
        closed = np.vstack([corners, corners[:1]])
        ax.fill(closed[:, 0], closed[:, 1], color=COLOURS["grey_points"], alpha=0.3, lw=0)
        ax.plot(closed[:, 0], closed[:, 1], color=COLOURS["black"], lw=3, ls=line_style)
        ax.plot(corners[:, 0], corners[:, 1], marker, color=COLOURS["black"], ms=11, zorder=6)
        middle_of_pair = corners.mean(axis=0)
        ax.annotate(f"{pair}: corners {marker_name[marker]}", xy=middle_of_pair, xytext=middle_of_pair + np.array(offset),
                    fontsize=ANNOT_PT, fontweight="bold", ha="left", va="center",
                    arrowprops=dict(arrowstyle="-|>", color=COLOURS["black"], lw=2.5),
                    bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none"), zorder=7)
    box_frame(ax, gri["low"], gri["high"])
    tag(ax, (gri["low"][0], gri["high"][1] + 0.25), "the box", ha="left")
    every = np.vstack(list(parallelograms.values()) + [np.array([gri["low"], gri["high"]])])
    ax.set_xlim(every[:, 0].min() - 0.4, every[:, 0].max() + 0.4)
    ax.set_ylim(every[:, 1].min() - 0.4, every[:, 1].max() + 0.6)
    ax.set_xlabel("a = change of ln k0(Ar)")
    ax.set_ylabel("b = change of ln k")
    save(fig, str(OUT / "fig_pairs_gri"))
    plt.close(fig)
    lines = [say("Two strips meet in a parallelogram: the points that fit both measurements. A pair fits together when "
                 "part of its parallelogram lies in the box."),
             say("Its four corners: each edge of the first measurement crosses each edge of the second (2 × 2 = 4). "
                 "One corner, A low edge with B low edge, by Cramer's rule:"),
             eq(f"{term(gri['S'][0, 0], 'a', first=True)} {term(gri['S'][0, 1], 'b')} = {fmt(-u[0] - gri['miss'][0])};  "
                f"{term(gri['S'][1, 0], 'a', first=True)} {term(gri['S'][1, 1], 'b')} = {fmt(-u[1] - gri['miss'][1])}"),
             eq(text),
             say(f"The figure is zoomed out to show every corner. The box of {SHORT[CONFLICT]} ({fmt(gri['low'][0])} ≤ a ≤ "
                 f"{fmt(gri['high'][0])}, {fmt(gri['low'][1])} ≤ b ≤ {fmt(gri['high'][1])}) is the thick frame on the "
                 "right."),
             say("AB and AC lie far to the left of the box, so in the linear model A cannot fit with B or with C. BC "
                 "reaches into the box."),
             say("The parallelograms are long and thin because the strips of A, B and C are almost parallel: their rows "
                 "S_i point almost the same way.")]
    deck.add("8a", f"Step 8a. Where the pairs meet ({SHORT[CONFLICT]}, linear model)",
             "Where are the corners of AB, AC and BC, and which pairs reach the box?", lines,
             table={"header": ["Pair", "Corners (a, b) of the parallelogram", "a range", "In the box?"], "rows": pair_rows},
             figure="fig_pairs_gri.png",
             drawn={"header": ["Drawn", "Corners (a, b)", "Style"],
                    "rows": [[pair, "; ".join(f"({fmt(c[0], 3)}, {fmt(c[1], 3)})" for c in corners),
                              f"outline '{pair_style[pair][0]}', corners: {marker_name[pair_style[pair][1]]}"]
                             for pair, corners in parallelograms.items()]
                    + [["the box", f"{fmt(gri['low'][0], 3)} ≤ a ≤ {fmt(gri['high'][0], 3)}; {fmt(gri['low'][1], 3)} ≤ b ≤ "
                        f"{fmt(gri['high'][1], 3)}", "thick frame"]]},
             notes="Each corner solves two edge equations by Cramer's rule (cramer).")

    # GRI in direct simulation
    sg = search[CONFLICT]
    use_prosper_style()
    fig, ax = plt.subplots(figsize=FIGURE_SIZE)
    both = np.logical_and.reduce([gri_fits[:, :, i] for i in np.flatnonzero(groups[CONFLICT])]).astype(float)
    if both.any():
        ax.contourf(gri_a, gri_b, both.T, levels=[0.5, 1.5], colors=[COLOURS["grey_points"]], alpha=0.35)
    span = gri["high"] - gri["low"]
    xs = np.linspace(gri["low"][0] - span[0], gri["high"][0] + span[0], 400)
    for k, name_of in enumerate(LABELS):
        z = (gri_ln[:, :, k] - ln_meas[k]).T / u[k]
        ax.contour(gri_a, gri_b, z, levels=[-1, 1], colors=[COLOUR[name_of]], linewidths=OUTLINE_PT,
                   linestyles="solid")
        for edge in (-1, 1):
            ax.plot(xs, (edge * u[k] - gri["miss"][k] - gri["S"][k, 0] * xs) / gri["S"][k, 1], color=COLOUR[name_of],
                    lw=2, ls="--")
        ax.plot([], [], color=COLOUR[name_of], lw=OUTLINE_PT, label=f"{name_of} direct")
    ax.plot([], [], color=COLOURS["black"], lw=2, ls="--", label="linear (thin, dashed)")
    ax.plot(*sg["start"], "o", color=COLOURS["black"], ms=14, mfc="white", mew=3, zorder=8)
    box_frame(ax, gri["low"], gri["high"])
    ax.set_xlim(gri["low"][0] - BOX_MARGIN * span[0], gri["high"][0] + BOX_MARGIN * span[0])
    ax.set_ylim(gri["low"][1] - BOX_MARGIN * span[1], gri["high"][1] + BOX_MARGIN * span[1])
    ax.set_xlabel("a = change of ln k0(Ar)")
    ax.set_ylabel("b = change of ln k")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=3, frameon=False, fontsize=12)
    save(fig, str(OUT / "fig_direct_gri"))
    plt.close(fig)
    lines = [say(f"The same plane from direct simulation on the {GRID_POINTS} × {GRID_POINTS} grid: the solid curves "
                 "are where miss_i = −u_i and +u_i. The thin dashed lines are the linear edges of the previous slide."),
             say("Near (0, 0) the two agree. Far from it they do not: the edges of A bend, because A (1005 K, 3.9 bar) "
                 "is near the second explosion limit."),
             say(f"Grey: the grid points where every member of {found} fits ({int(both.sum())} of {both.size}). The "
                 f"circle is the start point that the search found: ({fmt(sg['start'][0], 3)}, {fmt(sg['start'][1], 3)}), "
                 "misses " + ", ".join(f"{l} {fmt(v, 2)} u" for l, v in zip(LABELS, sg["start_misses"] / u)) + "."),
             say("This is why the program's answer is never trusted alone: each point that it proposes is simulated "
                 "directly, and the group is the set of measurements that fit in direct simulation.", "A")]
    deck.add("8a", f"Step 8a. The linear model against direct simulation ({SHORT[CONFLICT]})",
             "Is the linear answer right far from the published point?", lines, figure="fig_direct_gri.png",
             drawn={"header": ["Drawn", "Values", "Style"],
                    "rows": [[f"{l} direct edges", "contours miss/u = −1 and +1 of the grid", "solid"] for l in LABELS]
                    + [["linear edges", "as on the previous slides", "thin dashed"],
                       [f"{found} fits (direct)", f"{int(both.sum())} grid points", "grey"],
                       ["start point", f"({fmt(sg['start'][0], 4)}, {fmt(sg['start'][1], 4)})", "white circle"]]},
             notes="direct_grid simulates the grid with simulate.py and keeps it in hand_example/grid_<mechanism>.npz.")

    # the program of round 1 of GRI: switches, excess, big, trust square
    current0, S0, radius0, step0, group0 = search[CONFLICT]["first"]
    m = model[CONFLICT]
    step_low, step_high = np.maximum(m["low"], -radius0), np.minimum(m["high"], radius0)
    reach = np.maximum(np.abs(step_low), np.abs(step_high))
    big = np.abs(current0) + np.abs(S0) @ reach
    weight = 1.0 / (1.0 + np.sum(big / u))
    nodes = branch_and_bound(current0, S0, u, m["low"], m["high"], radius0)
    best = max((n for n in nodes if "new best" in n["status"]), key=lambda n: n["bound"])
    found_y = np.round(best["y"]).astype(bool)
    if not np.array_equal(found_y, group0) or not np.allclose(best["step"], step0, atol=1e-6):
        raise RuntimeError("the branch and bound of the deck and start_point.largest_group give different answers")
    excess_at = np.maximum(0, np.abs(current0 + S0 @ step0) / u - 1)
    use_prosper_style()
    fig, ax = plt.subplots(figsize=FIGURE_SIZE)
    view_low, view_high = step_low - 0.25, step_high + 0.25
    xs = np.linspace(view_low[0] - 1, view_high[0] + 1, 400)
    for k, name_of in enumerate(LABELS):
        for edge in (-1, 1):
            ax.plot(xs, (edge * u[k] - current0[k] - S0[k, 0] * xs) / S0[k, 1], color=COLOUR[name_of], lw=OUTLINE_PT,
                    label=name_of if edge < 0 else None)
    k = 0
    for edge in (-1, 1):
        ax.plot(xs, (edge * (1 + excess_at[k]) * u[k] - current0[k] - S0[k, 0] * xs) / S0[k, 1], color=COLOUR["A"],
                lw=3, ls=":", label=f"A band × (1 + e_A) = × {1 + excess_at[k]:.2f}" if edge < 0 else None)
    ax.plot([step_low[0], step_high[0], step_high[0], step_low[0], step_low[0]],
            [step_low[1], step_low[1], step_high[1], step_high[1], step_low[1]], color=COLOURS["black"], lw=3, ls="--",
            label=f"trust square, radius {radius0:.1f}")
    box_frame(ax, m["low"], m["high"])
    ax.plot(0, 0, "X", color=COLOURS["black"], ms=14, zorder=8)
    ax.plot(*step0, "o", color=COLOURS["black"], ms=14, mfc="white", mew=3, zorder=8)
    tag(ax, step0 + np.array([0.03, 0.05]), "program's point")
    ax.set_xlim(view_low[0], view_high[0])
    ax.set_ylim(view_low[1], view_high[1])
    ax.set_xlabel("a = change of ln k0(Ar)")
    ax.set_ylabel("b = change of ln k")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=3, frameon=False, fontsize=12)
    save(fig, str(OUT / "fig_program_gri"))
    plt.close(fig)
    lines = [say("For each measurement i the program has two more numbers that the solver chooses:"),
             say("a switch y_i: 1 = i is in the group, 0 = i is left out;"),
             say("an excess e_i ≥ 0: how much wider than u_i the band of i must be to reach the point, |miss_i| = "
                 "u_i (1 + e_i). It is not data and it never changes u."),
             eq("|miss_i + S_i · (a, b)| ≤ u_i (1 + e_i),   u_i e_i ≤ big_i (1 − y_i)"),
             say("y_i = 1 forces e_i = 0: i must fit. y_i = 0 lets e_i grow to big_i / u_i, so i may be anywhere in the "
                 "trust square. big_i is the largest |miss_i| there:"),
             eq("big_i = |miss_i| + |S_ia| max|a| + |S_ib| max|b|")]
    for k, name_of in enumerate(LABELS):
        lines.append(eq(f"{name_of}: {abs(current0[k]):.3f} + {abs(S0[k, 0]):.3f} × {reach[0]:.3f} + {abs(S0[k, 1]):.3f} "
                        f"× {reach[1]:.3f} = {big[k]:.3f}", name_of))
    lines += [eq("maximise  (y_A + y_B + y_C) − w (e_A + e_B + e_C)"),
              eq(f"w = 1 / (1 + Σ big_i / u_i) = 1 / (1 + {np.sum(big / u):.2f}) = {weight:.4f}"),
              say("First goal: the most switches at 1. Second goal (w is so small that it never outweighs one more "
                  "measurement): bring the left-out measurements closer. Without it, the search stopped in Burke "
                  "with B and C although A, B and C fit."),
              eq(f"answer: y = ({', '.join(str(int(g)) for g in group0)}) at ({fmt(step0[0])}, {fmt(step0[1])}); "
                 f"e = ({', '.join(f'{v:.2f}' for v in excess_at)})")]
    deck.add("8a", f"Step 8a. The mixed-integer program: switches and excess ({SHORT[CONFLICT]}, round 1)",
             "What does the program choose, and where does e_i come from?", lines, figure="fig_program_gri.png",
             drawn={"header": ["Drawn", "Values", "Style"],
                    "rows": [[f"{l} edges", f"{term(S0[k, 0], 'a', first=True)} {term(S0[k, 1], 'b')} = "
                              f"{fmt(-u[k] - current0[k])} and {fmt(u[k] - current0[k])}", "solid"] for k, l in enumerate(LABELS)]
                    + [["A band widened", f"{term(S0[0, 0], 'a', first=True)} {term(S0[0, 1], 'b')} = ±{(1 + excess_at[0]) * u[0]:.3f} "
                        f"− ({fmt(current0[0])})", "dotted, through the program's point"],
                       ["trust square", f"{fmt(step_low[0])} ≤ a ≤ {fmt(step_high[0])}; {fmt(step_low[1])} ≤ b ≤ "
                        f"{fmt(step_high[1])}", "dashed"],
                       ["program's point", f"({fmt(step0[0], 4)}, {fmt(step0[1], 4)})", "white circle"],
                       ["published point", "(0, 0)", "cross"]]},
             notes="start_point.largest_group; scipy milp (HiGHS). In the full run there are 650 switches.")

    error_line = np.abs(line_direct - line_linear) / u[None, :]
    use_prosper_style()
    fig, ax = plt.subplots(figsize=FIGURE_SIZE)
    for k, name_of in enumerate(LABELS):
        ax.plot(line_a, error_line[:, k], color=COLOUR[name_of], lw=OUTLINE_PT, label=name_of)
    for edge in (-start_point.FIRST_RADIUS, start_point.FIRST_RADIUS):
        ax.axvline(edge, color=COLOURS["black"], lw=3, ls="--")
    tag(ax, (start_point.FIRST_RADIUS + 0.02, 0.9 * error_line.max()), f"radius {start_point.FIRST_RADIUS:.1f}")
    ax.set_xlim(line_a[0], line_a[-1])
    ax.set_xlabel("a = change of ln k0(Ar)   (b = 0)")
    ax.set_ylabel("|direct − linear| / u")
    ax.legend(loc="upper center", frameon=False)
    save(fig, str(OUT / "fig_trust_error"))
    plt.close(fig)
    inner = np.abs(line_a) <= start_point.FIRST_RADIUS + 1e-9
    lines = [say("The linear model is trusted only near the point where its S were made. The program may move only "
                 "inside a square of half-width r (the trust radius) about the current point, cut to the box:"),
             eq("|a − a_now| ≤ r,  |b − b_now| ≤ r"),
             say(f"r = {start_point.FIRST_RADIUS:.1f} in the first round: a factor e^{start_point.FIRST_RADIUS:.1f} = "
                 f"{np.exp(start_point.FIRST_RADIUS):.2f} on k. It is our setting (start_point.FIRST_RADIUS), not a value "
                 "from the data. The rule then changes it:"),
             say(f"a step that is not kept: r / 2 (not below {start_point.SMALLEST_RADIUS}); a kept step that fits as "
                 f"many as the program predicted: 2 r (not above {start_point.LARGEST_RADIUS:.1f})."),
             say(f"The figure ({SHORT[DETAIL]}, along a at b = 0) shows the error of the linear model:"),
             eq(f"inside ±{start_point.FIRST_RADIUS:.1f}: largest error " + ", ".join(
                 f"{l} {error_line[inner, k].max():.2f} u" for k, l in enumerate(LABELS))),
             eq("over the whole box:   largest error " + ", ".join(
                 f"{l} {error_line[:, k].max():.2f} u" for k, l in enumerate(LABELS))),
             say(f"{SHORT[CONFLICT]}, round 1: the square is {fmt(step_low[0])} ≤ a ≤ {fmt(step_high[0])}, "
                 f"{fmt(step_low[1])} ≤ b ≤ {fmt(step_high[1])} (previous slide, dashed).")]
    deck.add("8a", "Step 8a. The trust radius", "Why may the program move only a little in each round?", lines,
             figure="fig_trust_error.png",
             drawn={"header": ["Drawn", "Values", "Style"],
                    "rows": [[l, f"|direct − linear| / u along a; largest {error_line[:, k].max():.2f} u at a = "
                              f"{fmt(line_a[np.argmax(error_line[:, k])], 3)}", "solid"] for k, l in enumerate(LABELS)]
                    + [["trust radius", f"a = ±{start_point.FIRST_RADIUS:.1f}", "dashed"]]},
             notes="The same direct simulations as the slide 'Why a linear model?'.")

    tree_figure(OUT / "fig_bb_tree.png", nodes)
    lines = [say("The relaxation: let each switch take any value from 0 to 1. That is a linear program, fast to solve, "
                 "and its best value is an upper bound: no choice of whole switches can do better."),
             say("Split: when a switch is between 0 and 1, make two branches, the switch = 1 and = 0, and solve each."),
             say("Drop: a branch whose bound is not larger than the best whole answer, or that has no point.")]
    lines.append(say("Node 1 (nothing fixed) gives the bound " + f"{nodes[0]['bound']:.3f}" + ": at most 2 measurements, "
                     "since 2.164 < 3. Each node of the figure gives its bound and its relaxed y; the next slide lists "
                     "every node. Orange: a dropped branch."))
    lines.append(say(f"Answer: y = ({', '.join(str(int(v)) for v in found_y)}) at ({fmt(best['step'][0])}, "
                     f"{fmt(best['step'][1])}), the same as the solver of the code (HiGHS). HiGHS adds more rules, so "
                     "its path can differ, but not its answer."))
    deck.add("8a", f"Step 8a. Branch and bound ({SHORT[CONFLICT]}, round 1)",
             "How does the solver find the best switches without a list of all sets?", lines, figure="fig_bb_tree.png",
             drawn={"header": ["Node", "Fixed switches", "Bound; relaxed y", "What happened"],
                    "rows": [[str(n["id"] + 1), ", ".join(f"y_{LABELS[i]} = {v}" for i, v in n["fixed"].items()) or "none",
                              (f"{n['bound']:.3f}; (" + ", ".join(f"{v:.3f}" for v in n["y"]) + ")") if "bound" in n else "—",
                              n["status"]] for n in nodes]},
             notes="branch_and_bound in this script: each node is a scipy linprog of start_point's program with relaxed "
                   "switches. Black boxes: split or best; orange boxes: dropped.")

    deck.add("8a", "Step 8a. The rounds of the search, checked by direct simulation",
             "Does the point of the program really fit, when the delays are simulated?",
             [say("One round: new S at the current point, the program in the trust square, then a direct simulation at "
                  "the program's point. The step is kept when more measurements fit, or the same number with a smaller "
                  "total excess:"),
              eq("total excess = Σ max(0, |miss_i| / u_i − 1)"),
              say("The excess only steers the search toward the measurements that do not fit yet; the test of the group "
                  "stays |miss| ≤ u."),
              say("A step that is not kept halves the trust radius and tries again from the same point. After a kept "
                  "step, the kept point is the new current point, and new S come from forward differences there "
                  f"(h = {sens.STEP_LN}); the next slide shows why."),
              say("The search stops when every measurement fits (the total excess is then 0, so no step can be "
                  "better), when no step is kept, or when a kept step with the same count lowers the excess by less "
                  f"than {start_point.STOP_CHANGE:.0%}."),
              say("The program puts members exactly on an edge (miss = ±1.000 u). In direct simulation such a member is "
                  "then just inside or just outside. Near ±1 the tables give as many digits as it takes to show which: "
                  "+0.9997 fits, +1.00001 does not.")],
             notes="The same rules as start_point.search, with the direct simulations of simulate.py.")

    # why new S at each new point: the error of the prediction at each tried point, with old S and with new S
    S_published = sb["path"][0]["S"]
    first_tries = [next(p for p in sb["path"] if p["round"] == r) for r in range(2, rounds_used + 1)]
    old_error = np.array([np.abs(sb["published_misses"] + S_published @ p["trial"] - p["trial_misses"]) / u
                          for p in first_tries])
    new_error = np.array([np.abs(p["from_misses"] + p["S"] @ (p["trial"] - p["from"]) - p["trial_misses"]) / u
                          for p in first_tries])
    S_last = sb["S_end"]
    use_prosper_style()
    fig, ax = plt.subplots(figsize=FIGURE_SIZE)
    rounds_x = [p["round"] for p in first_tries]
    for k, name_of in enumerate(LABELS):
        ax.plot(rounds_x, old_error[:, k], color=COLOUR[name_of], lw=3, ls="--", marker="s", ms=10)
        ax.plot(rounds_x, new_error[:, k], color=COLOUR[name_of], lw=OUTLINE_PT, ls="-", marker="o", ms=10,
                label=name_of)
    ax.axhline(1.0, color=COLOURS["black"], lw=2, ls=":")
    tag(ax, (rounds_x[-1], 1.08), "error = u", va="bottom", ha="right")
    ax.plot([], [], color=COLOURS["black"], lw=3, ls="--", marker="s", label="S of the published point")
    ax.plot([], [], color=COLOURS["black"], lw=OUTLINE_PT, marker="o", label="S of the current point")
    ax.set_xticks(rounds_x)
    ax.set_xlabel("round (first tried point of the round)")
    ax.set_ylabel("|predicted − direct miss| / u")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=3, frameon=False, fontsize=12)
    save(fig, str(OUT / "fig_new_S"))
    plt.close(fig)
    lines = [say("The new point is the point that the last round kept: the program proposed it, and direct simulation "
                 "showed more fits there (or the same number with misses closer to u)."),
             say("S is the slope of each delay at the point where it was measured. The delays bend, so the slope changes "
                 f"from point to point. A of {SHORT[DETAIL]}, at the published point and at the last point of the walk:"),
             eq(f"S_A = ({fmt(S_published[0, 0])}, {fmt(S_published[0, 1])}) at (0, 0);  "
                f"({fmt(S_last[0, 0])}, {fmt(S_last[0, 1])}) at ({fmt(sb['corner'][0])}, {fmt(sb['corner'][1])})"),
             say("The figure tests both slopes at each tried point: the prediction from the published point with its S "
                 "(dashed), and from the current point with its new S (solid), against direct simulation:")]
    lines += [eq(f"round {r}: largest error, old S {old_error[k].max():.2f} u; new S {new_error[k].max():.2f} u")
              for k, r in enumerate(rounds_x)]
    better = bool((new_error.max(axis=1) < old_error.max(axis=1)).all())
    worst_new = int(np.argmax(new_error.max(axis=1)))
    lines.append(say(("In every round the S of the current point predicts better than the S of the published point. "
                      if better else "The S of the current point does not predict better in every round. ")
                     + f"It is still not exact (round {rounds_x[worst_new]}: {new_error[worst_new].max():.2f} u), so "
                     "every tried point is simulated directly before it is kept. B and C hardly bend: their lines lie "
                     "near 0.", "A"))
    deck.add("8a", f"Step 8a. Why new S at each new point? ({SHORT[DETAIL]})",
             "What is the new point, and why measure S again there?", lines, figure="fig_new_S.png",
             drawn={"header": ["Round", "Tried point (a, b)", "Error with old S (A, B, C)", "Error with new S (A, B, C)"],
                    "rows": [[str(r), f"({fmt(p['trial'][0])}, {fmt(p['trial'][1])})",
                              ", ".join(f"{v:.2f}" for v in old_error[k]), ", ".join(f"{v:.2f}" for v in new_error[k])]
                             for k, (r, p) in enumerate(zip(rounds_x, first_tries))]},
             notes="Old: miss at (0, 0) + S(0, 0) · point. New: miss at the current point + S(current) · (point − "
                   "current). Both against the direct miss at the tried point.")
    for name in NAMES:
        log = search[name]["log"]
        kept_rows = [r for r in log if r[-1].startswith("kept")]
        parts = [log[k:k + ROUNDS_PER_SLIDE] for k in range(0, len(log), ROUNDS_PER_SLIDE)]
        for number, part in enumerate(parts):
            more = f" ({number + 1} of {len(parts)})" if len(parts) > 1 else ""
            deck.add("8a", f"Step 8a. The rounds of the search: {SHORT[name]}{more}",
                     "Which steps did the search keep, and why did it stop?",
                     [say(f"{len(kept_rows)} steps kept; after the last one, {fit_count(search[name]['corner_misses'])} "
                          "measurements fit"
                          + (", which is all of them, so the search stops" if search[name]["all_fit"] else "")
                          + ". 'Program's group' is the linear prediction; the misses are direct.")],
                     table={"header": ["Round", "Radius", "Program's group", "Point (a, b)", "Direct miss/u (A, B, C)",
                                       "Fit (direct); total excess", "Step"], "rows": part})

    # the group: edges, corners, margin, middle (the linear model at the last point of the search)
    sd = search[DETAIL]
    m = model[DETAIL]
    members = np.flatnonzero(np.abs(sd["corner_misses"]) <= u)
    group_poly = polygon_of(halfplanes_about(sd["corner"], sd["corner_misses"], sd["S_end"], u, members),
                            *sd["middle_box"])
    inner_poly = polygon_of(halfplanes_about(sd["corner"], sd["corner_misses"], sd["S_end"], u, members,
                                             1 - sd["margin"]), *sd["middle_box"])
    corner_rows = []
    for c in group_poly:
        found_edges = binding_text(sd["corner_misses"] - sd["S_end"] @ sd["corner"], sd["S_end"], u, members,
                                   *sd["middle_box"], c, "end of the last trust square (cut to the box)")
        corner_rows.append([f"({fmt(c[0], 4)}, {fmt(c[1], 4)})", " and ".join(n for _, n in found_edges)])
    group_full = polygon_of(halfplanes_about(sd["corner"], sd["corner_misses"], sd["S_end"], u, members),
                            m["low"], m["high"])
    square_low, square_high = sd["middle_box"]
    use_prosper_style()
    fig, (ax_all, ax) = plt.subplots(1, 2, figsize=WIDE_FIGURE_SIZE)
    for axis, poly in ((ax_all, group_full), (ax, group_poly)):
        closed = np.vstack([poly, poly[:1]])
        axis.fill(closed[:, 0], closed[:, 1], color=COLOURS["grey_points"], alpha=0.3, lw=0)
        axis.plot(closed[:, 0], closed[:, 1], color=COLOURS["black"], lw=OUTLINE_PT if axis is ax else 3)
        axis.plot([square_low[0], square_high[0], square_high[0], square_low[0], square_low[0]],
                  [square_low[1], square_low[1], square_high[1], square_high[1], square_low[1]], color=COLOURS["blue"],
                  lw=3, ls=":")
        axis.plot(*sd["corner"], "o", color=COLOURS["vermilion"], ms=16, mfc="none", mew=4, zorder=8)
        axis.plot(*sd["middle"], "o", color=COLOURS["blue"], ms=11, zorder=9)
        axis.set_xlabel("a = change of ln k0(Ar)")
    pad = 0.25 * (group_full.max(axis=0) - group_full.min(axis=0)) + 0.01
    ax_all.set_xlim(group_full[:, 0].min() - pad[0], group_full[:, 0].max() + pad[0])
    ax_all.set_ylim(group_full[:, 1].min() - pad[1], group_full[:, 1].max() + pad[1])
    ax_all.axvline(m["low"][0], color=COLOURS["black"], lw=OUTLINE_PT + 2)
    ax_all.set_ylabel("b = change of ln k")
    ax_all.set_title("the whole set that fits the group", fontsize=16)
    if len(inner_poly) > 2:
        inner_closed = np.vstack([inner_poly, inner_poly[:1]])
        ax.plot(inner_closed[:, 0], inner_closed[:, 1], color=COLOURS["blue"], lw=3, ls="--")
    ax.plot(group_poly[:, 0], group_poly[:, 1], "s", color=COLOURS["black"], ms=11, zorder=7)
    ax.plot([], [], color=COLOURS["black"], lw=OUTLINE_PT, label="edges of the group")
    ax.plot([], [], "s", color=COLOURS["black"], ms=11, label="corners")
    ax.plot([], [], color=COLOURS["blue"], lw=3, ls=":", label=f"last trust square, r = {sd['radius']:.3f}")
    ax.plot([], [], "o", color=COLOURS["vermilion"], ms=14, mfc="none", mew=4, label="last point of the search")
    ax.plot([], [], "o", color=COLOURS["blue"], ms=11, label=f"middle (start point), t = {sd['margin']:.3f}")
    pad = 0.12 * (square_high - square_low)
    ax.set_xlim(square_low[0] - pad[0], square_high[0] + pad[0])
    ax.set_ylim(square_low[1] - pad[1], square_high[1] + pad[1])
    ax.set_title("inside the last trust square", fontsize=16)
    fig.legend(*ax.get_legend_handles_labels(), loc="outside lower center", ncol=3, frameon=False, fontsize=12)
    save(fig, str(OUT / "fig_group"))
    plt.close(fig)
    on_edge = [f"{LABELS[i]} {miss_u(sd['corner_misses'][i] / u[i], 3)} u" for i in members]
    # what limits the middle: a wall of the allowed box, or the last trust square (each side of the middle box)
    box_side = (np.isclose(sd["middle_box"][0], m["low"]), np.isclose(sd["middle_box"][1], m["high"]))
    at_side = (np.isclose(sd["middle"], sd["middle_box"][0]), np.isclose(sd["middle"], sd["middle_box"][1]))
    on_wall = bool((at_side[0] & box_side[0]).any() or (at_side[1] & box_side[1]).any())
    on_square = bool((at_side[0] & ~box_side[0]).any() or (at_side[1] & ~box_side[1]).any())
    lines = [say("Why move: the last point of the walk is the solver's answer, and a linear solver always answers at a "
                 "corner of the group, where members sit on the edge of their strip. At the last point of "
                 f"{SHORT[DETAIL]}: " + ", ".join(on_edge) + "."),
             say("A member on its edge fits only just. A small error can push it out: the linear model, the surrogates "
                 f"of step 8b (allowed error {check_surrogate.HELD_BACK_LIMIT} u) or the ODE solver. Steps 8b and 9 start "
                 "from the middle, so every member should fit there with room to spare."),
             say(f"Left: the set that fits the group ({''.join(LABELS[i] for i in members)}) in the linear model at the "
                 "last point (grey). Right: its part inside the last trust square."),
             say("Edge: a line where one member sits exactly on its strip edge, miss_i = −u_i or +u_i. Corner: where two "
                 "edges meet, or an edge meets a wall."),
             say("Margin t and middle: shrink every strip of the group to (1 − t) u. The middle is the point that "
                 "stays inside for the largest t, so the member closest to its edge is as far from it as possible "
                 "(one linear program):"),
             eq("maximise t  with  |miss_i + S_i · step| ≤ u_i (1 − t)  for each i of the group"),
             eq(f"t = {sd['margin']:.3f}; linear misses at the middle: " + ", ".join(
                 f"{l} {fmt(sd['middle_linear'][k] / u[k], 3)} u" for k, l in enumerate(LABELS) if k in members)),
             eq("direct misses at the middle: " + ", ".join(
                 f"{l} {fmt(sd['middle_misses'][k] / u[k], 3)} u" for k, l in enumerate(LABELS))),
             say(f"The middle is searched only inside the last trust square (r = {sd['radius']:.3f}), where the linear "
                 "model holds. Here the middle lies "
                 + ("on an edge of that square" if on_square else "inside that square")
                 + (f", on the wall a = {fmt(m['low'][0], 4)} of the box." if on_wall else ".")),
             say("The middle replaces the last point only when every member still fits in direct simulation. It is the "
                 "start point of steps 8b and 9."),
             say(f"The room is t = {sd['margin']:.3f} u, "
                 + (f"less than the {check_surrogate.HELD_BACK_LIMIT} u error that step 8b allows: a surrogate error "
                    "could push a member out" if sd["margin"] < check_surrogate.HELD_BACK_LIMIT else
                    f"more than the {check_surrogate.HELD_BACK_LIMIT} u error that step 8b allows: a surrogate error of "
                    "that size cannot push a member out")
                 + (". The last trust square limits the middle." if on_square else
                    ". The group itself limits the middle, not the trust square."), "A")]
    table = []
    for name in NAMES:
        s_n = search[name]
        table.append([name, "".join(l for l, g in zip(LABELS, np.abs(s_n["corner_misses"]) <= u) if g),
                      f"({fmt(s_n['corner'][0], 4)}, {fmt(s_n['corner'][1], 4)})",
                      f"({fmt(s_n['middle'][0], 4)}, {fmt(s_n['middle'][1], 4)}); t = {s_n['margin']:.3f}",
                      ", ".join(miss_u(v, 3) for v in s_n["middle_misses"] / u), "middle" if s_n["keeps"] else "last point"])
    deck.add("8a", f"Step 8a. Edges, corners, margin and middle of the group ({SHORT[DETAIL]})",
             "Where are the corners and the middle of a group, and why start in the middle?", lines,
             table={"header": ["Mechanism", "Group", "Last point (a, b)", "Middle (a, b); margin t",
                               "Direct miss/u at the middle", "Start point"], "rows": table},
             figure="fig_group.png",
             drawn={"header": ["Corner (a, b)", "Conditions that hold with equality"], "rows": corner_rows},
             notes="start_point.middle_of_group. The square of the last round limits the middle.")

    # ridge region
    group = groups[DETAIL]
    m = dict(model[DETAIL])
    start = middles[DETAIL]
    m["S"] = search[DETAIL]["S_start"]                     # the sensitivities at the start point
    miss_start = start_miss[DETAIL]
    m["miss"] = miss_start - m["S"] @ start                # the linear model about the start point, in (a, b)
    low_s, high_s = m["low"] - start, m["high"] - start
    Vt, singular, z_low, z_high = region.ridge_region(miss_start[group], m["S"][group], u[group], low_s, high_s)
    scaled = (m["S"][group] / u[group][:, None]) * width[None, :]
    gram = scaled.T @ scaled
    trace, det = np.trace(gram), np.linalg.det(gram)
    eigen = [(trace + s * np.sqrt(trace ** 2 - 4 * det)) / 2 for s in (1, -1)]
    lines = [say("The data fix some directions of (a, b) and leave others free. Scale S at the start point to "
                 "measurement uncertainties per allowed width (rows of the group):"),
             eq("M_ij = S_ij × width_j / u_i;  width = " + f"({width[0]:.4f}, {width[1]:.4f})")]
    for row, k in enumerate(np.flatnonzero(group)):
        label = LABELS[k]
        lines.append(eq(f"{label}: ({fmt(m['S'][k, 0])} × {width[0]:.4f} / {u[k]:.4f}, {fmt(m['S'][k, 1])} × "
                        f"{width[1]:.4f} / {u[k]:.4f}) = ({fmt(scaled[row, 0], 2)}, {fmt(scaled[row, 1], 2)})", label))
    lines += [eq(f"MᵀM = [[{gram[0, 0]:.1f}, {gram[0, 1]:.1f}], [{gram[1, 0]:.1f}, {gram[1, 1]:.1f}]]"),
              eq(f"λ = (tr ± √(tr² − 4 det)) / 2 = ({trace:.1f} ± √({trace:.1f}² − 4 × {det:.1f})) / 2 = "
                 f"{eigen[0]:.1f}, {eigen[1]:.2f}"),
              eq(f"singular values √λ = {singular[0]:.2f} (stiff), {singular[1]:.3f} (sloppy)"),
              eq(f"directions (rows of Vt): stiff ({fmt(Vt[0, 0])}, {fmt(Vt[0, 1])}), sloppy ({fmt(Vt[1, 0])}, {fmt(Vt[1, 1])})"),
              say(f"Check: MᵀM v = λ v for the stiff direction: ({(gram @ Vt[0])[0]:.1f}, {(gram @ Vt[0])[1]:.1f}) = "
                  f"{eigen[0]:.1f} × ({fmt(Vt[0, 0])}, {fmt(Vt[0, 1])}).")]
    svd_lines = lines

    # why a ridge region: a quadratic fitted over three regions of the same mechanism
    def held_back_error(name, A_poly, b_poly, poly):
        """Fit the quadratics of step 8b over one region (hit-and-run samples) and return the held-back error in u."""
        mm = model[name]
        spread = poly.max(axis=0) - poly.min(axis=0)
        count = surrogate.SAMPLES_PER_TERM * surrogate.quadratic_terms(2)
        held = count // surrogate.HELD_BACK_EVERY
        scale = np.maximum(spread, 1e-12) / 2
        steps = np.vstack([surrogate.hit_and_run(A_poly, b_poly, count - held, scale, surrogate.SEED),
                           surrogate.hit_and_run(A_poly, b_poly, held, scale, surrogate.SEED + 1)])
        held_mask = np.arange(count) >= count - held
        centre, half = (mm["low"] + mm["high"]) / 2, (mm["high"] - mm["low"]) / 2
        ln = np.array([runs.ln_tau(name, s) for s in steps])
        found = surrogate.fit((steps - centre) / half, ln, np.zeros_like(ln, dtype=int), held_mask,
                              np.ones((3, 2), dtype=bool))
        return found[4] / u

    box_A, box_b = np.vstack([np.eye(2), -np.eye(2)]), np.concatenate([m["high"], -m["low"]])
    whole = polygon_of([], m["low"], m["high"])
    axis_ends = region.group_extents(miss_start[group], m["S"][group], u[group], low_s, high_s, np.eye(2))
    axis_low, axis_high = region.widened(axis_ends)
    axis_poly = polygon_of([], np.maximum(start + axis_low, m["low"]), np.minimum(start + axis_high, m["high"]))
    ridge_dirs = Vt / width[None, :]
    ridge_A = np.vstack([box_A, ridge_dirs, -ridge_dirs])
    ridge_b = np.concatenate([box_b, z_high + ridge_dirs @ start, -(z_low + ridge_dirs @ start)])
    ridge_poly = polygon_of(list(zip(ridge_A[4:], ridge_b[4:])), m["low"], m["high"])
    set_poly = polygon_of(halfplanes_about(start, miss_start, m["S"], u, np.flatnonzero(group)), m["low"], m["high"])

    def area(poly):
        x, y = poly[:, 0], poly[:, 1]
        return 0.5 * abs(np.dot(x, np.roll(y, 1)) - np.dot(y, np.roll(x, 1)))

    regions = {"the whole box": (box_A, box_b, whole),
               "a box along a and b about the group, × 1.5": (
                   np.vstack([box_A, np.eye(2), -np.eye(2)]),
                   np.concatenate([box_b, start + axis_high, -(start + axis_low)]), axis_poly),
               "the ridge region": (ridge_A, ridge_b, ridge_poly)}
    region_rows = []
    for text, (A_poly, b_poly, poly) in regions.items():
        error = held_back_error(DETAIL, A_poly, b_poly, poly)
        region_rows.append([text, f"{100 * area(poly) / area(whole):.1f} %"] + [f"{v:.3f}" for v in error])
    use_prosper_style()
    fig, ax = plt.subplots(figsize=FIGURE_SIZE)
    for k, name_of in enumerate(LABELS):
        ax.contour(grid_a, grid_b, grid_miss[:, :, k].T, levels=[-1, 1], colors=[COLOUR[name_of]], linewidths=3,
                   linestyles="solid")
        ax.plot([], [], color=COLOUR[name_of], lw=3, label=f"{name_of} edges (direct)")
    closed = np.vstack([set_poly, set_poly[:1]])
    ax.fill(closed[:, 0], closed[:, 1], color=COLOURS["grey_points"], alpha=0.5, lw=0, label="fits the group (linear)")
    for poly, style, text in ((axis_poly, ":", "box along a and b"), (ridge_poly, "--", "ridge region")):
        closed = np.vstack([poly, poly[:1]])
        ax.plot(closed[:, 0], closed[:, 1], color=COLOURS["black"], lw=OUTLINE_PT, ls=style, label=text)
    box_frame(ax, m["low"], m["high"])
    ax.plot(*start, "o", color=COLOURS["black"], ms=12, mfc="white", mew=3, zorder=8)
    both_regions = np.vstack([axis_poly, ridge_poly])
    pad = 0.5 * (both_regions.max(axis=0) - both_regions.min(axis=0))
    ax.set_xlim(both_regions[:, 0].min() - pad[0], both_regions[:, 0].max() + pad[0])
    ax.set_ylim(both_regions[:, 1].min() - pad[1], both_regions[:, 1].max() + pad[1])
    ax.set_xlabel("a = change of ln k0(Ar)")
    ax.set_ylabel("b = change of ln k")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=3, frameon=False, fontsize=12)
    save(fig, str(OUT / "fig_region_compare"))
    plt.close(fig)
    # ==== PART 3. From the group to the k range ===========================================================================
    deck.add("9", "Part 3. From the group to the k range", "Which values of each rate parameter fit the group?",
             [say("The walk gave the group and one point where the whole group fits: the start point."),
              say("The goal is the k range: for each rate parameter, the values at which some point fits the whole "
                  "group."),
              say("Part 3 shows how: where to look (the ridge region), cheap delays there (the surrogates), the ends of "
                  "each range (verified, then proven), and the overlap of the mechanisms.", "A")])
    cells_a = np.repeat(bk_a[:, None], len(bk_b), axis=1)[bk_all]
    use_prosper_style()
    fig, ax = plt.subplots(figsize=FIGURE_SIZE)
    grid_points = np.array([(x, y) for x in bk_a for y in bk_b])
    ax.plot(grid_points[:, 0], grid_points[:, 1], "o", color=COLOURS["grey_points"], ms=6, ls="none", zorder=2)
    cells_b = np.repeat(bk_b[None, :], len(bk_a), axis=0)[bk_all]
    cell = span / (GRID_POINTS - 1)
    view_low = np.array([bk["low"][0] - 2 * cell[0], cells_b.min() - 4 * cell[1]])
    view_high = np.array([cells_a.max() + 5 * cell[0], cells_b.max() + 3 * cell[1]])
    box_frame(ax, bk["low"], bk["high"])
    ax.set_xlim(view_low[0], view_high[0])
    ax.set_ylim(view_low[1], view_high[1])
    ax.set_xlabel("a = change of ln k0(Ar)")
    ax.set_ylabel("b = change of ln k")
    tag(ax, (bk["low"][0] + 0.2 * cell[0], view_high[1] - 0.6 * cell[1]), f"allowed wall a = {fmt(bk['low'][0])}",
        va="top")
    shadow_y = view_low[1] + 1.0 * cell[1]
    ax.plot([cells_a.min(), cells_a.max()], [shadow_y] * 2, color=COLOURS["blue"], lw=10, solid_capstyle="butt",
            zorder=6)
    for edge in (cells_a.min(), cells_a.max()):
        ax.plot([edge, edge], [shadow_y, bk["high"][1]], color=COLOURS["blue"], lw=2, ls=":", zorder=2)
    ax.plot(cells_a, np.repeat(bk_b[None, :], len(bk_a), axis=0)[bk_all], "s", color=COLOURS["blue"], ms=16,
            mec=COLOURS["black"], mew=2, ls="none", zorder=7)
    ax.plot(*search[DETAIL]["start"], "D", color=COLOURS["black"], ms=14, zorder=8)
    tag(ax, (cells_a.max() + 0.5 * cell[0], shadow_y), "range of a (grid)", va="center")
    tag(ax, search[DETAIL]["start"] + np.array([0.6 * cell[0], 0.0]), "start point", va="center")
    save(fig, str(OUT / "fig_group_to_range"))
    plt.close(fig)
    seconds = samples[DETAIL]["seconds_per_point"]
    deck.add("9", f"From the group to the k range ({SHORT[DETAIL]})", "What is the k range, and why is it hard to find?",
             [say("The k range of a parameter: every value of it at which some point fits the whole group. The other "
                  "parameters may take any allowed value there."),
              say(f"Grey: the direct grid points near the group; blue: those where A, B and C (the group of "
                  f"{SHORT[DETAIL]}) all fit. The range of a is the shadow of the blue points on the a axis:"),
              eq(f"a from {fmt(cells_a.min())} to {fmt(cells_a.max())} (grid spacing {span[0] / (GRID_POINTS - 1):.3f})"),
              say("To find the ends exactly, a search must evaluate the delays of the whole group at very many points. "
                  f"One point of the real problem is 650 delays, about {seconds:.0f} s on {samples[DETAIL]['workers']} "
                  "processes (Part 1). A search in 66 to 73 parameters needs too many such points."),
              say("So Part 3 does four things:"),
              say("1. Fit a cheap formula for each delay, a quadratic surrogate, to direct simulations (step 8b)."),
              say("2. Fit it only where the group fits: the ridge region (step 8a, next slides)."),
              say("3. Search each end with the surrogates, then check it by direct simulation (step 9); bound what the "
                  "search can miss (step 10)."),
              say("4. Combine the ranges of the mechanisms (step 11) and report (step 12).", "A")],
             figure="fig_group_to_range.png",
             drawn={"header": ["Drawn", "Values", "Style"],
                    "rows": [["grid points where the group fits", f"{points_all_fit} of {bk_all.size}", "blue squares"],
                             ["other grid points", "direct, miss of a member above u", "grey dots"],
                             ["range of a on the grid", f"{fmt(cells_a.min())} to {fmt(cells_a.max())}", "blue bar"],
                             ["start point", f"({fmt(search[DETAIL]['start'][0])}, {fmt(search[DETAIL]['start'][1])})",
                              "black diamond"]]},
             notes="The grid is coarse; step 9 finds the ends with the surrogates and checks them directly.")

    lines = [say("Step 8b replaces each simulation by a quadratic, fitted to direct simulations at sample points. Steps 9 "
                 "and 10 then search with the quadratics. A quadratic is accurate only over a small enough region."),
             say("Where must it be accurate? Only where the group can fit, because the ranges lie there (grey)."),
             say("Over the whole box, the quadratic of A cannot follow the bend of ln τ near the explosion limit "
                 "(the curved edges). A small region around the grey set is needed."),
             say("The grey set lies at a slant to the axes. A box along a and b around it covers more than the set; a "
                 "region along the ridge covers the set and less of the rest. The table gives the held-back error of "
                 "the quadratics fitted in each region, with the same number of samples:")]
    lines += [eq(f"{row[0]}: {row[1]} of the box; A {row[2]} u, B {row[3]} u, C {row[4]} u") for row in region_rows]
    lines.append(say(f"The limit of step 8b is {check_surrogate.HELD_BACK_LIMIT} u for the members of the group. With "
                     "two parameters both small regions pass; the whole box does not. With 66 to 73 parameters a box "
                     "along the axes around a slanted set is much larger than the set, and the laptop test of step 8b "
                     "measures the effect on the real data."))
    deck.add("8a", f"Step 8a. Why a ridge region? ({SHORT[DETAIL]})",
             "Where must the quadratic surrogates of step 8b be accurate, and why not the whole box?", lines,
             table={"header": ["Region", "Area", "held-back error A (u)", "B (u)", "C (u)"], "rows": region_rows},
             figure="fig_region_compare.png",
             drawn={"header": ["Drawn", "Corners (a, b)", "Style"],
                    "rows": [["fits the group (linear, at the start point)",
                              "; ".join(f"({fmt(c[0], 3)}, {fmt(c[1], 3)})" for c in set_poly), "grey"],
                             ["box along a and b", "; ".join(f"({fmt(c[0], 3)}, {fmt(c[1], 3)})" for c in axis_poly), "dotted"],
                             ["ridge region", "; ".join(f"({fmt(c[0], 3)}, {fmt(c[1], 3)})" for c in ridge_poly), "dashed"],
                             ["edges of A, B, C", "direct grid, miss/u = ±1", "solid curves"]]},
             notes="Each region: hit-and-run samples, direct simulations, surrogate.fit (as in step 8b).")

    # step 1 of the ridge: scale S to M; the strips in scaled coordinates
    members = np.flatnonzero(group)
    norms = np.linalg.norm(scaled, axis=1)
    set_scaled = (set_poly - start) / width
    use_prosper_style()
    fig, ax = plt.subplots(figsize=FIGURE_SIZE)
    view = max(0.25, 1.4 * np.abs(set_scaled).max())
    xs = np.linspace(-2 * view, 2 * view, 400)
    for row, k in enumerate(members):
        for edge in (-1, 1):
            target = edge - miss_start[k] / u[k]
            ax.plot(xs, (target - scaled[row, 0] * xs) / scaled[row, 1], color=COLOUR[LABELS[k]], lw=3,
                    label=LABELS[k] if edge < 0 else None)
        normal = scaled[row] / norms[row] * (0.75 - 0.2 * row) * view
        arrow(ax, np.zeros(2), normal, COLOUR[LABELS[k]], f"M_{LABELS[k]}",
              offset=np.array([normal[1], -normal[0]]) * 0.25 + normal * 0.1)
    closed = np.vstack([set_scaled, set_scaled[:1]])
    ax.fill(closed[:, 0], closed[:, 1], color=COLOURS["grey_points"], alpha=0.5, lw=0)
    ax.plot(0, 0, "o", color=COLOURS["black"], ms=12, mfc="white", mew=3, zorder=8)
    ax.set_xlim(-view, view)
    ax.set_ylim(-view, view)
    ax.set_aspect("equal")
    ax.set_xlabel("s_a = (a − a_start) / width_a")
    ax.set_ylabel("s_b = (b − b_start) / width_b")
    ax.legend(loc="upper left", frameon=True, framealpha=1.0, edgecolor="white")
    save(fig, str(OUT / "fig_scaled"))
    plt.close(fig)
    lines = [head("The names:"),
             say("S_ij: the sensitivity of step 7 at the start point: the change of ln τ_i per unit change of parameter j."),
             say("width_j: the allowed width of parameter j, allowed high − allowed low (step 4): "
                 f"width_a = {width[0]:.4f}, width_b = {width[1]:.4f}."),
             say("u_i: the uncertainty of measurement i."),
             eq("M_ij = S_ij × width_j / u_i"),
             say("M_ij is the number of uncertainties by which the delay of i moves when parameter j crosses its whole "
                 "allowed range. A large |M_ij|: measurement i fixes parameter j tightly."),
             say("In the scaled coordinates s_j = step_j / width_j (the box has width 1 in each direction), the strip of i "
                 "is −1 ≤ miss_i / u_i + M_i · s ≤ 1: its edges are perpendicular to the row M_i (the arrows), and its "
                 "width is 2 / |M_i|.")]
    for row, k in enumerate(members):
        lines.append(eq(f"{LABELS[k]}: M = ({fmt(m['S'][k, 0])} × {width[0]:.4f} / {u[k]:.4f}, {fmt(m['S'][k, 1])} × "
                        f"{width[1]:.4f} / {u[k]:.4f}) = ({fmt(scaled[row, 0], 2)}, {fmt(scaled[row, 1], 2)}); "
                        f"width 2 / {norms[row]:.2f} = {2 / norms[row]:.4f}", LABELS[k]))
    angles = np.degrees(np.arctan2(scaled[:, 1], scaled[:, 0]))
    lines.append(say("Direction of each row: " + ", ".join(f"{LABELS[k]} {angles[row]:.0f}°" for row, k in
                                                          enumerate(members))
                     + ". Rows that point nearly the same way give strips that are nearly parallel, so the grey set is "
                       "longer along them than across them."))
    deck.add("8a", f"Step 8a. The ridge, step 1: scale S to M ({SHORT[DETAIL]})",
             "What are S_ij, width_j and M_ij, and what do they show?", lines, figure="fig_scaled.png",
             drawn={"header": ["Drawn", "Values", "Style"],
                    "rows": [[f"{LABELS[k]} edges", f"M · s = ±1 − ({fmt(miss_start[k] / u[k], 3)})", "solid"] for k in members]
                    + [[f"arrow M_{LABELS[k]}", f"direction ({fmt(scaled[row, 0] / norms[row], 3)}, "
                        f"{fmt(scaled[row, 1] / norms[row], 3)})", "arrow (length not to scale)"] for row, k in enumerate(members)]
                    + [["fits the group", "; ".join(f"({fmt(c[0], 3)}, {fmt(c[1], 3)})" for c in set_scaled), "grey"],
                       ["start point", "s = (0, 0)", "white circle"]]},
             notes="region.ridge_region scales S in the same way.")

    # step 2 of the ridge: the singular value decomposition gives the directions; z are the coordinates along them
    use_prosper_style()
    fig, ax = plt.subplots(figsize=FIGURE_SIZE)
    for row, k in enumerate(members):
        for edge in (-1, 1):
            ax.plot(xs, (edge - miss_start[k] / u[k] - scaled[row, 0] * xs) / scaled[row, 1], color=COLOUR[LABELS[k]],
                    lw=2)
    ax.fill(closed[:, 0], closed[:, 1], color=COLOURS["grey_points"], alpha=0.5, lw=0)
    for k, (word, colour) in enumerate((("stiff", COLOURS["vermilion"]), ("sloppy", COLOURS["blue"]))):
        ax.plot(xs * Vt[k, 0], xs * Vt[k, 1], color=colour, lw=2, ls=":")
        arrow(ax, np.zeros(2), Vt[k] * 0.6 * view, colour, f"v{k + 1} {word}\nσ{k + 1} = {singular[k]:.2f}",
              offset=Vt[k] * 0.2 * view)
    ax.plot(0, 0, "o", color=COLOURS["black"], ms=12, mfc="white", mew=3, zorder=8)
    ax.set_xlim(-view, view)
    ax.set_ylim(-view, view)
    ax.set_aspect("equal")
    ax.set_xlabel("s_a = (a − a_start) / width_a")
    ax.set_ylabel("s_b = (b − b_start) / width_b")
    save(fig, str(OUT / "fig_directions"))
    plt.close(fig)
    lines = [say("Which directions of s do the data fix, and which do they leave free? The singular value "
                 "decomposition of M answers it:")] + svd_lines[len(svd_lines) - 4:]
    lines = [lines[0]] + [eq(f"MᵀM = [[{gram[0, 0]:.1f}, {gram[0, 1]:.1f}], [{gram[1, 0]:.1f}, {gram[1, 1]:.1f}]]"),
                          eq(f"λ = (tr ± √(tr² − 4 det)) / 2 = ({trace:.1f} ± √({trace:.1f}² − 4 × {det:.1f})) / 2 = "
                             f"{eigen[0]:.1f}, {eigen[1]:.2f}"),
                          eq(f"σ = √λ = {singular[0]:.2f}, {singular[1]:.3f}"),
                          eq(f"v1 = ({fmt(Vt[0, 0])}, {fmt(Vt[0, 1])}), v2 = ({fmt(Vt[1, 0])}, {fmt(Vt[1, 1])})")]
    lines += [say(f"v1 (stiff): across the strips. One unit of s along v1 moves the delays by σ1 = {singular[0]:.2f} u "
                  "(root mean square over the group): the data fix this direction tightly."),
              say(f"v2 (sloppy): along the strips. One unit moves them by only σ2 = {singular[1]:.3f} u: the data leave "
                  "this direction almost free."),
              say("z_k = v_k · s is the coordinate of a point along direction k; z = (z_1, z_2) is the same point in the "
                  "turned axes (dotted lines). The start point is z = (0, 0)."),
              say("With n parameters there are n directions, and z has n coordinates. In step 7 (all active parameters, at "
                  "the published point), 31 to 32 directions of each mechanism have σ > 1.")]
    deck.add("8a", f"Step 8a. The ridge, step 2: the directions ({SHORT[DETAIL]})",
             "Along which directions do the data fix the parameters, and what is z?", lines, figure="fig_directions.png",
             drawn={"header": ["Drawn", "Values", "Style"],
                    "rows": [["v1 (stiff)", f"({fmt(Vt[0, 0], 4)}, {fmt(Vt[0, 1], 4)}); σ1 = {singular[0]:.3f}", "orange arrow, dotted axis"],
                             ["v2 (sloppy)", f"({fmt(Vt[1, 0], 4)}, {fmt(Vt[1, 1], 4)}); σ2 = {singular[1]:.4f}", "blue arrow, dotted axis"],
                             ["strips and grey set", "as on the previous slide", "thin lines, grey"]]},
             notes="region.ridge_region: numpy's singular value decomposition gives the same values.")

    directions = Vt / width[None, :]
    ends = region.group_extents(miss_start[group], m["S"][group], u[group], low_s, high_s, directions)
    lines = [say("Along each direction k, z_k = Vt_k · (step / width). The range of z_k over the set that fits the "
                 "group is two linear programs; each end is a corner of that set:")]
    corner_rows = []
    for k, word in enumerate(("stiff", "sloppy")):
        for column, end in ((0, "lowest"), (1, "highest")):
            sign = 1 if column == 0 else -1
            result = linprog(sign * directions[k], A_ub=np.vstack([m["S"][group], -m["S"][group]]),
                             b_ub=np.concatenate([u[group] - miss_start[group], u[group] + miss_start[group]]),
                             bounds=list(zip(low_s, high_s)), method="highs")
            corner = result.x
            found = binding_text(miss_start, m["S"], u, np.flatnonzero(group), low_s, high_s, corner)
            corner_rows.append([f"z_{k + 1} ({word}), {end}", f"{ends[k, column]:.4f}",
                                f"({fmt(start[0] + corner[0], 4)}, {fmt(start[1] + corner[1], 4)})",
                                " and ".join(n for _, n in found)])
    z_mid, z_half = ends.mean(axis=1), ends[:, 1] - ends.mean(axis=1)
    lines += [eq(f"made 1.5 × wider about the middle: z_1 {fmt(z_mid[0], 4)} ± 1.5 × {z_half[0]:.4f} = "
                 f"{fmt(z_low[0], 4)} to {fmt(z_high[0], 4)}"),
              eq(f"z_2 {fmt(z_mid[1], 4)} ± 1.5 × {z_half[1]:.4f} = {fmt(z_low[1], 4)} to {fmt(z_high[1], 4)}"),
              say("The ridge region is this z box, cut to the allowed box: narrow across the ridge, long along it.")]
    region = polygon_of([(directions[0], z_high[0] + directions[0] @ start), (-directions[0], -(z_low[0] + directions[0] @ start)),
                         (directions[1], z_high[1] + directions[1] @ start), (-directions[1], -(z_low[1] + directions[1] @ start))],
                        m["low"], m["high"])
    zoom = (region.min(axis=0) - 0.08, region.max(axis=0) + 0.08)

    def outline(ax, drawn):
        closed = np.vstack([region, region[:1]])
        ax.plot(closed[:, 0], closed[:, 1], color=COLOURS["black"], lw=OUTLINE_PT, ls="--")
        drawn.append(["ridge region", "; ".join(f"({fmt(c[0], 3)}, {fmt(c[1], 3)})" for c in region), "dashed outline (corners)"])

    drawn = strips_figure(OUT / "fig_ridge_region.png", m["miss"], m["S"], u, m["low"], m["high"], shade_rows=[0, 1, 2],
                          points=[(start, "o", "start point (middle)")], zoom=zoom, extra=outline)
    deck.add("8a", f"Step 8a. The ridge region ({SHORT[DETAIL]})", "Where must the surrogates of step 8b be correct?",
             lines, table={"header": ["End", "z", "Corner (a, b)", "Conditions that hold with equality"], "rows": corner_rows},
             figure="fig_ridge_region.png", drawn={"header": ["Drawn", "Line or point", "Where"], "rows": drawn[-3:]},
             notes="region.group_extents and ridge_region. The figure is zoomed on the region.")

    # ---- 8b. hit-and-run and the quadratic surrogates ------------------------------------------------------------------------
    surrogates = {}
    for name in NAMES:
        m, group, start = model[name], groups[name], middles[name]
        S_start, miss_start = search[name]["S_start"], start_miss[name]
        low_s, high_s = m["low"] - start, m["high"] - start
        Vt_n, _, zl, zh = region.ridge_region(miss_start[group], S_start[group], u[group], low_s, high_s)
        dirs = Vt_n / width[None, :]
        A_poly = np.vstack([np.eye(2), -np.eye(2), dirs, -dirs])
        b_poly = np.concatenate([m["high"], -m["low"], zh + dirs @ start, -(zl + dirs @ start)])
        poly = polygon_of(list(zip(A_poly[4:], b_poly[4:])), m["low"], m["high"])
        spread = poly.max(axis=0) - poly.min(axis=0)
        count = surrogate.SAMPLES_PER_TERM * surrogate.quadratic_terms(2)
        held = count // surrogate.HELD_BACK_EVERY
        scale = np.maximum(spread, 1e-12) / 2
        steps = np.vstack([surrogate.hit_and_run(A_poly, b_poly, count - held, scale, surrogate.SEED),
                           surrogate.hit_and_run(A_poly, b_poly, held, scale, surrogate.SEED + 1)])
        held_back = np.arange(count) >= count - held
        centre, half = (m["low"] + m["high"]) / 2, (m["high"] - m["low"]) / 2
        x = (steps - centre) / half
        ln_tau = np.array([runs.ln_tau(name, s) for s in steps])
        c, b, A, fit_error, held_error, used = surrogate.fit(x, ln_tau, np.zeros_like(ln_tau, dtype=int), held_back,
                                                             np.ones((3, 2), dtype=bool))
        surrogates[name] = {"A_poly": A_poly, "b_poly": b_poly, "poly": poly, "steps": steps, "held_back": held_back,
                            "x": x, "ln_tau": ln_tau, "c": c, "b": b, "A": A, "centre": centre, "half": half,
                            "fit_error": fit_error / u, "held_error": held_error / u, "scale": scale}

    s = surrogates[DETAIL]
    centre_p, radius = surrogate.chebyshev_centre(s["A_poly"], s["b_poly"])
    rng = np.random.default_rng(surrogate.SEED)
    direction = rng.standard_normal(2) * s["scale"]
    along, slack = s["A_poly"] @ direction, s["b_poly"] - s["A_poly"] @ centre_p
    forward, backward = along > 1e-300, along < -1e-300
    t_high, t_low = np.min(slack[forward] / along[forward]), np.max(slack[backward] / along[backward])
    pick = rng.uniform(t_low, t_high)
    first = centre_p + pick * direction
    lines = [say("Why: the quadratics need direct simulations at points spread over the ridge region. Random points "
                 f"of the box seldom land in it: here it is {region_rows[2][1]} of the box, and with many parameters "
                 "almost none land in it. Hit-and-run walks inside the region, so every point it gives is usable."),
             say("Hit-and-run walks inside the region. One step from the current point p:"),
             eq(f"p = Chebyshev centre = ({fmt(centre_p[0], 4)}, {fmt(centre_p[1], 4)}), radius {radius:.4f}"),
             eq(f"random direction d = ({fmt(direction[0], 4)}, {fmt(direction[1], 4)})"),
             eq("each wall g · x ≤ h: the line p + t d leaves it at t = (h − g · p) / (g · d)"),
             eq(f"nearest walls: t_low = {fmt(t_low, 4)}, t_high = {fmt(t_high, 4)}"),
             eq(f"uniform t in [t_low, t_high]: t = {fmt(pick, 4)} → p′ = ({fmt(first[0], 4)}, {fmt(first[1], 4)})"),
             say(f"The walk keeps every {surrogate.THIN_PER_PARAMETER * 2}th point after a burn-in. "
                 f"{int((~s['held_back']).sum())} fitted samples from one chain, {int(s['held_back'].sum())} held back from "
                 f"another chain: 3 × 6 quadratic terms = {len(s['steps'])} samples.")]
    use_prosper_style()
    fig, ax = plt.subplots(figsize=FIGURE_SIZE)
    closed = np.vstack([s["poly"], s["poly"][:1]])
    ax.plot(closed[:, 0], closed[:, 1], color=COLOURS["black"], lw=OUTLINE_PT, ls="--")
    fitted = s["steps"][~s["held_back"]]
    held_steps = s["steps"][s["held_back"]]
    ax.plot(fitted[:, 0], fitted[:, 1], "o", color=COLOURS["black"], ms=9, label="fitted")
    ax.plot(held_steps[:, 0], held_steps[:, 1], "s", color=COLOURS["vermilion"], ms=11, label="held back")
    ax.plot(*centre_p, "+", color=COLOURS["blue"], ms=20, mew=4)
    ax.plot([centre_p[0], first[0]], [centre_p[1], first[1]], color=COLOURS["blue"], lw=3)
    ax.set_xlabel("a = change of ln k0(Ar)")
    ax.set_ylabel("b = change of ln k")
    ax.legend(loc="upper left", frameon=False)
    save(fig, str(OUT / "fig_samples"))
    plt.close(fig)
    drawn = [["fitted samples", "; ".join(f"({fmt(p[0], 3)}, {fmt(p[1], 3)})" for p in fitted[:4]) + " …", "black circles"],
             ["held-back samples", "; ".join(f"({fmt(p[0], 3)}, {fmt(p[1], 3)})" for p in held_steps), "orange squares"],
             ["first step", f"({fmt(centre_p[0], 3)}, {fmt(centre_p[1], 3)}) → ({fmt(first[0], 3)}, {fmt(first[1], 3)})",
              "blue cross and line"]]
    deck.add("8b", f"Step 8b. One hit-and-run step ({SHORT[DETAIL]})", "How are the samples drawn?", lines,
             figure="fig_samples.png", drawn={"header": ["Drawn", "Values (a, b)", "Marker"], "rows": drawn},
             notes="surrogate.hit_and_run; the first step uses the same random numbers as the code (seed 8).")

    k = 0
    i_worst = int(np.flatnonzero(s["held_back"])[np.argmax(np.abs(
        surrogate.evaluate(s["c"], s["b"], s["A"], s["x"][s["held_back"]])[:, k] - s["ln_tau"][s["held_back"], k]))])
    xw = s["x"][i_worst]
    c0, b0, A0 = s["c"][k], s["b"][k], s["A"][k]
    q = c0 + b0 @ xw + xw @ A0 @ xw
    lines = [say("Why a quadratic: the linear model of Part 2 is a straight line and misses the bend of ln τ. A "
                 "quadratic follows the bend inside the small ridge region. The held-back samples test this."),
             say("Each measurement gets one quadratic in x = (p − centre) / half-width of the allowed box:"),
             eq("ln τ ≈ c + b₁x₁ + b₂x₂ + A₁₁x₁² + 2A₁₂x₁x₂ + A₂₂x₂²"),
             say("The coefficients are a least-squares fit to the directly simulated ln τ of the fitted samples."),
             eq(f"A ({SHORT[DETAIL]}): c = {fmt(c0, 4)}, b = ({fmt(b0[0], 3)}, {fmt(b0[1], 3)}), "
                f"A₁₁ = {fmt(A0[0, 0], 3)}, A₁₂ = {fmt(A0[0, 1], 3)}, A₂₂ = {fmt(A0[1, 1], 3)}", "A"),
             head("Check at the held-back sample with the largest error:"),
             eq(f"x = ({fmt(xw[0], 4)}, {fmt(xw[1], 4)})"),
             eq(f"{fmt(c0, 4)} {term(b0[0], '', 3)}×{fmt(xw[0], 4)} {term(b0[1], '', 3)}×{fmt(xw[1], 4)} "
                f"{term(A0[0, 0], '', 3)}×{fmt(xw[0], 4)}² {term(2 * A0[0, 1], '', 3)}×{fmt(xw[0], 4)}×{fmt(xw[1], 4)} "
                f"{term(A0[1, 1], '', 3)}×{fmt(xw[1], 4)}² = {fmt(q, 4)}"),
             eq(f"direct ln τ = {fmt(s['ln_tau'][i_worst, k], 4)};  error = {abs(q - s['ln_tau'][i_worst, k]):.4f} = "
                f"{abs(q - s['ln_tau'][i_worst, k]) / u[k]:.3f} u  (limit 0.1 u)")]
    table = []
    for name in NAMES:
        sg = surrogates[name]
        table.append([name, "".join(l for l, g in zip(LABELS, groups[name]) if g)] +
                     [f"{sg['held_error'][j]:.3f}" for j in range(3)])
    deck.add("8b", "Step 8b. The quadratic surrogates and their held-back error", "Is the surrogate accurate enough?",
             lines, table={"header": ["Mechanism", "Group", "held-back error A (u)", "B (u)", "C (u)"], "rows": table},
             notes="surrogate.fit and surrogate.evaluate. A measurement outside the group does not need the 0.1 u limit.")

    # ---- 9. verified ranges --------------------------------------------------------------------------------------------
    verified, proven, verified_rows, proven_rows = {}, {}, [], []
    for name in NAMES:
        m, sg, group, start = model[name], surrogates[name], groups[name], middles[name]
        ln_meas = np.log(tau)
        quad = lambda p: surrogate.evaluate(sg["c"], sg["b"], sg["A"], ((p - sg["centre"]) / sg["half"])[None, :])[0]

        def solve(k, sign, widen):
            limit = u + widen
            cons = [{"type": "ineq", "fun": lambda p, i=i: limit[i] - (quad(p)[i] - ln_meas[i])} for i in np.flatnonzero(group)]
            cons += [{"type": "ineq", "fun": lambda p, i=i: limit[i] + (quad(p)[i] - ln_meas[i])} for i in np.flatnonzero(group)]
            best = None
            for trial in [start] + list(sg["steps"]):
                r = minimize(lambda p: sign * p[k], trial, constraints=cons, bounds=list(zip(m["low"], m["high"])),
                             method="SLSQP", options={"ftol": 1e-12, "maxiter": 500})
                ok = r.success and all(cc["fun"](r.x) >= -1e-7 for cc in cons)
                if ok and (best is None or sign * r.x[k] < sign * best[k]):
                    best = r.x
            if best is None:
                raise RuntimeError(f"{name}: no end for {'ab'[k]} ({'low' if sign > 0 else 'high'}); surrogate misses "
                                   f"at the start point / u: {np.round((quad(start) - ln_meas) / u, 3)}; widen {widen}")
            return best

        ends_v = {}
        for k, name_of in enumerate("ab"):
            for sign, end in ((1, "low"), (-1, "high")):
                p = solve(k, sign, np.zeros(3))
                direct = runs.ln_tau(name, p) - ln_meas
                moved = 0
                while not (np.abs(direct[group]) <= u[group]).all() and moved < 20:
                    p = p + 0.05 * (start - p)
                    direct = runs.ln_tau(name, p) - ln_meas
                    moved += 1
                ends_v[f"{name_of}_{end}"] = (p, quad(p) - ln_meas, direct, moved)
        verified[name] = ends_v
        for key, (p_end, *_rest) in ends_v.items():
            notes_end = [f"{'ab'[j]} at its allowed limit" for j in range(2)
                         if np.isclose(p_end[j], m["low"][j], atol=1e-6) or np.isclose(p_end[j], m["high"][j], atol=1e-6)]
            if np.any(sg["A_poly"][4:] @ p_end > sg["b_poly"][4:] + 1e-6):
                notes_end.append("outside the ridge region")
            ends_v[key] = (*ends_v[key], notes_end)
        proven_ends = {}
        widen = np.nan_to_num(sg["held_error"]) * u
        for k, name_of in enumerate("ab"):
            for sign, end in ((1, "low"), (-1, "high")):
                proven_ends[f"{name_of}_{end}"] = solve(k, sign, widen)
        proven[name] = proven_ends
        pub = m["published"]
        flag = lambda key: f" ({', '.join(ends_v[key][4])})" if ends_v[key][4] else ""
        verified_rows.append([name, f"{fmt(pub[0] + ends_v['a_low'][0][0], 4)}{flag('a_low')} to "
                                    f"{fmt(pub[0] + ends_v['a_high'][0][0], 4)}{flag('a_high')}",
                              f"{fmt(pub[1] + ends_v['b_low'][0][1], 4)}{flag('b_low')} to "
                              f"{fmt(pub[1] + ends_v['b_high'][0][1], 4)}{flag('b_high')}",
                              ", ".join(f"{fmt(v, 2)}" for v in ends_v["a_low"][2] / u),
                              ", ".join(f"{fmt(v, 2)}" for v in ends_v["a_high"][2] / u)])
        proven_rows.append([name, f"{fmt(pub[0] + proven_ends['a_low'][0], 4)} to {fmt(pub[0] + proven_ends['a_high'][0], 4)}",
                            f"{fmt(pub[1] + proven_ends['b_low'][1], 4)} to {fmt(pub[1] + proven_ends['b_high'][1], 4)}",
                            ", ".join(f"{u[j]:.3f} + {widen[j]:.3f}" for j in range(3) if group[j])])
    m, ends_v = model[DETAIL], verified[DETAIL]
    p, q_miss, direct, moved, end_notes = ends_v["a_low"]
    binding = int(np.argmax(np.abs(q_miss) / u))
    lines = [say("Why: an end of the k range is the lowest (or highest) value of a parameter at which every member "
                 "of the group fits. With the surrogates, each end is one small optimisation; direct simulation then "
                 "checks it."),
             say("Lowest a such that every surrogate miss of the group is within u (SLSQP from several starts):"),
             eq("min a  subject to  |q_i(a, b) − ln τ_meas,i| ≤ u_i  for i in the group, (a, b) in the box"),
             eq(f"{SHORT[DETAIL]} low end: a = {fmt(p[0], 4)}, b = {fmt(p[1], 4)} (changes)"),
             eq("surrogate misses there: " + ", ".join(f"{l} {fmt(v / u[j], 3)} u" for j, (l, v) in enumerate(zip(LABELS, q_miss)))),
             say(f"{LABELS[binding]} is closest to its edge ({fmt(q_miss[binding] / u[binding], 3)} u)"
                 + ("; a is at its allowed limit, so the allowed range holds this end." if "a at its allowed limit"
                    in end_notes else ": it holds the end.")),
             eq("direct simulation there: " + ", ".join(f"{l} {fmt(v / u[j], 3)} u" for j, (l, v) in enumerate(zip(LABELS, direct)))),
             say("Every measurement of the group fits in direct simulation, so the end is verified. An end that does "
                 "not fit moves toward the start point until it fits."),
             eq(f"absolute: ln k0(Ar) = {m['published'][0]:.4f} {signed(p[0], 4)} = {m['published'][0] + p[0]:.4f}"),
             say("An end where a parameter is at its allowed limit comes from the allowed range, not only from the "
                 "data (check 2 of step 9). An end outside the ridge region uses the surrogate where it was not "
                 "fitted: the full workflow then makes the region larger and samples again. The GRI ends need this.")]
    note = lines.pop()
    deck.add("9", f"Step 9. One end of a verified range ({SHORT[DETAIL]})",
             "What is the lowest value of a that fits the group?", lines)
    deck.add("9", "Step 9. The verified ranges of the three mechanisms", "What is each verified range, and what holds its ends?",
             [note],
             table={"header": ["Mechanism", "ln k0(Ar) range", "ln k range", "direct miss/u at a low (A, B, C)",
                               "at a high"], "rows": verified_rows},
             notes="In the example the ranges are searched with the quadratic surrogates of step 8b; the ends are "
                   "simulated directly. A measurement outside the group (GRI A) may miss at the ends.")
    lines = [say("Why: the search of step 9 can stop before the true end, and the surrogate has an error. Step 10 "
                 "gives a range that surely contains every value that fits."),
             say("The surrogate has an error. The proven range widens each u by the held-back error e_i:"),
             eq("|q_i(a, b) − ln τ_meas,i| ≤ u_i + e_i"),
             say("No value outside this range can fit the group, as long as the true error is at most e_i."),
             say("In two parameters, the outer bound is found directly. In 66 to 73 parameters, step 10 solves a convex "
                 "relaxation that is sure to contain the range."),
             say("Each verified range lies inside its proven range.")]
    outside = [SHORT[n] for n in NAMES if any("outside the ridge region" in e[4] for e in verified[n].values())]
    if outside:
        lines.append(say(f"{', '.join(outside)}: the ends lie outside the ridge region, where the surrogate was not "
                         "fitted. These proven ranges hold only after step 9 makes the region larger and step 8b samples "
                         "it again.", "A"))
    deck.add("10", "Step 10. Proven ranges", "Which values can surely not fit?", lines,
             table={"header": ["Mechanism", "ln k0(Ar) proven", "ln k proven", "widened limits u + e (group)"],
                    "rows": proven_rows})

    # ---- 11. overlap ---------------------------------------------------------------------------------------------------
    absolute = {name: [[model[name]["published"][k] + verified[name][f"{n}_low"][0][k],
                        model[name]["published"][k] + verified[name][f"{n}_high"][0][k]] for k, n in enumerate("ab")]
                for name in NAMES}
    overlap = [[max(absolute[n][k][0] for n in NAMES), min(absolute[n][k][1] for n in NAMES)] for k in range(2)]
    use_prosper_style()
    fig, axes = plt.subplots(2, 1, figsize=FIGURE_SIZE)
    drawn = []
    for k, (ax, title) in enumerate(zip(axes, ["ln k0(Ar), H + O2 + M", "ln k, H + O2 → O + OH"])):
        for y, name in enumerate(NAMES):
            ax.plot(absolute[name][k], [len(NAMES) - y] * 2, color=COLOUR[name], lw=10, ls=STYLE[name],
                    solid_capstyle="butt")
            span = max(absolute[n][k][1] for n in NAMES) - min(absolute[n][k][0] for n in NAMES)
            ax.text(absolute[name][k][1] + 0.04 * span, len(NAMES) - y, SHORT[name], va="center", fontsize=ANNOT_PT,
                    fontweight="bold", color=COLOUR[name])
            drawn.append([f"{title}: {SHORT[name]}", f"{absolute[name][k][0]:.4f} to {absolute[name][k][1]:.4f}", "bar"])
        if overlap[k][0] <= overlap[k][1]:
            ax.plot(overlap[k], [0, 0], color=COLOURS["black"], lw=10, solid_capstyle="butt")
            ax.text(overlap[k][1] + 0.04 * span, 0, "overlap", va="center", fontsize=ANNOT_PT, fontweight="bold")
        else:
            ax.text(min(absolute[n][k][0] for n in NAMES), 0, f"overlap: empty (gap {overlap[k][0] - overlap[k][1]:.3f})",
                    va="center", fontsize=ANNOT_PT, fontweight="bold")
        drawn.append([f"{title}: overlap", f"{overlap[k][0]:.4f} to {overlap[k][1]:.4f}" if overlap[k][0] <= overlap[k][1]
                      else "empty", "black bar"])
        ax.set_yticks([])
        ax.set_ylim(-0.8, len(NAMES) + 0.8)
        ax.set_xlabel(title)
        left = min(absolute[n][k][0] for n in NAMES)
        right = max(absolute[n][k][1] for n in NAMES)
        ax.set_xlim(left - 0.05 * (right - left), right + 0.3 * (right - left))
    save(fig, str(OUT / "fig_overlap"))
    plt.close(fig)
    lines = [say("Why: each mechanism gives its own range. The values that every mechanism allows are the overlap."),
             say("At a value in the overlap, every mechanism fits every measurement of its group, each with its own "
                 "value of the other parameter."),
             eq("overlap = [highest low end, lowest high end]")]
    for k, name_of in enumerate(("ln k0(Ar)", "ln k")):
        lows = ", ".join(f"{absolute[n][k][0]:.4f}" for n in NAMES)
        highs = ", ".join(f"{absolute[n][k][1]:.4f}" for n in NAMES)
        result = (f"{overlap[k][0]:.4f} to {overlap[k][1]:.4f}" if overlap[k][0] <= overlap[k][1]
                  else f"empty (gap {overlap[k][0] - overlap[k][1]:.4f})")
        lines.append(eq(f"{name_of}: max({lows}) = {overlap[k][0]:.4f};  min({highs}) = {overlap[k][1]:.4f} → {result}"))
    deck.add("11", "Step 11. The overlap of the mechanisms", "Which values fit in every mechanism?", lines,
             figure="fig_overlap.png", drawn={"header": ["Drawn", "Range", "Mark"], "rows": drawn})

    # ---- 12. report -----------------------------------------------------------------------------------------------------
    table = []
    for name in NAMES:
        group = groups[name]
        outside = [f"{l}: {fmt(start_miss[name][j] / u[j], 2)} u" for j, l in enumerate(LABELS) if not group[j]]
        held = sorted({note for e in verified[name].values() for note in e[4]})
        table.append([name, "".join(l for l, g in zip(LABELS, group) if g), "; ".join(outside) or "none",
                      f"{absolute[name][0][0]:.3f} to {absolute[name][0][1]:.3f}",
                      f"{absolute[name][1][0]:.3f} to {absolute[name][1][1]:.3f}", "; ".join(held) or "none"])
    nagy = f"{pb.nagy_low:.3f} to {pb.nagy_high:.3f}"
    deck.add("12", "Step 12. The report", "What does the report say for each mechanism?",
             [say("The report gives, for each mechanism, the group, each measurement outside it with its miss at the "
                  "start point, and the verified range of each parameter."),
              say(f"For ln k of H + O2 → O + OH, it also gives the Nagy 2015 range at 1000 K: {nagy}."),
              say("No uncertainty is changed: a measurement that does not fit stays in the data and is listed.")],
             table={"header": ["Mechanism", "Group", "Outside the group (miss at the start point)",
                               "ln k0(Ar) verified", "ln k verified", "Ends not set by the data alone"], "rows": table})

    # ---- the real data ---------------------------------------------------------------------------------------------------
    test = core.HERE / "results" / "start_point_test" / "check_by_source.csv"
    if test.exists():
        by_source = pd.read_csv(test, header=[0, 1], index_col=0)
        count_column = next(c for c in by_source.columns if c[1] == "measurements of the source")
        table = []
        for source, row in by_source.iterrows():
            table.append([source.replace("_", " "), str(int(row[count_column]))] +
                         [str(int(row[(n, "in group")])) for n in NAMES if (n, "in group") in row.index])
        group_table = pd.read_csv(core.HERE / "results" / "start_point_test" / "group.csv", index_col="row")
        sizes = ", ".join(f"{SHORT[n]} {int(group_table[f'in_group {n}'].sum())}" for n in NAMES
                          if f"in_group {n}" in group_table)
        deck.add("8a", "Step 8a on the real data (laptop test)", "How many of the 650 measurements fit together?",
                 [say(f"Group sizes: {sizes} of 650. The test moves the active parameters with the largest effect "
                      "(active limit 5); the full run moves 66 to 73 parameters."),
                  say("Measurements in the group of every mechanism: " + str(int(np.logical_and.reduce(
                      [group_table[f"in_group {n}"].astype(bool).to_numpy() for n in NAMES]).sum())) + " of 650.")],
                 table={"header": ["Source", "Measurements"] + [SHORT[n] for n in NAMES], "rows": table})

    # ---- B2BDC ---------------------------------------------------------------------------------------------------------
    notebook = HERE.parents[3] / "Prometheus" / "kineticmodelssite" / "analysis" / "ipynb" / "B2BDC" / "b2bdc copy 3.ipynb"
    settings = {}
    if notebook.exists():
        source = "".join("".join(c["source"]) for c in json.loads(notebook.read_text())["cells"] if c["cell_type"] == "code")
        for key in ("N_TOP", "POLY_DEGREE"):
            found_setting = re.search(rf"^{key}\s*=\s*(\d+)", source, re.M)
            settings[key] = int(found_setting.group(1)) if found_setting else None
    n_large = 73
    whole_error, ridge_error = region_rows[0], region_rows[-1]
    deck.add("0", "B2BDC and k_ranges: the same idea",
             "How does this workflow relate to the B2BDC notebook?",
             [say("B2BDC (Frenklach and co-workers): the feasible set is every parameter point of the prior box where each "
                  "model prediction is inside the bounds of its measurement. The result is the range of a quantity over "
                  "that set, as an inner bound (a point that is found and checked) and an outer bound (a proof by a "
                  "semidefinite program)."),
              say("k_ranges uses the same idea:"),
              say("the set that fits the group = the feasible set; the allowed box = the prior box;"),
              say("step 9 (verified ranges) = the inner bound; step 10 (proven ranges) = the outer bound;"),
              say("the quadratics of step 8b with their held-back error = the surrogate models with their fit error."),
              say(f"The notebook (Prometheus/.../B2BDC/b2bdc copy 3.ipynb) works this for Herzler 2009 with "
                  f"{settings.get('N_TOP')} parameters and surrogates of degree {settings.get('POLY_DEGREE')}, and "
                  "solves the sum-of-squares certificate with CVXPY (CLARABEL).")],
             notes="The notebook settings N_TOP and POLY_DEGREE are read from the notebook file.")
    rows_b2bdc = [
        ["Data that conflict",
         "consistency measure C_D < 0: widen every u (or each u by its own amount: vector consistency)",
         "the largest group of single measurements; no u changes; the report lists the others with their miss",
         "your decision: report the data as they are"],
        ["Where the surrogate holds", "the whole prior box", "the ridge region of the group",
         f"held-back error of A in this example: whole box {whole_error[2]} u, ridge region {ridge_error[2]} u "
         f"(limit {check_surrogate.HELD_BACK_LIMIT} u)"],
        ["Parameters", f"{settings.get('N_TOP')}", "66 to 73 active in each mechanism",
         f"terms of one surrogate at {n_large} parameters: degree 4 {math.comb(n_large + 4, 4):,}; "
         f"degree 2 {math.comb(n_large + 2, 2):,}"],
        ["Outer bound (step 10)", f"sum-of-squares certificate of degree {settings.get('POLY_DEGREE')}",
         "S-procedure for quadratics (degree 2)",
         f"size of the positive semidefinite matrix at {n_large} parameters: degree 4 {math.comb(n_large + 2, 2):,} rows; "
         f"degree 2 {n_large + 1} rows"],
        ["Which data to leave out", "Lagrange multipliers name the measurements in conflict; remove one, solve again",
         "one mixed-integer program per round picks the whole group",
         "removal one at a time does not promise the largest group, and each removal needs a new solve"]]
    test_group = core.HERE / "results" / "start_point_test" / "group.csv"
    if test_group.exists():
        out_of_group = pd.read_csv(test_group, index_col="row")
        left = ", ".join(f"{SHORT[n]} {int((~out_of_group[f'in_group {n}'].astype(bool)).sum())}" for n in NAMES
                         if f"in_group {n}" in out_of_group)
        rows_b2bdc[-1][3] += f" (laptop test: left out of 650: {left})"
    deck.add("0", "Why not the B2BDC notebook as it is?", "What in this problem does the notebook not handle?",
             [say("The notebook is right for a small problem. These data differ in three ways, and each one forces a "
                  "change. The mathematics of the bounds stays the same."),
              say("The notebook can still serve as an independent check of step 10 on this two-parameter example (not "
                  "done yet).")],
             table={"header": ["Item", "B2BDC notebook", "k_ranges", "Why"], "rows": rows_b2bdc},
             notes="Counts: a polynomial of degree d in n parameters has C(n + d, d) terms; a degree-4 certificate uses a "
                   "basis of C(n + 2, 2) monomials, a quadratic one n + 1.")

    # ---- appendix: the published methods that the walk uses (each citation checked by a search, 2026-11-25) -------
    deck.add("0", "Sources. The parts of the walk", "Where does each part of the walk come from?",
             [say("No single published method does the walk of step 8a. Each of its parts is a published method."),
              say("The pull arrows of the round slides are a picture of one measurement. The program uses all the "
                  "strips together.")],
             table={"header": ["Part of the walk", "Published method", "Sources"],
                    "rows": [
                        ["The pull: move along or against S by (|miss| − u) / |S|",
                         "Orthogonal projection onto a strip |miss + S · d| ≤ u: the relaxation method for linear "
                         "inequalities (a relative of Kaczmarz's method)",
                         "Kaczmarz 1937, Bull. Int. Acad. Pol. Sci. Lett. A 35, 355–357; Agmon 1954, Canad. J. Math. 6, "
                         "382–392; Motzkin and Schoenberg 1954, Canad. J. Math. 6, 393–404"],
                        ["A linear step inside the trust region, a check by direct simulation, new S at the new point",
                         "Sequential linear programming; for least squares, the Levenberg–Marquardt method",
                         "Griffith and Stewart 1961, Management Sci. 7, 379–392; Levenberg 1944, Quart. Appl. Math. 2, "
                         "164–168; Marquardt 1963, J. SIAM 11, 431–441"],
                        ["The largest group: one switch for each measurement in a mixed-integer program",
                         "The maximum feasible subsystem problem (NP-hard). The first integer programs for it "
                         "minimized the misclassified points of a linear classifier",
                         "Ibaraki and Muroga 1970, IEEE Trans. Syst. Sci. Cybern. 6, 53–62; Liittschwager and Wang "
                         "1978, Management Sci. 24, 1515–1525; Amaldi and Kann 1995, Theor. Comput. Sci. 147, 181–210; "
                         "Chinneck 2001, INFORMS J. Comput. 13, 210–223"]]},
             notes="Each citation was checked against a bibliographic record (journal, volume, pages) on 2026-11-25.")
    deck.add("0", "Sources. Kinetics methods that use S", "Which combustion methods are near the walk?",
             [say("These methods use the sensitivities S, the prior box or the bound |miss| ≤ u. None of them walks to "
                  "the largest group with a direct-simulation check of each step.")],
             table={"header": ["Method", "What it shares with step 8a", "What it does differently", "Sources"],
                    "rows": [
                        ["Solution mapping (GRI-Mech)", "S picks the parameters; the prior box",
                         "fits algebraic surrogates of each response, then optimizes on the surrogates",
                         "Frenklach, Wang and Rabinowitz 1992, Prog. Energy Combust. Sci. 18, 47–73"],
                        ["B2BDC and its consistency measure", "the bound |miss| ≤ u; the prior box",
                         "tests if the whole dataset is consistent; Lagrange multipliers name the data in conflict",
                         "Frenklach, Packard, Seiler and Feeley 2004, Int. J. Chem. Kinet. 36, 57–66; Feeley, Seiler, "
                         "Packard and Frenklach 2004, J. Phys. Chem. A 108 (44)"],
                        ["B2BDC vector consistency measure", "the goal: the most data that fit together",
                         "finds the fewest bounds to widen; works on surrogates",
                         "Hegde, Li, Oreluk, Packard and Frenklach 2018, SIAM/ASA J. Uncertain. Quantif. 6, 429–456"],
                        ["MUM-PCE", "S at the published point",
                         "least squares to all data; the uncertainty of the result",
                         "Sheen and Wang 2011, Combust. Flame 158, 2358–2374"],
                        ["Optima++ (Turányi group)", "direct simulation; prior bounds from direct measurements",
                         "minimizes an error function over all data",
                         "Turányi et al. 2012, Int. J. Chem. Kinet. 44, 284–302; Varga et al. 2015, Proc. Combust. "
                         "Inst. 35, 589–596"]]},
             notes="Each citation was checked against a bibliographic record on 2026-11-25. The pages of Feeley et al. "
                   "2004 were not found in the records, so the slide gives the volume and the issue only. Frenklach "
                   "1984 (Combust. Flame 58) was not found in the records, so the slide leaves it out.")

    deck.slides.sort(key=story_position)
    (OUT / "deck.json").write_text(json.dumps({"slides": deck.slides}, indent=1, ensure_ascii=False))
    print(f"{len(deck.slides)} slides written to {OUT / 'deck.json'}")


if __name__ == "__main__":
    main()
