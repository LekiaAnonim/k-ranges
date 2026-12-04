"""Draws node 1 of the branch-and-bound tree of round 1 (Burke H2, hand-worked example) step by step, and writes the
numbers of each step for the slides.

Node 1 is the relaxation of the program of round 1: each switch between 0 and 1. Its value is 3 minus the priced
excess sum_i price_i e_i, price_i = u_i / big_i + w (see fig_priced_excess_burke.py). Its step is the point of the
trust square where the priced excess is smallest. The steps:
  0. what node 1 makes smallest: the priced excess over the trust square;
  1. the strips of A and C do not meet inside the square, thus A or C must miss;
  2. keep A just fitting (on its high edge, miss_A = +u_A) and walk along this edge toward C, to the wall of the square;
  3. on the wall, walk from the edge of A to the edge of C: A misses more, C less, and the priced excess grows;
  4. the answer is the corner of the edge of A and the wall.
The script stops with an error if the corner is not the step of node 1 of hand_example_numbers.branch_and_bound.
It writes hand_example/fig_node1_step0.png ... fig_node1_step4.png (and .pdf) and hand_example/node1_steps.json.
usage (from k_ranges): PYTHONPATH=.:deck python deck/fig_node1_steps_burke.py
"""
import json
import sys
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt                                                       # noqa: E402

sys.path.insert(0, str(Path.home() / ".claude/skills/prosper-plots/assets"))
from prosper_style import (ANNOT_PT, COLOURS, LABEL_PT, MM, OUTLINE_PT, check_figure,  # noqa: E402
                           save, use_prosper_style)

import fig_middle_burke as burke                                                      # noqa: E402
import fig_priced_excess_burke as priced                                              # noqa: E402
import hand_example_numbers as hand                                                   # noqa: E402
from standard import start_point  # noqa: E402

LABELS = "ABC"
SIZE = (165 * MM, 140 * MM)
EDGE_WALK = [0.0, -0.1, -0.2, -0.3]            # the values of the change of a on the edge of A (step 2)
WALL_POINTS = 5                                # points on the wall from the edge of A to the edge of C (step 3)
STEP2_VIEW = ((-0.33, 0.04), (-0.30, 0.16))
STEP3_VIEW = ((-0.315, -0.255), (-0.262, -0.198))
STEP1_VIEW = ((-0.46, 0.30), (-0.42, 0.30))
GREY_FIELD = "#D9D9D9"


def setup():
    S, u, ln_measured, low, high, runs = burke.example()
    miss = runs.ln_tau(burke.NAME, np.zeros(2)) - ln_measured
    radius = start_point.FIRST_RADIUS
    step_low, step_high = np.maximum(low, -radius), np.minimum(high, radius)
    big = np.abs(miss) + np.abs(S) @ np.maximum(np.abs(step_low), np.abs(step_high))
    weight = 1.0 / (1.0 + np.sum(big / u))
    return miss, S, u, low, high, radius, step_low, step_high, big, weight, u / big + weight


def edge_b(miss, S, u, i, side, a):
    """Return b on the edge of measurement i (side +1: miss = +u, -1: miss = -u) at a."""
    return (side * u[i] - miss[i] - S[i, 0] * a) / S[i, 1]


def strips(ax, miss, S, u, xs, emphasise=()):
    for i, label in enumerate(LABELS):
        for side in (-1, 1):
            ax.plot(xs, edge_b(miss, S, u, i, side, xs), color=hand.COLOUR[label],
                    lw=OUTLINE_PT + (2 if (i, side) in emphasise else 0), zorder=2)


def square(ax, step_low, step_high):
    ax.plot([step_low[0], step_high[0], step_high[0], step_low[0], step_low[0]],
            [step_low[1], step_low[1], step_high[1], step_high[1], step_low[1]], color=COLOURS["black"], lw=3,
            ls="--", zorder=3)


def frame(ax, view):
    ax.set_xlim(*view[0])
    ax.set_ylim(*view[1])
    ax.set_xlabel("Δa = change of ln k0(Ar)", fontsize=LABEL_PT)
    ax.set_ylabel("Δb = change of ln k", fontsize=LABEL_PT)


def label(ax, xy, text, place, coords="axes fraction", **extra):
    if xy is None:
        ax.text(*place, text, transform=ax.transAxes, fontsize=ANNOT_PT, fontweight="bold",
                ha=extra.get("ha", "left"), va="center", color=COLOURS["black"], zorder=9,
                bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none"))
        return
    ax.annotate(text, xy=xy, xytext=place, textcoords=coords, fontsize=ANNOT_PT, fontweight="bold",
                ha=extra.get("ha", "left"), va="center", color=COLOURS["black"], zorder=9,
                bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none"),
                arrowprops=dict(arrowstyle="-|>", color=COLOURS["black"], lw=2.2, shrinkB=9) if xy is not None else None)


def finish(fig, name):
    for problem in check_figure(fig):
        print(f"{name}: {problem}")
    save(fig, str(hand.OUT / name))
    plt.close(fig)


def main():
    miss, S, u, low, high, radius, step_low, step_high, big, weight, price = setup()
    nodes = hand.branch_and_bound(miss, S, u, low, high, radius)
    node1 = nodes[0]
    predicted = lambda p: (miss + S @ p) / u
    excess = lambda p: np.maximum(0.0, np.abs(predicted(p)) - 1.0)

    # numbers of each step
    walk = []
    for a in EDGE_WALK:
        p = np.array([a, edge_b(miss, S, u, 0, 1, a)])
        walk.append({"da": a, "db": p[1], "miss_u": predicted(p).tolist(), "e_C": excess(p)[2],
                     "priced": float(excess(p) @ price)})
    slope_db = -S[0, 0] / S[0, 1]
    c_along = (miss[2] + S[2, 1] * edge_b(miss, S, u, 0, 1, 0.0), S[2, 0] + S[2, 1] * slope_db)
    a_meet = (-u[2] - c_along[0]) / c_along[1]
    wall_a = step_low[0]
    b_a_edge, b_c_edge = edge_b(miss, S, u, 0, 1, wall_a), edge_b(miss, S, u, 2, -1, wall_a)
    wall = []
    for b in np.linspace(b_a_edge, b_c_edge, WALL_POINTS):
        p = np.array([wall_a, b])
        e = excess(p)
        wall.append({"db": b, "e_A": e[0], "e_C": e[2], "priced": float(e @ price),
                     "A_part": e[0] * price[0], "C_part": e[2] * price[2]})
    corner = np.array([wall_a, b_a_edge])
    if not np.allclose(corner, node1["step"], atol=1e-6):
        raise RuntimeError(f"the corner {corner} is not the step of node 1 {node1['step']}")
    e_corner = excess(corner)
    numbers = {
        "u": u.tolist(), "big": big.tolist(), "u_over_big": (u / big).tolist(), "weight": weight,
        "price": price.tolist(), "radius": radius, "miss_published_u": (miss / u).tolist(),
        "S": S.tolist(), "a_edge_line": {"intercept": edge_b(miss, S, u, 0, 1, 0.0), "slope": slope_db},
        "c_along_a_edge_ln": {"at_zero": c_along[0], "slope": c_along[1]}, "a_meet": a_meet, "edge_walk": walk,
        "wall": wall, "wall_a": wall_a, "corner": corner.tolist(), "corner_miss_u": predicted(corner).tolist(),
        "corner_e": e_corner.tolist(), "y_C": 1 - (u / big)[2] * e_corner[2], "bound": node1["bound"],
        "priced_corner": float(e_corner @ price)}
    regions = []
    for rows in ([0, 1], [1, 2], [0, 2], [0, 1, 2]):
        polygon = hand.polygon_of(hand.strip_halfplanes(miss, S, u, rows), step_low, step_high)
        corners = []
        for c in polygon:
            e = excess(c)
            corners.append({"step": c.tolist(), "excess": e.tolist(), "value": len(rows) - weight * float(e.sum())})
        area = 0.0 if len(polygon) < 3 else 0.5 * abs(np.dot(polygon[:, 0], np.roll(polygon[:, 1], -1))
                                                       - np.dot(polygon[:, 1], np.roll(polygon[:, 0], -1)))
        regions.append({"fit": "".join(LABELS[r] for r in rows), "area": area, "corners": corners})
    numbers["regions"] = regions
    outside = hand.polygon_of(hand.strip_halfplanes(miss, S, u, [0, 1, 2]), low, high)
    numbers["abc_in_allowed_box"] = outside.tolist()          # A, B and C fit (linear), anywhere in the allowed box
    numbers["square_area"] = float(np.prod(step_high - step_low))
    (hand.OUT / "node1_steps.json").write_text(json.dumps(numbers, indent=1))

    use_prosper_style()
    # step 0: the priced excess over the square
    fig, ax = plt.subplots(figsize=SIZE)
    a = np.linspace(step_low[0], step_high[0], 601)
    b = np.linspace(step_low[1], step_high[1], 601)
    grid = np.array([(x, y) for y in b for x in a])
    cost = (np.maximum(0, np.abs(miss[None, :] + grid @ S.T) / u[None, :] - 1) @ price).reshape(len(b), len(a))
    ax.contourf(a, b, cost, levels=priced.LEVELS + [cost.max() + 1], cmap="Greys", alpha=0.55, zorder=0)
    lines = ax.contour(a, b, cost, levels=priced.LEVELS[1:], colors=COLOURS["black"], linewidths=1.8, zorder=1)
    ax.clabel(lines, fmt="%.3g", fontsize=14, inline_spacing=6)
    strips(ax, miss, S, u, np.linspace(-0.4, 0.4, 200))
    ax.plot(0, 0, "o", ms=16, mfc="white", mec=COLOURS["black"], mew=3.5, zorder=6)
    label(ax, None, "published point", (0.52, 0.56))
    label(ax, None, "line labels: priced\nexcess Σ price·e;\ndarker: larger", (0.60, 0.13))
    frame(ax, ((step_low[0], step_high[0]), (step_low[1], step_high[1])))
    finish(fig, "fig_node1_step0")

    # the regions where two measurements fit, and their corners (numbered in the order of the slide's table)
    fig, (ax, zoom) = plt.subplots(1, 2, figsize=(300 * MM, 140 * MM), gridspec_kw={"width_ratios": [1, 1]})
    zoom_view = ((-0.31, -0.10), (-0.285, -0.13))
    ranked = sorted([(c["value"], r["fit"], c) for r in regions if r["corners"] and len(r["fit"]) == 2
                     for c in r["corners"]], key=lambda x: -x[0])
    wide_view = ((-0.62, step_high[0]), (-0.50, step_high[1]))
    if len(outside):
        ax.fill(outside[:, 0], outside[:, 1], facecolor=COLOURS["black"], edgecolor=COLOURS["black"], lw=2, zorder=6)
        ax.annotate("A, B and C fit\n(linear): outside\nthe square", xy=outside.mean(axis=0), xytext=(0.02, 0.86),
                    textcoords="axes fraction", fontsize=14, fontweight="bold", ha="left", va="center",
                    color=COLOURS["black"], bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none"), zorder=10,
                    arrowprops=dict(arrowstyle="-|>", color=COLOURS["black"], lw=2, shrinkB=4))
    for panel, view in ((ax, wide_view), (zoom, zoom_view)):
        for r, hatch in zip(regions[:2], ("//", "\\\\")):
            poly = np.array([c["step"] for c in r["corners"]])
            panel.fill(poly[:, 0], poly[:, 1], facecolor="#D9D9D9", edgecolor=COLOURS["black"], hatch=hatch, lw=1.5,
                       zorder=1)
        strips(panel, miss, S, u, np.linspace(-0.8, 0.5, 300))
        square(panel, step_low, step_high)
        for k, (value, fit, c) in enumerate(ranked):
            star = k == 0
            panel.plot(*c["step"], "*" if star else "s", ms=24 if star else 10, color=COLOURS["black"],
                       mec="white", mew=1.2, zorder=8)
        frame(panel, view)
    for k, (value, fit, c) in enumerate(ranked):
        x, y = c["step"]
        for panel, view in ((ax, None), (zoom, zoom_view)):
            inside = view is None or (view[0][0] < x < view[0][1] and view[1][0] < y < view[1][1])
            if inside and (panel is zoom or x > zoom_view[0][1] or y > zoom_view[1][1]):
                panel.text(x + 0.006 * (1 if panel is ax else 0.3), y, f" {k + 1}", fontsize=15, fontweight="bold",
                           ha="left", va="center", color=COLOURS["black"], zorder=9,
                           bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none"))
    ax.set_title("// A, B;  \\\\ B, C;  black: A, B, C", fontsize=16, fontweight="bold")
    zoom.set_title("zoom on the wall Δa = −0.3", fontsize=16, fontweight="bold")
    zoom_box = np.array(zoom_view)
    ax.plot([zoom_box[0, 0], zoom_box[0, 1], zoom_box[0, 1], zoom_box[0, 0], zoom_box[0, 0]],
            [zoom_box[1, 0], zoom_box[1, 0], zoom_box[1, 1], zoom_box[1, 1], zoom_box[1, 0]], color=COLOURS["black"],
            lw=2.5, zorder=7)
    finish(fig, "fig_node1_regions")

    # step 1: the strips of A and C do not meet inside the square
    fig, ax = plt.subplots(figsize=SIZE)
    (v_a0, v_a1), (v_b0, v_b1) = STEP1_VIEW
    meet = hand.polygon_of(hand.strip_halfplanes(miss, S, u, [0, 2]), np.array([v_a0, v_b0]),
                           np.array([v_a1, v_b1]))
    ax.fill(meet[:, 0], meet[:, 1], color=COLOURS["black"], zorder=4)
    strips(ax, miss, S, u, np.linspace(v_a0, v_a1, 200))
    square(ax, step_low, step_high)
    ax.plot(0, 0, "o", ms=16, mfc="white", mec=COLOURS["black"], mew=3.5, zorder=6)
    label(ax, meet.mean(axis=0), f"A and C meet here:\nΔa < {a_meet:.3f},\noutside the square".replace("-", "−"),
          (0.40, 0.14))
    label(ax, None, "trust square\n(dashed)", (0.70, 0.88))
    frame(ax, STEP1_VIEW)
    finish(fig, "fig_node1_step1")

    # step 2: walk along the high edge of A
    fig, ax = plt.subplots(figsize=SIZE)
    strips(ax, miss, S, u, np.linspace(-0.5, 0.2, 200), emphasise=[(0, 1)])
    square(ax, step_low, step_high)
    for k, row in enumerate(walk):
        ax.plot(row["da"], row["db"], "o", ms=13, color=COLOURS["black"], mec="white", mew=1.5, zorder=8)
        ax.text(row["da"] + 0.012, row["db"] - 0.004, str(k + 1), fontsize=ANNOT_PT + 2, fontweight="bold",
                ha="left", va="top", color=COLOURS["black"], zorder=9,
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none"))
    label(ax, None, "A's high edge:\nA misses by exactly +1 u", (0.04, 0.88))
    c_at = np.array([-0.05, edge_b(miss, S, u, 2, -1, -0.05)])
    label(ax, c_at, "C's low edge\n(C at −1 u)", (0.62, 0.16))
    frame(ax, STEP2_VIEW)
    finish(fig, "fig_node1_step2")

    # step 3 and step 4: the wall
    for step_number in (3, 4):
        fig, ax = plt.subplots(figsize=SIZE)
        ax.axvspan(STEP3_VIEW[0][0], wall_a, color="white", zorder=3)
        strips(ax, miss, S, u, np.linspace(-0.4, -0.2, 200), emphasise=[(0, 1), (2, -1)])
        ax.axvline(wall_a, color=COLOURS["black"], lw=3, ls="--", zorder=4)
        if step_number == 3:
            for k, row in enumerate(wall):
                ax.plot(wall_a, row["db"], "o", ms=13, color=COLOURS["black"], mec="white", mew=1.5, zorder=8)
                ax.text(wall_a + 0.003, row["db"], f"{k + 1}: {row['priced']:.4f}", fontsize=ANNOT_PT,
                        fontweight="bold", ha="left", va="center", color=COLOURS["black"], zorder=9,
                        bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none"))
            label(ax, None, "priced excess\nat each point", (0.55, 0.88))
        else:
            ax.plot(*corner, "*", ms=30, color=COLOURS["black"], mec="white", mew=1.5, zorder=8)
            label(ax, corner, f"node 1: step\n({corner[0]:.3f}, {corner[1]:.3f})".replace("-", "−"), (0.24, 0.58))
            a_at = np.array([-0.294, edge_b(miss, S, u, 0, 1, -0.294)])
            c_at = np.array([-0.272, edge_b(miss, S, u, 2, -1, -0.272)])
            label(ax, a_at, "A's high edge\n(A at +1 u)", (0.55, 0.80))
            label(ax, c_at, "C's low edge\n(C at −1 u)", (0.62, 0.30))
        ax.set_title("dashed: wall of the trust square, Δa = −0.3", fontsize=ANNOT_PT, fontweight="bold")
        frame(ax, STEP3_VIEW)
        finish(fig, f"fig_node1_step{step_number}")
    print(json.dumps({k: numbers[k] for k in ("price", "a_meet", "corner", "y_C", "bound")}, indent=None))
    for row in walk:
        print("walk", {k: (np.round(v, 4).tolist() if isinstance(v, (list, float)) else v) for k, v in row.items()})
    for row in wall:
        print("wall", {k: round(v, 4) for k, v in row.items()})


if __name__ == "__main__":
    main()
