"""Draws the relaxation of node 1 of the branch-and-bound tree of round 1 (Burke H2, hand-worked example) as a
priced excess.

In the relaxation, each switch y_i lies between 0 and 1, and the condition u_i e_i <= big_i (1 - y_i) gives
y_i <= 1 - (u_i / big_i) e_i. The program takes each y_i at this largest value, thus its value is
  sum_i y_i - w sum_i e_i = 3 - sum_i price_i e_i,   price_i = u_i / big_i + w,
with e_i = max(0, |miss_i + S_i . step| / u_i - 1) the excess of the linear model at the step. Thus the bound of node
1 is 3 minus the smallest priced excess over the trust square, and the step of node 1 is where it is smallest.
Left: the priced excess over the trust square (radius start_point.FIRST_RADIUS about the published point), the strips
of A, B and C, the point of node 1 (the smallest priced excess) and the point of node 2 (the smallest priced excess
with C inside its strip). Right: the priced excess of the two points, as excess times price.
The script stops with an error if the smallest priced excess on the grid and the bound of node 1 of
hand_example_numbers.branch_and_bound differ by more than GRID_TOLERANCE.
It writes hand_example/fig_priced_excess_burke.pdf and .png.
usage (from k_ranges): PYTHONPATH=.:deck python deck/fig_priced_excess_burke.py
"""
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
import hand_example_numbers as hand                                                   # noqa: E402
from standard import start_point  # noqa: E402

LABELS = "ABC"
OUT = hand.OUT / "fig_priced_excess_burke"
GRID_POINTS = 801
GRID_TOLERANCE = 1e-3
LEVELS = [0, 0.0557, 0.089, 0.2, 0.5, 1.0, 2.0]       # contour levels of the priced excess (two are the two points)
ZOOM = ((-0.315, -0.18), (-0.30, -0.15))             # the corner of the trust square that the middle panel shows


def priced_excess(miss, S, u, price, steps):
    """Return the priced excess sum_i price_i max(0, |miss_i + S_i . step| / u_i - 1) at each step (rows)."""
    excess = np.maximum(0.0, np.abs(miss[None, :] + steps @ S.T) / u[None, :] - 1.0)
    return excess @ price, excess


def main():
    S, u, ln_measured, low, high, runs = burke.example()
    miss = runs.ln_tau(burke.NAME, np.zeros(2)) - ln_measured
    radius = start_point.FIRST_RADIUS
    step_low, step_high = np.maximum(low, -radius), np.minimum(high, radius)
    big = np.abs(miss) + np.abs(S) @ np.maximum(np.abs(step_low), np.abs(step_high))
    weight = 1.0 / (1.0 + np.sum(big / u))
    price = u / big + weight
    nodes = hand.branch_and_bound(miss, S, u, low, high, radius)
    node1, node2 = nodes[0], next(n for n in nodes if n["fixed"] == {2: 1})

    a = np.linspace(step_low[0], step_high[0], GRID_POINTS)
    b = np.linspace(step_low[1], step_high[1], GRID_POINTS)
    grid = np.array([(x, y) for y in b for x in a])
    cost, _ = priced_excess(miss, S, u, price, grid)
    if abs((3 - cost.min()) - node1["bound"]) > GRID_TOLERANCE:
        raise RuntimeError(f"grid {3 - cost.min():.4f} and node 1 {node1['bound']:.4f} differ")
    points = {"node 1": node1["step"], "node 2": node2["step"]}
    costs = {k: priced_excess(miss, S, u, price, p[None, :]) for k, p in points.items()}

    use_prosper_style()
    fig, (ax, zoom, bars) = plt.subplots(1, 3, figsize=(380 * MM, 150 * MM),
                                         gridspec_kw={"width_ratios": [1, 1, 1.05]})
    field = cost.reshape(len(b), len(a))
    xs = np.linspace(step_low[0] - 0.05, step_high[0] + 0.05, 400)
    for panel, levels in ((ax, LEVELS), (zoom, [0, 0.0557, 0.089, 0.2])):
        panel.contourf(a, b, field, levels=levels + [cost.max() + 1], cmap="Greys", alpha=0.55, zorder=0)
        lines = panel.contour(a, b, field, levels=levels[1:], colors=COLOURS["black"], linewidths=1.8, zorder=1)
        panel.clabel(lines, fmt="%.3g", fontsize=14, inline_spacing=6)
        for i, label in enumerate(LABELS):
            for edge in (-1, 1):
                burke.edge_line(panel, S[i], edge * u[i] - miss[i], xs, color=hand.COLOUR[label], lw=OUTLINE_PT,
                                zorder=2)
        panel.set_xlabel("a = change of ln k0(Ar)", fontsize=LABEL_PT)
    ax.plot(0, 0, "o", ms=16, mfc="white", mec=COLOURS["black"], mew=3.5, zorder=6)
    ax.text(0.015, 0.015, "published point", fontsize=ANNOT_PT, fontweight="bold", ha="left", va="bottom",
            bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none"), zorder=7)
    (z_a0, z_a1), (z_b0, z_b1) = ZOOM
    ax.plot([z_a0, z_a1, z_a1, z_a0, z_a0], [z_b0, z_b0, z_b1, z_b1, z_b0], color=COLOURS["black"], lw=3, ls="--",
            zorder=7)
    ax.text(z_a1 + 0.01, z_b1, "zoom", fontsize=ANNOT_PT, fontweight="bold", ha="left", va="top", zorder=7,
            bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none"))
    ax.set_xlim(step_low[0], step_high[0])
    ax.set_ylim(step_low[1], step_high[1])
    ax.set_ylabel("b = change of ln k", fontsize=LABEL_PT)
    ax.set_title("priced excess, trust square", fontsize=LABEL_PT - 2, fontweight="bold")
    for name, marker, place in (("node 1", "*", (0.55, 0.12)), ("node 2", "s", (0.55, 0.30))):
        p = points[name]
        total, excess = costs[name]
        zoom.plot(*p, marker, ms=26 if marker == "*" else 15, color=COLOURS["black"], mec="white", mew=1.5, zorder=8)
        zoom.annotate(f"{name}: {total[0]:.4f}", xy=p, xytext=place, textcoords="axes fraction", fontsize=ANNOT_PT,
                      fontweight="bold", ha="left", va="center", color=COLOURS["black"],
                      bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none"), zorder=8,
                      arrowprops=dict(arrowstyle="-|>", color=COLOURS["black"], lw=2.5, shrinkB=10))
    zoom.axvspan(z_a0, step_low[0], color="white", zorder=3)
    zoom.axvline(step_low[0], color=COLOURS["black"], lw=3, ls="--", zorder=4)
    zoom.text(step_low[0] + 0.003, z_b1 - 0.004, "wall of the\ntrust square", fontsize=14, fontweight="bold",
              ha="left", va="top", zorder=8, bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none"))
    zoom.set_xlim(z_a0, z_a1)
    zoom.set_ylim(z_b0, z_b1)
    zoom.set_title("zoom: the two points", fontsize=LABEL_PT - 2, fontweight="bold")

    # right: the two points as excess x price
    rows = [("node 1: A, B fit\nC misses", "node 1"), ("node 2: B, C fit\nA misses", "node 2")]
    for k, (text, name) in enumerate(rows):
        total, excess = costs[name]
        left = 0.0
        for i, label in enumerate(LABELS):
            part = excess[0, i] * price[i]
            if part <= 0:
                continue
            bars.barh(k, part, left=left, color=hand.COLOUR[label], edgecolor=COLOURS["black"], lw=2.5, height=0.5,
                      hatch="//" if label == "A" else "\\\\")
            bars.text(left + part + 0.002, k, f"e_{label} × price_{label}\n= {excess[0, i]:.4f} × {price[i]:.4f}\n"
                      f"= {part:.4f}", ha="left", va="center", fontsize=ANNOT_PT, fontweight="bold",
                      color=COLOURS["black"])
            left += part
    bars.set_yticks(range(len(rows)), [text for text, _ in rows], fontsize=ANNOT_PT + 1)
    bars.invert_yaxis()
    bars.set_xlim(0, 0.2)
    bars.set_ylim(1.5, -1.45)
    bars.set_xlabel("priced excess", fontsize=LABEL_PT)
    bars.set_title("bound of node 1\n= 3 − smallest priced excess\n"
                   f"= 3 − {costs['node 1'][0][0]:.4f} = {node1['bound']:.3f}",
                   fontsize=LABEL_PT - 2, fontweight="bold")
    price_text = "price = u / big + w\n" + "\n".join(f"{l}: {u[i]:.4f} / {big[i]:.3f} + {weight:.4f} = {price[i]:.4f}"
                                                       for i, l in enumerate(LABELS))
    bars.text(0.003, -1.35, price_text, ha="left", va="top", fontsize=14, color=COLOURS["black"], linespacing=1.4)
    for problem in check_figure(fig):
        print(problem)
    save(fig, str(OUT))
    plt.close(fig)
    for name in points:
        total, excess = costs[name]
        print(f"{name}: step {np.round(points[name], 4)}, excess {np.round(excess[0], 4)}, priced {total[0]:.4f}")
    print(f"prices {np.round(price, 4)}; smallest on the grid {cost.min():.4f}; bound of node 1 {node1['bound']:.4f}")
    print(f"written {OUT}.pdf and .png")


if __name__ == "__main__":
    main()
