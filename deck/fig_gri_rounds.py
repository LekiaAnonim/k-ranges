"""Draws rounds 1 and 2 of the walk of step 8a for GRI-Mech 3.0 (hand-worked example), where every program branches.

It reads hand_example/rounds_walk_gri.json (rounds_walk_burke.py "GRI-Mech 3.0" gri) and draws:
  fig_gri_round1_strips: the strips of A, B and C of the linear model at the published point (S of step 7), the
      trust square and the program's point; the three strips have no common point inside the square;
  fig_bb_tree_gri_round1: the branch-and-bound tree of round 1 with the arithmetic of each node
      (fig_bb_tree_burke_round1.draw_tree, which also writes bb_tree_gri_round1.json);
  fig_gri_round2_tries: the strips at the start of round 2, the six trust squares of its six tries (the radius
      halves after each try that is not kept) and the program's point of each try, with a zoom on the small squares;
  fig_bb_tree_gri_round2_try6: the tree of the kept try of round 2 (bb_tree_gri_round2_try6.json).
usage (from k_ranges): PYTHONPATH=.:deck python deck/fig_gri_rounds.py
"""
import json
import sys
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt                                                       # noqa: E402

sys.path.insert(0, str(Path.home() / ".claude/skills/prosper-plots/assets"))
from prosper_style import (COLOURS, LABEL_PT, MM, OUTLINE_PT, check_figure, save,     # noqa: E402
                           use_prosper_style)

import fig_bb_tree_burke_round1 as tree                                               # noqa: E402
import hand_example_numbers as hand                                                   # noqa: E402

LABELS = "ABC"
ROUND1_VIEW = ((-1.05, 0.40), (-0.45, 1.00))
ROUND2_ZOOM = 0.09                    # half-width of the zoom about the start of round 2


def strips(ax, start, miss, S, u, xs, lw=OUTLINE_PT):
    for i, label in enumerate(LABELS):
        for side in (-1, 1):
            target = side * u[i] - miss[i] + S[i] @ start
            ax.plot(xs, (target - S[i, 0] * xs) / S[i, 1], color=hand.COLOUR[label], lw=lw, zorder=2)


def square(ax, centre, low, high, radius, **style):
    lo = np.maximum(low, centre - radius)
    hi = np.minimum(high, centre + radius)
    ax.plot([lo[0], hi[0], hi[0], lo[0], lo[0]], [lo[1], lo[1], hi[1], hi[1], lo[1]], **style)


def walls(ax, low, high, view):
    for k in range(2):
        for v in (low[k], high[k]):
            if view[k][0] < v < view[k][1]:
                (ax.axvline if k == 0 else ax.axhline)(v, color=COLOURS["black"], lw=8, zorder=4)


def label(ax, text, xy, place, coords="axes fraction"):
    if xy is None:
        ax.text(*place, text, transform=ax.transAxes, fontsize=14, fontweight="bold", ha="left", va="center",
                color=COLOURS["black"], zorder=10, bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none"))
        return
    ax.annotate(text, xy=xy, xytext=place, textcoords=coords, fontsize=14, fontweight="bold", ha="left",
                va="center", color=COLOURS["black"], zorder=10,
                bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none"),
                arrowprops=dict(arrowstyle="-|>", color=COLOURS["black"], lw=2, shrinkB=8) if xy is not None else None)


def axes_names(ax, view):
    ax.set_xlim(*view[0])
    ax.set_ylim(*view[1])
    ax.set_xlabel("a = change of ln k0(Ar)", fontsize=LABEL_PT)
    ax.set_ylabel("b = change of ln k", fontsize=LABEL_PT)


def finish(fig, name):
    for problem in check_figure(fig):
        print(f"{name}: {problem}")
    save(fig, str(hand.OUT / name))
    plt.close(fig)


def main():
    walk = json.loads((hand.OUT / "rounds_walk_gri.json").read_text())
    u, low, high = np.array(walk["u"]), np.array(walk["low"]), np.array(walk["high"])
    first, second = walk["rounds"][0], walk["rounds"][1]
    use_prosper_style()

    # round 1: the strips at the published point
    t = first["tries"][0]
    start, S, miss = np.array(first["from"]), np.array(first["S"]), np.array(first["from_miss"])
    fig, ax = plt.subplots(figsize=(165 * MM, 140 * MM))
    strips(ax, start, miss, S, u, np.linspace(-1.2, 0.6, 300))
    walls(ax, low, high, ROUND1_VIEW)
    square(ax, start, low, high, t["radius"], color=COLOURS["black"], lw=3, ls="--", zorder=4)
    ax.plot(*start, "o", ms=16, mfc="white", mec=COLOURS["black"], mew=3.5, zorder=8)
    ax.plot(*t["point"], "*", ms=26, color=COLOURS["black"], mec="white", mew=1.5, zorder=9)
    label(ax, "published point\n(C fits)", None, (0.66, 0.22))
    label(ax, "program's point:\nonly B predicted to fit", t["point"], (0.03, 0.12))
    label(ax, "A's strip", (-0.55, 0.30), (0.05, 0.93), coords="axes fraction")
    label(ax, "dashed: trust square, r = 0.3\nthick: walls of the allowed box", None, (0.36, 0.92))
    axes_names(ax, ROUND1_VIEW)
    finish(fig, "fig_gri_round1_strips")

    # round 1: the tree
    tree.draw_tree(miss, S, u, low - start, high - start, t["radius"], hand.OUT / "fig_bb_tree_gri_round1",
                   hand.OUT / "bb_tree_gri_round1.json", key_at=("top", "right"))

    # round 2: six tries, the square shrinks
    start, S, miss = np.array(second["from"]), np.array(second["S"]), np.array(second["from_miss"])
    fig, (ax, zoom) = plt.subplots(1, 2, figsize=(300 * MM, 140 * MM))
    big_view = ((start[0] - 0.7, start[0] + 0.7), (start[1] - 0.7, start[1] + 0.7))
    small_view = ((start[0] - ROUND2_ZOOM, start[0] + ROUND2_ZOOM), (start[1] - ROUND2_ZOOM, start[1] + ROUND2_ZOOM))
    for panel, view in ((ax, big_view), (zoom, small_view)):
        strips(panel, start, miss, S, u, np.linspace(view[0][0] - 0.2, view[0][1] + 0.2, 300))
        walls(panel, low, high, view)
        for n, attempt in enumerate(second["tries"]):
            square(panel, start, low, high, attempt["radius"], color=COLOURS["black"], lw=2.5, ls="--", zorder=4)
            kept = attempt["kept"]
            panel.plot(*attempt["point"], "*" if kept else "X", ms=22 if kept else 13, color=COLOURS["black"],
                       mec="white", mew=1.2, zorder=9)
        panel.plot(*start, "o", ms=14, mfc="white", mec=COLOURS["black"], mew=3, zorder=8)
        axes_names(panel, view)
    for n, attempt in enumerate(second["tries"]):
        p = np.array(attempt["point"])
        for panel, view in ((ax, big_view), (zoom, small_view)):
            inside = view[0][0] < p[0] < view[0][1] and view[1][0] < p[1] < view[1][1]
            if inside and (panel is zoom or attempt["radius"] > ROUND2_ZOOM):
                panel.text(p[0], p[1], f"  {n + 1}", fontsize=15, fontweight="bold", ha="left", va="bottom",
                           color=COLOURS["black"], zorder=10)
    zoom_box = np.array(small_view).T
    ax.plot([zoom_box[0, 0], zoom_box[1, 0], zoom_box[1, 0], zoom_box[0, 0], zoom_box[0, 0]],
            [zoom_box[0, 1], zoom_box[0, 1], zoom_box[1, 1], zoom_box[1, 1], zoom_box[0, 1]],
            color=COLOURS["black"], lw=2.5, zorder=5)
    ax.set_title("tries 1–6: squares r = 0.6 … 0.019", fontsize=16, fontweight="bold")
    zoom.set_title("zoom: tries 4–6; star = kept", fontsize=16, fontweight="bold")
    finish(fig, "fig_gri_round2_tries")

    # round 2: the tree of the kept try
    kept = [n for n, attempt in enumerate(second["tries"]) if attempt["kept"]][0]
    tree.draw_tree(miss, S, u, low - start, high - start, second["tries"][kept]["radius"],
                   hand.OUT / f"fig_bb_tree_gri_round2_try{kept + 1}", hand.OUT / f"bb_tree_gri_round2_try{kept + 1}.json")


if __name__ == "__main__":
    main()
