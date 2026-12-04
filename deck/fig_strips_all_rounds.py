"""Draws how the strips of A, B and C move from round to round of the walk of step 8a (hand-worked example).

Each round makes a new linear model about its own start point: the misses and the sensitivities S are measured again
there, so the strip -u_i <= miss_i + S_i . (x - start) <= u_i of each measurement moves and turns. The figure puts all
rounds on the same axes (a, b), measured from the published point, so that the movement is visible:
  panels 1 to 5: one panel for each round, with the three strips (coloured bands), the region where all three fit in
      the linear model inside the trust square (grey), the trust square (dashed), the walls of the allowed box (thick),
      the path of the walk so far, the start of the round (circle) and the program's corner (star);
  panel 6: for each round, the part of the line a = A_FIXED that lies inside each strip, so that the shift and the
      widening of each strip from round to round are visible.
It reads hand_example/rounds_walk_<tag>.json (rounds_walk_burke.py) and writes hand_example/fig_strips_all_rounds_<tag>
(.png and .pdf) and hand_example/strips_all_rounds_<tag>.json with the numbers that the slide quotes.
usage (from k_ranges): PYTHONPATH=.:deck python deck/fig_strips_all_rounds.py [tag]
"""
import json
import sys
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt                                                       # noqa: E402

sys.path.insert(0, str(Path.home() / ".claude/skills/prosper-plots/assets"))
from prosper_style import COLOURS, LABEL_PT, MM, OUTLINE_PT, check_figure, save, use_prosper_style  # noqa: E402

import hand_example_numbers as hand                                                   # noqa: E402

LABELS = "ABC"
VIEW = ((-0.85, 0.35), (-0.85, 0.35))     # the same axes in panels 1 to 5
BAND_ALPHA = 0.22                         # the strength of the fill of a strip
WALL_PT = 8                               # the line width of a wall of the allowed box
TEXT_PT = 15
A_FIXED = -0.6                            # the line a = A_FIXED where panel 6 reads each strip


def edge_values(record, u, i, a):
    """Return the values of b on the low and the high edge of strip i at the points a (absolute coordinates)."""
    S, start, miss = np.array(record["S"]), np.array(record["from"]), np.array(record["from_miss"])
    edges = []
    for side in (-1, 1):
        target = side * u[i] - miss[i] + S[i] @ start             # S_i . x = side u_i - miss_i + S_i . start
        edges.append((target - S[i, 0] * a) / S[i, 1])
    return np.minimum(*edges), np.maximum(*edges)


def walls(ax, low, high):
    for k in range(2):
        for v in (low[k], high[k]):
            if VIEW[k][0] < v < VIEW[k][1]:
                (ax.axvline if k == 0 else ax.axhline)(v, color=COLOURS["black"], lw=WALL_PT, zorder=5)


def round_panel(ax, record, u, low, high, path):
    t = record["tries"][-1]
    start = np.array(record["from"])
    a = np.linspace(VIEW[0][0] - 0.1, VIEW[0][1] + 0.1, 400)
    for i, label in enumerate(LABELS):
        lower, upper = edge_values(record, u, i, a)
        ax.fill_between(a, lower, upper, color=hand.COLOUR[label], alpha=BAND_ALPHA, lw=0, zorder=1)
        for edge in (lower, upper):
            ax.plot(a, edge, color=hand.COLOUR[label], lw=3, zorder=3)
    if len(t["overlap"]):
        overlap = np.array(t["overlap"]) + start
        ax.fill(overlap[:, 0], overlap[:, 1], color="#808080", zorder=4)
    square = np.array([start + np.array(t["box_low"]), start + np.array(t["box_high"])])
    ax.plot(square[[0, 1, 1, 0, 0], 0], square[[0, 0, 1, 1, 0], 1], color=COLOURS["black"], lw=3, ls="--", zorder=6)
    walls(ax, low, high)
    path = np.array(path)
    ax.plot(path[:, 0], path[:, 1], "-o", color=COLOURS["black"], lw=2.5, ms=6, zorder=7)
    point = np.array(t["point"])
    ax.annotate("", xy=point, xytext=start, arrowprops=dict(arrowstyle="-|>", color=COLOURS["black"], lw=3,
                                                           mutation_scale=22, shrinkA=6, shrinkB=8), zorder=8)
    ax.plot(*start, "o", ms=14, mfc="white", mec=COLOURS["black"], mew=3, zorder=9)
    ax.plot(*point, "*", ms=24, color=COLOURS["black"], mec="white", mew=1.2, zorder=10)
    S = np.array(record["S"])
    ax.text(0.03, 0.97, f"Round {record['round']}\nS_A = ({S[0, 0]:.2f}, {S[0, 1]:.2f})".replace("-", "−"),
            transform=ax.transAxes, ha="left", va="top", fontsize=TEXT_PT, fontweight="bold", color=COLOURS["black"],
            zorder=11, bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none"))
    ax.axvline(A_FIXED, color=COLOURS["black"], lw=2.5, ls=":", zorder=5)


def crossing_panel(ax, numbers):
    """Draw, for each round, the part of the line a = a_fixed that lies inside each strip (a vertical bar for each
    measurement), so that the shift and the widening of each strip from round to round are visible."""
    offsets = {"A": -0.22, "B": 0.0, "C": 0.22}
    for row in numbers["rounds"]:
        for i, label in enumerate(LABELS):
            x = row["round"] + offsets[label]
            half = row["width_b"][i] / 2
            ax.plot([x, x], [row["middle_b"][i] - half, row["middle_b"][i] + half], color=hand.COLOUR[label],
                    lw=9, solid_capstyle="butt", zorder=3)
    for label in LABELS:
        first = numbers["rounds"][0]
        i = LABELS.index(label)
        ax.text(first["round"] + offsets[label], first["middle_b"][i] + first["width_b"][i] / 2 + 0.03, label,
                ha="center", va="bottom", fontsize=17, fontweight="bold", color=hand.COLOUR[label], zorder=4)
    ax.set_xticks([row["round"] for row in numbers["rounds"]])
    ax.set_xlim(0.5, len(numbers["rounds"]) + 0.5)
    ax.set_ylim(*VIEW[1])
    ax.set_xlabel("round", fontsize=LABEL_PT)
    ax.set_ylabel("b", fontsize=LABEL_PT)
    ax.text(0.03, 0.97, f"b inside each strip\nat a = {numbers['a_fixed']}".replace("-", "−"),
            transform=ax.transAxes, ha="left", va="top", fontsize=16, fontweight="bold", color=COLOURS["black"],
            zorder=11, bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none"))


def crossing_numbers(rounds, u, tag):
    """Return the numbers that panel 6 and the slide use: for each round, the width along b of each strip and the
    value of b at its middle line, both on the line a = A_FIXED."""
    a_fixed = np.array([A_FIXED])
    numbers = {"tag": tag, "a_fixed": A_FIXED, "rounds": []}
    for record in rounds:
        row = {"round": record["round"], "S": record["S"], "width_b": [], "middle_b": []}
        for i in range(len(LABELS)):
            lower, upper = edge_values(record, u, i, a_fixed)
            row["width_b"].append(float(upper[0] - lower[0]))
            row["middle_b"].append(float((upper[0] + lower[0]) / 2))
        row["overlap_corners"] = len(record["tries"][-1]["overlap"])
        row["point"] = record["tries"][-1]["point"]
        row["direct_count"] = record["tries"][-1]["count"]
        numbers["rounds"].append(row)
    return numbers


def main(tag="burke"):
    walk = json.loads((hand.OUT / f"rounds_walk_{tag}.json").read_text())
    u, low, high, rounds = np.array(walk["u"]), np.array(walk["low"]), np.array(walk["high"]), walk["rounds"]
    use_prosper_style()
    fig, axes = plt.subplots(2, 3, figsize=(300 * MM, 205 * MM))
    path = [rounds[0]["from"]]
    for record, ax in zip(rounds, axes.ravel()):
        round_panel(ax, record, u, low, high, path)
        path = path + [record["tries"][-1]["point"]]
        ax.set_xlim(*VIEW[0])
        ax.set_ylim(*VIEW[1])
        ax.set_aspect("equal")
    numbers = crossing_numbers(rounds, u, tag)
    crossing_panel(axes.ravel()[len(rounds)], numbers)
    for ax in axes.ravel()[len(rounds) + 1:]:
        ax.remove()
    for ax in axes[1][:len(rounds) - 3]:
        ax.set_xlabel("a = change of ln k0(Ar)", fontsize=LABEL_PT)
    for ax in axes[:, 0]:
        ax.set_ylabel("b = change of ln k", fontsize=LABEL_PT)
    fig.tight_layout(w_pad=1.0, h_pad=1.0)

    (hand.OUT / f"strips_all_rounds_{tag}.json").write_text(json.dumps(numbers, indent=1))
    name = f"fig_strips_all_rounds_{tag}"
    for problem in check_figure(fig):
        print(f"{name}: {problem}")
    save(fig, str(hand.OUT / name))
    plt.close(fig)
    for row in numbers["rounds"]:
        print(row["round"], "width_b", np.round(row["width_b"], 3), "middle_b", np.round(row["middle_b"], 3),
              "overlap corners", row["overlap_corners"])


if __name__ == "__main__":
    main(*sys.argv[1:])
