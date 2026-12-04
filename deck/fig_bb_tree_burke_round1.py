"""Draws the branch-and-bound tree of the program of round 1 of the walk of step 8a for Burke H2 (the hand-worked
example: parameters a = ln k0(Ar) of H + O2 + M and b = ln k of H + O2 <=> O + OH, measurements A, B and C).

The program is start_point.largest_group at the published point with the trust radius start_point.FIRST_RADIUS. The
misses come from the direct simulations that hand_example_numbers.py keeps in hand_example/simulations.json, and S
is the central sensitivity of step 7, as in the deck. The tree is a plain branch and bound
(hand_example_numbers.branch_and_bound): solve the relaxation (each switch between 0 and 1), split on a switch that
is not 0 or 1, drop a branch that has no point or cannot beat the best whole answer. The script stops with an error
if the best whole answer of the tree is not the answer of start_point.largest_group (HiGHS).
It writes hand_example/fig_bb_tree_burke_round1.pdf and .png.
usage (from k_ranges): PYTHONPATH=.:deck python deck/fig_bb_tree_burke_round1.py
"""
import json
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt                                                       # noqa: E402

sys.path.insert(0, str(Path.home() / ".claude/skills/prosper-plots/assets"))
from prosper_style import (ANNOT_PT, COLOURS, MM, OUTLINE_PT, check_figure, save,     # noqa: E402
                           use_prosper_style)

from minimal import core  # noqa: E402
import hand_example_numbers as hand                                                   # noqa: E402
from minimal import parameter_space as space  # noqa: E402
from minimal import sensitivities as sens  # noqa: E402
from standard import start_point  # noqa: E402

NAME = "Burke H2"
LABELS = "ABC"
OUT = hand.OUT / "fig_bb_tree_burke_round1"
BOX_TEXT_PT = 14


def round_one_program():
    """Return the miss (ln), S, u and the allowed box about the published point of Burke H2 for A, B and C."""
    measurements = pd.read_csv(core.MEASUREMENTS)
    parameters = pd.read_csv(space.OUT / "parameters.csv")
    rows = list(hand.MEASUREMENTS.values())
    u = measurements.uncertainty_2sigma.to_numpy()[rows]
    ln_measured = np.log(measurements.delay_s.to_numpy()[rows])
    saved = json.loads((hand.OUT / "simulations.json").read_text())
    miss = np.array(saved[f"{NAME}|{0:.12f}|{0:.12f}"]) - ln_measured
    data = np.load(sens.OUT / f"{core.core_file(NAME).stem}.npz")
    position = {row: j for j, row in enumerate(data["parameter_rows"])}
    S = data["central"][[position[hand.ROWS["a"]], position[hand.ROWS["b"]]]][:, rows].T
    columns = [hand.ROWS["a"], hand.ROWS["b"]]
    published = parameters.loc[columns, NAME].to_numpy()
    low = parameters.loc[columns, "allowed_low"].to_numpy() - published
    high = parameters.loc[columns, "allowed_high"].to_numpy() - published
    return miss, S, u, low, high


def switches(node):
    return ", ".join(f"y_{LABELS[k]} = {v}" for k, v in sorted(node["fixed"].items()))


def number(value):
    """Return a value as text: 0 and 1 without decimals, others with three; a minus sign, not a hyphen."""
    text = f"{value:.0f}" if abs(value - round(value)) < 1e-6 else f"{value:.3f}"
    return text.replace("-", "−")


def box_text(node, ratio, weight, verdict=""):
    """Return the text of a node with its arithmetic: the step and the excesses of the relaxation, each switch that
    is not 0 or 1 (y_i = 1 - (u_i / big_i) e_i), the sum that gives the bound, and what the tree does next."""
    title = f"Node {node['id'] + 1}"
    if "bound" not in node:
        ones = [LABELS[k] for k, v in sorted(node["fixed"].items()) if v == 1]
        strips = f"the strips of {' and '.join(ones)}" if len(ones) > 1 else f"the strip of {ones[0]}"
        return (f"{title}\n" + " = ".join(f"y_{l}" for l in ones) + " = 1: "
                + " = ".join(f"e_{l}" for l in ones) + " = 0\n"
                f"no point of the square lies\ninside {strips}\nno solution: dropped")
    lines = [f"{title}: step ({number(node['step'][0])}, {number(node['step'][1])})",
             "e = (" + ", ".join(f"{v:.4f}".rstrip("0").rstrip(".") if v > 1e-9 else "0" for v in node["e"]) + ")"]
    for k, v in enumerate(node["y"]):
        if k not in node["fixed"] and abs(v - round(v)) > 1e-6:
            lines.append(f"y_{LABELS[k]} = 1 − {ratio[k]:.4f} × {node['e'][k]:.4f} = {v:.3f}")
    excess = float(np.sum(node["e"]))
    whole = all(abs(v - round(v)) < 1e-6 for v in node["y"])
    word = "value" if whole else "bound"
    lines.append(f"{word} = " + " + ".join(number(v) for v in node["y"]))
    lines.append(f"− {weight:.4f} × {excess:.4f} = {node['bound']:.3f}")
    if "split" in node["status"]:
        lines.append("split on y_" + node["status"].split("y_")[1][0])
    if "dropped" in node["status"]:
        lines.append("not above the best: dropped")
    return "\n".join(lines) + verdict


def draw_tree(miss, S, u, low, high, radius, out, json_path, key_at=("top", "left")):
    """Solve the program of one try by plain branch and bound, check it against start_point.largest_group,
    draw the tree with the arithmetic of each node at out (.pdf and .png) and write the nodes to json_path."""
    nodes = hand.branch_and_bound(miss, S, u, low, high, radius)
    step, group, _, _ = start_point.largest_group(miss, S, u, low, high, radius)
    best = max((n for n in nodes if "new best" in n["status"]), key=lambda n: n["bound"])
    if not (np.array_equal(np.round(best["y"]).astype(bool), group) and np.allclose(best["step"], step, atol=1e-6)):
        raise RuntimeError("the plain branch and bound and start_point.largest_group give different answers")
    step_low, step_high = np.maximum(low, -radius), np.minimum(high, radius)
    big = np.abs(miss) + np.abs(S) @ np.maximum(np.abs(step_low), np.abs(step_high))
    weight = 1.0 / (1.0 + np.sum(big / u))
    ratio = u / big

    use_prosper_style()
    depth = max(n["depth"] for n in nodes)
    fig, ax = plt.subplots(figsize=(300 * MM, (165 if depth <= 2 else 205) * MM))
    x, free = {}, {}                  # free[depth]: the first x where a node of this depth may sit

    def shift(node_id, delta):
        x[node_id] += delta
        for child in (n["id"] for n in nodes if n["parent"] == node_id):
            shift(child, delta)

    def position(node_id):
        """Place a subtree: leaves one unit apart within a depth (a leaf may share x with a node of another
        depth), a parent over the middle of its children, and a subtree moved right when its root would sit on a
        node of its own depth."""
        depth = nodes[node_id]["depth"]
        children = [n["id"] for n in nodes if n["parent"] == node_id]
        if children:
            x[node_id] = float(np.mean([position(c) for c in children]))
            if x[node_id] < free.get(depth, 0.0):
                shift(node_id, free[depth] - x[node_id])
        else:
            x[node_id] = max(free.get(depth, 0.0), free.get(depth - 1, 0.0) - 1.0, 0.0)
        free[depth] = x[node_id] + 1.0
        return x[node_id]

    position(0)
    level = 2.35
    for n in nodes:
        if n["parent"] is None:
            continue
        p = nodes[n["parent"]]
        ax.plot([x[p["id"]], x[n["id"]]], [-p["depth"] * level, -n["depth"] * level], color=COLOURS["black"],
                lw=OUTLINE_PT, zorder=1, solid_capstyle="round")
        new = [k for k in n["fixed"] if k not in p["fixed"]][0]
        near = 0.5                                    # the label sits half-way along the edge, beside it
        side = 0.2 * np.sign(x[n["id"]] - x[p["id"]])
        ax.text(x[p["id"]] + near * (x[n["id"]] - x[p["id"]]) + side, -(p["depth"] + near) * level,
                f"y_{LABELS[new]} = {n['fixed'][new]}", ha="center", va="center", fontsize=ANNOT_PT + 1,
                fontweight="bold", color=COLOURS["black"],
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none"), zorder=3)
    for n in nodes:
        is_best = n is best
        dropped = "bound" not in n or "dropped" in n["status"]
        verdict = ""
        if "new best" in n["status"]:
            answer = "\nthe answer"
            verdict = answer if is_best else f"\nbeaten by node {best['id'] + 1}"
        ax.text(x[n["id"]], -n["depth"] * level, box_text(n, ratio, weight, verdict), ha="center", va="center",
                fontsize=BOX_TEXT_PT, color=COLOURS["black"], fontweight="bold" if is_best else "normal",
                linespacing=1.15,
                bbox=dict(boxstyle="round,pad=0.45", fc="white", ec=COLOURS["black"], lw=6 if is_best else 2.5,
                          ls="--" if dropped else "-"), zorder=4)
    key_x = min(x.values()) - 0.7 if key_at[1] == "left" else max(x.values()) + 0.7
    key_y = 0.85 if key_at[0] == "top" else -max(n["depth"] for n in nodes) * level - 1.1
    ax.text(key_x, key_y,
            "y = (y_A, y_B, y_C): the switches; e: the excesses\n"
            "relaxation: each free switch between 0 and 1;\n"
            "the link u_i e_i ≤ big_i (1 − y_i) gives\n"
            "y_i = 1 − (u_i / big_i) × e_i\n"
            "u / big: " + ", ".join(f"{l} {r:.4f}" for l, r in zip(LABELS, ratio)) + "\n"
            f"bound or value = Σ y_i − {weight:.4f} × Σ e_i",
            ha=key_at[1], va=key_at[0], fontsize=BOX_TEXT_PT, color=COLOURS["black"], linespacing=1.3)
    ax.set_xlim(min(x.values()) - 0.75, max(x.values()) + 0.75)
    ax.set_ylim(-depth * level - 1.25, 0.95)
    ax.axis("off")
    for problem in check_figure(fig):
        print(problem)
    save(fig, str(out))
    plt.close(fig)
    table = [{"node": n["id"] + 1, "parent": None if n["parent"] is None else n["parent"] + 1,
              "fixed": {LABELS[k]: v for k, v in n["fixed"].items()}, "status": n["status"],
              **({"bound": n["bound"], "y": n["y"].tolist(), "e": n["e"].tolist(), "step": n["step"].tolist()}
                 if "bound" in n else {})} for n in nodes]
    json_path.write_text(json.dumps(
        {"weight": weight, "u_over_big": ratio.tolist(), "best": best["id"] + 1, "nodes": table}, indent=1))
    for n in nodes:
        print(f"node {n['id'] + 1} [{switches(n) or 'none'}]: {n['status']}")
    print(f"weight {weight:.5f}; written {out}.pdf and .png")
    return nodes, best




def main():
    miss, S, u, low, high = round_one_program()
    radius = start_point.FIRST_RADIUS
    draw_tree(miss, S, u, low, high, radius, OUT, hand.OUT / "bb_tree_burke_round1.json")


if __name__ == "__main__":
    main()
