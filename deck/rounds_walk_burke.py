"""Records every calculation of rounds 2 to 5 of the walk of step 8a for Burke H2 (hand-worked example), and draws
one figure for each round.

The walk is the one of hand_example_numbers.py, replayed from the direct simulations of hand_example/simulations.json
(start_point.largest_group in each round, the keep and stop rules of start_point.search). For each round it keeps:
  1. the sensitivities: ln tau of A, B and C at the current point and at the point moved by sens.STEP_LN in
     a and in b, and S = (moved - current) / STEP_LN (forward differences, as sens.forward_sensitivities);
  2. the strips: -u_i <= miss_i + S_i . step <= u_i, written as low_i <= S_i . step <= high_i, and the trust square
     (half-width radius about the current point, cut to the allowed box);
  3. the program: big_i, the weight w, the corners of the set where all three strips overlap inside the square (each
     corner scores 3 when the overlap is not empty, thus the relaxation at node 1 is already whole), the corner that
     start_point.largest_group returns, the two conditions that are tight there and the 2 x 2 solve that gives it;
  4. the direct check: ln tau at the new point, the misses, the count, the total excess term by term, the keep rule
     and the radius rule.
Round 1 (the published point, S of step 7, branch and bound) has its own slides (fig_node1_steps_burke.py).
Each try also keeps the size of its plain branch-and-bound tree (hand_example_numbers.branch_and_bound).
It writes hand_example/rounds_walk_<tag>.json and hand_example/fig_round<k>_<tag>.png (and .pdf) for each round after
round 1 where the strips overlap. Another mechanism: give its name and a short tag.
usage (from k_ranges): PYTHONPATH=.:deck python deck/rounds_walk_burke.py ["GRI-Mech 3.0" gri]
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
from minimal import fit_test  # noqa: E402
import hand_example_numbers as hand                                                   # noqa: E402
from minimal import sensitivities as sens  # noqa: E402
from standard import start_point  # noqa: E402

LABELS = "ABC"
TIGHT = 1e-7
SIZE = (165 * MM, 140 * MM)
VIEW_PAD = 0.06                       # the view ends this far outside the overlap and the two points


def conditions(miss, S, u, box_low, box_high, allowed_low, allowed_high):
    """Return the linear conditions G x <= h of the program at node 1 with every switch 1 (x = step), with a name for
    each: the two edges of each strip and the four sides of the square cut to the allowed box."""
    rows = []
    for i, l in enumerate(LABELS):
        rows.append((S[i], u[i] - miss[i], f"{l} at its high edge (+1 u)"))
        rows.append((-S[i], u[i] + miss[i], f"{l} at its low edge (−1 u)"))
    for k, name in enumerate("ab"):
        unit = np.eye(2)[k]
        high_word = "wall of the allowed box" if box_high[k] == allowed_high[k] else "side of the trust square"
        low_word = "wall of the allowed box" if box_low[k] == allowed_low[k] else "side of the trust square"
        rows.append((unit, box_high[k], f"Δ{name} = {box_high[k]:+.4f} ({high_word})".replace("-", "−")))
        rows.append((-unit, -box_low[k], f"Δ{name} = {box_low[k]:+.4f} ({low_word})".replace("-", "−")))
    return rows


def corner_list(miss, S, u, box_low, box_high, weight):
    """Return every corner, inside the square cut to the box, of a region where two or three measurements fit in
    the linear model, ranked by the program's value (count that fit - w * total excess), best first; corners with
    the same value keep the order of increasing a, then b."""
    found = {}
    for rows in ([0, 1], [0, 2], [1, 2], [0, 1, 2]):
        for c in hand.polygon_of(hand.strip_halfplanes(miss, S, u, rows), box_low, box_high):
            found[tuple(np.round(c, 9))] = c
    corners = []
    for c in found.values():
        e = np.maximum(0.0, np.abs(miss + S @ c) / u - 1.0)
        fit = "".join(l for l, x in zip(LABELS, e) if x < 1e-7)
        corners.append({"step": c.tolist(), "fit": fit, "excess": e.tolist(),
                        "value": len(fit) - weight * float(e.sum())})
    return sorted(corners, key=lambda c: (-round(c["value"], 9), c["step"][0], c["step"][1]))


def draw_corners(record, u, low, tag):
    """Draw the corners of one round (the kept try): in the square, the regions where two measurements fit
    (hatched) and where all three fit (grey), each corner numbered by its rank; the corner that the solver returned
    is a star."""
    t = record["tries"][-1]
    start, S, miss = np.array(record["from"]), np.array(record["S"]), np.array(record["from_miss"])
    box_low, box_high = np.array(t["box_low"]), np.array(t["box_high"])
    fig, (ax, zoom) = plt.subplots(1, 2, figsize=(300 * MM, 140 * MM))
    overlap = np.array(t["overlap"]) + start
    pad = 0.15 * (overlap.max(axis=0) - overlap.min(axis=0)).max()
    zoom_view = np.array([overlap.min(axis=0) - pad, overlap.max(axis=0) + pad]).T
    full_view = np.array([start + box_low, start + box_high]).T
    margin = 0.07 * (full_view[:, 1] - full_view[:, 0])
    full_view = full_view + np.column_stack([-margin, margin])
    for panel, view in ((ax, full_view), (zoom, zoom_view)):
        for rows, hatch in (([0, 1], "//"), ([1, 2], "\\\\"), ([0, 2], "||")):
            poly = hand.polygon_of(hand.strip_halfplanes(miss, S, u, rows), box_low, box_high)
            if len(poly):
                poly = poly + start
                panel.fill(poly[:, 0], poly[:, 1], facecolor="white", edgecolor=COLOURS["black"], hatch=hatch, lw=1,
                           zorder=1)
        panel.fill(overlap[:, 0], overlap[:, 1], color="#BDBDBD", zorder=2)
        xs = np.linspace(view[0][0] - 0.3, view[0][1] + 0.3, 300)
        for i, label in enumerate(LABELS):
            for side in (-1, 1):
                target = side * u[i] - miss[i] + S[i] @ start
                panel.plot(xs, (target - S[i, 0] * xs) / S[i, 1], color=hand.COLOUR[label], lw=OUTLINE_PT, zorder=3)
        sq = np.array([start + box_low, start + box_high])
        panel.plot(sq[[0, 1, 1, 0, 0], 0], sq[[0, 0, 1, 1, 0], 1], color=COLOURS["black"], lw=3, ls="--", zorder=4)
        panel.set_xlim(*view[0])
        panel.set_ylim(*view[1])
        panel.set_xlabel("a = change of ln k0(Ar)", fontsize=LABEL_PT)
        panel.set_ylabel("b = change of ln k", fontsize=LABEL_PT)
    chosen = np.array(t["point"])
    for k, c in enumerate(t["corners"]):
        xy = start + np.array(c["step"])
        star = np.allclose(xy, chosen, atol=1e-6)
        in_zoom = zoom_view[0][0] < xy[0] < zoom_view[0][1] and zoom_view[1][0] < xy[1] < zoom_view[1][1]
        for panel in (ax, zoom):
            panel.plot(*xy, "*" if star else "s", ms=24 if star else 9, color=COLOURS["black"], mec="white", mew=1.2,
                       zorder=8)
            if (panel is zoom) == in_zoom:
                panel.annotate(f"{k + 1}", xy=xy, xytext=(8, 6), textcoords="offset points", fontsize=15,
                               fontweight="bold", ha="left", va="bottom", color=COLOURS["black"], zorder=9,
                               bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.85))
    zb = zoom_view
    ax.plot([zb[0][0], zb[0][1], zb[0][1], zb[0][0], zb[0][0]], [zb[1][0], zb[1][0], zb[1][1], zb[1][1], zb[1][0]],
            color=COLOURS["black"], lw=2.5, zorder=7)
    ax.set_title("// A, B;  \\\\ B, C;  || A, C;  dashed: square", fontsize=15, fontweight="bold", pad=12)
    zoom.set_title("zoom: grey = A, B, C fit; star = solver", fontsize=15, fontweight="bold", pad=12)
    name = f"fig_round{record['round']}_{tag}_corners"
    for problem in check_figure(fig):
        print(f"{name}: {problem}")
    save(fig, str(hand.OUT / name))
    plt.close(fig)


def draw_round(record, u, low, tag):
    """Draw one round in (a, b) about the published point: the strips of the linear model at the current point, the
    trust square cut to the allowed box, the overlap of the three strips (grey, corners as squares), the current point
    and the corner that the program returns."""
    t = record["tries"][-1]
    start, S = np.array(record["from"]), np.array(record["S"])
    miss = np.array(record["from_miss"])
    overlap = np.array(t["overlap"]) + start
    point = np.array(t["point"])
    box = np.array([t["box_low"], t["box_high"]]) + start
    found = np.vstack([overlap, start[None, :], point[None, :]])
    view_low, view_high = found.min(axis=0) - VIEW_PAD, found.max(axis=0) + VIEW_PAD
    fig, ax = plt.subplots(figsize=SIZE)
    xs = np.linspace(view_low[0] - 0.2, view_high[0] + 0.2, 300)
    for i, label in enumerate(LABELS):
        for side in (-1, 1):
            # miss_i + S_i . (x - start) = side u_i
            target = side * u[i] - miss[i] + S[i] @ start
            ax.plot(xs, (target - S[i, 0] * xs) / S[i, 1], color=hand.COLOUR[label], lw=OUTLINE_PT, zorder=2)
    ax.fill(overlap[:, 0], overlap[:, 1], color="#D9D9D9", zorder=1)
    ax.plot(overlap[:, 0], overlap[:, 1], "s", ms=10, color=COLOURS["black"], zorder=6)
    for k in range(2):
        for v, at_wall in ((box[0, k], np.isclose(box[0, k], low[k])), (box[1, k], False)):
            style = dict(color=COLOURS["black"], lw=8 if at_wall else 3, ls="-" if at_wall else "--", zorder=4)
            (ax.axvline if k == 0 else ax.axhline)(v, **style)
    ax.annotate("", xy=point, xytext=start, arrowprops=dict(arrowstyle="-|>", color=COLOURS["black"], lw=3.5,
                                                           mutation_scale=26, shrinkA=10, shrinkB=12), zorder=7)
    ax.plot(*start, "o", ms=16, mfc="white", mec=COLOURS["black"], mew=3.5, zorder=8)
    ax.plot(*point, "*", ms=28, color=COLOURS["black"], mec="white", mew=1.5, zorder=9)
    word = lambda xy: f"({xy[0]:.3f}, {xy[1]:.3f})".replace("-", "−")
    ax.text(0.03, 0.97, f"round start {word(start)}: white circle\nprogram's corner {word(point)}: star\n"
            f"grey: A, B and C fit (linear), {len(overlap)} corners",
            transform=ax.transAxes, ha="left", va="top", fontsize=14, fontweight="bold", color=COLOURS["black"],
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none"), zorder=10)
    ax.set_xlim(view_low[0], view_high[0])
    ax.set_ylim(view_low[1], view_high[1])
    ax.set_xlabel("a = change of ln k0(Ar)", fontsize=LABEL_PT)
    ax.set_ylabel("b = change of ln k", fontsize=LABEL_PT)
    name = f"fig_round{record['round']}_{tag}"
    for problem in check_figure(fig):
        print(f"{name}: {problem}")
    save(fig, str(hand.OUT / name))
    plt.close(fig)


def main(name="Burke H2", tag="burke"):
    S7, u, ln_measured, low, high, runs = burke.example(name)
    h = sens.STEP_LN
    values = np.zeros(2)
    current = runs.ln_tau(name, values) - ln_measured
    count, total = int((np.abs(current) <= u).sum()), fit_test.excess(current, u)
    radius, rounds = start_point.FIRST_RADIUS, []
    S = S7
    for round_number in range(1, start_point.MOST_ROUNDS + 1):
        if count == len(u):
            break
        record = {"round": round_number, "from": values.tolist(), "from_ln_tau": (current + ln_measured).tolist(),
                  "from_miss": current.tolist(), "from_miss_u": (current / u).tolist(), "from_count": count,
                  "from_excess": total, "radius": radius}
        if round_number > 1:
            base = current + ln_measured
            moved = [runs.ln_tau(name, values + h * np.eye(2)[j]) for j in range(2)]
            S = np.column_stack([(m - base) / h for m in moved])
            record["moved_ln_tau"] = [m.tolist() for m in moved]
        record["S"] = S.tolist()
        tries = []
        while radius >= start_point.SMALLEST_RADIUS:
            box_low, box_high = np.maximum(low - values, -radius), np.minimum(high - values, radius)
            step, group, predicted, _ = start_point.largest_group(current, S, u, low - values, high - values, radius)
            big = np.abs(current) + np.abs(S) @ np.maximum(np.abs(box_low), np.abs(box_high))
            weight = 1.0 / (1.0 + np.sum(big / u))
            rows = conditions(current, S, u, box_low, box_high, low - values, high - values)
            overlap = hand.polygon_of([(g, v) for g, v, _ in rows[:6]], box_low, box_high)
            tight = [(g, v, name) for g, v, name in rows if abs(g @ step - v) < TIGHT]
            nodes = hand.branch_and_bound(current, S, u, low - values, high - values, radius)
            trial = values + step
            trial_ln = runs.ln_tau(name, trial)
            trial_miss = trial_ln - ln_measured
            trial_count, trial_total = int((np.abs(trial_miss) <= u).sum()), fit_test.excess(trial_miss, u)
            kept = trial_count > count or (trial_count == count and trial_total < total)
            tries.append({"radius": radius, "box_low": box_low.tolist(), "box_high": box_high.tolist(),
                          "strip_low": (-u - current).tolist(), "strip_high": (u - current).tolist(),
                          "big": big.tolist(), "weight": weight, "group": group.tolist(), "predicted": predicted,
                          "overlap": overlap.tolist(), "step": step.tolist(), "point": trial.tolist(),
                          "predicted_miss_u": ((current + S @ step) / u).tolist(),
                          "tight": [{"name": name, "row": g.tolist(), "value": float(v)} for g, v, name in tight[:2]],
                          "direct_ln_tau": trial_ln.tolist(), "direct_miss": trial_miss.tolist(),
                          "direct_miss_u": (trial_miss / u).tolist(),
                          "excess_terms": np.maximum(0, np.abs(trial_miss) / u - 1).tolist(),
                          "count": trial_count, "excess": trial_total, "kept": kept, "tree_nodes": len(nodes),
                          "splits": sum("split" in n["status"] for n in nodes),
                          "root_y": nodes[0]["y"].tolist() if "y" in nodes[0] else None,
                          "corners": corner_list(current, S, u, box_low, box_high, weight)})
            if kept:
                new_radius = min(start_point.LARGEST_RADIUS, 2 * radius) if trial_count >= predicted else radius
                tries[-1]["next_radius"] = new_radius
                radius = new_radius
                break
            radius /= 2
        record["tries"] = tries
        rounds.append(record)
        if not kept:
            break
        values, current, count, total = trial, trial_miss, trial_count, trial_total
    use_prosper_style()
    for r in rounds[1:]:
        if r["tries"][-1]["overlap"]:
            draw_round(r, u, low, tag)
            draw_corners(r, u, low, tag)
    (hand.OUT / f"rounds_walk_{tag}.json").write_text(json.dumps(
        {"u": u.tolist(), "ln_measured": ln_measured.tolist(), "step_ln": h, "low": low.tolist(),
         "high": high.tolist(), "rounds": rounds, "stop_count": count, "name": name}, indent=1))
    for r in rounds:
        t = r["tries"][-1]
        print(f"round {r['round']}: from {np.round(r['from'], 4)} -> {np.round(t['point'], 4)}; S {np.round(r['S'], 3)}; "
              f"tight {[x['name'] for x in t['tight']]}; overlap corners {len(t['overlap'])}; "
              f"pred {np.round(t['predicted_miss_u'], 3)}; direct {np.round(t['direct_miss_u'], 3)}; "
              f"count {t['count']} excess {t['excess']:.3f}; tries {len(r['tries'])}")
        if t["overlap"]:
            print("   overlap", np.round(np.array(t["overlap"]) + np.array(r["from"]), 4).tolist())


if __name__ == "__main__":
    main(*sys.argv[1:3]) if len(sys.argv) > 2 else main()
