"""Adds three slides on the program of round 1 (Burke H2) before the slide "Round 1, node 1: ...":
  1. the inputs, the constants and the unknowns of start_point.largest_group, with their values;
  2. the mixed-integer linear program written out, in general and with the numbers of round 1;
  3. branch and bound: the problem at each node, the rules, and the nodes of round 1 with the rule that each one meets.
The numbers come from node1_steps.json (fig_node1_steps_burke.py), bb_tree_burke_round1.json
(fig_bb_tree_burke_round1.py) and rounds_walk_burke.json (rounds_walk_burke.py); run them first.
usage: python3 deck/add_program_slides.py "SOURCE.pptx" "OUTPUT.pptx"   (python3 with python-pptx)
"""
import json
import sys

from pptx import Presentation
from pptx.util import Inches

import add_node1_slides as form
import add_round_slides as rounds
import add_tree_middle_slides as place

LABELS = "ABC"
BEFORE = "Round 1, node 1:"
BRANCH_AND_BOUND = "Branch and bound: how the solver finds the answer"
TIE_BREAK_TOP = Inches(6.35)              # under the table of nodes
M = form.MINUS
p, s = rounds.p, rounds.s


def triple(values, digits=4):
    return ", ".join(f"{l} {p(v, digits)}" for l, v in zip(LABELS, values))


def linear(coefficients, names):
    """Return a linear expression 'c1·x1 ± c2·x2 ...' with minus signs, skipping zero coefficients."""
    text = ""
    for c, name in zip(coefficients, names):
        if abs(c) < 1e-15:
            continue
        if not text:
            text = f"{M if c < 0 else ''}{p(abs(c), 4 if abs(c) < 1 else 3)}·{name}"
        else:
            text += f" {M if c < 0 else '+'} {p(abs(c), 4 if abs(c) < 1 else 3)}·{name}"
    return text


def short(value):
    """Return 0 and 1 without decimals, other values with three (or four for an excess), never −0."""
    if abs(value - round(value)) < 5e-5:
        return str(int(round(value)))
    return p(value, 3)


def tie_break_text(nodes, best, w):
    """Return the line that says why the best whole answer beats the other whole answers with the same count (the
    tie-break term w * sum e), or None when the whole answers do not have the same count."""
    whole = [x for _, x in sorted(nodes.items()) if "new best" in x["status"]]
    counts = {int(round(sum(x["y"]))) for x in whole}
    if len(whole) < 2 or len(counts) != 1:
        return None

    def cost(x):                            # each measurement that may miss: its excess and w times the excess
        return ", ".join(f"{l} misses by {p(e)}, cost {p(w * e)}" for l, y, e in zip(LABELS, x["y"], x["e"]) if y < 0.5)
    others = "; ".join(f"node {x['node']}: {cost(x)}" for x in whole if x["node"] != best["node"])
    return (f"**Nodes {' and '.join(str(x['node']) for x in whole)} each fit {counts.pop()} measurements. Node "
            f"{best['node']} wins on the tie-break term w·Σe (w = {p(w)}): {cost(best)}; {others}.")


def add_tie_break(slide, nodes, best, w, top=TIE_BREAK_TOP):
    """Put the tie-break line under the table of the branch-and-bound slide."""
    text = tie_break_text(nodes, best, w)
    if text is not None:
        form.add_text(slide, [text], Inches(0.3), top, Inches(12.75), Inches(0.8), size=15)


def main(source, output):
    n = json.loads((form.HERE / "node1_steps.json").read_text())
    tree = json.loads((form.HERE / "bb_tree_burke_round1.json").read_text())
    walk = json.loads((form.HERE / "rounds_walk_burke.json").read_text())
    u, big, w, S = n["u"], n["big"], n["weight"], n["S"]
    miss = [m * ui for m, ui in zip(n["miss_published_u"], u)]
    low, high, r = walk["low"], walk["high"], n["radius"]
    nodes = {x["node"]: x for x in tree["nodes"]}
    best = nodes[tree["best"]]
    deck = Presentation(source)
    count_before = len(deck.slides)

    # 1: inputs, constants, unknowns
    slide = rounds.plain_slide(deck, "Round 1's program: inputs, constants and unknowns (Burke)")
    rows = [["", "Symbol", "Meaning", "Where it comes from", "Round 1 value"],
            ["Input", "miss_i", "ln τ_sim − ln τ_meas at the current point", "direct simulation", triple(miss)],
            ["Input", "S_i = (S_ia, S_ib)", "d ln τ_i / d(a, b) at the current point",
             "round 1: step 7 (central); later: forward differences",
             "; ".join(f"{l} ({p(S[i][0], 3)}, {p(S[i][1], 3)})" for i, l in enumerate(LABELS))],
            ["Input", "u_i", "measurement uncertainty, ln(1 + 2σ_i)", "data files", triple(u)],
            ["Input", "low, high", "allowed box, from the current point", "step 4",
             f"Δa {p(low[0], 3)} to {p(high[0], 3)}; Δb {p(low[1], 3)} to {p(high[1], 3)}"],
            ["Input", "r", "trust radius", "the walk (0.3 at the start)", str(r)],
            ["Constant", "square", "max(low, −r) ≤ step ≤ min(high, r)", "code (start_point.py:134)",
             f"Δa, Δb from {M}{r} to {r}"],
            ["Constant", "big_i", "|miss_i| + |S_ia|·reach_a + |S_ib|·reach_b: the largest |miss| in the square",
             "code (start_point.py:135)", triple(big, 3)],
            ["Constant", "w", "1 / (1 + Σ big_i / u_i): w·Σe_i < 1, so the count comes first",
             "code (start_point.py:136)", p(w)],
            ["Unknown", "Δa, Δb", "the step", "the solver", f"({p(best['step'][0], 3)}, {p(best['step'][1], 3)})"],
            ["Unknown", "y_i ∈ {0, 1}", "switch: 1 = must fit, 0 = may miss", "the solver",
             "(" + ", ".join(rounds.form.plain(v, 0) for v in best["y"]) + ")"],
            ["Unknown", "e_i ≥ 0", "excess: the miss may be up to u_i (1 + e_i)", "the solver",
             "(" + ", ".join(short(v) if abs(v) < 5e-5 else p(v) for v in best["e"]) + ")"]]
    form.add_table(slide, rows, Inches(0.3), Inches(0.9), Inches(12.75), widths=[0.9, 1.4, 3.6, 2.6, 3.4],
                   bold_rows=(0,))
    form.add_text(slide, [
        "Output: the step, the predicted group (y_i = 1), the number in it, and the gap of the solver. The walk then "
        "simulates the step directly.",
        f"reach = max(|lowest step|, |highest step|) in each direction; here {r} for both.",
    ], Inches(0.3), Inches(5.75), Inches(12.75), Inches(1.0), size=15)

    # 2: the program written out
    slide = rounds.plain_slide(deck, "The mixed-integer linear program, written out (Burke, round 1)")
    form.add_text(slide, [
        "**maximise  y_A + y_B + y_C − w·(e_A + e_B + e_C)",
        "for each measurement i:   S_i·step − u_i·e_i ≤ u_i − miss_i      (miss + S·step ≤ u (1 + e))",
        "                                     −S_i·step − u_i·e_i ≤ u_i + miss_i    (miss + S·step ≥ −u (1 + e))",
        "                                     big_i·y_i + u_i·e_i ≤ big_i              (y_i = 1 forces e_i = 0)",
        "step inside the square;  y_i ∈ {0, 1};  e_i ≥ 0",
    ], Inches(0.3), Inches(0.85), Inches(12.75), Inches(1.9), size=15)
    rows = [["Row", "With the numbers of round 1"],
            ["objective", f"maximise  y_A + y_B + y_C {M} {p(w)}·(e_A + e_B + e_C)"]]
    for i, l in enumerate(LABELS):
        rows.append([f"{l}, upper", f"{linear([S[i][0], S[i][1], -u[i]], ['Δa', 'Δb', f'e_{l}'])} ≤ "
                     f"{p(u[i])} {M} ({s(miss[i])}) = {p(u[i] - miss[i])}"])
        rows.append([f"{l}, lower", f"{linear([-S[i][0], -S[i][1], -u[i]], ['Δa', 'Δb', f'e_{l}'])} ≤ "
                     f"{p(u[i])} + ({s(miss[i])}) = {p(u[i] + miss[i])}"])
        rows.append([f"{l}, link", f"{linear([big[i], u[i]], [f'y_{l}', f'e_{l}'])} ≤ "
                     f"{p(big[i], 4 if big[i] < 1 else 3)}"])
    rows.append(["bounds", f"{M}{r} ≤ Δa ≤ {r};  {M}{r} ≤ Δb ≤ {r};  y_A, y_B, y_C ∈ {{0, 1}};  e_A, e_B, e_C ≥ 0"])
    form.add_table(slide, rows, Inches(0.3), Inches(2.8), Inches(12.75), widths=[1.2, 11])
    slide.notes_slide.notes_text_frame.text = (
        "In the code (start_point.py:138-145) the unknowns are one vector x = [Δa, Δb, y_A, y_B, y_C, e_A, e_B, e_C], "
        "the objective is written as minimise [0, 0, −1, −1, −1, w, w, w]·x, and scipy.optimize.milp passes it to "
        "HiGHS with integrality on y only.")

    # 3: branch and bound
    slide = rounds.plain_slide(deck, BRANCH_AND_BOUND)
    form.add_text(slide, [
        "**Relaxation at a node: the same program, with y_i allowed anywhere from 0 to 1, plus the switches fixed on "
        "the path to the node. It is a linear program: solved exactly (simplex).",
        "1. Start with node 1: nothing fixed. Best whole answer so far: none (value −∞).",
        "2. Take an open node and solve its relaxation. Its best value is the bound: no whole answer under the node "
        "can score more.",
        "3. No solution: drop the node.   Bound ≤ best so far: drop the node.",
        "4. All y_i are 0 or 1: a whole answer. If its value beats the best so far, it becomes the best.",
        "5. Otherwise pick the y_i furthest from 0 and 1 and split: one child with y_i = 1, one with y_i = 0.",
        "6. Repeat until no node is open. The best whole answer is the answer; gap = (highest open bound − best) / "
        "best, here 0.",
    ], Inches(0.3), Inches(0.85), Inches(12.75), Inches(3.0), size=14)
    rows = [["Node", "Switches fixed", "Relaxation: step, y, e", "Bound / value", "Rule"]]
    for k in sorted(nodes):
        x = nodes[k]
        fixed = ", ".join(f"y_{l} = {v}" for l, v in sorted(x["fixed"].items())) or "none"
        if "bound" in x:
            result = (f"({p(x['step'][0], 3)}, {p(x['step'][1], 3)}); y = (" + ", ".join(short(v) for v in x["y"])
                      + "); e = (" + ", ".join(short(v) if abs(v) < 5e-5 else p(v) for v in x["e"]) + ")")
            value = p(x["bound"], 3)
        else:
            result, value = "no solution", "—"
        rule = ("3: no solution, dropped" if "no point" in x["status"] else
                "5: " + x["status"].split(": ")[-1] if "split" in x["status"] else
                ("4: the answer" if k == tree["best"] else "4: whole, beaten later") if "new best" in x["status"] else
                "3: " + x["status"])
        rows.append([str(k), fixed, result, value, rule])
    form.add_table(slide, rows, Inches(0.3), Inches(4.0), Inches(12.75), widths=[0.6, 1.7, 6.2, 1.1, 2.3],
                   bold_rows=(0, tree["best"]))
    add_tie_break(slide, nodes, best, w)

    new = list(deck.slides._sldIdLst)[count_before:]
    before = place.position(deck, lambda text: text.startswith(BEFORE))
    ids = deck.slides._sldIdLst
    for k, element in enumerate(new):
        ids.remove(element)
        ids.insert(before + k, element)
    deck.save(output)
    for k, slide in enumerate(deck.slides):
        title = slide.shapes.title.text if slide.shapes.title is not None else ""
        print(k + 1, title)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
