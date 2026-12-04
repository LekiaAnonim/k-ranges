"""Adds six slides on rounds 1 and 2 of the walk of GRI-Mech 3.0, where every program branches, after the slide of the
middle of the group (Burke).

The numbers and figures come from rounds_walk_burke.py "GRI-Mech 3.0" gri (hand_example/rounds_walk_gri.json) and
fig_gri_rounds.py (fig_gri_round1_strips, fig_bb_tree_gri_round1 and its json, fig_gri_round2_tries,
fig_bb_tree_gri_round2_try<k> and its json); run them first. The slides have the form of add_node1_slides.py.
usage: python3 deck/add_gri_slides.py "SOURCE.pptx" "OUTPUT.pptx"   (python3 with python-pptx)
"""
import json
import sys

from pptx import Presentation
from pptx.util import Inches

import add_node1_slides as form
import add_round_slides as rounds
import add_tree_middle_slides as place

LABELS = "ABC"
AFTER = "After round 5: move to the middle of the group"
p, s = rounds.p, rounds.s


def fits(flags):
    return ", ".join(l for l, f in zip(LABELS, flags) if f) or "none"


def misses(values, digits=2):
    return ", ".join(s(v, digits) for v in values)


def main(source, output):
    walk = json.loads((form.HERE / "rounds_walk_gri.json").read_text())
    tree1 = json.loads((form.HERE / "bb_tree_gri_round1.json").read_text())
    u, h = walk["u"], walk["step_ln"]
    first, second = walk["rounds"][0], walk["rounds"][1]
    third = walk["rounds"][2] if len(walk["rounds"]) > 2 else None
    kept_try = [n for n, t in enumerate(second["tries"]) if t["kept"]][0]
    tree2 = json.loads((form.HERE / f"bb_tree_gri_round2_try{kept_try + 1}.json").read_text())
    deck = Presentation(source)
    count_before = len(deck.slides)
    t1 = first["tries"][0]
    best1 = {n["node"]: n for n in tree1["nodes"]}[tree1["best"]]

    # 1: the strips do not meet
    slide = rounds.plain_slide(deck, "GRI, round 1: the three strips do not meet inside the square")
    picture = slide.shapes.add_picture(str(form.HERE / "fig_gri_round1_strips.png"), Inches(0.3), Inches(0.9),
                                       height=Inches(5.6))
    left = picture.left + picture.width + Inches(0.2)
    width = Inches(13.15) - left
    S = first["S"]
    form.add_text(slide, [
        f"GRI-Mech 3.0 at its published point: miss/u (A, B, C) = {misses(first['from_miss_u'])}; "
        f"{first['from_count']} fit (C).",
        "S from step 7 (central differences): " + "; ".join(
            f"{l} ({p(S[i][0], 3)}, {p(S[i][1], 3)})" for i, l in enumerate(LABELS)) + ".",
    ], left, Inches(0.9), width, Inches(1.4), size=15)
    rows = [["", "−u − miss", "≤ S_a·Δa + S_b·Δb ≤", "u − miss"]]
    for i, l in enumerate(LABELS):
        rows.append([l, p(t1["strip_low"][i]), f"{rounds.term(S[i][0], 'Δa', True)} {rounds.term(S[i][1], 'Δb')}",
                     p(t1["strip_high"][i])])
    form.add_table(slide, rows, left, Inches(2.45), width, widths=[0.35, 1.1, 2.1, 1.1])
    form.add_text(slide, [
        f"Inside the trust square (r = {t1['radius']}) no point lies inside all three strips; A's strip does not "
        "even reach the square.",
        f"**So node 1 has switches that are not 0 or 1: y = ({', '.join(p(v, 3) for v in t1['root_y'])}). "
        f"The tree must branch ({t1['tree_nodes']} nodes, {t1['splits']} splits).",
    ], left, Inches(4.0), width, Inches(2.4), size=15)

    # 2: the tree of round 1
    slide = rounds.plain_slide(deck, "GRI, round 1: branch and bound, node by node")
    picture = slide.shapes.add_picture(str(form.HERE / "fig_bb_tree_gri_round1.png"), Inches(0.3), Inches(0.85),
                                       height=Inches(6.55))
    picture.left = int((deck.slide_width - picture.width) / 2)
    e = best1["e"]
    slide.notes_slide.notes_text_frame.text = (
        f"Node {best1['node']}: only B is predicted to fit; A misses by {p(e[0], 2)} and C by {p(e[2], 2)} "
        f"(excess, in u). Value {best1['bound']:.3f}. "
        "Same rules as the Burke tree: each node solves the relaxation with the switches on its path fixed; a switch "
        "that is not 0 or 1 splits the node; a node with no solution, or with a bound not above the best whole "
        "answer, is dropped. Node 7 is whole but its value 0.695 is below 0.758, so it is dropped. "
        "Numbers: deck/hand_example/bb_tree_gri_round1.json (fig_gri_rounds.py).")

    # 3: the direct check of round 1
    slide = rounds.plain_slide(deck, "GRI, round 1: the direct check")
    form.add_text(slide, [
        f"The program's point: (a, b) = ({p(t1['point'][0])}, {p(t1['point'][1])}). The linear model predicts "
        f"that only {fits(t1['group'])} fits.",
        "Direct simulation at this point:",
    ], Inches(0.4), Inches(0.9), Inches(12.5), Inches(0.9), size=17)
    rows = [["", "predicted miss/u (linear)", "direct miss/u", "fits", "max(0, |miss|/u − 1)"]]
    for i, l in enumerate(LABELS):
        rows.append([l, s(t1["predicted_miss_u"][i], 3), s(t1["direct_miss_u"][i], 3),
                     "yes" if abs(t1["direct_miss_u"][i]) <= 1 else "no", p(t1["excess_terms"][i])])
    form.add_table(slide, rows, Inches(0.4), Inches(1.85), Inches(12.5), widths=[0.4, 2, 1.6, 0.8, 2])
    S2 = second["S"]
    form.add_text(slide, [
        f"**The linear model was far off for A: predicted {s(t1['predicted_miss_u'][0], 2)} u, direct "
        f"{s(t1['direct_miss_u'][0], 2)} u. A is near the second explosion limit, so its S changes fast.",
        f"S of A at the published point (step 7): ({p(S[0][0], 3)}, {p(S[0][1], 3)}); at the new point (round 2): "
        f"({p(S2[0][0], 3)}, {p(S2[0][1], 3)}).",
        f"Keep rule: {t1['count']} fit (was {first['from_count']}): kept, more fit. Total excess "
        f"{' + '.join(p(v) for v in t1['excess_terms'])} = {p(t1['excess'])}.",
        f"Radius rule: the direct count {t1['count']} reaches the predicted {t1['predicted']}, so the radius "
        f"doubles to {t1['next_radius']}.",
    ], Inches(0.4), Inches(3.4), Inches(12.5), Inches(3.5), size=17)

    # 4: round 2, the sensitivities and the strips
    rounds.sensitivity_slide(deck, second, u, h, "GRI, round 2, steps 1–2: new sensitivities and strips")

    # 5: the six tries
    slide = rounds.plain_slide(deck, "GRI, round 2: six tries, the square shrinks")
    picture = slide.shapes.add_picture(str(form.HERE / "fig_gri_round2_tries.png"), Inches(0.3), Inches(0.8),
                                       height=Inches(3.45))
    picture.left = int((deck.slide_width - picture.width) / 2)
    rows = [["Try", "radius", "nodes / splits", "node 1: y", "predicted", "point (a, b)", "direct miss/u", "fit",
             "excess", "result"]]
    for n, t in enumerate(second["tries"]):
        rows.append([str(n + 1), p(t["radius"], 4), f"{t['tree_nodes']} / {t['splits']}",
                     "(" + ", ".join(p(v, 2) for v in t["root_y"]) + ")",
                     fits(t["group"]), f"({p(t['point'][0], 3)}, {p(t['point'][1], 3)})", misses(t["direct_miss_u"]),
                     str(t["count"]), p(t["excess"], 3), "kept" if t["kept"] else "halve r"])
    form.add_table(slide, rows, Inches(0.3), Inches(4.3), Inches(12.75),
                   widths=[0.45, 0.75, 1.1, 1.5, 0.95, 1.5, 1.75, 0.4, 0.75, 0.85], bold_rows=(0, kept_try + 1))
    slide.notes_slide.notes_text_frame.text = (
        f"Round 2 starts at ({p(second['from'][0])}, {p(second['from'][1])}) with {second['from_count']} fit and "
        f"total excess {p(second['from_excess'], 3)}. A try is kept when more measurements fit, or the same number "
        "with a smaller total excess; otherwise the radius halves and the program runs again. As the square shrinks, "
        "y_C at node 1 falls: C's strip is further out of reach.")

    # 6: the tree of the kept try and the end of the walk
    slide = rounds.plain_slide(deck, f"GRI, round 2, try {kept_try + 1}: the tree and the end of the walk")
    picture = slide.shapes.add_picture(str(form.HERE / f"fig_bb_tree_gri_round2_try{kept_try + 1}.png"),
                                       Inches(0.3), Inches(0.8), height=Inches(4.3))
    picture.left = int((deck.slide_width - picture.width) / 2)
    tk = second["tries"][kept_try]
    lines = [
        f"Try {kept_try + 1} (r = {p(tk['radius'], 4)}): no point of the square lies inside C's strip (node 2), so "
        f"the answer keeps A and B (node 3).",
        f"Direct: miss/u {misses(tk['direct_miss_u'])}; {tk['count']} fit (was {second['from_count']}); total excess "
        f"{p(tk['excess'], 3)} (was {p(second['from_excess'], 3)}): kept, same count, smaller excess. "
        f"The radius doubles to {tk['next_radius']}.",
    ]
    if third is not None:
        lines.append(
            f"**Round 3: {len(third['tries'])} tries (r = "
            + ", ".join(p(t["radius"], 4) for t in third["tries"])
            + "), none kept, so the walk stops. GRI's group is A and B; C misses by "
            + s(third["from_miss_u"][2], 2) + " u.")
    form.add_text(slide, lines, Inches(0.6), Inches(5.2), Inches(12.2), Inches(2.1), size=15)

    new = list(deck.slides._sldIdLst)[count_before:]
    after = place.position(deck, lambda text: text.startswith(AFTER))
    ids = deck.slides._sldIdLst
    for n, element in enumerate(new):
        ids.remove(element)
        ids.insert(after + 1 + n, element)
    deck.save(output)
    for n, slide in enumerate(deck.slides):
        title = slide.shapes.title.text if slide.shapes.title is not None else ""
        print(n + 1, title)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
