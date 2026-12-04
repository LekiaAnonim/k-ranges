"""Adds two slides for each of rounds 2 to 5 of the walk of Burke H2, with the calculation of each step, after the
slide of that round ("round k: ..." on the slide).

Slide 1 of a round: the sensitivities by forward differences and the strips of the linear model.
Slide 2 of a round: the program (big, w, the overlap of the strips, the corner it returns and the 2 x 2 solve that
gives the corner) and the direct check (misses, count, total excess, the keep rule and the radius rule).
The numbers and figures come from rounds_walk_burke.py (hand_example/rounds_walk_burke.json and
fig_round<k>_burke.png); run it first. The slides have the form of add_node1_slides.py.
usage: python3 deck/add_round_slides.py "SOURCE.pptx" "OUTPUT.pptx"   (python3 with python-pptx)
"""
import json
import sys

from pptx import Presentation
from pptx.util import Inches

import add_node1_slides as form
import add_tree_middle_slides as place

LABELS = "ABC"
M = form.MINUS


def p(value, digits=4):
    return form.plain(value, digits)


def s(value, digits=4):
    return form.signed(value, digits)


def term(coefficient, variable, first=False):
    """Return 'c·x' with the sign written as an operation (first term: sign only when negative)."""
    if first:
        return f"{p(coefficient, 3)}·{variable}"
    return f"{'+' if coefficient >= 0 else M} {p(abs(coefficient), 3)}·{variable}"


def edge_equation(tight, S, u, miss):
    """Return (coefficients of S . step, value, text) of a tight condition, written with S (edges) or alone
    (walls)."""
    name = tight["name"]
    for i, label in enumerate(LABELS):
        if name.startswith(f"{label} at its high edge"):
            return S[i], u[i] - miss[i], f"{label} at +1 u: {term(S[i][0], 'Δa', True)} {term(S[i][1], 'Δb')} = " \
                                         f"u − miss = {p(u[i])} {M} ({s(miss[i])}) = {p(u[i] - miss[i])}"
        if name.startswith(f"{label} at its low edge"):
            return S[i], -u[i] - miss[i], f"{label} at −1 u: {term(S[i][0], 'Δa', True)} {term(S[i][1], 'Δb')} = " \
                                          f"−u − miss = {M}{p(u[i])} {M} ({s(miss[i])}) = {p(-u[i] - miss[i])}"
    row = tight["row"]
    variable = "Δa" if abs(row[0]) > 0 else "Δb"
    value = tight["value"] * (1 if (row[0] + row[1]) > 0 else -1)
    wall = name.split("(")[1].rstrip(")")
    return ([1.0, 0.0] if variable == "Δa" else [0.0, 1.0]), value, f"{wall}: {variable} = {p(value)}"


def solve_text(equations):
    """Return the lines of the 2 x 2 solve of the two tight conditions."""
    (g1, v1, _), (g2, v2, _) = equations
    det = g1[0] * g2[1] - g2[0] * g1[1]
    da = (v1 * g2[1] - v2 * g1[1]) / det
    db = (g1[0] * v2 - g2[0] * v1) / det
    walls = [e for e in equations if e[0] in ([1.0, 0.0], [0.0, 1.0])]
    if walls:
        (gw, vw, _), (ge, ve, _) = walls[0], [e for e in equations if e is not walls[0]][0]
        if gw[0] == 1.0:
            return [f"Put Δa = {p(vw)} in the edge: Δb = ({p(ve)} {M} ({term(ge[0], '', True).rstrip('·')})·({p(vw)}))"
                    f" / ({p(ge[1], 3)}) = {p(db)}"], da, db
        return [f"Put Δb = {p(vw)} in the edge: Δa = ({p(ve)} {M} ({p(ge[1], 3)})·({p(vw)})) / ({p(ge[0], 3)}) "
                f"= {p(da)}"], da, db
    return [f"det = ({p(g1[0], 3)})·({p(g2[1], 3)}) {M} ({p(g2[0], 3)})·({p(g1[1], 3)}) = {p(det)}",
            f"Δa = (({p(v1)})·({p(g2[1], 3)}) {M} ({p(v2)})·({p(g1[1], 3)})) / det = {p(da)}",
            f"Δb = (({p(g1[0], 3)})·({p(v2)}) {M} ({p(g2[0], 3)})·({p(v1)})) / det = {p(db)}"], da, db


def point_text(xy, digits=4):
    return "(" + ", ".join(p(v, digits) for v in xy) + ")"


def plain_slide(deck, title):
    layout = next(l for l in deck.slide_layouts if l.name == "Title Only")
    slide = deck.slides.add_slide(layout)
    slide.shapes.title.text = title
    slide.shapes.title.left, slide.shapes.title.top = Inches(0.38), Inches(0.17)
    slide.shapes.title.width, slide.shapes.title.height = Inches(12.6), Inches(0.6)
    for run in slide.shapes.title.text_frame.paragraphs[0].runs:
        run.font.size = form.Pt(form.TITLE_PT)
    return slide


def sensitivity_slide(deck, record, u, h, title):
    """Add the slide of steps 1 and 2 of a round: S by forward differences and the strips."""
    k, t, t0 = record["round"], record["tries"][-1], record["tries"][0]
    S, miss, start = record["S"], record["from_miss"], record["from"]
    base, moved = record["from_ln_tau"], record["moved_ln_tau"]
    slide = plain_slide(deck, title)
    form.add_text(slide, [
        f"Start of round {k}: (a, b) = {point_text(start)}; miss/u (A, B, C) = "
        + ", ".join(s(v, 3) for v in record["from_miss_u"])
        + f"; {record['from_count']} fit; total excess {p(record['from_excess'], 3)}.",
        f"**Step 1. S at this point by forward differences: simulate A, B and C at the point, at a + {h} and at "
        f"b + {h}; S = (moved − here) / {h}.",
    ], Inches(0.4), Inches(0.85), Inches(12.5), Inches(1.0), size=16)
    rows = [["", "ln τ here", f"ln τ at a + {h}", f"ln τ at b + {h}", "S_a", "S_b"]]
    for i, label in enumerate(LABELS):
        rows.append([label, p(base[i]), p(moved[0][i]), p(moved[1][i]),
                     f"({p(moved[0][i])} {M} ({p(base[i])})) / {h} = {p(S[i][0], 3)}",
                     f"({p(moved[1][i])} {M} ({p(base[i])})) / {h} = {p(S[i][1], 3)}"])
    form.add_table(slide, rows, Inches(0.4), Inches(2.0), Inches(12.5), widths=[0.4, 1, 1.1, 1.1, 2.6, 2.6])
    form.add_text(slide, [
        "**Step 2. The strips: each measurement fits when −u ≤ miss + S_a·Δa + S_b·Δb ≤ u, that is "
        "−u − miss ≤ S_a·Δa + S_b·Δb ≤ u − miss.",
    ], Inches(0.4), Inches(3.55), Inches(12.5), Inches(0.6), size=16)
    rows = [["", "u", "miss", "−u − miss", "≤ S_a·Δa + S_b·Δb ≤", "u − miss"]]
    for i, label in enumerate(LABELS):
        rows.append([label, p(u[i]), s(miss[i]), p(t["strip_low"][i]),
                     f"{term(S[i][0], 'Δa', True)} {term(S[i][1], 'Δb')}", p(t["strip_high"][i])])
    form.add_table(slide, rows, Inches(0.4), Inches(4.25), Inches(12.5), widths=[0.4, 1, 1, 1.2, 2.4, 1.2])
    form.add_text(slide, [
        f"Trust square of the first try: radius {t0['radius']}, cut to the allowed box: Δa from {p(t0['box_low'][0])} "
        f"to {p(t0['box_high'][0])}, Δb from {p(t0['box_low'][1])} to {p(t0['box_high'][1])}.",
    ], Inches(0.4), Inches(5.8), Inches(12.5), Inches(0.6), size=16)
    return slide


def main(source, output):
    walk = json.loads((form.HERE / "rounds_walk_burke.json").read_text())
    u, h = walk["u"], walk["step_ln"]
    deck = Presentation(source)
    for record in walk["rounds"][1:]:
        k = record["round"]
        t = record["tries"][-1]
        S, miss, start = record["S"], record["from_miss"], record["from"]
        base, moved = record["from_ln_tau"], record["moved_ln_tau"]

        sensitivity_slide(deck, record, u, h, f"Round {k}, steps 1–2: new sensitivities and strips")
        first = len(deck.slides) - 1

        # the corners of the round: every corner the program could return
        slide = plain_slide(deck, f"Round {k}: the corners the program can return")
        picture = slide.shapes.add_picture(str(form.HERE / f"fig_round{k}_burke_corners.png"), Inches(0.3),
                                           Inches(0.85), height=Inches(3.0))
        chosen = t["point"]
        rows = [["#", "fit", "corner (a, b)", "misses", "value", ""]]
        solver_row = 0
        for n, c in enumerate(t["corners"]):
            xy = [start[0] + c["step"][0], start[1] + c["step"][1]]
            out = [f"{l}: {p(e)}" for l, e in zip(LABELS, c["excess"]) if e > 1e-7]
            is_solver = abs(xy[0] - chosen[0]) < 1e-6 and abs(xy[1] - chosen[1]) < 1e-6
            solver_row = n + 1 if is_solver else solver_row
            rows.append([str(n + 1), ", ".join(c["fit"]), point_text(xy, 3), "; ".join(out) or "none",
                         p(c["value"]), "solver" if is_solver else ""])
        form.add_table(slide, rows, Inches(6.85), Inches(0.85), Inches(6.25), widths=[0.3, 0.75, 1.75, 1.45, 0.8, 0.7],
                       bold_rows=(0, solver_row))
        best = [c for c in t["corners"] if abs(c["value"] - t["corners"][0]["value"]) < 1e-9]
        tie = len(best) > 1
        lines = [f"Every corner, inside the square, of a region where two or three measurements fit: "
                 f"{len(t['corners'])}. Ranked by value = count − w·Σe, w = {p(t['weight'])}."]
        if tie:
            lines += [f"**The {len(best)} corners of the grey region (A, B and C fit) all score exactly 3: every e is "
                      "0, so the tie-break term is 0. The program has no reason to prefer one.",
                      f"The solver returns corner {solver_row}. Which tied corner it returns depends on the "
                      f"solver's inner path, not on the code: any of the {len(best)} is an equally good answer.",
                      "Corners where only two fit score below 3 and are never chosen."]
        else:
            lines += [f"**One corner has the best value; the solver returns it (corner {solver_row})."]
        if t["count"] == len(u):
            lines.append("This corner has B on its edge (+1 u): this is why the walk then moves to the middle.")
        form.add_text(slide, lines, Inches(0.3), Inches(4.05), Inches(6.4), Inches(3.3), size=13)

        # slide 2: the program and the direct check
        slide = plain_slide(deck, f"Round {k}, steps 3–4: the program's corner, the direct check")
        picture = slide.shapes.add_picture(str(form.HERE / f"fig_round{k}_burke.png"), Inches(0.3), Inches(0.9),
                                           height=Inches(5.4))
        left = picture.left + picture.width + Inches(0.2)
        width = Inches(13.15) - left
        equations = [edge_equation(x, S, u, miss) for x in t["tight"]]
        lines, da, db = solve_text(equations)
        form.add_text(slide, [
            "**Step 3. The program.",
            f"big = ({', '.join(p(v, 3) for v in t['big'])}); w = {p(t['weight'])}.",
            f"The three strips overlap inside the square (grey, {len(t['overlap'])} corners). So node 1 already has "
            "y = (1, 1, 1) and e = 0: bound 3, no branching.",
            "Every point of the overlap scores 3. The solver returns a corner, where two conditions are tight:",
            *[e[2] for e in equations],
            *lines,
            f"New point = {point_text(start)} + ({p(da)}, {p(db)}) = {point_text(t['point'])}; predicted miss/u "
            + ", ".join(s(v, 2) for v in t["predicted_miss_u"]) + ".",
        ], left, Inches(0.85), width, Inches(3.6), size=13)
        rows = [["", "predicted miss/u", "direct miss/u", "fits", "max(0, |miss|/u − 1)"]]
        for i, label in enumerate(LABELS):
            rows.append([label, s(t["predicted_miss_u"][i], 4), s(t["direct_miss_u"][i], 4),
                         "yes" if abs(t["direct_miss_u"][i]) <= 1 else "no", p(t["excess_terms"][i])])
        form.add_table(slide, rows, left, Inches(4.45), width, widths=[0.35, 1.2, 1.1, 0.5, 1.5])
        why = ("more fit" if t["count"] > record["from_count"] else "same count, smaller excess")
        radius_text = (f"the direct count {t['count']} reaches the predicted {t['predicted']}, so the radius doubles to "
                       f"{t['next_radius']}" if t["next_radius"] > t["radius"] else
                       f"the direct count {t['count']} is below the predicted {t['predicted']}, so the radius stays "
                       f"{t['next_radius']}")
        closing = (["**All three fit: the walk stops. Next: the middle of the group."]
                   if t["count"] == len(u) else [f"Radius: {radius_text}."])
        form.add_text(slide, [
            f"**Step 4. {t['count']} fit (was {record['from_count']}); total excess "
            f"{' + '.join(p(v) for v in t['excess_terms'])} = {p(t['excess'])} (was {p(record['from_excess'])}): "
            f"kept, {why}.",
            *closing,
        ], left, Inches(6.1), width, Inches(1.3), size=13)

        # move both slides after the slide of round k
        after = place.position(deck, lambda text, k=k: f"round {k}:" in text)
        ids = deck.slides._sldIdLst
        elements = list(ids)[first:first + 3]
        for n, element in enumerate(elements):
            ids.remove(element)
            ids.insert(after + 1 + n, element)
    deck.save(output)
    for n, slide in enumerate(deck.slides):
        rounds = [x.text_frame.text for x in slide.shapes if x.has_text_frame and x.text_frame.text.startswith("round")]
        title = slide.shapes.title.text if slide.shapes.title is not None else ""
        print(n + 1, title, rounds[0] if rounds else "")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
