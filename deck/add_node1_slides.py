"""Adds five slides that explain node 1 of round 1 (Burke H2) step by step to a copy of the deck.

The figures and the numbers come from fig_node1_steps_burke.py (hand_example/fig_node1_step0..4.png and
hand_example/node1_steps.json); run it first. The slides use the "Title Only" layout of the deck and tables in the
form of the deck (no table style, black lines of 1 pt, text of 13 pt). They go after slide AFTER_SLIDE.
The source deck does not change: the script writes a new file next to it.
usage: python3 deck/add_node1_slides.py "SOURCE.pptx" "OUTPUT.pptx"   (python3 with python-pptx)
"""
import copy
import json
import sys
from pathlib import Path

from lxml import etree
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.oxml.ns import qn
from pptx.util import Inches, Pt

HERE = Path(__file__).resolve().parent / "hand_example"
AFTER_SLIDE = 9
TITLE_PT = 30
TEXT_PT = 17
TABLE_PT = 13
FIGURE = dict(left=Inches(0.3), top=Inches(0.95), height=Inches(5.6))
RIGHT = Inches(6.95)
RIGHT_WIDTH = Inches(6.1)
BLACK = RGBColor(0, 0, 0)
MINUS = "−"


def signed(value, digits=4):
    return f"{value:+.{digits}f}".replace("-", MINUS)


def plain(value, digits=4):
    return f"{value:.{digits}f}".replace("-", MINUS)


def border(cell):
    """Give a cell black lines of 1 pt on its four sides, as the tables of the deck."""
    tcPr = cell._tc.get_or_add_tcPr()
    for side in ("a:lnL", "a:lnR", "a:lnT", "a:lnB"):
        line = etree.SubElement(tcPr, qn(side), w="12700", cap="flat", cmpd="sng", algn="ctr")
        fill = etree.SubElement(line, qn("a:solidFill"))
        etree.SubElement(fill, qn("a:srgbClr"), val="000000")
        etree.SubElement(line, qn("a:prstDash"), val="solid")


def add_table(slide, rows, left, top, width, widths=None, bold_rows=(0,)):
    shape = slide.shapes.add_table(len(rows), len(rows[0]), left, top, width, Inches(0.32 * len(rows)))
    table = shape.table
    tblPr = table._tbl.tblPr
    for key in list(tblPr.attrib):
        del tblPr.attrib[key]
    for child in list(tblPr):
        tblPr.remove(child)
    if widths:
        total = sum(widths)
        for k, w in enumerate(widths):
            table.columns[k].width = int(width * w / total)
    for r, row in enumerate(rows):
        for c, text in enumerate(row):
            cell = table.cell(r, c)
            cell.fill.background()
            cell.margin_left = cell.margin_right = Inches(0.05)
            cell.text = str(text)
            for paragraph in cell.text_frame.paragraphs:
                for run in paragraph.runs:
                    run.font.size = Pt(TABLE_PT)
                    run.font.bold = r in bold_rows
                    run.font.color.rgb = BLACK
            border(cell)
    return shape


def add_text(slide, lines, left, top, width, height, size=TEXT_PT):
    box = slide.shapes.add_textbox(left, top, width, height)
    frame = box.text_frame
    frame.word_wrap = True
    for k, line in enumerate(lines):
        paragraph = frame.paragraphs[0] if k == 0 else frame.add_paragraph()
        bold = line.startswith("**")
        paragraph.text = line.strip("*")
        paragraph.space_after = Pt(6)
        for run in paragraph.runs:
            run.font.size = Pt(size)
            run.font.bold = bold
            run.font.color.rgb = BLACK
    return box


def new_slide(deck, title, figure):
    layout = next(l for l in deck.slide_layouts if l.name == "Title Only")
    slide = deck.slides.add_slide(layout)
    slide.shapes.title.text = title
    slide.shapes.title.left, slide.shapes.title.top = Inches(0.38), Inches(0.17)
    slide.shapes.title.width, slide.shapes.title.height = Inches(12.6), Inches(0.6)
    for run in slide.shapes.title.text_frame.paragraphs[0].runs:
        run.font.size = Pt(TITLE_PT)
    slide.shapes.add_picture(str(HERE / figure), **FIGURE)
    slide.shapes.title.text_frame.word_wrap = True
    return slide


def main(source, output):
    n = json.loads((HERE / "node1_steps.json").read_text())
    u, big, ratio, price, w = n["u"], n["big"], n["u_over_big"], n["price"], n["weight"]
    deck = Presentation(source)
    count_before = len(deck.slides)

    # 0: what node 1 makes smallest
    s = new_slide(deck, "Round 1, node 1: what does the relaxation make smallest?", "fig_node1_step0.png")
    e_c, y_c = n["corner_e"][2], n["y_C"]
    add_text(s, [
        "Node 1 is the program with each switch y between 0 and 1. The best value comes in three steps.",
        "**Step 1. The best y for a fixed step and e.",
        "y_i is only in its link row and in the objective (with +1), so it is as large as the link allows:",
        "u_i·e_i ≤ big_i·(1 − y_i)   gives   y_i = 1 − (u_i / big_i)·e_i",
        "**Step 2. Put this y into the objective.",
        "Σ y_i − w·Σ e_i = Σ [1 − (u_i / big_i)·e_i] − Σ w·e_i",
        "                    = 3 − Σ (u_i / big_i + w)·e_i",
        "price_i = u_i / big_i + w is the factor of e_i after the two sums merge. 3 is the number of "
        "measurements, not Σ y.",
        "**Step 3. The best e for a fixed step.",
        "Each price is above 0, so e_i is as small as the strip rows allow: e_i = max(0, |miss_i + S_i·step| / u_i − 1).",
        "Node 1's step is where Σ price_i·e_i is smallest (the contours on the left); its bound is 3 minus that.",
    ], RIGHT, Inches(0.85), RIGHT_WIDTH, Inches(4.5), size=13)
    add_table(s, [["", "u", "big", "u / big", "price = u / big + w"]]
              + [[l, plain(u[i]), plain(big[i], 4), plain(ratio[i]), plain(price[i])] for i, l in enumerate("ABC")],
              RIGHT, Inches(5.25), RIGHT_WIDTH, widths=[0.6, 1, 1, 1, 2])
    add_text(s, [f"Check, w = {w:.4f}: 3 − {plain(price[2])} × {plain(e_c)} = {plain(n['bound'], 3)} = "
                 f"(1 + 1 + {plain(y_c, 3)}) − {plain(w)} × {plain(e_c)}."],
             RIGHT, Inches(6.6), RIGHT_WIDTH, Inches(0.5), size=13)

    # 1: A and C cannot both fit
    s = new_slide(deck, "Node 1, step 1: A and C cannot both fit inside the square", "fig_node1_step1.png")
    add_text(s, [
        f"The strips of A and C meet only where Δa < {plain(n['a_meet'], 3)}.",
        f"The trust square stops at Δa = {plain(n['wall_a'], 1)}.",
        "**So at every point of the square, A or C misses: one of them must have excess.",
        "The cheapest point keeps one of them just fitting and brings the other as close as it can.",
        "(Node 3 of the tree proves the same: with y_A = y_C = 1 there is no solution.)",
    ], RIGHT, Inches(1.2), RIGHT_WIDTH, Inches(4.5))

    # 1b: the regions where two fit, and their corners
    s = new_slide(deck, "Node 1: where two measurements fit, and the corners", "fig_node1_regions.png")
    for shape in list(s.shapes):
        if shape.shape_type == 13:                                   # the picture: wide, at the top
            shape.height = Inches(3.05)
            shape.width = int(shape.height * 300 / 140)
            shape.left = int((deck.slide_width - shape.width) / 2)
            shape.top = Inches(0.8)
    regions = {r["fit"]: r for r in n["regions"]}
    ranked = sorted([(c["value"], fit, c) for fit, r in regions.items() if len(fit) == 2 for c in r["corners"]],
                    key=lambda x: -x[0])
    tree_point = {1: "node 5 (answer)"}
    rows = [["#", "fit", "corner (Δa, Δb)", "misses", f"2 − {w:.4f}·e", "tree"]]
    for k, (value, fit, c) in enumerate(ranked):
        out = [l for l in "ABC" if l not in fit][0]
        e = c["excess"]["ABC".index(out)]
        if fit == "BC" and abs(e - n["wall"][-1]["e_A"]) < 1e-6:
            tree_point[k + 1] = "node 4"
        rows.append([str(k + 1), f"{fit[0]}, {fit[1]}", f"({plain(c['step'][0], 3)}, {plain(c['step'][1], 3)})",
                     f"{out}: e = {plain(e)}", plain(value), tree_point.get(k + 1, "")])
    add_table(s, rows, Inches(0.3), Inches(3.95), Inches(8.3), widths=[0.3, 0.6, 1.6, 1.4, 1.1, 1.4],
              bold_rows=(0, 1))
    add_text(s, [
        f"Every point of a hatched region fits two measurements: infinitely many points. Areas: A, B "
        f"{plain(regions['AB']['area'])}; B, C {plain(regions['BC']['area'])} (square {plain(n['square_area'], 2)}). "
        "A and C: no common point inside the square (node 3).",
        "A, B and C fit together only outside the square (black), at Δa from "
        f"{plain(max(c[0] for c in n['abc_in_allowed_box']), 3)} to {plain(min(c[0] for c in n['abc_in_allowed_box']), 3)}: "
        "its corners would score 3, but the step must stay inside the square.",
        "**All points of a region fit the same number; 2 − w·e separates them. The value is linear, so its best "
        "point is a corner: only these 7 corners can be the answer.",
        "The solver does not list points: branch and bound works over the switches, and the simplex method moves "
        "from corner to corner.",
    ], Inches(8.8), Inches(3.85), Inches(4.3), Inches(3.6), size=12)

    # 2: walk along A's high edge
    line = n["a_edge_line"]
    c_line = n["c_along_a_edge_ln"]
    s = new_slide(deck, "Node 1, step 2: keep A just fitting, walk along A's high edge", "fig_node1_step2.png")
    add_text(s, [
        f"On A's high edge, A misses by exactly +1 u: Δb = {plain(line['intercept'])} + {plain(line['slope'], 3)}·Δa.",
        f"Along it, C's miss is {plain(c_line['at_zero'])} {MINUS} {plain(-c_line['slope'])}·Δa (ln): "
        f"C closes in as Δa falls.",
        f"**C would reach its edge at Δa = {plain(n['a_meet'], 3)}; the wall stops the walk at "
        f"{plain(n['wall_a'], 3)}, so point 4 is the cheapest on this edge.",
    ], RIGHT, Inches(0.95), RIGHT_WIDTH, Inches(2.9))
    add_table(s, [["Point", "Δa", "Δb", "miss/u (A, B, C)", "e_C", "priced"]]
              + [[str(k + 1), plain(r["da"], 2), signed(r["db"]),
                  ", ".join(signed(v, 2) for v in r["miss_u"]), plain(r["e_C"]), plain(r["priced"])]
                 for k, r in enumerate(n["edge_walk"])],
              RIGHT, Inches(4.15), RIGHT_WIDTH, widths=[0.7, 0.8, 1, 2.2, 0.9, 0.9], bold_rows=(0, 4))
    add_text(s, ["B stays inside its strip on this walk (e_B = 0), so its high price never applies."],
             RIGHT, Inches(5.9), RIGHT_WIDTH, Inches(0.6), size=15)

    # 3: the wall
    wall = n["wall"]
    saved = wall[0]["C_part"] - wall[1]["C_part"]
    added = wall[1]["A_part"] - wall[0]["A_part"]
    s = new_slide(deck, "Node 1, step 3: on the wall, let A miss instead", "fig_node1_step3.png")
    add_text(s, [
        "Walk down the wall from A's edge (point 1) to C's edge (point 5).",
        f"Each move saves {plain(saved)} of C's cost, but adds {plain(added)} of A's cost: "
        "A's price is lower, but A's excess grows about 8 times faster.",
        "**The priced excess only grows, so point 1 is the cheapest.",
    ], RIGHT, Inches(0.95), RIGHT_WIDTH, Inches(2.5))
    add_table(s, [["Point", "Δb", "e_A", "e_C", "e_A × price_A", "e_C × price_C", "priced"]]
              + [[str(k + 1), signed(r["db"]), plain(r["e_A"]), plain(r["e_C"]), plain(r["A_part"]),
                  plain(r["C_part"]), plain(r["priced"])] for k, r in enumerate(wall)],
              RIGHT, Inches(3.75), RIGHT_WIDTH, widths=[0.85, 1.15, 0.9, 0.9, 1.2, 1.2, 0.9], bold_rows=(0, 1))

    # 4: the corner
    s = new_slide(deck, "Node 1, step 4: the answer is a corner", "fig_node1_step4.png")
    miss_a = n["miss_published_u"][0] * u[0]
    S_a = n["S"][0]
    corner = n["corner"]
    add_text(s, [
        "Two conditions are tight at node 1's step: A's high edge and the wall Δa = −0.300.",
        f"A's edge at the wall: {plain(miss_a)} + {plain(S_a[0], 3)}·({plain(corner[0], 3)}) "
        f"{MINUS} {plain(-S_a[1], 3)}·Δb = {plain(u[0])}, so Δb = {plain(corner[1])}.",
        f"There e_C = {plain(n['corner_e'][2])}, so y_C = 1 {MINUS} {plain(ratio[2])} × {plain(n['corner_e'][2])} "
        f"= {plain(n['y_C'], 3)}.",
        f"**Bound = 1 + 1 + {plain(n['y_C'], 3)} {MINUS} {plain(w)} × {plain(n['corner_e'][2])} "
        f"= {plain(n['bound'], 3)}.",
        "The solver (HiGHS, simplex) moves from corner to corner while the priced excess falls, and stops "
        "here: the best point of a linear program is always at a corner.",
        "y_C = 0.949 is not 0 or 1, so the tree splits on y_C next.",
    ], RIGHT, Inches(0.95), RIGHT_WIDTH, Inches(5.6))

    # move the new slides after AFTER_SLIDE
    ids = deck.slides._sldIdLst
    new = list(ids)[count_before:]
    for k, element in enumerate(new):
        ids.remove(element)
        ids.insert(AFTER_SLIDE + k, element)
    deck.save(output)
    print(f"{len(new)} slides added after slide {AFTER_SLIDE}; written {output}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
