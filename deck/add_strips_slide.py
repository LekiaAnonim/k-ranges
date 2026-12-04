"""Adds one slide on how the strips of A, B and C move from round 1 to round 5 of the walk (Burke H2), before the
slide "After round 5: move to the middle of the group".

The figure and the numbers come from fig_strips_all_rounds.py (hand_example/fig_strips_all_rounds_burke.png and
strips_all_rounds_burke.json); run it first. The slide has the form of add_node1_slides.py.
It is the last step of the rebuild from the original deck; run it once on a deck that does not have the slide.
usage: python3 deck/add_strips_slide.py "SOURCE.pptx" "OUTPUT.pptx"   (python3 with python-pptx)
"""
import json
import sys

from pptx import Presentation
from pptx.util import Inches

import add_node1_slides as form
import add_round_slides as rounds
import add_tree_middle_slides as place

LABELS = "ABC"
BEFORE = "After round 5: move to the middle of the group"
TITLE = "Rounds 1–5: how the strips move"
p, s = rounds.p, rounds.s


def main(source, output):
    n = json.loads((form.HERE / "strips_all_rounds_burke.json").read_text())
    first, last = n["rounds"][0], n["rounds"][-1]
    a = s(n["a_fixed"], 1)
    deck = Presentation(source)
    count_before = len(deck.slides)
    slide = rounds.plain_slide(deck, TITLE)
    picture = slide.shapes.add_picture(str(form.HERE / "fig_strips_all_rounds_burke.png"), Inches(0.2),
                                       Inches(0.85), height=Inches(6.0))
    left = picture.left + picture.width + Inches(0.15)
    width = deck.slide_width - left - Inches(0.2)
    S0, S1 = first["S"][0], last["S"][0]
    corners = ", ".join(str(r["overlap_corners"]) for r in n["rounds"])
    counts = ", ".join(str(r["direct_count"]) for r in n["rounds"])
    form.add_text(slide, [
        "Each round measures miss and S again at its own start point (circle). So each strip is drawn again.",
        f"**A moves and widens. S_A goes from ({p(S0[0], 2)}, {s(S0[1], 2)}) to ({p(S1[0], 2)}, {s(S1[1], 2)}). "
        f"At a = {a}, A's width in b goes from {p(first['width_b'][0], 3)} to {p(last['width_b'][0], 3)}.",
        f"B and C almost stay. At a = {a}, the middle of B goes from {s(first['middle_b'][1], 3)} to "
        f"{s(last['middle_b'][1], 3)}; C from {s(first['middle_b'][2], 3)} to {s(last['middle_b'][2], 3)}.",
        f"Grey (A, B, C fit, linear) inside the square: corners {corners} in rounds 1–5. In round 1 it is outside "
        "the square.",
        f"Direct check after each round: {counts} fit.",
        "**If the delays were linear in (a, b), no strip would move. A's strip moves because A's delay is curved.",
    ], left, Inches(0.9), width, Inches(6.3), size=15)
    slide.notes_slide.notes_text_frame.text = (
        "Dotted line: a = " + a + ", where panel 6 reads each strip. Thick black lines: walls of the allowed box "
        "(a = ln 0.5, and the lowest b). Dashed: trust square of the round, cut to the box. Star: the program's corner. "
        "Small dots and the black line: the path so far. Numbers: deck/hand_example/strips_all_rounds_burke.json "
        "(fig_strips_all_rounds.py).")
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
