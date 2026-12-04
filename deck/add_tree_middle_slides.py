"""Adds two slides to the deck: the branch-and-bound tree of round 1 (after the slide "Node 1, step 4") and the middle
of the group (after the slide of round 5 of Burke).

The figures and numbers come from fig_bb_tree_burke_round1.py (hand_example/fig_bb_tree_burke_round1.png and
bb_tree_burke_round1.json) and fig_middle_burke.py (hand_example/fig_middle_burke.png and middle_burke.json); run
them first. The slides have the form of add_node1_slides.py.
usage: python3 deck/add_tree_middle_slides.py "SOURCE.pptx" "OUTPUT.pptx"   (python3 with python-pptx)
"""
import json
import sys

from pptx import Presentation
from pptx.util import Inches, Pt

import add_node1_slides as form

TREE_AFTER = "Node 1, step 4"           # the title of the slide that the tree follows
MIDDLE_AFTER = "round 5:"               # text on the slide of round 5 that the middle follows


def slide_text(slide):
    return " ".join(shape.text_frame.text for shape in slide.shapes if shape.has_text_frame)


def position(deck, test):
    """Return the index of the first slide whose text passes test."""
    return next(k for k, slide in enumerate(deck.slides) if test(slide_text(slide)))


def picture_slide(deck, title, figure, height):
    layout = next(l for l in deck.slide_layouts if l.name == "Title Only")
    slide = deck.slides.add_slide(layout)
    slide.shapes.title.text = title
    slide.shapes.title.left, slide.shapes.title.top = Inches(0.38), Inches(0.17)
    slide.shapes.title.width, slide.shapes.title.height = Inches(12.6), Inches(0.6)
    for run in slide.shapes.title.text_frame.paragraphs[0].runs:
        run.font.size = Pt(form.TITLE_PT)
    picture = slide.shapes.add_picture(str(form.HERE / figure), Inches(0.3), Inches(0.9), height=height)
    return slide, picture.left + picture.width


def move(deck, slide_index, after_index):
    ids = deck.slides._sldIdLst
    element = list(ids)[slide_index]
    ids.remove(element)
    ids.insert(after_index + 1, element)


def main(source, output):
    tree = json.loads((form.HERE / "bb_tree_burke_round1.json").read_text())
    middle = json.loads((form.HERE / "middle_burke.json").read_text())
    nodes = {n["node"]: n for n in tree["nodes"]}
    best = nodes[tree["best"]]
    beaten = [n for n in tree["nodes"] if "new best" in n["status"] and n["node"] != tree["best"]][0]
    deck = Presentation(source)

    # the tree: the figure is drawn at slide size (300 x 165 mm); the key line sits in its empty lower-right part
    slide, right = picture_slide(deck, "Round 1: branch and bound, node by node", "fig_bb_tree_burke_round1.png",
                                 Inches(6.5))
    picture = slide.shapes[-1]
    picture.left = int((deck.slide_width - picture.width) / 2)
    step = ", ".join(form.plain(v, 3) for v in best["step"])
    form.add_text(slide, [f"**The answer, step ({step}), is only a proposal: the walk simulates it directly next."],
                  picture.left + int(0.64 * picture.width), picture.top + int(0.64 * picture.height),
                  int(0.34 * picture.width), Inches(1.4), size=16)
    slide.notes_slide.notes_text_frame.text = (
        "Each node solves the relaxation with the switches on its path fixed. A switch that is not 0 or 1: split into "
        "two nodes, = 1 and = 0. No solution, or a bound no better than the best whole answer: dropped. "
        f"Node {beaten['node']} ({beaten['bound']:.3f}) and node {best['node']} ({best['bound']:.3f}) both fit 2; "
        f"node {best['node']}'s leftover miss costs less. Numbers: deck/hand_example/bb_tree_burke_round1.json "
        "(fig_bb_tree_burke_round1.py).")
    tree_index = len(deck.slides) - 1
    move(deck, tree_index, position(deck, lambda text: text.startswith(TREE_AFTER)))

    # the middle of the group
    slide, right = picture_slide(deck, "After round 5: move to the middle of the group", "fig_middle_burke.png",
                                 Inches(6.3))
    left = right + Inches(0.25)
    width = Inches(13.1) - left
    misses = lambda values: ", ".join(form.signed(v, 2) for v in values)
    point = lambda values: "(" + ", ".join(form.plain(v, 3) for v in values) + ")"
    form.add_text(slide, [
        "A, B and C all fit after round 5, so the walk stops: no step can fit more or bring them closer.",
        f"The last point is a corner: B sits on its edge ({form.signed(middle['last_miss_u'][1], 4)} u). "
        "A small error could push it out.",
        f"One linear program narrows every strip to (1 − t) u and finds the point that stays inside for the "
        f"largest t: t = {middle['t']:.3f}.",
        "**The middle is kept only if every measurement still fits in direct simulation. It is the start point "
        "of steps 8b and 9.",
    ], left, Inches(1.0), width, Inches(3.6), size=16)
    form.add_table(slide, [["Point", "(Δa, Δb)", "miss/u (A, B, C)"],
                           ["last point, direct", point(middle["last"]), misses(middle["last_miss_u"])],
                           ["middle, linear", point(middle["middle"]), misses(middle["middle_linear_u"])],
                           ["middle, direct", point(middle["middle"]), misses(middle["middle_direct_u"])]],
                   left, Inches(4.9), width, widths=[1.45, 1.85, 1.9], bold_rows=(0, 3))
    middle_index = len(deck.slides) - 1
    move(deck, middle_index, position(deck, lambda text: MIDDLE_AFTER in text))
    deck.save(output)
    for k, s in enumerate(deck.slides):
        title = s.shapes.title.text if s.shapes.title is not None else ""
        extra = [shape.text_frame.text for shape in s.shapes if shape.has_text_frame and "round" in shape.text_frame.text[:8]]
        print(k + 1, title, extra[0] if extra else "")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
