"""Adds the tie-break line (add_program_slides.tie_break_text) under the table of the slide "Branch and bound: how the
solver finds the answer" of an existing deck, for a deck that already has the slides of add_program_slides.py.
A slide that already has the line keeps it. The numbers come from node1_steps.json and bb_tree_burke_round1.json.
usage: python3 deck/add_tie_break_line.py "SOURCE.pptx" "OUTPUT.pptx"   (python3 with python-pptx; SOURCE is not changed)
"""
import json
import sys

from pptx import Presentation

import add_node1_slides as form
import add_program_slides as program


def main(source, output):
    n = json.loads((form.HERE / "node1_steps.json").read_text())
    tree = json.loads((form.HERE / "bb_tree_burke_round1.json").read_text())
    nodes = {x["node"]: x for x in tree["nodes"]}
    text = program.tie_break_text(nodes, nodes[tree["best"]], n["weight"])
    deck = Presentation(source)
    slide = next(s for s in deck.slides if s.shapes.title is not None and s.shapes.title.text == program.BRANCH_AND_BOUND)
    present = any(shape.has_text_frame and shape.text_frame.text == text.lstrip("*") for shape in slide.shapes)
    if not present:
        program.add_tie_break(slide, nodes, nodes[tree["best"]], n["weight"])
    deck.save(output)
    print("the line was already on the slide" if present else "added:", text.lstrip("*"))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
