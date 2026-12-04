"""Corrects the round slides of Burke in the deck.

1. The second slide with the text "round 3: BC → AC (Burke)" shows round 4 (it starts at a point that fits AC and
   ends at AC). Its text becomes "round 4: AC → AC (Burke)"; the format of the text stays.
2. The slide "round 6: stop (Burke)" comes from an older build of the hand-worked example, without the rule that
   stops the walk when every measurement fits. With the present code (start_point.py), the walk stops after round 5,
   and the slide of the middle of the group follows. The script removes the round 6 slide.
usage: python3 deck/fix_round_slides.py "SOURCE.pptx" "OUTPUT.pptx"   (python3 with python-pptx)
"""
import sys

from pptx import Presentation

ROUND_3 = "round 3: BC → AC (Burke)"
ROUND_4 = "round 4: AC → AC (Burke)"
ROUND_6 = "round 6: stop (Burke)"


def boxes_with(slide, text):
    return [shape for shape in slide.shapes if shape.has_text_frame and shape.text_frame.text.strip() == text]


def main(source, output):
    deck = Presentation(source)
    with_round_3 = [slide for slide in deck.slides if boxes_with(slide, ROUND_3)]
    if len(with_round_3) == 2:
        box = boxes_with(with_round_3[1], ROUND_3)[0]
        runs = [run for paragraph in box.text_frame.paragraphs for run in paragraph.runs]
        runs[0].text = ROUND_4
        for run in runs[1:]:
            run.text = ""
        print(f"slide {list(deck.slides).index(with_round_3[1]) + 1}: '{ROUND_3}' -> '{ROUND_4}'")
    ids = deck.slides._sldIdLst
    for k, slide in enumerate(list(deck.slides)):
        if boxes_with(slide, ROUND_6):
            element = list(ids)[k]
            deck.part.drop_rel(element.rId)
            ids.remove(element)
            print(f"slide {k + 1} ('{ROUND_6}') removed")
    deck.save(output)
    for k, slide in enumerate(deck.slides):
        rounds = [shape.text_frame.text for shape in slide.shapes
                  if shape.has_text_frame and shape.text_frame.text.startswith("round")]
        title = slide.shapes.title.text if slide.shapes.title is not None else ""
        print(k + 1, title, rounds[0] if rounds else "")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
