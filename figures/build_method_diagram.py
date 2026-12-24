"""Write the k_ranges method diagram as a Word file with editable shapes and arrows.

Each box is a Word shape with a text box, and each arrow is a Word line shape. Thus the user can move, resize and
edit each part in Word. The step numbers are the steps of PLAN.md. Run from the folder k_ranges:
    python figures/build_method_diagram.py
The file is figures/k_ranges_method_diagram.docx.
"""

import re
import zipfile
from pathlib import Path
from xml.sax.saxutils import escape

EMU_PER_INCH = 914400
OUTPUT = Path(__file__).with_name("k_ranges_method_diagram.docx")

# The colours of the Prosper Storyboard palette: an outline colour and a light fill for each role.
ROLES = {
    "input": ("2F6F8F", "E3EEF3"),
    "step": ("4A5866", "F2F4F6"),
    "side": ("B7791F", "FBF3E2"),
    "left_out": ("C2410C", "FBEAE2"),
    "result": ("1F7A4D", "E3F1E9"),
    "note": ("7B8794", "FFFFFF"),
}
INK = "1F2933"
ARROW = "4A5866"

# Column positions (inches from the left margin). The usable width is 7.5 inches.
LEFT_X, LEFT_W = 0.0, 1.35
MAIN_X, MAIN_W = 1.55, 3.5
RIGHT_X, RIGHT_W = 5.3, 2.2
GAP = 0.18
TOP = 0.48


def emu(inches):
    return int(round(inches * EMU_PER_INCH))


def runs(text, size_half_points, bold=False, colour=INK):
    """Return the runs of a text. The text "_{...}" gives a subscript."""
    result = []
    for part in re.split(r"(_\{[^}]*\})", text):
        if not part:
            continue
        subscript = part.startswith("_{")
        value = part[2:-1] if subscript else part
        properties = (f'<w:rFonts w:ascii="Calibri" w:hAnsi="Calibri" w:cs="Calibri"/>'
                      + ("<w:b/>" if bold else "")
                      + f'<w:color w:val="{colour}"/><w:sz w:val="{size_half_points}"/>'
                      + f'<w:szCs w:val="{size_half_points}"/>'
                      + ('<w:vertAlign w:val="subscript"/>' if subscript else ""))
        result.append(f'<w:r><w:rPr>{properties}</w:rPr><w:t xml:space="preserve">{escape(value)}</w:t></w:r>')
    return "".join(result)


def paragraph(text, size_half_points=17, bold=False, colour=INK, after=0, centre=False):
    alignment = '<w:jc w:val="center"/>' if centre else ""
    return (f'<w:p><w:pPr><w:spacing w:before="0" w:after="{after}" w:line="235" w:lineRule="auto"/>{alignment}</w:pPr>'
            f"{runs(text, size_half_points, bold, colour)}</w:p>")


class Drawing:
    """Collect the anchored shapes of the page."""

    def __init__(self):
        self.shapes = []

    def anchor(self, x, y, width, height, shape_xml, name):
        number = len(self.shapes) + 1
        self.shapes.append(
            f'<w:r><w:drawing><wp:anchor distT="0" distB="0" distL="0" distR="0" simplePos="0" '
            f'relativeHeight="{251658240 + number}" behindDoc="0" locked="0" layoutInCell="1" allowOverlap="1">'
            f'<wp:simplePos x="0" y="0"/>'
            f'<wp:positionH relativeFrom="margin"><wp:posOffset>{emu(x)}</wp:posOffset></wp:positionH>'
            f'<wp:positionV relativeFrom="margin"><wp:posOffset>{emu(y)}</wp:posOffset></wp:positionV>'
            f'<wp:extent cx="{emu(width)}" cy="{emu(height)}"/><wp:effectExtent l="0" t="0" r="0" b="0"/>'
            f'<wp:wrapNone/><wp:docPr id="{number}" name="{escape(name)}"/><wp:cNvGraphicFramePr/>'
            f'<a:graphic><a:graphicData uri="http://schemas.microsoft.com/office/word/2010/wordprocessingShape">'
            f"{shape_xml}</a:graphicData></a:graphic></wp:anchor></w:drawing></w:r>")

    def box(self, name, x, y, width, height, role, title, body, dashed=False):
        """Add a rounded box with a bold title and a body. The body is a list of paragraphs."""
        line, fill = ROLES[role]
        dash = '<a:prstDash val="dash"/>' if dashed else ""
        text = paragraph(title, 18, bold=True, colour=INK, after=30)
        text += "".join(paragraph(item, 16, after=20) for item in body)
        shape = (f'<wps:wsp><wps:cNvSpPr/><wps:spPr><a:xfrm><a:off x="0" y="0"/>'
                 f'<a:ext cx="{emu(width)}" cy="{emu(height)}"/></a:xfrm>'
                 f'<a:prstGeom prst="roundRect"><a:avLst><a:gd name="adj" fmla="val 7000"/></a:avLst></a:prstGeom>'
                 f'<a:solidFill><a:srgbClr val="{fill}"/></a:solidFill>'
                 f'<a:ln w="22225"><a:solidFill><a:srgbClr val="{line}"/></a:solidFill>{dash}</a:ln></wps:spPr>'
                 f"<wps:txbx><w:txbxContent>{text}</w:txbxContent></wps:txbx>"
                 f'<wps:bodyPr rot="0" vert="horz" wrap="square" lIns="64008" tIns="45720" rIns="64008" bIns="36576" '
                 f'anchor="t" anchorCtr="0"><a:noAutofit/></wps:bodyPr></wps:wsp>')
        self.anchor(x, y, width, height, shape, name)

    def label(self, name, x, y, width, height, text, colour=INK, size_half_points=15):
        """Add a text label without a fill or an outline."""
        shape = (f'<wps:wsp><wps:cNvSpPr txBox="1"/><wps:spPr><a:xfrm><a:off x="0" y="0"/>'
                 f'<a:ext cx="{emu(width)}" cy="{emu(height)}"/></a:xfrm><a:prstGeom prst="rect"><a:avLst/></a:prstGeom>'
                 f"<a:noFill/><a:ln><a:noFill/></a:ln></wps:spPr>"
                 f"<wps:txbx><w:txbxContent>{paragraph(text, size_half_points, colour=colour)}</w:txbxContent></wps:txbx>"
                 f'<wps:bodyPr rot="0" vert="horz" wrap="square" lIns="0" tIns="0" rIns="0" bIns="0" anchor="t">'
                 f"<a:noAutofit/></wps:bodyPr></wps:wsp>")
        self.anchor(x, y, width, height, shape, name)

    def arrow(self, name, points, colour=ARROW, dashed=False):
        """Add an arrow along the points (inches from the margin). The head is at the last point."""
        xs = [p[0] for p in points]
        ys = [p[1] for p in points]
        left, top = min(xs), min(ys)
        width, height = max(max(xs) - left, 0.001), max(max(ys) - top, 0.001)
        path_w, path_h = emu(width), emu(height)
        moves = [f'<a:pt x="{emu(px - left)}" y="{emu(py - top)}"/>' for px, py in points]
        path = f"<a:moveTo>{moves[0]}</a:moveTo>" + "".join(f"<a:lnTo>{m}</a:lnTo>" for m in moves[1:])
        dash = '<a:prstDash val="dash"/>' if dashed else ""
        shape = (f'<wps:wsp><wps:cNvSpPr/><wps:spPr><a:xfrm><a:off x="0" y="0"/>'
                 f'<a:ext cx="{path_w}" cy="{path_h}"/></a:xfrm>'
                 f'<a:custGeom><a:avLst/><a:gdLst/><a:ahLst/><a:cxnLst/><a:rect l="0" t="0" r="r" b="b"/>'
                 f'<a:pathLst><a:path w="{path_w}" h="{path_h}" fill="none">{path}</a:path></a:pathLst></a:custGeom>'
                 f'<a:noFill/><a:ln w="22225"><a:solidFill><a:srgbClr val="{colour}"/></a:solidFill>{dash}'
                 f'<a:round/><a:tailEnd type="triangle" w="med" len="med"/></a:ln></wps:spPr>'
                 f"<wps:bodyPr/></wps:wsp>")
        self.anchor(left, top, width, height, shape, name)


def build():
    drawing = Drawing()
    heights = {"models": 0.62, "core": 0.88, "thermo": 0.55, "box": 1.18, "simulate": 0.92, "group": 1.2,
               "surrogate": 0.78, "ranges": 1.12, "result": 0.8}
    y = {}
    position = TOP
    for key, height in heights.items():
        y[key] = position
        position += height + GAP
    bottom = {key: y[key] + heights[key] for key in heights}
    centre = MAIN_X + MAIN_W / 2

    # The mechanism column.
    drawing.box("Kinetic models", MAIN_X, y["models"], MAIN_W, heights["models"], "input", "Kinetic models",
                ["Published mechanisms M_{1}, M_{2}, M_{3}. The first test uses Burke H2, Glarborg 2018 and "
                 "GRI-Mech 3.0."])
    drawing.box("Step 2 core", MAIN_X, y["core"], MAIN_W, heights["core"], "step",
                "Step 2. Cut each model to the measurement core",
                ["Keep the species with only the elements of the measured mixtures (H, O) and the bath gases "
                 "(Ar, N2). Keep the reactions between these species.",
                 "Check: each core gives the delay of its full model within 0.5 %."])
    drawing.box("Step 3 thermo", MAIN_X, y["thermo"], MAIN_W, heights["thermo"], "step",
                "Step 3. Use the same enthalpies in every core",
                ["Each core species gets the ATcT Δ_{f}H(298.15 K). Thus a difference between models cannot "
                 "come from Δ_{f}H."])
    drawing.box("Step 4 parameters and allowed box", MAIN_X, y["box"], MAIN_W, heights["box"], "step",
                "Step 4. Define the parameters x and the allowed box",
                ["x: ln k at three anchor temperatures, the collider ratios and F_{cent}. Each model is one "
                 "point x_{m}.",
                 "Allowed range: the lowest published value ÷ 2 to the highest × 2. Where an evaluation exists "
                 "(Nagy 2015), the range is at least the evaluated uncertainty."])
    drawing.box("Steps 5 to 7 simulate", MAIN_X, y["simulate"], MAIN_W, heights["simulate"], "step",
                "Steps 5 to 7. Simulate, then find the active parameters",
                ["Cantera simulates each measurement at a point x. The sensitivities S = ∂ ln τ / ∂x at the "
                 "published point show which parameters can move a delay by more than 0.1 u. The other "
                 "parameters keep their published values."])
    drawing.box("Steps 8a and 8c group", MAIN_X, y["group"], MAIN_W, heights["group"], "step",
                "Steps 8a and 8c. Find the largest group that fits",
                ["A mixed-integer linear program has one flag for each measurement. Inside a trust region about "
                 "the published point, it finds the step that fits the most measurements. Direct simulation "
                 "checks each step.",
                 "Own group: one model. Shared group: all models at the same time."])
    drawing.box("Step 8b surrogates", MAIN_X, y["surrogate"], MAIN_W, heights["surrogate"], "step",
                "Step 8b. Surrogate models near the data",
                ["Sample the region near the data (hit-and-run). Fit one quadratic M_{e}(x) for each "
                 "measurement. Check: the held-back error is less than 0.1 u."])
    half = (MAIN_W - 0.2) / 2
    drawing.box("Step 9 verified range", MAIN_X, y["ranges"], half, heights["ranges"], "step",
                "Step 9. Verified range (inner)",
                ["The lowest and the highest value of each parameter where the group fits. Direct simulation "
                 "checks each end."])
    drawing.box("Step 10 proven range", MAIN_X + half + 0.2, y["ranges"], half, heights["ranges"], "step",
                "Step 10. Proven range (outer)",
                ["A convex relaxation (the B2BDC S-procedure) with the surrogate error added to each u. No value "
                 "outside the range fits."])
    drawing.box("Steps 11 and 12 result", MAIN_X, y["result"], MAIN_W, heights["result"], "result",
                "Steps 11 and 12. The range of each rate parameter",
                ["The overlap of the shared-group ranges of all models: from the highest low end to the lowest "
                 "high end. The report gives the verified and the proven ranges, the groups and each measurement "
                 "outside a group."])

    # The measurement column.
    measurements_height = 1.12
    drawing.box("Measurements", RIGHT_X, y["models"], RIGHT_W, measurements_height, "input",
                "Step 1. Measurements with uncertainty u",
                ["Ignition delays (IDT), laminar burning velocities (LBV) and species profiles (SP). The first "
                 "test uses 650 shock-tube ignition delays of H2/O2 mixtures."])
    fit_top = y["models"] + measurements_height + GAP
    fit_height = y["box"] + 0.55 - fit_top
    drawing.box("Fit condition", RIGHT_X, fit_top, RIGHT_W, fit_height, "step", "The fit condition",
                ["Measurement e fits at x when |ln τ_{e}(x) − ln τ_{e,meas}| ≤ ln(1 + 2σ_{e}) = u_{e}.",
                 "This is the two-sided form L_{e} ≤ M_{e}(x) ≤ U_{e} of B2BDC, with x in the allowed box."])
    left_out_top = y["group"] + 0.05
    drawing.box("Measurements outside the group", RIGHT_X, left_out_top, RIGHT_W, 1.6, "left_out",
                "Measurements outside the group",
                ["Each one is listed with its miss in u. The B2BDC consistency measures (SCM, VCM) show which "
                 "bounds conflict, and by how much.",
                 "The cause can be the data, the simulation or the chemistry. We do not change a measurement."])
    islands_top = y["surrogate"] + 0.5
    drawing.box("Step 10b islands", RIGHT_X, islands_top, RIGHT_W, 1.12, "step", "Step 10b. Search for islands",
                ["Search the rest of the allowed box for a separate set of points that fit. An island adds to the "
                 "range. No island is evidence, not proof."], dashed=True)

    # The side inputs of step 4 and the notes.
    drawing.box("Direct k measurements", LEFT_X, y["box"], LEFT_W, 0.52, "side", "Direct k measurements", [])
    drawing.box("Theory k calculations", LEFT_X, y["box"] + 0.66, LEFT_W, 0.52, "side", "Theory k calculations", [])
    drawing.label("Side input note", LEFT_X, y["box"] + 1.25, LEFT_W, 0.75,
                  "A rate network of these studies sets the allowed range (design, 2026-12-18). They are not fit "
                  "conditions.", colour="4A5866", size_half_points=14)
    drawing.box("Terms", LEFT_X, y["group"], LEFT_W, bottom["surrogate"] - y["group"], "note", "Terms",
                ["x: the rate parameters.", "τ: ignition delay.", "u: the measurement uncertainty.",
                 "Group: the largest set of measurements that fit together.",
                 "Verified: inside the true range. Proven: contains the true range."])
    drawing.box("Legend", LEFT_X, y["ranges"], LEFT_W, bottom["result"] - y["ranges"], "note", "Colours",
                ["Blue: input.", "Grey: step.", "Yellow: side data.", "Orange: left out.", "Green: result.",
                 "Dashed: evidence, not proof."])

    # The arrows of the mechanism column.
    order = ["models", "core", "thermo", "box", "simulate", "group", "surrogate"]
    for upper, lower in zip(order, order[1:]):
        drawing.arrow(f"Arrow {upper} to {lower}", [(centre, bottom[upper]), (centre, y[lower])])
    first_x = MAIN_X + half / 2
    second_x = MAIN_X + half + 0.2 + half / 2
    drawing.arrow("Arrow surrogate to verified", [(first_x, bottom["surrogate"]), (first_x, y["ranges"])])
    drawing.arrow("Arrow surrogate to proven", [(second_x, bottom["surrogate"]), (second_x, y["ranges"])])
    drawing.arrow("Arrow verified to result", [(first_x, bottom["ranges"]), (first_x, y["result"])])
    drawing.arrow("Arrow proven to result", [(second_x, bottom["ranges"]), (second_x, y["result"])])

    # The arrows between the columns.
    right_centre = RIGHT_X + RIGHT_W / 2
    core_middle = y["core"] + heights["core"] / 2
    drawing.arrow("Arrow measurements to core", [(RIGHT_X, core_middle), (MAIN_X + MAIN_W, core_middle)])
    drawing.arrow("Arrow measurements to fit condition",
                  [(right_centre, y["models"] + measurements_height), (right_centre, fit_top)])
    box_link = y["box"] + 0.3
    drawing.arrow("Arrow allowed box to fit condition", [(MAIN_X + MAIN_W, box_link), (RIGHT_X, box_link)])
    lane = bottom["simulate"] + GAP / 2
    drawing.arrow("Arrow fit condition to group",
                  [(right_centre, fit_top + fit_height), (right_centre, lane), (MAIN_X + MAIN_W - 0.4, lane),
                   (MAIN_X + MAIN_W - 0.4, y["group"])])
    group_link = left_out_top + 0.45
    drawing.arrow("Arrow group to left out", [(MAIN_X + MAIN_W, group_link), (RIGHT_X, group_link)],
                  colour=ROLES["left_out"][0])
    island_link = y["ranges"] + 0.3
    drawing.arrow("Arrow proven to islands", [(MAIN_X + MAIN_W, island_link), (RIGHT_X, island_link)],
                  dashed=True)
    result_link = y["result"] + 0.4
    drawing.arrow("Arrow islands to result",
                  [(right_centre, islands_top + 1.12), (right_centre, result_link), (MAIN_X + MAIN_W, result_link)],
                  dashed=True)
    for index, top in enumerate((y["box"] + 0.26, y["box"] + 0.92)):
        drawing.arrow(f"Arrow side input {index + 1}", [(LEFT_X + LEFT_W, top), (MAIN_X, top)],
                      colour=ROLES["side"][0])

    assert bottom["result"] <= 10.0, f"the diagram ends at {bottom['result']:.2f} in, below the page"
    return drawing


def document_xml(drawing):
    title = (f'<w:p><w:pPr><w:spacing w:before="0" w:after="40"/></w:pPr>'
             f'<w:r><w:rPr><w:rFonts w:ascii="Cambria" w:hAnsi="Cambria"/><w:b/><w:color w:val="{INK}"/>'
             f'<w:sz w:val="28"/></w:rPr><w:t xml:space="preserve">The range of each rate constant that the '
             f"measurements define</w:t></w:r></w:p>")
    subtitle = (f'<w:p><w:pPr><w:spacing w:before="0" w:after="0"/></w:pPr>{runs("The method of k_ranges. The step numbers are the steps of PLAN.md.", 17, colour="4A5866")}'
                f'{"".join(drawing.shapes)}</w:p>')
    section = ('<w:sectPr><w:pgSz w:w="12240" w:h="15840"/>'
               '<w:pgMar w:top="720" w:right="720" w:bottom="720" w:left="720" w:header="360" w:footer="360" '
               'w:gutter="0"/></w:sectPr>')
    return ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<w:document xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main" '
            'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships" '
            'xmlns:wp="http://schemas.openxmlformats.org/drawingml/2006/wordprocessingDrawing" '
            'xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main" '
            'xmlns:wps="http://schemas.microsoft.com/office/word/2010/wordprocessingShape" '
            'xmlns:mc="http://schemas.openxmlformats.org/markup-compatibility/2006">'
            f"<w:body>{title}{subtitle}{section}</w:body></w:document>")


STYLES = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
          '<w:styles xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main">'
          '<w:docDefaults><w:rPrDefault><w:rPr><w:rFonts w:ascii="Calibri" w:hAnsi="Calibri" w:cs="Calibri" '
          'w:eastAsia="Calibri"/><w:sz w:val="18"/><w:szCs w:val="18"/><w:lang w:val="en-US"/></w:rPr></w:rPrDefault>'
          '<w:pPrDefault><w:pPr><w:spacing w:after="0" w:line="240" w:lineRule="auto"/></w:pPr></w:pPrDefault>'
          '</w:docDefaults><w:style w:type="paragraph" w:default="1" w:styleId="Normal"><w:name w:val="Normal"/>'
          '</w:style></w:styles>')
CONTENT_TYPES = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                 '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
                 '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
                 '<Default Extension="xml" ContentType="application/xml"/>'
                 '<Override PartName="/word/document.xml" '
                 'ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.document.main+xml"/>'
                 '<Override PartName="/word/styles.xml" '
                 'ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.styles+xml"/>'
                 '</Types>')
PACKAGE_RELS = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
                '<Relationship Id="rId1" '
                'Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" '
                'Target="word/document.xml"/></Relationships>')
DOCUMENT_RELS = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                 '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
                 '<Relationship Id="rId1" '
                 'Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" '
                 'Target="styles.xml"/></Relationships>')


def main():
    drawing = build()
    with zipfile.ZipFile(OUTPUT, "w", zipfile.ZIP_DEFLATED) as package:
        package.writestr("[Content_Types].xml", CONTENT_TYPES)
        package.writestr("_rels/.rels", PACKAGE_RELS)
        package.writestr("word/document.xml", document_xml(drawing))
        package.writestr("word/_rels/document.xml.rels", DOCUMENT_RELS)
        package.writestr("word/styles.xml", STYLES)
    print(f"wrote {OUTPUT} with {len(drawing.shapes)} shapes")


if __name__ == "__main__":
    main()
