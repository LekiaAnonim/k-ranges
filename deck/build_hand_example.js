// The k_ranges workflow, step by step, on a small example. Plain black on white; colour only marks the measurements A, B and C.
// Every slide comes from hand_example/deck.json (hand_example_numbers.py): a question, the solution with every number,
// a table, and a figure. A figure slide is followed by a slide with the numbers that the figure draws.
// usage: PPTX_SKILL=<pptx skill dir> NODE_PATH=../../b2bdc/deck/node_modules node build_hand_example.js [OUT.pptx]
const imageSizeModule = require("image-size");
const imageSize = imageSizeModule.imageSize || imageSizeModule;
const fs = require("fs");
const path = require("path");
const pptxgen = require("pptxgenjs");
const { applyTheme } = require(process.env.PPTX_SKILL + "/scripts/apply_theme.js");

const HERE = __dirname;
const DECK = JSON.parse(fs.readFileSync(path.join(HERE, "hand_example", "deck.json")));
const FIG = (name) => path.join(HERE, "hand_example", name);
const OUT = process.argv[2] || path.join(HERE, "hand_example.pptx");

const COLOUR = { A: "D55E00", B: "0072B2", C: "009E73" };         // the same colours as the figures
const BLACK = "000000";
const MONO = "Courier New";
const THEME = {
  name: "Plain", headFontFace: "Arial", bodyFontFace: "Arial",
  colors: { dk1: "000000", lt1: "FFFFFF", dk2: "000000", lt2: "FFFFFF", accent1: COLOUR.A, accent2: COLOUR.B,
            accent3: COLOUR.C, accent4: "000000", accent5: "000000", accent6: "000000", hlink: COLOUR.B, folHlink: COLOUR.B },
};
const STEPS = ["1", "4", "5–6", "7", "8a", "8b", "9", "10", "11", "12"];
const W = 13.333;

const pres = new pptxgen();
pres.layout = "LAYOUT_WIDE";
pres.theme = { headFontFace: THEME.headFontFace, bodyFontFace: THEME.bodyFontFace };
pres.title = "The k_ranges workflow, step by step";
const C = pres.SchemeColor;
pres.defineSlideMaster({
  title: "CONTENT", background: { color: "FFFFFF" },
  objects: [
    { placeholder: { options: { name: "title", type: "title", x: 0.5, y: 0.25, w: 12.3, h: 0.75, fontSize: 28, bold: true,
                                color: C.text1, valign: "middle" }, text: "" } },
  ],
  slideNumber: { x: 12.45, y: 7.08, w: 0.6, h: 0.3, fontSize: 11, color: "000000" },
});

// the step map at the foot of each slide: the current step in black
function stepMap(slide, step) {
  const x0 = 0.5, w = 1.13, y = 7.05;
  STEPS.forEach((s, k) => {
    const here = s === step;
    slide.addText(`Step ${s}`, { isTextBox: true, x: x0 + k * (w + 0.06), y, w, h: 0.3, fontSize: 11, bold: here,
                                 align: "center", valign: "middle", margin: 0, color: here ? "FFFFFF" : BLACK,
                                 fill: { color: here ? BLACK : "FFFFFF" }, line: { color: BLACK, width: 1 },
                                 objectName: `step map ${s}` });
  });
}

// the text size: 15 pt (equations 13 pt) at scale 1; a smaller scale when the lines do not fit their box
function runs(lines, scale = 1) {
  return lines.map((l, k) => {
    const last = k === lines.length - 1;
    const colour = l.colour ? COLOUR[l.colour] : BLACK;
    if (l.kind === "eq") return { text: l.text, options: { fontFace: MONO, fontSize: 13 * scale, bold: true, color: colour, breakLine: !last } };
    if (l.kind === "head") return { text: l.text, options: { bold: true, fontSize: 15 * scale, color: BLACK, breakLine: !last } };
    return { text: l.text, options: { fontSize: 15 * scale, color: colour, breakLine: !last } };
  });
}

// a rough height of the lines (inches) in a text box of width w, to place a table below them
function linesHeight(lines, w, scale = 1) {
  return lines.reduce((h, l) => {
    const perInch = (l.kind === "eq" ? 9.5 : 8.5) / scale;     // characters per inch at 13 pt mono / 15 pt Arial
    const line = (l.kind === "eq" ? 0.26 : 0.29) * scale;       // inches per line, with the space after a paragraph
    return h + line * Math.max(1, Math.ceil(l.text.length / (perInch * w)));
  }, 0) + 0.1;
}

// the largest scale (down to 0.7, 10.5 pt) at which the lines fit a box of width w and height h
function fitScale(lines, w, h) {
  for (const scale of [1, 0.93, 0.87, 0.8, 0.75, 0.7]) if (linesHeight(lines, w, scale) <= h) return scale;
  return 0.7;
}

// a rough height of a table (inches): each row as tall as its longest cell after wrapping
function tableHeight(table, w, fontSize) {
  const perInch = 130 / fontSize, columns = table.header.length;
  const rowHeight = (row) => Math.max(...row.map((c) => Math.ceil(String(c).length / (perInch * w / columns))))
    * fontSize / 60 + 0.12;
  return [table.header, ...table.rows].reduce((h, row) => h + rowHeight(row), 0);
}

function addTable(slide, table, x, y, w, fontSize) {
  const header = table.header.map((t) => ({ text: t, options: { bold: true } }));
  const body = table.rows.map((row, k) => row.map((cell, j) => {
    const colour = table.colours && j === 0 ? COLOUR[table.colours[k]] : BLACK;
    return { text: String(cell), options: { color: colour, bold: !!(table.colours && j === 0) } };
  }));
  slide.addTable([header, ...body], { x, y, w, fontSize, color: BLACK, border: { type: "solid", pt: 1, color: BLACK },
                                      margin: 0.05, valign: "middle", autoPage: false });
}

// place a figure inside the box (x, y, w, h) with its own width-to-height ratio, so it is never stretched;
// centred across the box when centre is true
function placeImage(slide, figure, x, y, w, h, altText, centre) {
  const size = imageSize(FIG(figure));
  const scale = Math.min(w / size.width, h / size.height);
  const fw = size.width * scale, fh = size.height * scale;
  slide.addImage({ path: FIG(figure), x: centre ? x + (w - fw) / 2 : x, y, w: fw, h: fh, altText });
}

function base(s, title) {
  const slide = pres.addSlide({ masterName: "CONTENT" });
  slide.addText(title, { placeholder: "title" });
  stepMap(slide, s.step);
  return slide;
}

function question(slide, text) {
  slide.addText(text, { isTextBox: true, x: 0.5, y: 1.0, w: 12.3, h: 0.4, fontSize: 17, italic: true, color: BLACK,
                        margin: 0, valign: "middle", objectName: "question" });
}

for (const s of DECK.slides) {
  const slide = base(s, s.title);
  question(slide, s.question);
  if (s.figure && s.full) {
    // a figure that needs the whole slide; its text follows on the next slide
    placeImage(slide, s.figure, 0.5, 1.5, 12.3, 5.4, s.title, true);
  } else if (s.figure) {
    placeImage(slide, s.figure, 0.4, 1.5, 6.0, 4.8, s.title, false);
    if (s.lines.length) slide.addText(runs(s.lines, fitScale(s.lines, 6.2, 5.4)), { isTextBox: true, x: 6.7, y: 1.5, w: 6.2, h: 5.4, valign: "top",
                                                      margin: 0, paraSpaceAfter: 4, objectName: "solution" });
  } else {
    const room = s.table ? 3.2 : 5.4;
    const scale = fitScale(s.lines, 12.3, room);
    const h = linesHeight(s.lines, 12.3, scale);
    if (s.lines.length) slide.addText(runs(s.lines, scale), { isTextBox: true, x: 0.5, y: 1.5, w: 12.3, h, valign: "top",
                                                      margin: 0, paraSpaceAfter: 4, objectName: "solution" });
    if (s.table) {
      // the table starts below the text; its font gets smaller until it fits above the step map
      const y = 1.6 + h;
      const size = [13, 11, 10, 9, 8].find((f) => y + tableHeight(s.table, 12.3, f) <= 6.95) || 8;
      addTable(slide, s.table, 0.5, y, 12.3, size);
    }
  }
  slide.addNotes(s.notes || "Built from deck/hand_example/deck.json (deck/hand_example_numbers.py).");

  // after a full-slide figure: what it shows (the text) and the numbers that it draws
  if (s.figure && s.full) {
    const more = base(s, s.title + ": what it shows");
    question(more, s.question);
    const room = s.drawn ? 3.4 : 5.4;
    const scale = fitScale(s.lines, 12.3, room);
    const h = linesHeight(s.lines, 12.3, scale);
    more.addText(runs(s.lines, scale), { isTextBox: true, x: 0.5, y: 1.5, w: 12.3, h, valign: "top", margin: 0,
                                         paraSpaceAfter: 4, objectName: "solution" });
    if (s.drawn) {
      // a long table goes in two halves side by side, so that it ends above the step map
      const y = 1.6 + h;
      const half = Math.ceil(s.drawn.rows.length / 2);
      const parts = s.drawn.rows.length > 8
        ? [{ header: s.drawn.header, rows: s.drawn.rows.slice(0, half) }, { header: s.drawn.header, rows: s.drawn.rows.slice(half) }]
        : [s.drawn];
      const w = parts.length === 1 ? 12.3 : 6.05;
      const size = [13, 11, 10, 9, 8].find((f) => y + tableHeight(parts[0], w, f) <= 6.8) || 8;
      parts.forEach((part, k) => addTable(more, part, 0.5 + k * 6.25, y, w, size));
    }
    more.addNotes(s.notes || "Built from deck/hand_example/deck.json (deck/hand_example_numbers.py).");
  } else if (s.figure) {
  // after a figure: the numbers that it draws, and the table of the slide
    const more = base(s, s.title + ": the numbers");
    question(more, "What does the figure draw, and what are the results in numbers?");
    placeImage(more, s.figure, 0.4, 1.5, 3.5, 2.8, s.title, false);
    if (s.drawn) addTable(more, s.drawn, 4.2, 1.5, 8.7, 11);
    const below = Math.max(4.5, 1.5 + (s.drawn ? tableHeight(s.drawn, 8.7, 11) : 0) + 0.2);
    if (s.table) addTable(more, s.table, 0.4, below, 12.5, 11);
    more.addNotes("Every number in these tables comes from deck/hand_example/deck.json.");
  }
}

(async () => {
  await pres.writeFile({ fileName: OUT });
  await applyTheme(OUT, THEME);
  console.log(`wrote ${OUT}`);
})();
