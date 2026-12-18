// Where the minimal code of k_ranges can give a wrong range: its nine limitations, as a Prosper Storyboard.
// Order: why (slide 1), what (slides 2-3), what it shows (slides 4-12, one limitation each), what it means (slide 13).
// Picture world: the map of two rate parameters. A point of the map is one setting of the two rate dials; the area F
// is where every measurement of the group fits. Each step of the minimal code draws something on this map.
// Every number comes from limitation_numbers.json (limitation_figures.py), and every figure is a PNG of that script.
// usage (from k_ranges): NODE_PATH=../b2bdc/deck/node_modules node minimal/figures/build_limitations_deck.js [OUT.pptx]
const fs = require("fs");
const path = require("path");
const pptxgen = require("pptxgenjs");
const { applyTheme } = require("/Users/lekiaprosper/.claude/skills/synced/02812373-138d-4a58-874b-33e46fa50871_41ee01bd-6032-47fd-8129-13b21ac8d26b/pptx/scripts/apply_theme.js");

const HERE = __dirname;
const DATA = JSON.parse(fs.readFileSync(path.join(HERE, "limitation_numbers.json"), "utf8"));
const N = DATA.numbers, CAPTION = DATA.captions;
const OUT = process.argv[2] || path.join(HERE, "minimal_limitations.pptx");
const THEME = {
  name: "Minimal limitations", headFontFace: "Cambria", bodyFontFace: "Calibri",
  colors: { dk1: "1F2933", lt1: "FFFFFF", dk2: "4A5866", lt2: "EEF2F4",
            accent1: "C2410C", accent2: "1F7A4D", accent3: "B7791F", accent4: "7B8794", accent5: "2F6F8F", accent6: "9AA5B1",
            hlink: "2F6F8F", folHlink: "7B8794" },
};
// the colours of the figures (prosper_style ROLE), for the native drawings that repeat them
const FIG = { F: "56B4E9", F_edge: "0072B2", minimal: "D55E00", reference: "000000", region: "B4508C", surrogate: "E69F00" };
const pres = new pptxgen();
pres.layout = "LAYOUT_WIDE";
pres.theme = { headFontFace: THEME.headFontFace, bodyFontFace: THEME.bodyFontFace };
pres.title = "Where the minimal code can give a wrong range";
pres.author = "Lekia Prosper";
const C = pres.SchemeColor;
const L = 0.6, R = 12.73, W = R - L;
pres.defineSlideMaster({
  title: "SCENE", background: { color: C.background1 },
  objects: [{ placeholder: { options: { name: "title", type: "title", x: L, y: 0.42, w: W, h: 0.66, fontSize: 28, bold: true,
    color: C.text1, align: "left", valign: "middle", margin: 0 }, text: "" } }],
  slideNumber: { x: 12.23, y: 7.08, w: 0.5, h: 0.3, fontSize: 10, color: C.text2, align: "right" },
});

// ---------------------------------------------------------------- drawing kit
let uid = 0;
const nm = (s) => `${s} ${++uid}`;
const T = (s, text, o) => s.addText(text, { margin: 0, isTextBox: true, objectName: nm(o.objectName || "Text"), ...o });
const subtitle = (s, t) => T(s, t, { x: L, y: 1.1, w: W, h: 0.5, fontSize: 15, color: C.text2, valign: "top", objectName: "Subtitle" });
const label = (s, t, x, y, w = 6, color = C.text2) => T(s, t, { x, y, w, h: 0.26, fontSize: 10.5, bold: true, color, charSpacing: 1, objectName: "Label" });
const STEPS = ["8.1 GROUP", "8.2 WALK", "9 VERIFIED", "10 PROVEN"];
function storyMap(s, active) {
  // the four steps of the chain; the step of this slide is dark
  let x = R;
  for (let i = STEPS.length - 1; i >= 0; i--) {
    const w = 0.2 + 0.075 * STEPS[i].length;
    x -= w;
    const on = active.includes(i);
    s.addText(STEPS[i], { shape: pres.shapes.ROUNDED_RECTANGLE, rectRadius: 0.1, x, y: 0.12, w, h: 0.24, fontSize: 8.5, bold: true,
      charSpacing: 0.5, align: "center", valign: "middle", margin: 0, color: on ? C.background1 : C.accent6,
      fill: { color: on ? C.text1 : C.background1 }, line: { color: on ? C.text1 : C.accent6, width: 0.75 }, isTextBox: true,
      objectName: nm("Story map step") });
    x -= 0.06;
  }
}
function panel(s, x, y, w, h, fill = C.background2) {
  s.addShape(pres.shapes.ROUNDED_RECTANGLE, { x, y, w, h, rectRadius: 0.08, fill: { color: fill }, line: { color: fill, width: 1 }, objectName: nm("Panel") });
}
function pill(s, x, y, w, text, color, o = {}) {
  s.addText(text, { shape: pres.shapes.ROUNDED_RECTANGLE, rectRadius: 0.17, x, y, w, h: o.h || 0.34, fontSize: o.fs || 12, bold: true,
    align: "center", valign: "middle", margin: [0, 6, 0, 6], color: C.background1, fill: { color }, line: { color, width: 0 },
    isTextBox: true, objectName: nm("Verdict") });
}
function numbered(s, items, x, y, w, o = {}) {
  // numbered actions, one under the other
  const gap = o.gap || 0.78;
  items.forEach((t, i) => {
    const yy = y + i * gap;
    s.addText(String(i + 1), { shape: pres.shapes.OVAL, x, y: yy, w: 0.34, h: 0.34, fontSize: 13, bold: true, color: C.background1,
      fill: { color: C.text1 }, line: { color: C.text1, width: 0 }, align: "center", valign: "middle", margin: 0, isTextBox: true,
      objectName: nm("Step number") });
    T(s, t, { x: x + 0.46, y: yy - 0.06, w: w - 0.46, h: gap - 0.06, fontSize: 13.5, color: C.text1, valign: "top", objectName: "Step" });
  });
}
function line(s, x1, y1, x2, y2, o = {}) {
  s.addShape(pres.shapes.LINE, { x: Math.min(x1, x2), y: Math.min(y1, y2), w: Math.abs(x2 - x1) || 0.0001, h: Math.abs(y2 - y1) || 0.0001,
    flipH: x2 < x1, flipV: y2 < y1,
    line: { color: o.color || C.accent4, width: o.width || 1.75, dashType: o.dash || "solid", endArrowType: o.arrow ? "triangle" : undefined },
    objectName: nm(o.name || "Line") });
}
function rect(s, x, y, w, h, o = {}) {
  s.addShape(pres.shapes.RECTANGLE, { x, y, w, h, fill: o.fill ? { color: o.fill, transparency: o.tr || 0 } : { type: "none" },
    line: { color: o.line || C.text1, width: o.lw || 1.5, dashType: o.dash || "solid" }, objectName: nm(o.name || "Box") });
}
function dot(s, x, y, r, color, name = "Point", o = {}) {
  s.addShape(o.square ? pres.shapes.RECTANGLE : pres.shapes.OVAL, { x: x - r, y: y - r, w: 2 * r, h: 2 * r, fill: { color },
    line: { color: o.edge || color, width: o.lw || 0 }, objectName: nm(name) });
}
function blob(s, x, y, w, h, o = {}) {
  s.addShape(pres.shapes.OVAL, { x, y, w, h, rotate: o.rotate || 0, fill: o.fill ? { color: o.fill, transparency: o.tr || 0 } : { type: "none" },
    line: { color: o.line || FIG.F_edge, width: o.lw || 2, dashType: o.dash || "solid" }, objectName: nm(o.name || "Area F") });
}
function dial(s, cx, cy, r, color, angle, name) {
  s.addShape(pres.shapes.OVAL, { x: cx - r, y: cy - r, w: 2 * r, h: 2 * r, fill: { color: C.background1 }, line: { color, width: 2 }, objectName: nm(name) });
  const a = angle * Math.PI / 180;
  line(s, cx, cy, cx + 0.75 * r * Math.sin(a), cy - 0.75 * r * Math.cos(a), { color, width: 2.25, name: "Dial needle" });
}
function pngSize(file) {
  const b = fs.readFileSync(file);
  return { w: b.readUInt32BE(16), h: b.readUInt32BE(20) };
}
function figure(s, stem, x, y, wMax, hMax) {
  const file = path.join(HERE, `${stem}.png`);
  const { w, h } = pngSize(file);
  const scale = Math.min(wMax / w, hMax / h);
  const ww = w * scale, hh = h * scale;
  s.addImage({ path: file, x: x + (wMax - ww) / 2, y: y + (hMax - hh) / 2, w: ww, h: hh, objectName: nm(`Figure ${stem}`),
    altText: CAPTION[stem] });
}
const f3 = (v) => v.toFixed(3), f4 = (v) => v.toFixed(4), f2 = (v) => v.toFixed(2);
const k = (v) => v.toLocaleString("en-US");
const STATUS = { open: ["OPEN", C.accent1], fixed: ["FIXED 2026-12-04", C.accent2], none: ["NO EVIDENCE YET", C.accent3] };

// one limitation: the question, the figure on the left, the numbered actions and the full-code addition on the right
function limitationSlide({ n, steps, question, sub, stem, status, actions, fullCode, place }) {
  const s = pres.addSlide({ masterName: "SCENE", sectionTitle: "What it shows" });
  storyMap(s, steps);
  s.addText(`${n}. ${question}`, { placeholder: "title" });
  subtitle(s, sub);
  figure(s, stem, L, 1.72, 7.35, 4.95);
  const px = 8.15, pw = R - px;
  panel(s, px, 1.72, pw, 4.95);
  const [text, colour] = STATUS[status];
  pill(s, px + 0.2, 1.88, 2.3, text, colour);
  label(s, "WHAT HAPPENS", px + 0.2, 2.38);
  numbered(s, actions, px + 0.2, 2.72, pw - 0.4, { gap: actions.length > 3 ? 0.66 : 0.78 });
  const yb = 2.72 + actions.length * (actions.length > 3 ? 0.66 : 0.78) + 0.05;
  label(s, status === "fixed" ? "THE FIX" : "WHAT THE FULL CODE DOES", px + 0.2, yb, pw - 0.4, C.accent2);
  T(s, fullCode, { x: px + 0.2, y: yb + 0.3, w: pw - 0.4, h: 6.55 - yb - 0.3 - 0.35, fontSize: 12, color: C.text1, valign: "top", objectName: "Full code" });
  T(s, place, { x: px + 0.2, y: 6.3, w: pw - 0.4, h: 0.3, fontSize: 10, color: C.text2, valign: "top", fontFace: "Courier New", objectName: "Place in the code" });
  T(s, "Figure: minimal/figures/" + stem + ".pdf. The caption with every number is in the speaker notes.",
    { x: L, y: 6.8, w: 9, h: 0.25, fontSize: 10, color: C.text2, objectName: "Source" });
  s.addNotes(CAPTION[stem]);
  return s;
}

// ================================================================ 1: why
pres.addSection({ title: "Why" });
{
  const s = pres.addSlide({ masterName: "SCENE", sectionTitle: "Why" });
  storyMap(s, []);
  s.addText("Where can the minimal code give a wrong range?", { placeholder: "title" });
  subtitle(s, "The minimal code finds, for each mechanism, the range of each rate parameter where the measurements fit. A range that is too narrow or too wide gives a false statement about a rate constant.");
  // left: two dials set one point on the map
  panel(s, L, 1.95, 5.6, 4.65);
  label(s, "TWO RATE DIALS SET ONE POINT", L + 0.2, 2.05);
  dial(s, 1.45, 3.05, 0.42, FIG.F_edge, -40, "Dial ln k0(Ar)");
  dial(s, 1.45, 4.62, 0.42, FIG.F_edge, 30, "Dial ln k");
  T(s, "ln k₀(Ar)\nH + O₂ + M", { x: 0.85, y: 3.55, w: 1.2, h: 0.5, fontSize: 11, bold: true, color: C.text1, align: "center", objectName: "Dial label" });
  T(s, "ln k\nH + O₂ → O + OH", { x: 0.8, y: 5.12, w: 1.3, h: 0.5, fontSize: 11, bold: true, color: C.text1, align: "center", objectName: "Dial label" });
  const mx = 2.55, my = 2.5, mw = 3.4, mh = 3.6;
  rect(s, mx, my, mw, mh, { line: C.text1, lw: 2, name: "Allowed box" });
  blob(s, mx + 0.6, my + 0.9, 2.0, 1.5, { fill: FIG.F, tr: 30, rotate: -25 });
  dot(s, mx + 1.6, my + 1.65, 0.08, FIG.minimal, "Point of the dials", { edge: "FFFFFF", lw: 1 });
  line(s, 1.87, 3.05, mx + 1.5, my + 1.6, { color: C.accent4, width: 1.25, dash: "dash", name: "Dial to point" });
  T(s, "F: every measurement of the group fits", { x: mx + 0.15, y: my + 2.6, w: mw - 0.3, h: 0.45, fontSize: 11.5, bold: true, color: FIG.F_edge, objectName: "F label" });
  T(s, "allowed box", { x: mx + 0.1, y: my + mh - 0.35, w: 1.4, h: 0.25, fontSize: 10.5, color: C.text2, objectName: "Box label" });
  T(s, "A measurement fits when |ln τ_sim − ln τ_meas| ≤ u, its 2σ uncertainty.", { x: L + 0.2, y: 6.15, w: 5.2, h: 0.4, fontSize: 11.5, color: C.text1, objectName: "Fit rule" });
  // right: the chain of the four steps
  const cx = 6.5;
  panel(s, cx, 1.95, R - cx, 4.65);
  label(s, "THE CHAIN OF THE MINIMAL CODE", cx + 0.2, 2.05);
  const jobs = [
    ["8.1 group", "Find the largest set of measurements that fit together, and a point where they fit."],
    ["8.2 walk", "From that point, walk to the lowest and the highest value of each parameter in F."],
    ["9 verified", "The verified range: from the corners that the walk found, each a point of F."],
    ["10 proven", "The proven range: a bound that no point of F can pass, from quadratic surrogates."],
  ];
  jobs.forEach(([name, job], i) => {
    const y = 2.45 + i * 0.98;
    s.addText(name, { shape: pres.shapes.ROUNDED_RECTANGLE, rectRadius: 0.1, x: cx + 0.25, y, w: 1.55, h: 0.5, fontSize: 13, bold: true,
      color: C.background1, fill: { color: C.text1 }, line: { color: C.text1, width: 0 }, align: "center", valign: "middle", margin: 0,
      isTextBox: true, objectName: nm("Step box") });
    T(s, job, { x: cx + 1.95, y: y - 0.04, w: R - cx - 2.15, h: 0.62, fontSize: 13, color: C.text1, valign: "middle", objectName: "Step job" });
    if (i < jobs.length - 1) line(s, cx + 1.02, y + 0.52, cx + 1.02, y + 0.94, { color: C.accent4, width: 2, arrow: true, name: "Chain arrow" });
  });
  T(s, "A wrong result in one step makes every later step wrong.", { x: cx + 0.25, y: 6.15, w: R - cx - 0.45, h: 0.35, fontSize: 13, bold: true, color: C.accent1, objectName: "Chain message" });
  s.addNotes("The minimal code is minimal/ in k_ranges. Steps 8 to 10 are in largest_group.py, walk_to_corners.py, main.write_verified_ranges and proven_range.py. The README section 'Limitations, their evidence and the additions of the full code' gives the text of each limitation.");
}

// ================================================================ 2: what: the hand-worked example
pres.addSection({ title: "What" });
{
  const s = pres.addSlide({ masterName: "SCENE", sectionTitle: "What" });
  storyMap(s, [0, 1, 2, 3]);
  s.addText("How can we see the true answer?", { placeholder: "title" });
  subtitle(s, "With only two parameters and three measurements (A, B and C), direct simulation on a 61 × 61 map shows F. Then each step of the minimal code can be drawn on the map and compared with F.");
  panel(s, L, 1.95, 6.3, 4.7);
  label(s, "ONE MAP, ALL STEPS", L + 0.2, 2.05);
  const mx = 1.0, my = 2.45, mw = 5.5, mh = 3.95;
  rect(s, mx, my, mw, mh, { line: C.text1, lw: 2, name: "Allowed box" });
  blob(s, mx + 1.0, my + 0.95, 3.3, 2.0, { fill: FIG.F, tr: 30, rotate: -20 });
  rect(s, mx + 0.95, my + 0.62, 3.45, 2.65, { line: FIG.region, lw: 2.25, dash: "dash", name: "Region of step 10" });
  rect(s, mx + 1.3, my + 0.95, 2.75, 2.0, { line: FIG.minimal, lw: 2.25, name: "Verified ranges" });
  dot(s, mx + 0.55, my + 0.5, 0.09, FIG.reference, "Published point", { square: true });
  dot(s, mx + 2.6, my + 1.95, 0.09, FIG.minimal, "Start point", { edge: "FFFFFF", lw: 1 });
  line(s, mx + 0.62, my + 0.57, mx + 2.52, my + 1.88, { color: FIG.minimal, width: 2, arrow: true, name: "Group search" });
  [[mx + 1.3, my + 1.75], [mx + 4.05, my + 2.1], [mx + 2.3, my + 0.95], [mx + 2.9, my + 2.95]].forEach(([x, y]) =>
    dot(s, x, y, 0.07, FIG.minimal, "Corner"));
  const lab = (t, x, y, c, w = 2.2) => T(s, t, { x, y, w, h: 0.25, fontSize: 11, bold: true, color: c, objectName: "Map label" });
  lab("published point", mx + 0.1, my + 0.12, FIG.reference);
  lab("8.1: start point", mx + 2.72, my + 1.72, FIG.minimal);
  lab("8.2 and 9: corners, verified box", mx + 1.3, my + 3.0, FIG.minimal, 3.4);
  lab("10: region", mx + 3.3, my + 0.33, FIG.region);
  lab("F", mx + 1.55, my + 1.3, FIG.F_edge, 0.4);
  // right: new words
  const nx = 7.15;
  const words = [
    ["group", "the measurements that fit together at one point"],
    ["F", "the area of the map where every measurement of the group fits (direct simulation)"],
    ["verified range", "the lowest and highest value of a parameter at points of F that the walk found"],
    ["proven range", "a bound from step 10: as in B2BDC, quadratics stand in for the simulations, and a point counts as fitting when |quadratic| ≤ u + ε"],
    ["region", "the box where step 10 works: centred on the verified ranges, 1.5 times as wide, cut at the allowed limits"],
  ];
  words.forEach(([word, meaning], i) => {
    const y = 1.95 + i * 0.95;
    panel(s, nx, y, R - nx, 0.82, C.background2);
    T(s, "NEW WORD", { x: nx + 0.18, y: y + 0.08, w: 1.4, h: 0.2, fontSize: 9, bold: true, color: C.accent3, charSpacing: 1, objectName: "New word tag" });
    T(s, word, { x: nx + 0.18, y: y + 0.3, w: 1.6, h: 0.4, fontSize: 14, bold: true, color: C.text1, objectName: "Word" });
    T(s, meaning, { x: nx + 1.85, y: y + 0.06, w: R - nx - 2.0, h: 0.72, fontSize: 12, color: C.text1, valign: "middle", objectName: "Meaning" });
  });
  s.addNotes("A schematic of the map, with no data. The figures on the next slides use the real map of the hand-worked example: ln k0(Ar) of H + O2 + M and ln k of H + O2 <=> O + OH at 1000 K, measurements A (Naumann 2011), B (Skinner 1965) and C (Fujimoto 1967). The map is results1/minimal_test/limitation_figures/fine_map_*.npz, from minimal/figures/limitation_data.py.");
}

// ================================================================ 3: what: the nine limitations
{
  const s = pres.addSlide({ masterName: "SCENE", sectionTitle: "What" });
  storyMap(s, [0, 1, 2, 3]);
  s.addText("Nine places where a step can go wrong", { placeholder: "title" });
  subtitle(s, "The next slides show each limitation with the result files of a real run. One is fixed; one has no evidence yet.");
  const rows = [
    ["1", "8.1", "The search stops at a group that is too small.", "open"],
    ["2", "8.1", "Some measurements of the group are on the edge of their uncertainty.", "open"],
    ["3", "8.2", "The walk stops short of the corners.", "fixed"],
    ["4", "8.2", "The walk is expensive: its cost grows as n².", "open"],
    ["5", "9", "Nothing tests how far F goes past a verified end.", "open"],
    ["6", "10", "One quadratic is not accurate over the whole region.", "open"],
    ["7", "10", "A proven bound can be false.", "open"],
    ["8", "10", "The region is too small, thus a face fails.", "open"],
    ["9", "10", "A separate part of F is not excluded.", "none"],
  ];
  rows.forEach(([n, step, text, status], i) => {
    const y = 1.85 + i * 0.55;
    panel(s, L, y, W, 0.47, i % 2 ? C.background1 : C.background2);
    T(s, n, { x: L + 0.15, y: y + 0.08, w: 0.4, h: 0.32, fontSize: 15, bold: true, color: C.text1, objectName: "Number" });
    T(s, `step ${step}`, { x: L + 0.6, y: y + 0.1, w: 1.0, h: 0.28, fontSize: 12, color: C.text2, objectName: "Step" });
    T(s, text, { x: L + 1.65, y: y + 0.08, w: 7.6, h: 0.32, fontSize: 14, color: C.text1, objectName: "Limitation" });
    const [label_, colour] = STATUS[status];
    pill(s, R - 2.5, y + 0.07, 2.35, label_, colour, { h: 0.32, fs: 11 });
  });
}

// ================================================================ 4-12: the limitations
pres.addSection({ title: "What it shows" });
const g = N["group Burke H2"], gg = N["group GRI-Mech 3.0"];
limitationSlide({ n: 1, steps: [0], stem: "limitation_1_group", status: "open",
  question: "Why does the search stop at a group that is too small?",
  sub: `The largest group on the map is ${g.best} for Burke H2 and ${gg.best} for GRI-Mech 3.0. The search finds ${g.found} and ${gg.found}.`,
  actions: [
    "The search starts at the published point and asks a linear model for a step that fits more measurements.",
    `For Burke H2 the model predicted ${g.predicted} measurements. Direct simulation at the step gave ${g.direct}.`,
    "The search keeps a step only when more measurements fit. It halves the step until it stops.",
  ],
  fullCode: "The total excess: the program also brings the other measurements closer to their uncertainty, and the search keeps a step with the same count and a smaller total excess.",
  place: "largest_group.py: largest_group_step, search" });

const e = N.edge;
limitationSlide({ n: 2, steps: [0], stem: "limitation_2_edge", status: "open",
  question: "Why does the walk start on the edge?",
  sub: `GRI-Mech 3.0, laptop test: at the start point, ${e.on_edge} of the ${e.group} measurements of the group are above ${e.limit} u.`,
  actions: [
    "The search ends where its last program put measurements exactly on the edge of their uncertainty.",
    "The walk starts there. A small outward move of one of these measurements breaks the fit.",
    "Direct simulation then rejects the step of the walk.",
  ],
  fullCode: "The full code moves the start to the point of largest margin: one linear program finds the point where the measurement closest to its edge is as far inside as possible (start_point.middle_of_group). In the minimal walk this move did not make the widths better.",
  place: "main.find_largest_group, after search" });

const wk = N.walk, cv = N.curvature;
const ie = "AB".indexOf(cv.edge_measurement), io = "AB".indexOf(cv.other);
limitationSlide({ n: 3, steps: [1], stem: "limitation_3_curvature", status: "fixed",
  question: "Why did the walk stop short of the corners?",
  sub: `GRI-Mech 3.0, hand-worked example: one step of the walk without additions (stage 0), from the point where it stopped.`,
  actions: [
    `There, ${cv.edge_measurement} is on its edge. The linear program moves along that edge: ${f3(cv.end.forward[ie])} at the end of the step.`,
    `Direct simulation is almost straight, but it rises: ${cv.edge_measurement} is outside after ${f2(cv.last_fitting_fraction)} of the step (${f3(cv.end.direct[ie])} at the end). The walk rejects the step.`,
    `The forward-difference slope is wrong: its error is about the curvature of ln τ × h/2 (h = ${cv.step_ln}). Central slopes give ${f3(cv.end.central[ie])}.`,
  ],
  fullCode: "The walk of the full code uses central differences, a curvature margin and bisection. The next slide shows what each one changed in the minimal walk.",
  place: "problem.slopes (forward), problem.central_slopes" });

limitationSlide({ n: 3, steps: [1, 2], stem: "limitation_3_walk", status: "fixed",
  question: "What did each addition to the walk change?",
  sub: `Stage 0: no addition; 1: + curvature margin; 2: + bisection; 3: + central differences (installed). Laptop test: median width ${f3(wk.medians[0])} → ${f3(wk.medians[3])} of the full walk.`,
  actions: [
    "Stage 1 aims inside each edge by the error of the last step (curvature × radius²). Alone, it moved few walks.",
    "Stage 2 keeps the part of a rejected step that fits. Stage 3 makes the slopes right, thus fewer steps fail.",
    `On the hand-worked map, the stage 0 corners fall short by ${f3(wk.shortfall_before)}; the stage 3 corners by ${f4(wk.shortfall_after)}.`,
  ],
  fullCode: "All three additions are in the minimal walk (2026-12-04). A fourth, the move to the point of largest margin, did not make the widths better and is not in it.",
  place: "walk_to_corners.py: corner_step, last_fitting_point, walk" });

// ---------------------------------------------------------------- after a rejected step: radius halving and bisection
const cm = N.cost_model;
{
  const s = pres.addSlide({ masterName: "SCENE", sectionTitle: "What it shows" });
  storyMap(s, [1]);
  s.addText("3. What happens after a rejected step?", { placeholder: "title" });
  subtitle(s, "Two different actions. Halving the radius makes the next step shorter. Bisection keeps the part of the rejected step that fits. Stage 3 does both.");
  const pw = (W - 0.3) / 2, py = 1.75, ph = 4.3;
  // left: halving the trust radius
  panel(s, L, py, pw, ph);
  label(s, "HALVING THE TRUST RADIUS · STAGE 0 AND LATER", L + 0.2, py + 0.12, pw - 0.4);
  const cx = L + 1.75, cy = py + 2.0;
  [[2.4, "solid", `radius ${cm.first_radius}`], [1.2, "dash", `${cm.first_radius / 2}`], [0.6, "dash", `${cm.first_radius / 4}`]].forEach(([size, dash, text], i) => {
    rect(s, cx - size / 2, cy - size / 2, size, size, { line: FIG.region, lw: i ? 1.5 : 2.25, dash, name: "Trust square" });
    T(s, text, { x: cx - size / 2, y: cy - size / 2 - 0.24, w: 1.3, h: 0.22, fontSize: 10.5, bold: true, color: FIG.region, objectName: "Square label" });
  });
  dot(s, cx, cy, 0.09, FIG.minimal, "Point p", { edge: "000000", lw: 1 });
  T(s, "p (fits)", { x: cx - 0.4, y: cy + 0.32, w: 0.8, h: 0.22, fontSize: 11, bold: true, color: FIG.minimal, align: "center", objectName: "p label" });
  line(s, cx, cy, cx + 1.15, cy - 1.15, { color: FIG.minimal, width: 2, name: "Rejected step" });
  T(s, "✕", { x: cx + 0.95, y: cy - 1.37, w: 0.4, h: 0.4, fontSize: 20, bold: true, color: FIG.minimal, align: "center", objectName: "Rejected end" });
  T(s, "rejected step", { x: cx + 0.68, y: cy - 0.5, w: 1.1, h: 0.22, fontSize: 10.5, bold: true, color: FIG.minimal, objectName: "Step label" });
  const tx = L + 3.55, tw = pw - 3.75;
  T(s, [
    { text: "The walk stays at p.", options: { breakLine: true } },
    { text: "The next linear program may move each parameter only half as far.", options: { breakLine: true } },
    { text: "Cost: no simulation.", options: { bold: true, breakLine: true } },
    { text: `Stage 0 had only this. After ${cm.bisection_simulations} rejections the radius is below ${cm.end_tolerance}, and the walk stops where it is.`, options: {} },
  ], { x: tx, y: py + 0.6, w: tw, h: 3.3, fontSize: 13, color: C.text1, valign: "top", paraSpaceAfter: 8, objectName: "Radius text" });
  // right: bisection
  const rx = L + pw + 0.3;
  panel(s, rx, py, pw, ph);
  label(s, "BISECTION · STAGE 2 AND LATER", rx + 0.2, py + 0.12, pw - 0.4);
  const x0 = rx + 0.45, x1 = rx + pw - 0.55, ly = py + 1.25;
  const X = (f) => x0 + (x1 - x0) * f;
  line(s, x0, ly, x1, ly, { color: C.accent4, width: 2, name: "The rejected step" });
  dot(s, x0, ly, 0.09, FIG.minimal, "Point p", { edge: "000000", lw: 1 });
  T(s, "p: fits", { x: x0 - 0.3, y: ly + 0.14, w: 0.8, h: 0.22, fontSize: 11, bold: true, color: FIG.minimal, objectName: "p label" });
  T(s, "✕", { x: X(1) - 0.2, y: ly - 0.21, w: 0.4, h: 0.4, fontSize: 20, bold: true, color: FIG.minimal, align: "center", objectName: "Rejected end" });
  T(s, "p + s: does not fit", { x: X(1) - 1.4, y: ly + 0.14, w: 1.6, h: 0.22, fontSize: 11, bold: true, color: FIG.minimal, align: "right", objectName: "End label" });
  // schematic halvings toward a boundary at 0.3 of the step
  let inside = 0, outside = 1;
  const boundary = 0.3;
  for (let i = 1; i <= 4; i++) {
    const middle = (inside + outside) / 2;
    const fits = middle < boundary;
    T(s, String(i), { shape: pres.shapes.OVAL, x: X(middle) - 0.14, y: ly - 0.62, w: 0.28, h: 0.28, fontSize: 10, bold: true, color: C.background1,
      fill: { color: fits ? C.accent2 : C.accent1 }, line: { color: fits ? C.accent2 : C.accent1, width: 0 }, align: "center", valign: "middle", objectName: "Halving" });
    line(s, X(middle), ly - 0.32, X(middle), ly, { color: fits ? C.accent2 : C.accent1, width: 1.5, name: "Halving tick" });
    if (fits) inside = middle; else outside = middle;
  }
  dot(s, X(inside), ly, 0.1, C.accent2, "Last point that fits", { edge: "000000", lw: 1 });
  line(s, x0 + 0.1, ly + 0.55, X(inside), ly + 0.55, { color: C.accent2, width: 2.5, arrow: true, name: "The walk moves" });
  T(s, "the walk moves to the last point that fits", { x: x0, y: ly + 0.62, w: 3.4, h: 0.25, fontSize: 11, bold: true, color: C.accent2, objectName: "Move label" });
  T(s, [
    { text: "Simulate the middle of the interval. If the group fits there (green), it is the new inside end; if not (red), the new outside end. Repeat.", options: { breakLine: true } },
    { text: `Cost: one simulation of the group for each halving, about log₂(${cm.first_radius} / ${cm.end_tolerance}) ≈ ${cm.bisection_simulations}, thus about ${cm.bisection_simulations} × ${cm.group} simulations for a group of ${cm.group}.`, options: { bold: true, breakLine: true } },
    { text: `Slide 6: B leaves after ${f2(N.curvature.last_fitting_fraction)} of the step, thus bisection keeps about that part of the step.`, options: {} },
  ], { x: rx + 0.2, y: py + 2.35, w: pw - 0.4, h: 1.85, fontSize: 12.5, color: C.text1, valign: "top", paraSpaceAfter: 6, objectName: "Bisection text" });
  T(s, "After a rejected step, stage 3 first moves to the last point that fits (bisection), then halves the radius for the next step. The positions of the halvings on this slide are a schematic.",
    { x: L, y: 6.2, w: W, h: 0.5, fontSize: 13, bold: true, color: C.text1, objectName: "Both" });
  s.addNotes(`walk_to_corners.walk: after a rejected trial step, last_fitting_point bisects the line from p to p + s to END_TOLERANCE (${cm.end_tolerance}) of the allowed width, the walk moves to the last point that fits, and the radius becomes half as large. The first radius is ${cm.first_radius} of the allowed width (job file walk.first_radius). Numbers: minimal/figures/limitation_numbers.json, cost_model.`);
}

const c = N.cost;
limitationSlide({ n: 4, steps: [1], stem: "limitation_4_cost", status: "open",
  question: "Why is the walk so expensive?",
  sub: `GRI-Mech 3.0, ${c.n} active parameters, ${c.group} measurements. Stages: 0 no addition, 1 + curvature margin, 2 + bisection, 3 + central differences. Stage 3 used ${k(c.stage_3)} direct simulations.`,
  actions: [
    `There are 2n walks: a low and a high corner for each of the n = ${c.n} parameters.`,
    `Each new point needs central slopes: 2n simulations of each measurement. Here ${c.per_round.toFixed(1)} per measurement per round.`,
    "Thus the cost grows about as n². The cluster run of step 7 found 66 to 72 active parameters.",
  ],
  fullCode: "A prototype, not in the full code: end-targeted active learning. A Gaussian process of each measurement replaces most direct simulations; direct simulation checks only the aimed points.",
  place: "walk_to_corners.walk; problem.central_slopes" });

// ---------------------------------------------------------------- the cost of the walk, term by term
{
  const s = pres.addSlide({ masterName: "SCENE", sectionTitle: "What it shows" });
  storyMap(s, [1]);
  s.addText("4. How many simulations does the walk need?", { placeholder: "title" });
  subtitle(s, "Each walk has rounds; each round simulates the whole group of m measurements several times. The new slopes are the largest part, and they grow with n.");
  // the formula as cards
  const cards = [
    ["2n", "walks", "a low and a high corner for each of the n parameters"],
    ["R", "rounds per walk", `laptop test: ${f2(cm.rounds_per_walk)}`],
    ["2n·φ + r", "per measurement per round", `new slopes 2n in a share φ = ${f2(cm.share)} of the rounds; trial step and bisection r = ${f2(cm.rest)}`],
    ["m", "measurements of the group", `laptop test: ${cm.group}`],
  ];
  const cw = 2.55, gap = 0.62, y0 = 1.75;
  cards.forEach(([sym, name, note], i) => {
    const x = L + i * (cw + gap);
    panel(s, x, y0, cw, 1.75);
    T(s, sym, { x: x + 0.1, y: y0 + 0.1, w: cw - 0.2, h: 0.55, fontSize: 26, bold: true, color: C.text1, align: "center", fontFace: "Cambria", objectName: "Symbol" });
    T(s, name, { x: x + 0.1, y: y0 + 0.66, w: cw - 0.2, h: 0.3, fontSize: 12.5, bold: true, color: C.accent5, align: "center", objectName: "Term" });
    T(s, note, { x: x + 0.12, y: y0 + 0.98, w: cw - 0.24, h: 0.72, fontSize: 11, color: C.text1, align: "center", valign: "top", objectName: "Note" });
    if (i < cards.length - 1) T(s, "×", { x: x + cw, y: y0 + 0.55, w: gap, h: 0.5, fontSize: 26, bold: true, color: C.text2, align: "center", objectName: "Times" });
  });
  // the table
  const rows = [["", "n", "2n · R · (2n·φ + r) · m", "simulations", "time on 20 cores"]];
  rows.push(["Laptop test, GRI-Mech 3.0 (measured)", `${cm.n}`, `${cm.walks} · ${f2(cm.rounds_per_walk)} · ${f2(cm.per_round_stage_3)} · ${cm.group}`, k(N.cost.stage_3), "4,973 s on the laptop"]);
  Object.entries(cm.cluster).forEach(([name, e]) => {
    const perRound = 2 * e.active * cm.share + cm.rest;
    rows.push([`Cluster estimate, ${name}`, `${e.active}`, `${2 * e.active} · ${f2(cm.rounds_per_walk)} · ${f2(perRound)} · ${cm.group}`, `${(e.simulations / 1e6).toFixed(1)} million`, `${e.days.toFixed(1)} days`]);
  });
  const ty = 3.8, widths = [3.6, 0.6, 3.6, 1.9, 2.4];
  rows.forEach((row, r) => {
    const y = ty + r * 0.42;
    if (r) panel(s, L, y - 0.03, W, 0.38, r % 2 ? C.background2 : C.background1);
    let x = L + 0.1;
    row.forEach((cell, c) => {
      T(s, cell, { x, y, w: widths[c] - 0.1, h: 0.32, fontSize: r ? 12.5 : 11, bold: r === 0 || c === 3, color: r ? C.text1 : C.text2, align: c ? "right" : "left", objectName: "Cell" });
      x += widths[c];
    });
  });
  const slopeShare = (2 * cm.cluster["Burke H2"].active * cm.share) / (2 * cm.cluster["Burke H2"].active * cm.share + cm.rest);
  T(s, [
    { text: `φ and r come from stages 2 and 3 of the laptop test (stage 3 − stage 2 = n·φ), thus the laptop row matches by construction; it is not a test. `, options: {} },
    { text: `The estimate keeps R, φ and m = ${cm.group}; step 8.1 gives the real group. Time: ${cm.wall_seconds_per_simulation.toFixed(4)} s of wall time per simulation on ${cm.cluster_cores} cores (cluster step 7, job 12423054). `, options: {} },
    { text: `At n = ${cm.cluster["Burke H2"].active}, the new slopes are ${(100 * slopeShare).toFixed(0)} % of each round: the cost grows as about 4n²·φ·R·m.`, options: { bold: true } },
  ], { x: L, y: 5.95, w: W, h: 0.9, fontSize: 11.5, color: C.text1, valign: "top", objectName: "Notes on the estimate" });
  s.addNotes("The model and its numbers are in minimal/figures/limitation_figures.py (cost_model) and limitation_numbers.json. The cluster numbers are in results1/minimal_test/limitation_figures/cluster_step7_job12423054.json. The laptop time of 4,973 s is from minimal/README.md (limitation 3).");
}

const bd = N.beyond;
limitationSlide({ n: 5, steps: [2], stem: "limitation_5_beyond", status: "open",
  question: "How far does F go past a verified end?",
  sub: `GRI-Mech 3.0, walk without the fix: F goes ${f3(bd.gap)} further than the verified low end, and the grid check saw nothing.`,
  actions: [
    `The verified low end of ln k₀(Ar) is ${f4(bd.verified_low)}. The full walk reaches ${f4(bd.full_low)}.`,
    `The lowest grid point that fits is ${f4(bd.grid_low)}, inside the verified range. The check reports a shortfall of 0.`,
    "No step of the minimal code simulates a point past a verified end.",
  ],
  fullCode: "The check of step 9 (checks/check_verified_ranges.py) simulates a line 0.01 past each end and counts the points that fit.",
  place: "a check 5 in checks/check_minimal_on_grid.py" });

const q = N.quadratic;
limitationSlide({ n: 6, steps: [3], stem: "limitation_6_quadratic", status: "open",
  question: "Why is one quadratic not enough?",
  sub: `GRI-Mech 3.0 after the walk fix: in the region of step 10, the quadratic of measurement A is wrong by up to ${f2(q.largest_error)} u; ε from ${q.held_back} held-back points is ${f2(q.epsilon_A)} u.`,
  actions: [
    `Step 10 samples the region (the box about the verified ranges, 1.5 times as wide) and fits one quadratic of each measurement.`,
    `As in B2BDC, the surrogate error ε is added to the uncertainty: a point fits when |quadratic| ≤ u + ε. ε comes from only ${q.held_back} held-back points.`,
    "Near an explosion limit ln τ changes fast. Inside the vermilion line the true error is larger than ε, thus u + ε is still too narrow there.",
  ],
  fullCode: "The ridge frame and pieces: the region is a box along the directions of the data, and a piece is cut in half when its held-back error is above 0.3 u.",
  place: "proven_range.region_of, fitted_quadratics" });

const fb = N.false_bound;
limitationSlide({ n: 7, steps: [3], stem: "limitation_7_false_bound", status: "open",
  question: "How can a proven bound be false?",
  sub: `GRI-Mech 3.0 after the walk fix: the proven low end of ln k is ${f4(fb.bound)}, but the walk verified a point of F at ${f4(fb.corner)}.`,
  actions: [
    "The relaxation keeps only the points where |quadratic| ≤ u + ε for every measurement of the group (orange).",
    "Where a quadratic is wrong by more than epsilon, it removes points that truly fit (sky area below the line).",
    `Check 4 finds ${fb.fit_past} points that fit 0.01 below the bound.`,
  ],
  fullCode: "Direct simulation at the point of each bound. Where the error is above epsilon, epsilon becomes 1.2 times this error, and the relaxation finds the bounds again.",
  place: "main.write_proven_ranges, after the bounds" });

const rg = N.region;
limitationSlide({ n: 8, steps: [3], stem: "limitation_8_region", status: "open",
  question: "What happens when the region is too small?",
  sub: `The region is the box where step 10 samples, fits and bounds: centred on the verified ranges, 1.5 times as wide. Glarborg 2018: its high face is at ${f4(rg.region_high)}; F goes on to ${f4(rg.full_high)}.`,
  actions: [
    "The region comes from the verified ranges. A walk that stops short gives a region that is too small.",
    `F crosses the high face: ${rg.outside} map points of F are past it.`,
    "The face test fails, thus no range of this mechanism is proven.",
  ],
  fullCode: "A piece with failed faces becomes 1.5 times wider at those faces, and step 10 runs again (at most 10 times).",
  place: "a loop in main.write_proven_ranges" });

limitationSlide({ n: 9, steps: [3], stem: "limitation_9_island", status: "none",
  question: "Could F have a second part that nobody looks at?",
  sub: "A schematic, with no data. The full code has the same limitation.",
  actions: [
    "The face test shows that the part of F with the start point stays in the region.",
    "It cannot show that no other part of F exists elsewhere in the allowed box.",
    "No run has shown such a part yet.",
  ],
  fullCode: "Step 10b (island_search.py), not written yet: rule out each cell of the box outside the region with surrogates and epsilon.",
  place: "step 10b, after step 10" });

// ================================================================ 13: what it means
pres.addSection({ title: "What it means" });
{
  const s = pres.addSlide({ masterName: "SCENE", sectionTitle: "What it means" });
  storyMap(s, [0, 1, 2, 3]);
  s.addText("What the limitations mean for a range today", { placeholder: "title" });
  subtitle(s, "The walk is fixed. A verified range is a set of points of F, but it can be short. A proven range is not reliable until limitations 6 to 8 are fixed.");
  const items = [
    ["Trust", "A verified end: each one is a point where the group fits in direct simulation.", C.accent2],
    ["Check", "The size of the group (limitation 1) and how far F goes past each end (limitation 5).", C.accent3],
    ["Do not trust yet", "A proven bound: one quadratic can be wrong, and a bound can cut off points that fit (limitations 6 and 7).", C.accent1],
    ["Cost", `The walk grows as n²: about ${k(c.stage_3)} simulations for 10 parameters on the laptop. The cluster has 66 to 72 active parameters.`, C.accent1],
  ];
  items.forEach(([head, text, colour], i) => {
    const y = 1.95 + i * 1.12;
    panel(s, L, y, W, 0.95);
    pill(s, L + 0.2, y + 0.3, 2.2, head, colour);
    T(s, text, { x: L + 2.65, y: y + 0.12, w: W - 2.85, h: 0.72, fontSize: 15, color: C.text1, valign: "middle", objectName: "Meaning" });
  });
  T(s, "The order of the next additions is in minimal/README.md, 'Next steps'. No addition starts until it is decided.", { x: L, y: 6.55, w: W, h: 0.35, fontSize: 12, color: C.text2, objectName: "Next" });
}

(async () => {
  await pres.writeFile({ fileName: OUT });
  await applyTheme(OUT, THEME);
  console.log(`wrote ${OUT}`);
})();
