// Own shape + cubic offset: how step 4 (parameter_space.py) gives ln k between the four anchors, as a Prosper Storyboard.
// Order: why (slides 1-2), how (3), what it shows (4), what it means (5).
// Picture world: a rate arrow carrying rate dials, one dial at each anchor temperature; k(T) curves drawn to scale on
// equal steps in 1/T. Every number comes from offset_numbers.json (offset_numbers.py, from the step-4 code and files).
// usage: NODE_PATH=../../b2bdc/deck/node_modules node build_offset_deck.js [OUT.pptx]
const fs = require("fs");
const path = require("path");
const pptxgen = require("pptxgenjs");

const N = JSON.parse(fs.readFileSync(path.join(__dirname, "offset_numbers.json"), "utf8"));
const OUT = process.argv[2] || path.join(__dirname, "own_shape_offset.pptx");
const C = { ink: "1F2933", text2: "4A5866", panel: "EEF2F4", white: "FFFFFF", red: "C2410C", green: "1F7A4D",
            gold: "B7791F", grey: "7B8794", blue: "2F6F8F", soft: "9AA5B1", rule: "E5E9EC", plot: "F7F9FA" };
const pres = new pptxgen();
pres.layout = "LAYOUT_WIDE";
pres.theme = { headFontFace: "Cambria", bodyFontFace: "Calibri" };
pres.title = "Own shape + cubic offset"; pres.author = "Lekia Prosper";
const L = 0.6, R = 12.73, W = R - L;
pres.defineSlideMaster({
  title: "SCENE", background: { color: C.white },
  objects: [{ placeholder: { options: { name: "title", type: "title", x: L, y: 0.42, w: W, h: 0.66, fontSize: 27, bold: true,
    color: C.ink, align: "left", valign: "middle", margin: 0, fontFace: "Cambria" }, text: "" } }],
  slideNumber: { x: 12.23, y: 7.08, w: 0.5, h: 0.3, fontSize: 10, color: C.text2, align: "right" },
});

// ---------------------------------------------------------------- drawing kit (after b2bdc/deck/build_why_deck.js)
let uid = 0;
const nm = (s) => `${s} ${++uid}`;
const T = (s, text, o) => s.addText(text, { margin: 0, isTextBox: true, fontFace: "Calibri", objectName: nm(o.objectName || "Text"), ...o });
const subtitle = (s, t) => T(s, t, { x: L, y: 1.1, w: W, h: 0.45, fontSize: 15.5, color: C.text2, valign: "top", objectName: "Subtitle" });
const label = (s, t, x, y, w = 6) => T(s, t, { x, y, w, h: 0.26, fontSize: 11, bold: true, color: C.text2, charSpacing: 1, objectName: "Label" });
const PARTS = ["WHY", "WHAT", "HOW", "WHAT IT SHOWS", "WHAT IT MEANS"];
function tracker(s, part) {
  let x = R;
  for (let i = PARTS.length - 1; i >= 0; i--) {
    const w = 0.16 + 0.075 * PARTS[i].length; x -= w;
    const on = i === part;
    s.addText(PARTS[i], { shape: pres.shapes.ROUNDED_RECTANGLE, rectRadius: 0.1, x, y: 0.12, w, h: 0.24, fontSize: 8.5, bold: true,
      align: "center", valign: "middle", margin: 0, color: on ? C.white : C.soft, fill: { color: on ? C.ink : C.white },
      line: { color: on ? C.ink : C.soft, width: 0.75 }, isTextBox: true, objectName: nm("Part") });
    x -= 0.06;
  }
}
function line(s, x1, y1, x2, y2, o = {}) {
  s.addShape(pres.shapes.LINE, { x: Math.min(x1, x2), y: Math.min(y1, y2), w: Math.abs(x2 - x1) || 0.0001, h: Math.abs(y2 - y1) || 0.0001,
    flipH: x2 < x1, flipV: y2 < y1,
    line: { color: o.color || C.grey, width: o.width || 1.75, dashType: o.dash || "solid", endArrowType: o.arrow ? "triangle" : undefined,
            beginArrowType: o.both ? "triangle" : undefined }, objectName: nm(o.name || "Line") });
}
function poly(s, pts, o = {}) {
  const xs = pts.map((p) => p[0]), ys = pts.map((p) => p[1]);
  const x0 = Math.min(...xs), y0 = Math.min(...ys), w = Math.max(Math.max(...xs) - x0, 0.001), h = Math.max(Math.max(...ys) - y0, 0.001);
  s.addShape(pres.shapes.CUSTOM_GEOMETRY, { x: x0, y: y0, w, h, points: pts.map((p) => ({ x: p[0] - x0, y: p[1] - y0 })),
    fill: { type: "none" }, line: { color: o.color, width: o.width || 3, dashType: o.dash || "solid" }, objectName: nm(o.name || "Curve") });
}
function panel(s, x, y, w, h, fill = C.panel) {
  s.addShape(pres.shapes.ROUNDED_RECTANGLE, { x, y, w, h, rectRadius: 0.08, fill: { color: fill }, line: { color: fill, width: 1 }, objectName: nm("Panel") });
}
function pill(s, x, y, w, text, color, o = {}) {
  s.addText(text, { shape: pres.shapes.ROUNDED_RECTANGLE, rectRadius: 0.17, x, y, w, h: o.h || 0.36, fontSize: o.fs || 12.5, bold: true,
    align: "center", valign: "middle", margin: [0, 6, 0, 6], color: C.white, fill: { color }, line: { color, width: 0 },
    isTextBox: true, fontFace: "Calibri", objectName: nm("Verdict") });
}
function steps(s, items) {
  const y = 6.62, gap = 0.3, w = (W - gap * (items.length - 1)) / items.length;
  items.forEach((t, i) => {
    const x = L + i * (w + gap);
    s.addText(String(i + 1), { shape: pres.shapes.OVAL, x, y, w: 0.36, h: 0.36, fontSize: 13, bold: true, color: C.white,
      fill: { color: C.ink }, line: { color: C.ink, width: 0 }, align: "center", valign: "middle", margin: 0, isTextBox: true, objectName: nm("Step number") });
    T(s, t, { x: x + 0.46, y: y - 0.1, w: w - 0.46, h: 0.58, fontSize: 12.5, bold: true, color: C.ink, valign: "middle", objectName: "Step" });
  });
}
function dot(s, x, y, r, color, name = "Dot", o = {}) {
  s.addShape(pres.shapes.OVAL, { x: x - r, y: y - r, w: 2 * r, h: 2 * r, fill: { color: o.hollow ? C.white : color },
    line: { color, width: o.lw || 2 }, objectName: nm(name) });
}
function dial(s, cx, cy, r, color, angle, o = {}) {
  s.addShape(pres.shapes.OVAL, { x: cx - r, y: cy - r, w: 2 * r, h: 2 * r, fill: { color: C.white }, line: { color, width: 2.25 }, objectName: nm(o.name || "Rate dial") });
  const a = angle * Math.PI / 180;
  line(s, cx, cy, cx + 0.72 * r * Math.sin(a), cy - 0.72 * r * Math.cos(a), { color, width: 2.25, name: "Dial needle" });
  dot(s, cx, cy, 0.035, color, "Dial hub");
}
const lin = (a, b, p, q) => (v) => p + (q - p) * (v - a) / (b - a);
const f2 = (v) => v.toFixed(2), f3 = (v) => v.toFixed(3);
const signed = (v, d = 2) => (v >= 0 ? "+" : "−") + Math.abs(v).toFixed(d);
const K = (t) => `${Math.round(t)} K`;

// a k(T) plot on equal steps in 1/T: cold (835 K) on the left, hot (2554 K) on the right
function plot(s, x, y, w, h, o) {
  s.addShape(pres.shapes.RECTANGLE, { x, y, w, h, fill: { color: C.plot }, line: { color: C.soft, width: 0.75 }, objectName: nm("Plot area") });
  const tl = o.tl || N.t_low, th = o.th || N.t_high;
  const inverse = lin(1000 / tl, 1000 / th, x, x + w), X = (t) => inverse(1000 / t), Y = lin(o.y0, o.y1, y + h, y);
  (o.yticks || []).forEach((v) => {
    line(s, x, Y(v), x + w, Y(v), { color: C.rule, width: 0.75, name: "Grid" });
    T(s, o.yfmt ? o.yfmt(v) : String(v), { x: x - 0.62, y: Y(v) - 0.11, w: 0.56, h: 0.22, fontSize: 10.5, color: C.text2, align: "right", objectName: "Y tick" });
  });
  (o.tticks || []).forEach((t) => {
    line(s, X(t), y + h, X(t), y + h + 0.06, { color: C.grey, width: 1, name: "Tick" });
    T(s, String(t), { x: X(t) - 0.35, y: y + h + 0.07, w: 0.7, h: 0.22, fontSize: 10.5, color: C.text2, align: "center", objectName: "T tick" });
  });
  T(s, o.xlabel || "temperature (K), equal steps in 1/T", { x, y: y + h + 0.3, w, h: 0.24, fontSize: 11, color: C.text2, align: "center", objectName: "X label" });
  if (o.ylabel) s.addText(o.ylabel, { x: x - 0.82 - h / 2, y: y + h / 2 - 0.15, w: h, h: 0.3, rotate: 270, fontSize: 11, color: C.text2, align: "center",
    margin: 0, isTextBox: true, fontFace: "Calibri", objectName: nm("Y label") });
  // a T value outside the window is dropped; a value outside the y range is clipped to the frame
  const inside = (t) => t >= Math.min(tl, th) - 1e-9 && t <= Math.max(tl, th) + 1e-9;
  const P = (t, v) => [X(t), Math.min(Math.max(Y(v), y), y + h)];
  const curve = (ts, vs, co) => poly(s, ts.map((t, i) => [t, vs[i]]).filter((p) => inside(p[0])).map((p) => P(p[0], p[1])), co);
  return { X, Y, P, curve, x, y, w, h };
}
const G = N.grid_K, AN = N.anchors_K;
const valueAt = (vs, t) => { let best = 0; G.forEach((g, i) => { if (Math.abs(g - t) < Math.abs(G[best] - t)) best = i; }); return vs[best]; };
const TT = [900, 1000, 1200, 1500, 2000, 2500];
const KUNIT = "k in cm³ mol⁻¹ s⁻¹";
const REACTION = "H₂O₂ + OH → H₂O + HO₂";
const SUB = "₀₁₂₃₄₅₆₇₈₉";
// a reaction key as text: subscript digits after letters, an arrow for <=>
const pretty = (key) => key.replace(/([A-Za-z])(\d)/g, (m, a, d) => a + SUB[Number(d)]).replace(" <=> ", " → ");
const [term1, term2] = N.terms;
const crossK = G[G.findIndex((g, i) => term2.ln_k[i] > term1.ln_k[i])];
const pctLow = (1 - Math.exp(N.cubic_miss)) * 100;
const small = N.shapes.filter((r) => r.largest_difference <= 0.03);

pres.addSection({ title: "Why" });

// ================================================================ 1: why a rule between the anchors
{
  const s = pres.addSlide({ masterName: "SCENE" }); tracker(s, 0);
  s.addText("Why does a simulation need k between the anchors?", { placeholder: "title" });
  subtitle(s, `The solver turns only four dials for each rate. A simulation needs k at every temperature it passes through.`);

  panel(s, L, 1.7, 5.4, 4.7);
  label(s, "THE PARAMETERS OF ONE RATE (GRI-MECH 3.0)", L + 0.2, 1.8);
  T(s, REACTION, { x: L + 0.2, y: 2.2, w: 5, h: 0.4, fontSize: 18, bold: true, color: C.ink, objectName: "Reaction" });
  line(s, L + 0.35, 3.05, L + 5.05, 3.05, { color: C.grey, width: 3, arrow: true, name: "Reaction arrow" });
  AN.forEach((t, i) => {
    const cx = L + 0.85 + i * 1.2;
    dial(s, cx, 3.05, 0.34, C.blue, -60 + 30 * i);
    T(s, K(t), { x: cx - 0.55, y: 3.47, w: 1.1, h: 0.26, fontSize: 13, bold: true, color: C.ink, align: "center", objectName: "Anchor" });
    T(s, `ln k = ${f2(N.own[i])}`, { x: cx - 0.6, y: 3.74, w: 1.2, h: 0.24, fontSize: 11.5, color: C.blue, align: "center", objectName: "Own value" });
  });
  const cards = [
    ["Anchor", `one of four fixed temperatures: ${AN.map(K).join(", ")}, at equal steps in 1/T over the data`],
    ["Parameter", `ln k of one rate at one anchor: one dial. ${N.rate_count} rates × 4 anchors = ${N.parameter_count} dials`],
    ["Own", "the value the published mechanism gives (here GRI-Mech 3.0)"],
  ];
  cards.forEach(([word, text], i) => {
    const y = 4.2 + i * 0.68;
    pill(s, L + 0.2, y + 0.06, 1.1, word, C.ink, { fs: 12 });
    T(s, text, { x: L + 1.42, y, w: 3.85, h: 0.5, fontSize: 12, color: C.ink, valign: "middle", objectName: "New word" });
  });

  panel(s, L + 5.65, 1.7, W - 5.65, 4.7);
  label(s, "WHAT THE SIMULATION NEEDS", L + 5.85, 1.8);
  const p = plot(s, L + 6.6, 2.2, 5.55, 3.35, { y0: 27.6, y1: 36.6, yticks: [28, 30, 32, 34, 36], tticks: TT, ylabel: `ln k   (${KUNIT})` });
  p.curve(G, N.own_curve, { color: C.blue, width: 3, name: "GRI own k(T)" });
  AN.forEach((t, i) => dot(s, ...p.P(t, N.own[i]), 0.09, C.blue, "Anchor value"));
  for (let i = 0; i < 3; i++) {
    const t = 1 / ((1 / AN[i] + 1 / AN[i + 1]) / 2);
    const [qx, qy] = p.P(t, valueAt(N.own_curve, t));
    T(s, "?", { x: qx - 0.2, y: qy - 0.62, w: 0.4, h: 0.4, fontSize: 24, bold: true, color: C.red, align: "center", objectName: "Parameter between" });
  }
  T(s, "GRI own k(T)", { x: p.x + 0.15, y: p.y + 0.12, w: 2, h: 0.24, fontSize: 12, bold: true, color: C.blue, objectName: "Legend" });
  steps(s, ["The solver turns four dials for each rate.", `The dials set ln k at ${AN.map((t) => Math.round(t)).join(", ")} K.`,
            `A measurement can start at any T from ${Math.round(N.t_low)} to ${Math.round(N.t_high)} K.`, "So we need a rule for k between the dials."]);
  s.addNotes(`parameter_space.anchor_temperatures (four temperatures at equal steps in 1/T from ${Math.round(N.t_low)} to ${Math.round(N.t_high)} K); ` +
             `parameter_space.published_ln_k (published ln k in the key direction, cm-mol-s). Values: results/parameters/parameters.csv.`);
}

// ================================================================ 2: why the pure cubic fails for GRI
{
  const s = pres.addSlide({ masterName: "SCENE" }); tracker(s, 0);
  s.addText("Why can't one smooth curve through the four dials follow GRI?", { placeholder: "title" });
  subtitle(s, "GRI-Mech 3.0 writes this rate as the sum of two terms. The sum turns a sharp corner; a cubic in 1/T cannot.");

  panel(s, L, 1.7, 6.4, 4.7);
  label(s, "GRI'S TWO TERMS AND THEIR SUM", L + 0.2, 1.8);
  const p = plot(s, L + 0.95, 2.2, 5.2, 3.35, { y0: 27.6, y1: 36.6, yticks: [28, 30, 32, 34, 36], tticks: TT, ylabel: `ln k   (${KUNIT})` });
  p.curve(G, term1.ln_k, { color: C.soft, width: 2.25, dash: "dash", name: "Term 1" });
  p.curve(G, term2.ln_k, { color: C.grey, width: 2.25, dash: "sysDot", name: "Term 2" });
  p.curve(G, N.own_curve, { color: C.blue, width: 3.5, name: "GRI own sum" });
  p.curve(G, N.cubic, { color: C.red, width: 2.5, name: "Pure cubic" });
  AN.forEach((t, i) => dot(s, ...p.P(t, N.own[i]), 0.08, C.blue, "Anchor value"));
  T(s, `term 1: 2.0 × 10¹² exp(−${Math.round(term1.Ea_cal_mol)} cal mol⁻¹ / RT), flat`, { x: p.x + 0.12, y: p.y + 0.1, w: 4.9, h: 0.24, fontSize: 11, color: C.text2, objectName: "Term 1 label" });
  T(s, `term 2: 1.7 × 10¹⁸ exp(−${Math.round(term2.Ea_cal_mol).toLocaleString("en-US")} cal mol⁻¹ / RT), steep`, { x: p.x + 0.12, y: p.y + 0.36, w: 4.9, h: 0.24, fontSize: 11, color: C.grey, objectName: "Term 2 label" });
  T(s, "GRI own = term 1 + term 2", { x: p.x + 0.12, y: p.y + 0.62, w: 4.9, h: 0.24, fontSize: 11.5, bold: true, color: C.blue, objectName: "Sum label" });
  T(s, "cubic through the 4 dots", { x: p.x + 0.12, y: p.y + 0.88, w: 4.9, h: 0.24, fontSize: 11.5, bold: true, color: C.red, objectName: "Cubic label" });
  const [cx] = p.P(crossK, 0);
  line(s, cx, p.y + p.h - 0.05, cx, p.y + 1.3, { color: C.gold, width: 1.5, dash: "dash", name: "Terms cross" });
  T(s, `terms equal at ${K(crossK)}`, { x: cx + 0.08, y: p.y + 1.3, w: 1.9, h: 0.24, fontSize: 11, bold: true, color: C.gold, objectName: "Cross label" });

  panel(s, L + 6.65, 1.7, W - 6.65, 4.7);
  label(s, `ZOOM: ${K(N.t_low)} TO 1300 K`, L + 6.85, 1.8);
  const zv = G.map((g, i) => [g, N.own_curve[i], N.cubic[i]]).filter((r) => r[0] <= 1300);
  const zlo = Math.min(...zv.map((r) => Math.min(r[1], r[2]))) - 0.15, zhi = Math.max(...zv.map((r) => Math.max(r[1], r[2]))) + 0.15;
  const z = plot(s, L + 7.65, 2.2, 4.35, 2.5, { th: 1300, y0: zlo, y1: zhi, yticks: [28, 28.5, 29, 29.5, 30, 30.5].filter((v) => v > zlo && v < zhi),
                                              yfmt: (v) => v.toFixed(1), tticks: [850, 900, 1000, 1100, 1200, 1300] });
  z.curve(G, N.own_curve, { color: C.blue, width: 3.5, name: "GRI own sum (zoom)" });
  z.curve(G, N.cubic, { color: C.red, width: 2.5, name: "Pure cubic (zoom)" });
  AN.filter((t) => t <= 1300).forEach((t) => dot(s, ...z.P(t, N.own[AN.indexOf(t)]), 0.08, C.blue, "Anchor value"));
  const [mx, my0] = z.P(N.cubic_miss_K, N.own_at_miss), [, my1] = z.P(N.cubic_miss_K, N.cubic_at_miss);
  line(s, mx, my0, mx, my1, { color: C.red, width: 2, both: true, arrow: true, name: "Miss" });
  T(s, `${signed(N.cubic_miss)} at ${K(N.cubic_miss_K)}\nk ${pctLow.toFixed(0)} % too low`, { x: mx + 0.1, y: my0 - 0.62, w: 1.7, h: 0.46, fontSize: 11.5, bold: true, color: C.red, objectName: "Miss label" });

  label(s, "MORE DIALS DO NOT FIX IT (LARGEST MISS, LN K)", L + 6.85, 5.3);
  const rows = [[4, Math.abs(N.cubic_miss)], ...Object.entries(N.more_anchors).map(([n, v]) => [Number(n), v])];
  rows.forEach(([n, v], i) => {
    const x = L + 6.85 + i * 1.3;
    T(s, `${n} anchors`, { x, y: 5.62, w: 1.2, h: 0.24, fontSize: 11.5, color: C.text2, align: "center", objectName: "Anchor count" });
    pill(s, x + 0.1, 5.9, 1.0, f3(v), v > 0.02 ? C.red : C.green, { fs: 12.5, h: 0.34 });
  });
  steps(s, ["Term 1 is almost flat in T.", "Term 2 rises steeply with T.", `Their sum turns a corner near ${K(crossK)}.`,
            `A cubic cannot turn so sharply: GRI's own point is not GRI.`]);
  s.addNotes(`Terms: GRI-Mech 3.0 core reactions 24 and 25 (results/core/reactions.csv). Pure cubic: parameter_space.polynomial_through_anchors ` +
             `on the own anchor values. Misses with 5, 6, 7 anchors: offset_numbers.py (more_anchors).`);
}

pres.addSection({ title: "How" });

// ================================================================ 3: how own shape + cubic offset works
{
  const s = pres.addSlide({ masterName: "SCENE" }); tracker(s, 2);
  s.addText("How does the own shape + cubic offset build k(T)?", { placeholder: "title" });
  subtitle(s, `Example: the solver puts ${N.other_mechanism}'s own values on GRI's four dials. GRI keeps its own curve and only moves it.`);

  panel(s, L, 1.7, 6.6, 4.7);
  label(s, "LN K: GRI OWN, THE NEW DIAL VALUES, THE NEW CURVE", L + 0.2, 1.8);
  const p = plot(s, L + 0.95, 2.2, 5.4, 3.35, { y0: 27.6, y1: 36.6, yticks: [28, 30, 32, 34, 36], tticks: TT, ylabel: `ln k   (${KUNIT})` });
  p.curve(G, N.own_curve, { color: C.blue, width: 3, name: "GRI own k(T)" });
  p.curve(G, N.moved, { color: C.green, width: 3.5, name: "New k(T)" });
  AN.forEach((t, i) => {
    const [ax, ay0] = p.P(t, N.own[i]), [, ay1] = p.P(t, N.other[i]);
    if (Math.abs(ay1 - ay0) > 0.12) line(s, ax, ay0, ax, ay1, { color: C.gold, width: 2.25, arrow: true, name: "Move of dial" });
    dot(s, ax, ay0, 0.08, C.blue, "Own dial value");
    dot(s, ax, ay1, 0.1, C.gold, "New dial value");
    T(s, signed(N.difference[i]), { x: ax + (i === 3 ? -0.95 : 0.1), y: (i < 2 ? Math.max(ay0, ay1) + 0.08 : (ay0 + ay1) / 2 - 0.12), w: 0.8, h: 0.24, fontSize: 12, bold: true, color: C.gold,
      align: i === 3 ? "right" : "left", objectName: "Difference" });
  });
  T(s, "GRI own k(T)", { x: p.x + 0.12, y: p.y + 0.1, w: 3, h: 0.24, fontSize: 12, bold: true, color: C.blue, objectName: "Legend" });
  T(s, `new dial values (${N.other_mechanism}'s own)`, { x: p.x + 0.12, y: p.y + 0.36, w: 3.5, h: 0.24, fontSize: 12, bold: true, color: C.gold, objectName: "Legend" });
  T(s, "new k(T) = GRI own + offset", { x: p.x + 0.12, y: p.y + 0.62, w: 3.5, h: 0.24, fontSize: 12, bold: true, color: C.green, objectName: "Legend" });

  panel(s, L + 6.85, 1.7, W - 6.85, 4.7);
  label(s, "THE OFFSET = NEW − OWN", L + 7.05, 1.8);
  const q = plot(s, L + 7.75, 2.2, 4.15, 2.45, { y0: -6.2, y1: 1.0, yticks: [-6, -4, -2, 0], tticks: [900, 1200, 1500, 2000, 2500], ylabel: "offset (ln k)" });
  line(s, q.x, q.Y(0), q.x + q.w, q.Y(0), { color: C.grey, width: 1.25, name: "Zero" });
  q.curve(G, N.offset, { color: C.gold, width: 3.5, name: "Offset cubic" });
  AN.forEach((t, i) => dot(s, ...q.P(t, N.difference[i]), 0.09, C.gold, "Difference at anchor"));
  T(s, [{ text: "ln k(T) = own ln k(T) + offset(T)", options: { bold: true, fontSize: 15, color: C.ink, breakLine: true } },
        { text: "offset(T): the cubic in 1/T through (new − own) at the four anchors", options: { fontSize: 12, color: C.text2 } }],
    { x: L + 7.05, y: 5.35, w: W - 7.25, h: 0.85, valign: "top", objectName: "Rule" });
  steps(s, ["Read GRI's own ln k at each anchor.", `Subtract: new − own = ${N.difference.map((d) => signed(d)).join(", ")}.`,
            "Join the four differences with a cubic in 1/T: the offset.", "Add the offset to GRI's own curve at every T."]);
  s.addNotes("parameter_space.published_ln_k (GRI's own curve); parameter_space.ln_k_offset (the cubic through point − own); " +
             "parameter_space.polynomial_through_anchors (the polynomial in 1000/T, numpy Polynomial.fit with degree = anchors − 1).");
}

pres.addSection({ title: "What it shows" });

// ================================================================ 4: what it gives and what it costs
{
  const s = pres.addSlide({ masterName: "SCENE" }); tracker(s, 3);
  s.addText("What does the rule give, and what does it cost?", { placeholder: "title" });
  subtitle(s, "At its own point each mechanism is exactly itself. At the same dial values, two mechanisms can differ between the dials.");

  panel(s, L, 1.7, 6.6, 4.7);
  label(s, `SAME FOUR DIAL VALUES, TWO SHAPES`, L + 0.2, 1.8);
  const lo = Math.min(...N.moved, ...N.other_curve) - 0.2, hi = Math.max(...N.moved, ...N.other_curve) + 0.2;
  const p = plot(s, L + 0.95, 2.2, 5.4, 3.35, { y0: lo, y1: hi, yticks: [28.5, 29, 29.5, 30, 30.5].filter((v) => v > lo && v < hi), yfmt: (v) => v.toFixed(1),
                                                tticks: TT, ylabel: `ln k   (${KUNIT})` });
  p.curve(G, N.other_curve, { color: C.grey, width: 3, dash: "dash", name: `${N.other_mechanism} own k(T)` });
  p.curve(G, N.moved, { color: C.green, width: 3.5, name: "GRI shape, same dial values" });
  AN.forEach((t, i) => dot(s, ...p.P(t, N.other[i]), 0.1, C.gold, "Dial value"));
  const [gx, gy0] = p.P(N.gap_K, valueAt(N.other_curve, N.gap_K)), [, gy1] = p.P(N.gap_K, valueAt(N.moved, N.gap_K));
  line(s, gx, gy0, gx, gy1, { color: C.red, width: 2, arrow: true, both: true, name: "Shape difference" });
  T(s, `${signed(N.gap)} at ${K(N.gap_K)}`, { x: gx + 0.12, y: Math.max(gy0, gy1) + 0.04, w: 1.6, h: 0.24, fontSize: 12, bold: true, color: C.red, objectName: "Gap label" });
  T(s, `${N.other_mechanism} own k(T)`, { x: p.x + 2.3, y: p.y + p.h - 0.62, w: 3, h: 0.24, fontSize: 12, bold: true, color: C.grey, objectName: "Legend" });
  T(s, "GRI shape through the same dials", { x: p.x + 2.3, y: p.y + p.h - 0.36, w: 3, h: 0.24, fontSize: 12, bold: true, color: C.green, objectName: "Legend" });

  panel(s, L + 6.85, 1.7, W - 6.85, 4.7);
  label(s, "ALL 22 RATES: LARGEST DIFFERENCE (LN K)", L + 7.05, 1.8);
  const rows = N.shapes.slice().sort((a, b) => b.largest_difference - a.largest_difference);
  const bx = L + 9.55, bw = 2.35, top = 2.2, rh = 0.175, max = rows[0].largest_difference;
  rows.forEach((r, i) => {
    const y = top + i * rh, big = r.largest_difference > 0.03;
    T(s, `${pretty(r.key)} ${r.kind === "k" ? "" : r.kind}`.trim(), { x: L + 7.0, y, w: 2.45, h: rh, fontSize: 8.5, color: big ? C.red : C.text2, align: "right", valign: "middle", objectName: "Rate" });
    s.addShape(pres.shapes.RECTANGLE, { x: bx, y: y + 0.025, w: Math.max(bw * r.largest_difference / max, 0.01), h: rh - 0.05,
      fill: { color: big ? C.red : C.green }, line: { color: big ? C.red : C.green, width: 0 }, objectName: nm("Difference bar") });
    if (big || i === 2) T(s, f3(r.largest_difference), { x: bx + bw * r.largest_difference / max + 0.05, y, w: 0.6, h: rh, fontSize: 9, bold: true,
      color: big ? C.red : C.green, valign: "middle", objectName: "Bar value" });
  });
  T(s, `own point: largest miss ${N.check.file_miss.toExponential(0)} (check_parameter_space.py)`, { x: L + 7.05, y: 6.08, w: W - 7.25, h: 0.24, fontSize: 11, color: C.text2, objectName: "Check" });
  steps(s, ["At its own point the offset is zero: GRI is exactly GRI.", `At the same four values, GRI and ${N.other_mechanism} meet at every dial.`,
            `Between the dials they differ by up to ${f2(N.gap)} (${K(N.gap_K)}).`, `For ${small.length} of ${N.shapes.length} rates the difference is at most ${f3(Math.max(...small.map((r) => r.largest_difference)))}.`]);
  s.addNotes("Left: offset_numbers.py (moved = GRI own + ln_k_offset at Burke's own anchor values; other_curve = Burke own). " +
             "Right: results/parameters/shapes.csv from check_parameter_space.py (same anchor values = mean of the own values).");
}

pres.addSection({ title: "What it means" });

// ================================================================ 5: what it means
{
  const s = pres.addSlide({ masterName: "SCENE" }); tracker(s, 4);
  s.addText("What does this mean for the ranges?", { placeholder: "title" });
  subtitle(s, "The ranges are ranges of the dials. Between the dials, each mechanism keeps its own shape.");
  const cards = [
    [C.green, "Comparable at the dials", `Every mechanism has the same ${N.parameter_count} dials (84 each). The overlap of step 11 compares the ranges dial by dial.`],
    [C.green, "Each mechanism starts as itself", "At its own point the offset is zero. The step-5 check (own delay within 0.5 %) then tests only the simulator."],
    [C.red, "Read two rates with care", `For ${N.shapes.filter((r) => r.largest_difference > 0.03).map((r) => pretty(r.key)).join(" and ")}, the same dial values give k(T) that differ between mechanisms by up to ${N.shapes.filter((r) => r.largest_difference > 0.03).map((r) => f3(r.largest_difference)).join(" and ")} in ln k. The report says so.`],
    [C.gold, "Open for step 5", `The simulation multiplies every reaction of a rate by exp(offset(T)). Above ${K(N.t_high)}, during ignition, the offset needs a rule. Proposal: keep its ${K(N.t_high)} value. Not decided.`],
  ];
  cards.forEach(([color, head, text], i) => {
    const x = L + (i % 2) * (W / 2 + 0.1), y = 1.75 + Math.floor(i / 2) * 2.35, w = W / 2 - 0.1;
    panel(s, x, y, w, 2.15);
    s.addShape(pres.shapes.RECTANGLE, { x, y: y + 0.15, w: 0.1, h: 1.85, fill: { color }, line: { color, width: 0 }, objectName: nm("Card mark") });
    T(s, head, { x: x + 0.3, y: y + 0.18, w: w - 0.5, h: 0.4, fontSize: 18, bold: true, color, fontFace: "Cambria", objectName: "Card head" });
    T(s, text, { x: x + 0.3, y: y + 0.68, w: w - 0.5, h: 1.35, fontSize: 14.5, color: C.ink, valign: "top", objectName: "Card text" });
  });
  s.addNotes("Overlap: PLAN.md step 11 (combine.py). Factor exp(offset(T)): planned for simulate.py (step 5); k0(Ar) moves the low-pressure part of every collider, k_inf the high-pressure part.");
}

pres.writeFile({ fileName: OUT }).then((f) => console.log(`wrote ${f}`));
