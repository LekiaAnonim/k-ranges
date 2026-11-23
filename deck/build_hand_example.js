// The k_ranges workflow solved by hand: three mechanisms, two parameters, three measurements, options B and C.
// Plain black on white; red, blue and green only where a slide must point at something.
// Every number comes from hand_example/numbers.json (hand_example_numbers.py, steps 1 to 7) and
// hand_example/workflow.json (hand_example_workflow.py, steps 8a to 11).
// usage: NODE_PATH=../../b2bdc/deck/node_modules node build_hand_example.js [OUT.pptx]
const fs = require("fs");
const path = require("path");
const pptxgen = require("pptxgenjs");
const { applyTheme } = require(process.env.PPTX_SKILL + "/scripts/apply_theme.js");

const HERE = __dirname;
const N = JSON.parse(fs.readFileSync(path.join(HERE, "hand_example", "numbers.json")));
const FIG = (name) => path.join(HERE, "hand_example", name);
const OUT = process.argv[2] || path.join(HERE, "hand_example.pptx");

const THEME = {
  name: "Plain", headFontFace: "Arial", bodyFontFace: "Arial",
  colors: { dk1: "000000", lt1: "FFFFFF", dk2: "000000", lt2: "FFFFFF", accent1: "D00000", accent2: "0000D0",
            accent3: "008000", accent4: "000000", accent5: "000000", accent6: "000000", hlink: "0000D0", folHlink: "0000D0" },
};
const RED = "D00000", BLUE = "0000D0", GREEN = "008000", BLACK = "000000";

const f = (x, d = 3) => (x < 0 ? "−" : "") + Math.abs(x).toFixed(d);          // a real minus sign
const fs_ = (x, d = 3) => (x >= 0 ? "+" : "") + f(x, d);                         // with a sign
const ms = (s) => (s * 1e3).toFixed(3) + " ms";
const M = N.measurements, PA = N.parameters.a, PB = N.parameters.b;
const BURKE = N.mechanisms["Burke H2"], GLAR = N.mechanisms["Glarborg 2018"], GRI = N.mechanisms["GRI-Mech 3.0"];

const pres = new pptxgen();
pres.layout = "LAYOUT_WIDE";                                                       // 13.33 x 7.5 in
pres.theme = { headFontFace: THEME.headFontFace, bodyFontFace: THEME.bodyFontFace };
pres.title = "Rate ranges by hand";
const C = pres.SchemeColor;

pres.defineSlideMaster({
  title: "TITLE", background: { color: "FFFFFF" },
  objects: [
    { placeholder: { options: { name: "title", type: "title", x: 0.8, y: 2.3, w: 11.7, h: 1.3, fontSize: 40, bold: true,
                                color: C.text1, valign: "bottom" }, text: "" } },
    { placeholder: { options: { name: "body", type: "body", x: 0.8, y: 3.8, w: 11.7, h: 1.6, fontSize: 20,
                                color: C.text1, valign: "top" }, text: "" } },
  ],
});
pres.defineSlideMaster({
  title: "CONTENT", background: { color: "FFFFFF" },
  objects: [
    { placeholder: { options: { name: "title", type: "title", x: 0.6, y: 0.35, w: 12.1, h: 0.85, fontSize: 30, bold: true,
                                color: C.text1, valign: "middle" }, text: "" } },
  ],
  slideNumber: { x: 12.3, y: 7.0, w: 0.6, h: 0.3, fontSize: 11, color: "000000" },
});

const notes = (slide, text) => slide.addNotes(text);
const text = (slide, runs, opts) => slide.addText(runs, { isTextBox: true, fontSize: 18, color: BLACK, valign: "top",
                                                          margin: 0, paraSpaceAfter: 6, ...opts });
const line = (t, o = {}) => ({ text: t, options: { breakLine: true, ...o } });
const table = (slide, rows, opts) => slide.addTable(rows, { fontSize: 16, color: BLACK, border: { type: "solid", pt: 1, color: "000000" },
                                                            margin: 0.06, valign: "middle", ...opts });
const head = (cells) => cells.map((c) => ({ text: c, options: { bold: true } }));
const content = (title) => { const s = pres.addSlide({ masterName: "CONTENT" }); s.addText(title, { placeholder: "title" }); return s; };


// by-hand slides: each writes out a calculation (formula, numbers put in, result)
const MONO = "Courier New";
const eq = (t, o = {}) => line(t, { fontFace: MONO, fontSize: 15, ...o });
const handSlide = (title, items, noteText, opts = {}) => {
  const sl = content(title);
  text(sl, items, { x: 0.6, y: 1.35, w: 12.1, h: 5.6, fontSize: 15, paraSpaceAfter: 4, ...opts });
  notes(sl, noteText);
  return sl;
};
const ln = Math.log, sq = (x) => x * x;
const par = (x, d = 3) => (x < 0 ? `(${f(x, d)})` : f(x, d));                   // a negative number in brackets
// all corners of {|miss_i + S_i x| <= half_i, low <= x <= high} for the rows A, B, C (2 parameters): for each pair of
// limit lines, Cramer's rule; a corner counts when it satisfies every limit
const limitsOf = (mech, halves, low, high) => {
  const L = [];
  ["A", "B", "C"].forEach((k, i) => { const [sa, sb] = mech.S[k]; const m = mech.miss[k];
    L.push({ name: `${k} upper edge`, c: [sa, sb], r: halves[i] - m }); L.push({ name: `${k} lower edge`, c: [sa, sb], r: -halves[i] - m }); });
  L.push({ name: "a = allowed low", c: [1, 0], r: low[0] }); L.push({ name: "a = allowed high", c: [1, 0], r: high[0] });
  L.push({ name: "b = allowed low", c: [0, 1], r: low[1] }); L.push({ name: "b = allowed high", c: [0, 1], r: high[1] });
  return L;
};
const corners = (mech, halves, low, high) => {
  const L = limitsOf(mech, halves, low, high), out = [];
  const inside = (x) => ["A", "B", "C"].every((k, i) => Math.abs(mech.miss[k] + mech.S[k][0] * x[0] + mech.S[k][1] * x[1]) <= halves[i] + 1e-9)
    && x[0] >= low[0] - 1e-9 && x[0] <= high[0] + 1e-9 && x[1] >= low[1] - 1e-9 && x[1] <= high[1] + 1e-9;
  for (let i = 0; i < L.length; i++) for (let j = i + 1; j < L.length; j++) {
    const [p, q] = [L[i], L[j]], det = p.c[0] * q.c[1] - p.c[1] * q.c[0];
    if (Math.abs(det) < 1e-12) continue;
    const x = [(p.r * q.c[1] - p.c[1] * q.r) / det, (p.c[0] * q.r - p.r * q.c[0]) / det];
    if (inside(x)) out.push({ x, det, p, q });
  }
  return out;
};
const cramerLines = (label, cn) => [
  line(`${label}: where "${cn.p.name}" meets "${cn.q.name}":`, { bold: true }),
  eq(`  ${f(cn.p.c[0])} a ${cn.p.c[1] < 0 ? "−" : "+"} ${f(Math.abs(cn.p.c[1]))} b = ${f(cn.p.r)}`),
  eq(`  ${f(cn.q.c[0])} a ${cn.q.c[1] < 0 ? "−" : "+"} ${f(Math.abs(cn.q.c[1]))} b = ${f(cn.q.r)}`),
  eq(`  det = ${par(cn.p.c[0])}×${par(cn.q.c[1])} − ${par(cn.p.c[1])}×${par(cn.q.c[0])} = ${f(cn.det)}`),
  eq(`  a = (${par(cn.p.r)}×${par(cn.q.c[1])} − ${par(cn.p.c[1])}×${par(cn.q.r)}) / det = ${f(cn.x[0])}`),
  eq(`  b = (${par(cn.p.c[0])}×${par(cn.q.r)} − ${par(cn.p.r)}×${par(cn.q.c[0])}) / det = ${f(cn.x[1])}`),
];

// 1 -------------------------------------------------------------------------------------------------------------------
let s = pres.addSlide({ masterName: "TITLE" });
s.addText("Rate ranges by hand", { placeholder: "title" });
s.addText([line("The k_ranges workflow, step by step, on three mechanisms, two parameters and three measurements"),
           line("Every number comes from the project result files", { color: "000000" })], { placeholder: "body" });
notes(s, "Built by deck/build_hand_example.js from deck/hand_example/numbers.json (deck/hand_example_numbers.py).");

// 2 -------------------------------------------------------------------------------------------------------------------
s = content("The question and the test");
text(s, [
  line("Question: for each rate parameter, which values let the mechanism reproduce every measured ignition delay?", { bold: true }),
  line(" "),
  line("A simulated delay fits a measurement when"),
  line("|ln(τ_sim / τ_meas)| ≤ u,   with u = ln(1 + 2σ)", { fontSize: 24, color: BLUE }),
  line("σ is the relative standard deviation of the measured delay, so u is its 2σ measurement uncertainty."),
  line(" "),
  line("This example: Burke H2, two parameters, three measurements. The other 91 parameters stay at their published values."),
  line("The real run: about 90 parameters, 650 measurements, three mechanisms.", { breakLine: false }),
], { x: 0.6, y: 1.5, w: 12.1, h: 5.2 });
notes(s, "fit_test.py: miss = ln(simulated / measured); fits when |miss| <= uncertainty_2sigma.");

// 3 -------------------------------------------------------------------------------------------------------------------
s = content("Step 1. Measurements: what each experiment says");
const mixture = (x) => Object.entries(x).map(([k, v]) => `${(v * 100).toFixed(1)} % ${k}`).join(", ");
table(s, [head(["", "Experiment", "T", "p", "Mixture", "Signal", "Measured τ", "σ", "u"]),
  ...["A", "B", "C"].map((k) => [{ text: k, options: { bold: true } }, M[k].source, `${M[k].T_K.toFixed(0)} K`,
    `${M[k].P_bar.toFixed(2)} bar`, mixture(M[k].mixture), M[k].signal, ms(M[k].tau_s), M[k].sigma.toFixed(2), f(M[k].u)])],
  { x: 0.6, y: 1.6, w: 12.1, colW: [0.4, 1.7, 1.0, 1.1, 3.4, 1.9, 1.3, 0.6, 0.7] });
text(s, [line("Each row is one shock-tube experiment from its data file."),
         line("u is the band around the measured delay that a simulation must hit.", { breakLine: false })],
     { x: 0.6, y: 3.3, w: 12.1, h: 1.2 });
notes(s, "measurements.py -> results/measurements.csv rows " + ["A", "B", "C"].map((k) => M[k].row).join(", "));

// H1 -----------------------------------------------------------------------------------------------------------------
handSlide("By hand: the measurement uncertainty u", [
  line("u = ln(1 + 2σ): the band in ln τ that holds the measured delay ± 2 standard deviations.", { bold: true }),
  line(" "),
  ...["A", "B", "C"].map((k) => eq(`${k}:  u = ln(1 + 2 × ${M[k].sigma.toFixed(2)}) = ln(${(1 + 2 * M[k].sigma).toFixed(2)}) = ${ln(1 + 2 * M[k].sigma).toFixed(4)}`)),
  line(" "),
  line("A simulated delay fits when |ln τ_sim − ln τ_meas| ≤ u, that is, when τ_sim is between τ_meas × e^−u and τ_meas × e^u:"),
  ...["A", "B", "C"].map((k) => eq(`${k}:  ${ms(M[k].tau_s * Math.exp(-M[k].u))} to ${ms(M[k].tau_s * Math.exp(M[k].u))}  (measured ${ms(M[k].tau_s)})`)),
], "measurements.py: uncertainty_2sigma = ln(1 + 2 sigma_relative).");

// 4 -------------------------------------------------------------------------------------------------------------------
s = content("Steps 2 and 3. The reactions and their thermochemistry");
text(s, [
  line("Step 2 keeps the reactions among H, O and the bath gases. Two of them matter most here:", { bold: true }),
  line("H + O2 → O + OH   (chain branching: one H atom gives two radicals)", { color: BLUE, indentLevel: 1 }),
  line("H + O2 + M → HO2   (removes the H atom; M is the collision partner)", { color: RED, indentLevel: 1 }),
  line(" "),
  line("Step 3 sets the enthalpy of formation of each species to its ATcT value in every mechanism.", { bold: true }),
  line("Then every mechanism uses the same equilibrium constants for its reverse rates.", { breakLine: false }),
], { x: 0.6, y: 1.6, w: 12.1, h: 4.5 });
notes(s, "core.py -> results/core/reactions.csv; thermo.py -> ATcT 1.228 enthalpies.");

// 5 -------------------------------------------------------------------------------------------------------------------
s = content("Step 4. The two parameters and their allowed ranges");
const prow = (sym, p, nagy) => [{ text: sym, options: { bold: true } }, `${p.kind}, ${p.key}, ${p.anchor_K.toFixed(0)} K`,
  f(p["Burke H2"]), f(p["Glarborg 2018"]), f(p["GRI-Mech 3.0"]), `${f(p.rule_low)} to ${f(p.rule_high)}`, nagy,
  `${f(p.allowed_low)} to ${f(p.allowed_high)}`];
table(s, [head(["", "Parameter", "Burke", "Glarborg", "GRI", "Rule: lowest − ln 2 to highest + ln 2", "Nagy 2015", "Allowed"]),
  prow("a", PA, "none"), prow("b", PB, `${f(PB.nagy_low)} to ${f(PB.nagy_high)}`)],
  { x: 0.6, y: 1.5, w: 12.1, colW: [0.4, 2.8, 0.95, 1.25, 0.9, 2.2, 1.6, 2.0] });
text(s, [
  line("The table stores ln k, so ÷2 and ×2 on k are −0.693 and +0.693 on ln k."),
  line("Allowed = the wider of the rule and Nagy at each end. For b, Nagy lies inside the rule."),
  line(" "),
  line("As changes from the Burke values:", { bold: true }),
  line(`a ∈ [${f(BURKE.box_low[0])}, ${fs_(BURKE.box_high[0])}]     b ∈ [${f(BURKE.box_low[1])}, ${fs_(BURKE.box_high[1])}]`,
       { fontSize: 24, color: BLUE, breakLine: false }),
], { x: 0.6, y: 3.6, w: 12.1, h: 3.2 });
notes(s, "parameter_space.py -> results/parameters/parameters.csv rows 25 (a) and 35 (b).");

// H2 -----------------------------------------------------------------------------------------------------------------
{
  const pubs = (p) => [p["Burke H2"], p["Glarborg 2018"], p["GRI-Mech 3.0"]];
  const ruleLines = (sym, p) => { const lo = Math.min(...pubs(p)), hi = Math.max(...pubs(p)); return [
    line(`${sym}: published ${pubs(p).map((v) => f(v)).join(", ")} (Burke, Glarborg, GRI)`, { bold: true }),
    eq(`  rule: lowest − ln 2 = ${f(lo)} − 0.693 = ${f(lo - Math.LN2)};  highest + ln 2 = ${f(hi)} + 0.693 = ${f(hi + Math.LN2)}`),
    ...(p.nagy_low === null ? [eq("  Nagy 2015: no range for this rate")] : [
      eq(`  Nagy: centre ± f ln 10 = ${f((p.nagy_low + p.nagy_high) / 2)} ± ${f((p.nagy_high - p.nagy_low) / 2)}  (f = ${((p.nagy_high - p.nagy_low) / 2 / Math.LN10).toFixed(3)}) = ${f(p.nagy_low)} to ${f(p.nagy_high)}`)]),
    eq(`  allowed = lower of the low ends to higher of the high ends = ${f(p.allowed_low)} to ${f(p.allowed_high)}`),
    eq(`  as a change from Burke: ${f(p.allowed_low)} − ${f(p["Burke H2"])} = ${f(p.allowed_low - p["Burke H2"])};  ${f(p.allowed_high)} − ${f(p["Burke H2"])} = ${fs_(p.allowed_high - p["Burke H2"])}`),
    line(" ")]; };
  handSlide("By hand: the allowed ranges of a and b", [...ruleLines("a = ln k0(Ar), H + O2 + M, 1000 K", PA), ...ruleLines("b = ln k, H + O2 → O + OH, 1000 K", PB),
    line(`In k itself: e^${f(PB["Burke H2"])} = ${Math.exp(PB["Burke H2"]).toExponential(3)} cm3/mol/s (Burke k1 at 1000 K).`)],
    "parameter_space.add_allowed_ranges; priors/nagy2015.py gives f(T).");
}

// 6 -------------------------------------------------------------------------------------------------------------------
s = content("Step 4. One anchor value moves the whole k(T) curve");
s.addImage({ path: FIG("fig_anchor_change.png"), x: 0.6, y: 1.4, w: 7.2, h: 4.8, altText: "Change of ln k against T" });
const AC = N.anchor_change;
text(s, [
  line("Change of ln k at any T:", { bold: true }),
  line("Δln k = dα + dn ln T − dε / T", { color: BLUE, fontSize: 22 }),
  line(" "),
  line(`Example: +0.3 at ${N.anchors[0].toFixed(0)} K, 0 at ${N.anchors[1].toFixed(0)} K and ${N.anchors[2].toFixed(0)} K.`),
  line("Three equations give:"),
  line(`dα = ${f(AC.d_alpha)},  dn = ${f(AC.d_n)},  dε = ${f(AC.d_eps, 0)} K`),
  line(" "),
  line(`Check at 1000 K: ${f(AC.d_alpha)} + ${f(AC.d_n)} × 6.908 + ${f(-AC.d_eps / 1000)} = 0.300`, { breakLine: false }),
], { x: 8.1, y: 1.6, w: 4.7, h: 5.0, fontSize: 16 });
notes(s, "parameter_space.arrhenius_offset: basis [1, ln T, -1000/T]; Cantera then changes A, n and Ea.");

// H3 -----------------------------------------------------------------------------------------------------------------
{
  const T = N.anchors, Lg = T.map((t) => ln(t)), I = T.map((t) => 1 / t), D = [0.3, 0, 0];
  const dn = (D[0] - D[1] - (D[1] - D[2])) / ((Lg[0] - Lg[1]) - (Lg[1] - Lg[2]));
  const de = ((Lg[1] - Lg[2]) * dn - (D[1] - D[2])) / (I[1] - I[2]);
  const da = D[2] - Lg[2] * dn + I[2] * de;
  handSlide("By hand: one anchor value moves the whole curve", [
    line("Change at an anchor T: dα + dn ln T − dε / T = Δ. Example: Δ = 0.3 at 1000 K, 0 at the other anchors.", { bold: true }),
    ...T.map((t, k) => eq(`(${k + 1})  dα + ${Lg[k].toFixed(4)} dn − dε / ${t.toFixed(1)} = ${D[k]}`)),
    line("The anchors are at equal steps in 1/T, so (1)−(2) and (2)−(3) have the same dε term:"),
    eq(`(1)−(2): ${(Lg[0] - Lg[1]).toFixed(4)} dn − ${(I[0] - I[1]).toExponential(4)} dε = 0.3`),
    eq(`(2)−(3): ${(Lg[1] - Lg[2]).toFixed(4)} dn − ${(I[1] - I[2]).toExponential(4)} dε = 0`),
    eq(`subtract: ${((Lg[0] - Lg[1]) - (Lg[1] - Lg[2])).toFixed(4)} dn = 0.3   →   dn = ${dn.toFixed(4)}`),
    eq(`from (2)−(3): dε = ${(Lg[1] - Lg[2]).toFixed(4)} × ${dn.toFixed(4)} / ${(I[1] - I[2]).toExponential(4)} = ${de.toFixed(1)} K`),
    eq(`from (3): dα = 0 − ${Lg[2].toFixed(4)} × ${dn.toFixed(4)} + (${de.toFixed(1)}) / ${T[2].toFixed(0)} = ${da.toFixed(4)}`),
    line("Check:"),
    ...T.map((t, k) => eq(`  T = ${t.toFixed(0)} K: ${da.toFixed(4)} + ${Lg[k].toFixed(4)} × ${dn.toFixed(4)} − (${de.toFixed(1)}) / ${t.toFixed(1)} = ${(da + Lg[k] * dn - de / t).toFixed(4)}`)),
  ], "parameter_space.arrhenius_offset solves the same 3 x 3 system with numpy.");
}

// 7 -------------------------------------------------------------------------------------------------------------------
s = content("Steps 5 and 6. Simulate and compute the miss");
const fitCell = (k) => { const r = BURKE.miss[k] / M[k].u; const ok = Math.abs(r) <= 1;
  return { text: ok ? "yes" : "no", options: { bold: true, color: ok ? BLUE : RED } }; };
table(s, [head(["", "Measured τ", "Simulated τ (Burke)", "miss = ln(τ_sim / τ_meas)", "miss / u", "Fits?"]),
  ...["A", "B", "C"].map((k) => [{ text: k, options: { bold: true } }, ms(M[k].tau_s), ms(BURKE.tau_sim_s[k]),
    fs_(BURKE.miss[k]), fs_(BURKE.miss[k] / M[k].u, 2), fitCell(k)])],
  { x: 0.6, y: 1.6, w: 12.1, colW: [0.5, 2.0, 2.6, 3.4, 1.8, 1.8] });
text(s, [line(`At A the published Burke delay is ${(BURKE.tau_sim_s.A / M.A.tau_s).toFixed(1)} times the measured one.`),
         line("At C it is too short. Only B fits.", { breakLine: false })], { x: 0.6, y: 4.0, w: 12.1, h: 1.2 });
notes(s, "simulate.py + fit_test.py -> results/fit_test/Burke_H2.csv. The solver now uses an absolute tolerance of 1e-20 (OH* peaks near Y = 1e-15); at the published point the delays change by at most 0.003 u.");

// H4 -----------------------------------------------------------------------------------------------------------------
handSlide("By hand: the miss of each measurement (Burke)", [
  line("miss = ln(τ_sim / τ_meas); it fits when |miss| / u ≤ 1.", { bold: true }),
  line(" "),
  ...["A", "B", "C"].map((k) => eq(`${k}:  ln(${ms(BURKE.tau_sim_s[k])} / ${ms(M[k].tau_s)}) = ln(${(BURKE.tau_sim_s[k] / M[k].tau_s).toFixed(4)}) = ${fs_(BURKE.miss[k])};   ${fs_(BURKE.miss[k])} / ${M[k].u.toFixed(4)} = ${fs_(BURKE.miss[k] / M[k].u, 2)}  → ${Math.abs(BURKE.miss[k] / M[k].u) <= 1 ? "fits" : "misses"}`)),
], "fit_test.misses: miss = ln(simulated / measured), miss_in_uncertainties = miss / uncertainty_2sigma.");

// 8 -------------------------------------------------------------------------------------------------------------------
s = content("Step 7. Sensitivities: how each delay moves");
table(s, [head(["", "S_a = d ln τ / d a", "S_b = d ln τ / d b", "S_a / S_b"]),
  ...["A", "B", "C"].map((k) => [{ text: k, options: { bold: true } }, fs_(BURKE.S[k][0]), fs_(BURKE.S[k][1]),
    f(BURKE.S[k][0] / BURKE.S[k][1], 2)])],
  { x: 0.6, y: 1.5, w: 6.4, colW: [0.5, 2.2, 2.2, 1.5] });
text(s, [
  line("S = [ln τ(+0.05) − ln τ(−0.05)] / 0.10", { color: BLUE }),
  line(" "),
  line("At A, S_a ≈ −S_b: the delay depends on the ratio of branching to H removal. This is the second explosion limit, 2k1 = k0[M]."),
  line(" "),
  line(`Curvature at A: forward ${f(N.burke_A_forward_backward[0], 2)}, backward ${f(N.burke_A_forward_backward[1], 2)}.`, { breakLine: false }),
], { x: 7.4, y: 1.5, w: 5.4, h: 4.0, fontSize: 16 });
text(s, [
  line("linear_change of a at A = S_a × allowed width / u", { bold: true }),
  line(`= ${f(BURKE.S.A[0])} × ${f(N.width_a)} / ${f(M.A.u)} = ${N.linear_change_a_at_A.toFixed(1)}`, { color: RED, fontSize: 22 }),
  line("Over its allowed range, a can move this delay by 84 measurement uncertainties, so a is active.", { breakLine: false }),
], { x: 0.6, y: 4.2, w: 6.4, h: 2.6, fontSize: 16 });
notes(s, "sensitivities.py -> results/sensitivities/Burke_H2.npz (central, forward, backward).");

// H5 -----------------------------------------------------------------------------------------------------------------
{
  const SD = N.S_detail_A;
  const sLines = (sym, d) => [
    line(`S_${sym} at A: move ${sym} by ±${d.h} and simulate A again`, { bold: true }),
    eq(`  τ(+${d.h}) = ${ms(d.tau_plus)},  τ(−${d.h}) = ${ms(d.tau_minus)}   (τ at the published point ${ms(d.tau0)})`),
    eq(`  S_${sym} = [ln ${(d.tau_plus * 1e3).toFixed(4)} − ln ${(d.tau_minus * 1e3).toFixed(4)}] / (2 × ${d.h}) = (${ln(d.tau_plus * 1e3).toFixed(4)} − ${ln(d.tau_minus * 1e3).toFixed(4)}) / ${(2 * d.h).toFixed(2)} = ${fs_((ln(d.tau_plus) - ln(d.tau_minus)) / (2 * d.h))}`),
    eq(`  forward (ln τ(+h) − ln τ) / h = ${fs_((ln(d.tau_plus) - ln(d.tau0)) / d.h, 2)};  backward = ${fs_((ln(d.tau0) - ln(d.tau_minus)) / d.h, 2)}`),
    line(" ")];
  handSlide("By hand: the sensitivities at A", [...sLines("a", SD.a), ...sLines("b", SD.b),
    line("linear_change of a at A = |S_a| × allowed width / u", { bold: true }),
    eq(`  = ${f(BURKE.S.A[0])} × (${f(PA.allowed_high)} − ${f(PA.allowed_low)}) / ${M.A.u.toFixed(4)} = ${f(BURKE.S.A[0])} × ${f(N.width_a)} / ${M.A.u.toFixed(4)} = ${N.linear_change_a_at_A.toFixed(1)}`),
  ], "sensitivities.py; the delays at +-h are rebuilt from the saved forward and backward differences.");
}

// 9 -------------------------------------------------------------------------------------------------------------------
s = content("The linear model: each measurement becomes a strip");
s.addImage({ path: FIG("fig_strip_A.png"), x: 0.5, y: 1.3, w: 6.3, h: 5.3, altText: "Strip of measurement A in the (a, b) plane" });
text(s, [
  line("Linear form (step 8b fits quadratics instead):", { bold: true }),
  line("ln τ ≈ ln τ_pub + S_a a + S_b b"),
  line(" "),
  line("The test |miss| ≤ u then reads:"),
  ...["A", "B", "C"].map((k, i) => line(`${k}:  ${f(BURKE.S[k][0])} a ${BURKE.S[k][1] < 0 ? "−" : "+"} ${f(Math.abs(BURKE.S[k][1]))} b ∈ ` +
      `[${f(-M[k].u - BURKE.miss[k])}, ${f(M[k].u - BURKE.miss[k])}]`, { color: [RED, BLUE, GREEN][i], fontSize: 17 })),
  line(" "),
  line("Where the ends come from (A):", { bold: true }),
  eq(`u = ln(1 + 2×0.10) = ${f(M.A.u)}`, { fontSize: 13 }),
  eq(`miss_pub = ln(${(BURKE.tau_sim_s.A * 1e3).toFixed(3)} ms / ${(M.A.tau_s * 1e3).toFixed(3)} ms) = ${f(BURKE.miss.A)}`, { fontSize: 13 }),
  eq(`−u ≤ miss_pub + S_a a + S_b b ≤ u`, { fontSize: 13 }),
  eq(`low  = −u − miss_pub = −${f(M.A.u)} − ${f(BURKE.miss.A)} = ${f(-M.A.u - BURKE.miss.A)}`, { fontSize: 13 }),
  eq(`high =  u − miss_pub =  ${f(M.A.u)} − ${f(BURKE.miss.A)} = ${f(M.A.u - BURKE.miss.A)}`, { fontSize: 13 }),
  line(" "),
  line("A alone is a thin diagonal strip: it fixes the ratio of the two rates, not either rate.", { breakLine: false }),
], { x: 7.0, y: 1.5, w: 5.9, h: 5.2, fontSize: 16 });
notes(s, "The linear form uses the step-7 central sensitivities; surrogate.py fits per-point quadratics instead.");

// 10 ------------------------------------------------------------------------------------------------------------------
const W = JSON.parse(fs.readFileSync(path.join(HERE, "hand_example", "workflow.json")));
const NAMES = ["Burke H2", "Glarborg 2018", "GRI-Mech 3.0"];
const SHORT = { "Burke H2": "Burke", "Glarborg 2018": "Glarborg", "GRI-Mech 3.0": "GRI" };
const KEYS = ["A", "B", "C"];
const range = (x, d = 3) => `${f(x[0], d)} to ${f(x[1], d)}`;
s = content("Three mechanisms: GRI has no common point");
s.addImage({ path: FIG("fig_w_gri_conflict.png"), x: 0.5, y: 1.3, w: 6.3, h: 5.3, altText: "The three strips of GRI-Mech 3.0" });
text(s, [
  line("In Burke and Glarborg the three strips meet:", { bold: true }),
  line(`Burke a ∈ [${f(BURKE.range_a[0])}, ${f(BURKE.range_a[1])}], Glarborg a ∈ [${f(GLAR.range_a[0])}, ${f(GLAR.range_a[1])}].`),
  line(" "),
  line("In GRI-Mech 3.0 they do not (left):", { bold: true, color: RED }),
  line(`its delay at A is ${(GRI.miss.A / M.A.u).toFixed(1)} u too long, and S_a there is only ${f(GRI.S.A[0], 2)} (Burke ${f(BURKE.S.A[0], 2)}).`),
  line(`The best point still misses by ${GRI.best_largest_miss.value.toFixed(2)} u.`),
  line(" "),
  line("The data, as stated, do not fit together in every mechanism. Option B (an increase of the uncertainties) and option C (a Bayesian posterior) treat this.", { breakLine: false }),
], { x: 7.0, y: 1.5, w: 5.9, h: 5.2, fontSize: 16 });
notes(s, "Linear model of step 7 for each mechanism; hand_example_numbers.py.");

// 11 ------------------------------------------------------------------------------------------------------------------
s = content("Step 8a (B). The smallest increase of each mechanism");
s.addImage({ path: FIG("fig_w_minimal.png"), x: 0.5, y: 1.3, w: 6.3, h: 5.3, altText: "GRI bands with the smallest increase" });
text(s, [
  line("One linear program for each mechanism:", { bold: true }),
  line("minimise r_A + r_B + r_C with |miss_i + S_i·step| ≤ u_i (1 + r_i)", { color: BLUE }),
], { x: 7.0, y: 1.5, w: 5.9, h: 1.0, fontSize: 16 });
table(s, [head(["r_i (u)", "A", "B", "C", "Sum"]),
  ...NAMES.map((n) => [{ text: SHORT[n], options: { bold: true } }, ...KEYS.map((k) => W.increase[n][k].toFixed(2)),
    KEYS.reduce((t, k) => t + W.increase[n][k], 0).toFixed(2)])],
  { x: 7.0, y: 2.6, w: 5.9, colW: [1.3, 1.15, 1.15, 1.15, 1.15] });
text(s, [
  line("Burke and Glarborg need no increase. Only GRI does, and its increase stays in GRI."),
  line(" "),
  line("With its r_i the GRI bands only touch (left, dashed: the stated u): its feasible set is one point, and every range would have zero width.", { color: RED, breakLine: false }),
], { x: 7.0, y: 4.2, w: 5.9, h: 2.6, fontSize: 16 });
notes(s, "start_point.py does the same for each mechanism with sequential linear programming and direct simulation; hand_example_workflow.py.");

// H7 -----------------------------------------------------------------------------------------------------------------
{
  const g = GRI, st = W.start["GRI-Mech 3.0"];
  const bSolved = (-M.B.u - g.miss.B - g.S.B[0] * st[0]) / g.S.B[1];
  const at = (k) => g.miss[k] + g.S[k][0] * st[0] + g.S[k][1] * bSolved;
  handSlide("By hand: GRI's smallest increase", [
    line("The linear program puts GRI's point where two limits meet: a at its allowed low end, and B on its lower edge.", { bold: true }),
    eq(`a = ${f(g.box_low[0])}   (allowed low end of a in GRI)`),
    eq(`B on its lower edge:  ${f(g.miss.B)} + ${f(g.S.B[0])} a ${g.S.B[1] < 0 ? "−" : "+"} ${f(Math.abs(g.S.B[1]))} b = −${M.B.u.toFixed(4)}`),
    eq(`  b = (−${M.B.u.toFixed(4)} − ${f(g.miss.B)} − ${par(g.S.B[0])}×${par(st[0])}) / ${par(g.S.B[1])} = ${f(bSolved)}`),
    line("The misses there, and the increase each needs: r = max(0, |miss| / u − 1). The band is |miss| ≤ u, so a miss of −1.00 u sits on the edge just as +1.00 u does; r is never negative.", { breakLine: true }),
    ...["A", "B", "C"].map((k) => eq(`${k}: ${f(g.miss[k])} + ${par(g.S[k][0])}×${par(st[0])} + ${par(g.S[k][1])}×${par(bSolved)} = ${fs_(at(k))};  /u = ${fs_(at(k) / M[k].u, 2)};  r = max(0, ${Math.abs(at(k) / M[k].u).toFixed(2)} − 1) = ${Math.max(0, Math.abs(at(k) / M[k].u) - 1).toFixed(2)}`)),
    line(" "),
    line(`Why there: A's miss has ${par(g.S.A[0])} a and ${par(g.S.A[1])} b, so lowering A needs a lower a (a is already at its allowed end) or a higher b. A higher b lowers B's miss (${par(g.S.B[1])} b) below its band and makes C's miss (${par(g.S.C[1])} b) more negative. So no move lowers the total increase; the linear program checks every other choice.`, { color: BLUE }),
    eq(`b + 0.01: r_A ${fs_(g.S.A[1] * 0.01 / M.A.u)}, r_B ${fs_(-g.S.B[1] * 0.01 / M.B.u)}, r_C ${fs_(-g.S.C[1] * 0.01 / M.C.u)}  →  total ${fs_((g.S.A[1] / M.A.u - g.S.B[1] / M.B.u - g.S.C[1] / M.C.u) * 0.01)}`, { breakLine: false }),
  ], "start_point.linear_program (scipy linprog, HiGHS); the same point in hand_example_workflow.mechanism_increase.");
}

// 12 ------------------------------------------------------------------------------------------------------------------
const G = "GRI-Mech 3.0";
const bandG = (k) => 1 + W.increase_with_margin[G][k];
s = content("Step 8a (B). The margin of one u per increased point");
s.addImage({ path: FIG("fig_w_margin.png"), x: 0.5, y: 1.3, w: 6.3, h: 5.3, altText: "GRI bands with the margin" });
text(s, [
  line("A point with r_i > 0 gets one more measurement uncertainty:", { bold: true }),
  line("|miss_i| ≤ u_i (2 + r_i)", { color: BLUE, fontSize: 22 }),
  line(" "),
  line(`GRI band half-widths: A ${bandG("A").toFixed(2)} u, B ${bandG("B").toFixed(2)} u (no increase), C ${bandG("C").toFixed(2)} u.`),
  line("Burke and Glarborg keep u for every point."),
  line(" "),
  line("The point is placed at its least-conflicting value and keeps ± u around it. The feasible set (grey) now has area, so the ranges have width."),
  line("Dashed: the bands of the smallest increase.", { breakLine: false }),
], { x: 7.0, y: 1.5, w: 5.9, h: 5.2, fontSize: 16 });
notes(s, "start_point.MARGIN = 1; steps 8a (region), 9B and 10B use u (2 + r) for the points with r > 0.");

// H8 -----------------------------------------------------------------------------------------------------------------
handSlide("By hand: the band of each point with the margin", [
  line("Half-width of the band: u (1 + r) without the margin, u (2 + r) with it, for a point with r > 0. A point with r = 0 keeps u.", { bold: true }),
  line(" "),
  ...NAMES.flatMap((n) => [line(SHORT[n], { bold: true }), ...KEYS.map((k) => { const r = W.increase[n][k]; return r > 0
    ? eq(`  ${k}: r = ${r.toFixed(2)};  ${M[k].u.toFixed(4)} × (1 + ${r.toFixed(2)}) = ${(M[k].u * (1 + r)).toFixed(4)};  with the margin ${M[k].u.toFixed(4)} × (2 + ${r.toFixed(2)}) = ${(M[k].u * (2 + r)).toFixed(4)}`)
    : eq(`  ${k}: r = 0;  half-width u = ${M[k].u.toFixed(4)}`); })]),
], "start_point.MARGIN = 1: increase_with_margin = r + 1 for r > 0.");

// 13 ------------------------------------------------------------------------------------------------------------------
const share = (n, k) => { const R = W.region[n]; return (R.region[k][1] - R.region[k][0]) / (R.allowed[k][1] - R.allowed[k][0]); };
s = content("Step 8a. The start point and the axis region");
table(s, [head(["", "Start (a, b)", "B range of a", "C interval of a", "Region of a", "Allowed a"]),
  ...NAMES.map((n) => { const R = W.region[n]; return [{ text: SHORT[n], options: { bold: true } },
    `${f(W.start[n][0], 2)}, ${f(W.start[n][1], 2)}`, range(R.b[0], 2), range(R.c[0], 2), range(R.region[0], 2), range(R.allowed[0], 2)]; })],
  { x: 0.6, y: 1.5, w: 12.1, colW: [1.4, 2.0, 2.2, 2.2, 2.2, 2.1] });
text(s, [
  line("Region = the wider of the B range and the C interval (99.9 %), × 1.5 about its middle, cut to the allowed box.", { bold: true }),
  line(" "),
  line(`The region of a covers ${NAMES.map((n) => `${SHORT[n]} ${(100 * share(n, 0)).toFixed(0)} %`).join(", ")} of the allowed width.`),
  line("The C interval sets it: along the diagonal ridge of the strips, the data say little, so the interval is long.", { indentLevel: 1 }),
  line("Values are changes from each mechanism's published value (ln k).", { breakLine: false }),
], { x: 0.6, y: 3.6, w: 12.1, h: 3.0, fontSize: 16 });
notes(s, "start_point.region: B range by linear programs with the margin; C interval from a Gaussian with sigma = lambda u / 2.");

// 14 ------------------------------------------------------------------------------------------------------------------
const RG = W.ridge, DIM = W.dimensions, SU = W.surrogate;
s = content("Step 8b. The ridge directions, by hand (Burke)");
s.addImage({ path: FIG("fig_w_ridge_directions.png"), x: 0.5, y: 1.3, w: 6.3, h: 5.3, altText: "Stiff and sloppy directions at the start point" });
text(s, [
  line("1. Scale each sensitivity to u per allowed width:", { bold: true }),
  line("M_i,j = S_i,j × width_j / u_i   (the linear_change of step 7)"),
], { x: 7.0, y: 1.4, w: 5.9, h: 0.9, fontSize: 15 });
table(s, [head(["M", "a", "b"]), ...KEYS.map((k, i) => [{ text: k, options: { bold: true, color: [RED, BLUE, GREEN][i] } },
  RG.M[i][0].toFixed(1), RG.M[i][1].toFixed(1)])], { x: 7.0, y: 2.35, w: 3.0, colW: [0.8, 1.1, 1.1], fontSize: 14 });
text(s, [
  line("2. Its singular value decomposition gives two directions:", { bold: true }),
  line(`stiff (${f(RG.Vt[0][0], 2)}, ${f(RG.Vt[0][1], 2)}): ${RG.singular[0].toFixed(0)} u per width`, { color: RED }),
  line("a down, b up: it changes k1 / k0[M], the explosion limit at A.", { indentLevel: 1 }),
  line(`sloppy (${f(RG.Vt[1][0], 2)}, ${f(RG.Vt[1][1], 2)}): ${RG.singular[1].toFixed(1)} u per width`, { color: BLUE }),
  line("a and b up together: the ratio stays, so A hardly moves.", { indentLevel: 1, breakLine: false }),
], { x: 7.0, y: 3.85, w: 5.9, h: 3.0, fontSize: 15 });
notes(s, "start_point.ridge_region: numpy SVD of diag(1/u) S diag(allowed width); the rows of Vt are the directions z.");

// H9 -----------------------------------------------------------------------------------------------------------------
{
  const Mx = RG.M, p = Mx.reduce((t, r) => t + sq(r[0]), 0), q = Mx.reduce((t, r) => t + r[0] * r[1], 0), r2 = Mx.reduce((t, r) => t + sq(r[1]), 0);
  const mid = (p + r2) / 2, rad = Math.sqrt(sq((p - r2) / 2) + sq(q)), l1 = mid + rad, l2 = mid - rad;
  const vec = (l) => { const v = [q, l - p], n = Math.hypot(...v); return v.map((x) => x / n); };
  const [v1, v2] = [vec(l1), vec(l2)];
  handSlide("By hand: the singular values and directions", [
    line("The singular values of M are the square roots of the eigenvalues of the 2 × 2 matrix MᵀM.", { bold: true }),
    eq(`MᵀM = [[Σ M_a², Σ M_a M_b], [Σ M_a M_b, Σ M_b²]]`),
    eq(`Σ M_a²    = ${Mx.map((r) => r[0].toFixed(2) + "²").join(" + ")} = ${p.toFixed(1)}`),
    eq(`Σ M_a M_b = ${Mx.map((r) => `${r[0].toFixed(2)}×(${r[1].toFixed(2)})`).join(" + ")} = ${q.toFixed(1)}`),
    eq(`Σ M_b²    = ${Mx.map((r) => `(${r[1].toFixed(2)})²`).join(" + ")} = ${r2.toFixed(1)}`),
    line("Eigenvalues: λ = (p + r)/2 ± √(((p − r)/2)² + q²):"),
    eq(`λ = ${mid.toFixed(1)} ± √(${sq((p - r2) / 2).toFixed(1)} + ${sq(q).toFixed(1)}) = ${mid.toFixed(1)} ± ${rad.toFixed(1)}  →  λ1 = ${l1.toFixed(1)}, λ2 = ${l2.toFixed(2)}`),
    eq(`σ1 = √λ1 = ${Math.sqrt(l1).toFixed(2)};  σ2 = √λ2 = ${Math.sqrt(Math.max(l2, 0)).toFixed(2)}`),
    line("Directions: the eigenvector (q, λ − p), divided by its length:"),
    eq(`stiff  (${q.toFixed(1)}, ${(l1 - p).toFixed(1)}) / ${Math.hypot(q, l1 - p).toFixed(1)} = (${v1[0].toFixed(3)}, ${v1[1].toFixed(3)})   (sign is free)`),
    eq(`sloppy (${q.toFixed(1)}, ${(l2 - p).toFixed(1)}) / ${Math.hypot(q, l2 - p).toFixed(1)} = (${v2[0].toFixed(3)}, ${v2[1].toFixed(3)})`),
    line(`numpy gives σ = ${RG.singular.map((v) => v.toFixed(2)).join(", ")} and the directions (${RG.Vt[0].map((v) => v.toFixed(3)).join(", ")}), (${RG.Vt[1].map((v) => v.toFixed(3)).join(", ")}): the same up to the sign.`, { color: BLUE, breakLine: false }),
  ], "start_point.ridge_region: numpy.linalg.svd of diag(1/u) S diag(width).", { fontSize: 14 });
}

// 14b -----------------------------------------------------------------------------------------------------------------
s = content("Step 8b. The ridge region: narrow across, long along");
s.addImage({ path: FIG("fig_w_ridge_region.png"), x: 0.5, y: 1.3, w: 6.3, h: 5.3, altText: "Ridge region against the axis region" });
text(s, [
  line("3. In the new coordinates z = Vt (step / width), take for each direction the wider of the B extent and the C interval, × 1.5, and cut it to the allowed box:", { bold: true }),
  line(`stiff z: ${f(RG.z_low[0], 3)} to ${f(RG.z_high[0], 3)} widths`, { color: RED }),
  line(`sloppy z: ${f(RG.z_low[1], 2)} to ${f(RG.z_high[1], 2)} widths`, { color: BLUE }),
  line(" "),
  line(`The ridge region (grey) covers ${(100 * RG.share_ridge).toFixed(0)} % of the allowed box; the axis region (dotted) ${(100 * RG.share_axis).toFixed(0)} %.`),
  line("The axis region is a box around a diagonal ridge, so it also holds the far side of the explosion limit. The ridge region does not.", { breakLine: false }),
], { x: 7.0, y: 1.5, w: 5.9, h: 5.2, fontSize: 15 });
notes(s, "ridge_<mechanism>.npz of step 8a holds Vt, z_low and z_high; surrogate.py --region-shape ridge samples it.");

// H10 ----------------------------------------------------------------------------------------------------------------
{
  const D = RG.detail;
  const sl = handSlide("By hand: the extent of the ridge region along each direction", [
    line("z_k = direction_k · (step from the start point) / width. For each direction:", { bold: true }),
  ], "start_point.b_extents (two linear programs per direction), start_point.gaussian_c, start_point.widened; surrogate.ridge_frame cuts z to the box.",
    { h: 0.6 });
  table(sl, [head(["", "B extent (linear programs)", "C interval (±3.29 sd)", "Wider of the two", "× 1.5 about the middle", "z range of the box", "Region"]),
    ...[0, 1].map((k) => [k === 0 ? "stiff" : "sloppy", range(D.b_ext[k]), range(D.c_ext[k]),
      range([Math.min(D.b_ext[k][0], D.c_ext[k][0]), Math.max(D.b_ext[k][1], D.c_ext[k][1])]),
      range([D.widened[0][k], D.widened[1][k]]), range([D.box_range[0][k], D.box_range[1][k]]),
      { text: range([RG.z_low[k], RG.z_high[k]]), options: { bold: true } }])],
    { x: 0.6, y: 2.0, w: 12.1, colW: [0.9, 1.95, 1.95, 1.8, 1.85, 1.8, 1.85], fontSize: 13 });
  const k = 0, lo = Math.min(D.b_ext[k][0], D.c_ext[k][0]), hi = Math.max(D.b_ext[k][1], D.c_ext[k][1]);
  text(sl, [
    line("Stiff row, step by step:", { bold: true }),
    eq(`wider: low = min(${f(D.b_ext[k][0], 4)}, ${f(D.c_ext[k][0], 4)}) = ${f(lo, 4)};  high = max(${f(D.b_ext[k][1], 4)}, ${f(D.c_ext[k][1], 4)}) = ${f(hi, 4)}`),
    eq(`middle = (${f(lo, 4)} + ${f(hi, 4)}) / 2 = ${f((lo + hi) / 2, 4)};  half = 1.5 × (${f(hi, 4)} − (${f(lo, 4)})) / 2 = ${f(0.75 * (hi - lo), 4)}`),
    eq(`× 1.5: ${f((lo + hi) / 2 - 0.75 * (hi - lo), 4)} to ${f((lo + hi) / 2 + 0.75 * (hi - lo), 4)}; the box allows ${range([D.box_range[0][k], D.box_range[1][k]], 4)}, so it stays`),
    line(`C: λ at the start point = max(1, |miss| / (u/2)) = ${D.lambda.map((v) => v.toFixed(2)).join(", ")} (A, B, C); the Gaussian has precision SᵀWS + diag(1/width²), and its interval is the centre ± 3.29 sd.`),
    line(`Sloppy row: the C interval (${range(D.c_ext[1], 2)}) × 1.5 reaches ${f(D.widened[0][1], 2)}, but the allowed box allows only ${f(D.box_range[0][1], 2)}, so the region starts there.`, { breakLine: false }),
  ], { x: 0.6, y: 3.6, w: 12.1, h: 3.3, fontSize: 14 });
}

// 14c -----------------------------------------------------------------------------------------------------------------
s = content("Step 8b. Surrogates in three regions (Burke)");
s.addImage({ path: FIG("fig_w_surrogate.png"), x: 0.4, y: 1.25, w: 12.5, h: 4.03, altText: "Surrogate against direct simulation in three regions, measurement A" });
const SC = ["box", "axis", "ridge"], SN = { box: "allowed box", axis: "axis region", ridge: "ridge region" };
table(s, [head(["", "Spread of ln τ at A (u)", "Held-back error A (u)", "B (u)", "C (u)"]),
  ...SC.map((c) => [SN[c], SU[c].ln_tau_range_u.A.toFixed(1),
    ...KEYS.map((k) => ({ text: SU[c].held_back_error_u[k] < 0.01 ? SU[c].held_back_error_u[k].toExponential(0) : SU[c].held_back_error_u[k].toFixed(2),
      options: { bold: true, color: SU[c].held_back_error_u[k] > 0.1 ? RED : BLUE } }))])],
  { x: 0.6, y: 5.5, w: 8.6, colW: [1.8, 2.4, 2.0, 1.2, 1.2], fontSize: 13 });
text(s, [line("Limit 0.1 u. Only the ridge region passes at A: there ln τ spans 6 u, and a quadratic follows it.", { bold: true, breakLine: false })],
  { x: 9.4, y: 5.5, w: 3.5, h: 1.4, fontSize: 14 });
notes(s, "Every 5th sample held back; a quadratic in (a, b) with 6 terms fitted to 32 samples.");

// H11 ----------------------------------------------------------------------------------------------------------------
{
  const A_ = SU.ridge.A_detail, c = A_.coefficients, z = A_.worst_z;
  const terms = [c[0], c[1] * z[0], c[2] * z[1], c[3] * z[0] * z[0], c[4] * z[1] * z[1], c[5] * z[0] * z[1]];
  handSlide("By hand: the surrogate of A in the ridge region", [
    line("The quadratic is fitted by least squares to 32 samples (6 coefficients). In the scaled coordinates z = (x − mean) / sd:", { bold: true }),
    eq(`ln τ_A ≈ ${f(c[0])} ${fs_(c[1])} z_a ${fs_(c[2])} z_b ${fs_(c[3])} z_a² ${fs_(c[4])} z_b² ${fs_(c[5])} z_a z_b`),
    eq(`mean (a, b) = (${f(A_.mean[0])}, ${f(A_.mean[1])}),  sd = (${f(A_.std[0])}, ${f(A_.std[1])})`),
    line(" "),
    line("Check it at the held-back sample with the largest error:", { bold: true }),
    eq(`x = (${f(A_.worst_x[0])}, ${f(A_.worst_x[1])})  →  z = ((${f(A_.worst_x[0])} − (${f(A_.mean[0])})) / ${f(A_.std[0])}, ...) = (${f(z[0])}, ${f(z[1])})`),
    eq(`terms: ${terms.map((t) => fs_(t, 4)).join("  ")}`),
    eq(`sum = ${f(A_.worst_predicted, 4)}  (surrogate);  direct simulation ${f(A_.worst_direct, 4)}`),
    eq(`error = |${f(A_.worst_predicted, 4)} − (${f(A_.worst_direct, 4)})| / u = ${Math.abs(A_.worst_predicted - A_.worst_direct).toFixed(4)} / ${A_.u.toFixed(4)} = ${(Math.abs(A_.worst_predicted - A_.worst_direct) / A_.u).toFixed(3)} u  (limit 0.1)`, { bold: true }),
  ], "surrogate.fit fits the same quadratic with numpy lstsq; the deck example uses z = (x - mean) / sd of the samples.");
}

// 14d -----------------------------------------------------------------------------------------------------------------
s = content("Step 8b. Rejection fails in many dimensions");
table(s, [head(["Active parameters", "Region", "Rejection: kept fraction of the drawn samples"]),
  ["2", "this example", RG.kept_fraction_2.toFixed(2)],
  [DIM.test ? String(DIM.test.parameters) : "15", "step 8a laptop test, Burke", DIM.test ? DIM.test.kept_fraction.toExponential(1) : "not computed"],
  [String(DIM.full.parameters), "all active parameters, Burke (linear model)", { text: DIM.full.kept_fraction === 0 ? "0 of 1 000 000" : DIM.full.kept_fraction.toExponential(1), options: { bold: true, color: RED } }]],
  { x: 0.6, y: 1.5, w: 12.1, colW: [2.4, 4.6, 5.1] });
text(s, [
  line("Rejection draws uniform points in the z box and keeps those inside the allowed box.", { bold: true }),
  line("Each direction of the z box mixes all the parameters. In many dimensions almost every point leaves the allowed box along some parameter, so the kept fraction falls very fast."),
  line(" "),
  line(`With ${DIM.full.parameters} parameters (${DIM.full.stiff_directions} of them stiff directions), rejection gives nothing. Hit-and-run gives 300 samples in ${DIM.full.hit_and_run_seconds_300.toFixed(0)} s, all inside the region.`, { color: BLUE, bold: true, breakLine: false }),
], { x: 0.6, y: 3.6, w: 12.1, h: 3.0, fontSize: 17 });
notes(s, "surrogate.py --sampler auto: hit-and-run when a trial of 2^14 rejection points keeps less than 1e-3.");

// 14e -----------------------------------------------------------------------------------------------------------------
s = content("Step 8b. Hit-and-run, step by step");
s.addImage({ path: FIG("fig_w_hit_and_run.png"), x: 0.5, y: 1.3, w: 6.3, h: 5.3, altText: "Ten steps of hit-and-run" });
text(s, [
  line("The region is a set of linear limits: A x ≤ b (the allowed box and the z box).", { bold: true }),
  line("1. Start at the Chebyshev centre: the centre of the largest ball inside (one linear program).", { breakLine: true }),
  line("2. Take a random direction d.", { breakLine: true }),
  line("3. Chord: for each limit, solve a_i·(x + t d) = b_i; the nearest t on each side gives the ends (grey lines).", { breakLine: true }),
  line("4. Jump to a uniform point on the chord (blue arrows).", { breakLine: true }),
  line("5. Repeat; keep every 10 n-th point (n = number of parameters).", { breakLine: true }),
  line(" "),
  line("No step leaves the region, so no sample is lost. Most chords cross the thin ridge, so the walk moves along it slowly: this is why only every 10 n-th point is kept.", { color: BLUE }),
  line("The held-back samples come from an independent chain (another seed), so none of them is a near neighbour of a fitted sample.", { bold: true, breakLine: false }),
], { x: 7.0, y: 1.4, w: 5.9, h: 5.4, fontSize: 14 });
notes(s, "surrogate.hit_and_run and surrogate.chebyshev_centre; burn-in 10 thins; fitted chain seed 8, held-back chain seed 9.");

// H12 ----------------------------------------------------------------------------------------------------------------
{
  const F = RG.first_step;
  handSlide("By hand: one step of hit-and-run", [
    line("Step 1 of the walk on the previous slide:", { bold: true }),
    eq(`current point x = (${f(F.p[0], 4)}, ${f(F.p[1], 4)})   (the Chebyshev centre)`),
    eq(`random direction d = (${f(F.d[0], 4)}, ${f(F.d[1], 4)})`),
    line("For each limit a_i · x ≤ b_i, the line x + t d meets it at t = (b_i − a_i · x) / (a_i · d):"),
    eq(`nearest forward (t > 0): t_high = ${f(F.t_high, 4)}   at the limit "${F.limit_high}"`),
    eq(`nearest backward (t < 0): t_low = ${f(F.t_low, 4)}   at the limit "${F.limit_low}"`),
    eq(`draw t uniformly in [${f(F.t_low, 4)}, ${f(F.t_high, 4)}]: t = ${f(F.t, 4)}`),
    eq(`new point = x + t d = (${f(F.p[0], 4)} + ${f(F.t, 4)}×(${f(F.d[0], 4)}), ${f(F.p[1], 4)} + ${f(F.t, 4)}×(${f(F.d[1], 4)})) = (${f(F.p_new[0], 4)}, ${f(F.p_new[1], 4)})`),
    line(" "),
    line(`The limits are the allowed box (4) and the z box (4). The Chebyshev centre comes from one linear program: the largest ball inside has radius ${RG.chebyshev_radius.toFixed(4)}.`, { breakLine: false }),
  ], "surrogate.hit_and_run does exactly this, n = number of parameters, and keeps every 10 n-th point.");
}

// 14f -----------------------------------------------------------------------------------------------------------------
s = content("Step 8b. Hit-and-run matches exact samples");
s.addImage({ path: FIG("fig_w_samplers.png"), x: 0.5, y: 1.3, w: 8.4, h: 4.0, altText: "Rejection and hit-and-run samples" });
text(s, [
  line("Where rejection still works (here, 2 parameters), compare the two:", { bold: true }),
  line(`largest difference of the marginal distributions: ${RG.marginal_distance.toFixed(2)} (300 samples each).`),
  line(" "),
  line("check_surrogate.py does the same on a known region (a cube cut by a slanted slab, 4000 samples): 0.030, limit 0.05.", { breakLine: false }),
], { x: 9.1, y: 1.4, w: 3.8, h: 5.0, fontSize: 15 });
text(s, [line("Hit-and-run points are random, not Sobol, so they cover the region less evenly. A least-squares quadratic with 3 samples per term does not need Sobol's even cover.", { breakLine: false })],
  { x: 0.6, y: 5.5, w: 8.3, h: 1.2, fontSize: 15 });
notes(s, "Kolmogorov-Smirnov distance of each parameter's marginal distribution.");

// 14g (only when the real step-8b comparison exists) -----------------------------------------------------------------
const REAL = path.join(HERE, "hand_example", "real_8b.json");
if (fs.existsSync(REAL)) {
  const R8 = JSON.parse(fs.readFileSync(REAL));
  s = content("Step 8b on the real data: axis against ridge region");
  const cell = (v, bad) => ({ text: v, options: { bold: true, color: bad ? RED : BLUE } });
  table(s, [head(["", "Region", "Samples", "Sampler (kept)", "Held-back error: largest / median (u)", "Above 0.1 u", "Start point (u)"]),
    ...NAMES.flatMap((n) => ["axis", "ridge"].map((shape, k) => { const r = R8[n][shape]; return [
      k === 0 ? { text: SHORT[n], options: { bold: true } } : "", shape, String(r.samples),
      `${r.sampler} (${r.kept_fraction.toExponential(1)})`,
      cell(`${r.held_back_largest.toFixed(2)} / ${r.held_back_median.toFixed(3)}`, r.held_back_largest > 0.1),
      cell(`${r.above_limit} of ${r.measurements}`, r.above_limit > 0), cell(r.start_point_largest.toFixed(2), r.start_point_largest > 0.1)]; }))],
    { x: 0.6, y: 1.5, w: 12.1, colW: [1.3, 0.9, 1.1, 2.0, 3.1, 1.6, 2.1], fontSize: 13 });
  const worst = NAMES.map((n) => `${SHORT[n]} ridge: ` + (Object.entries(R8[n].ridge.worst_sources).map(([k, v]) => `${k.replace("_", " ")} ${v}`).join(", ") || "none")).join("; ");
  text(s, [
    line("Laptop test: 10 to 15 active parameters per mechanism, the regions of step 8a, every 5th sample held back.", { bold: true }),
    line(`Sources with the most measurements above the limit — ${worst}.`, { breakLine: false }),
  ], { x: 0.6, y: 5.0, w: 12.1, h: 1.8, fontSize: 15 });
  notes(s, "real_8b_numbers.py from results/surrogate_test (axis) and results/surrogate_test_ridge (ridge): *_surrogates.npz and check.csv.");
}

// 15 ------------------------------------------------------------------------------------------------------------------
s = content("Step 9B. Verified ranges with the increased uncertainties");
s.addImage({ path: FIG("fig_w_burke_B.png"), x: 0.5, y: 1.3, w: 6.3, h: 5.3, altText: "Burke feasible set" });
const worstOf = (n) => { let best = { v: 0, k: "" };
  for (const e of Object.values(W.direct_ends[n])) for (const [k, v] of Object.entries(e)) if (Math.abs(v.direct) > best.v) best = { v: Math.abs(v.direct), k };
  return best; };
table(s, [head(["", "a (change)", "b (change)", "Worst direct miss"]),
  ...NAMES.map((n) => { const w = worstOf(n); return [{ text: SHORT[n], options: { bold: true } }, range(W.verified[n].a, 2), range(W.verified[n].b, 2),
    { text: `${w.v.toFixed(2)} (${w.k})`, options: { bold: true, color: w.v > 1 ? RED : BLUE } }]; })],
  { x: 7.0, y: 1.5, w: 5.9, colW: [1.2, 1.6, 1.6, 1.5] });
text(s, [
  line("Each end is a corner of the grey set (Burke, left)."),
  line(" "),
  line("Direct simulation of each end, in units of the increased uncertainty: blue dots fit, red crosses miss.", { bold: true }),
  line("Where the linear model is wrong (A near the explosion limit), an end misses in direct simulation. Step 9B then moves that end inward until it fits.", { color: RED, breakLine: false }),
], { x: 7.0, y: 3.4, w: 5.9, h: 3.4, fontSize: 16 });
notes(s, "verified_ranges.py: SLSQP on the surrogates with u (2 + r) for increased points; each end then simulated directly.");

// H6 -----------------------------------------------------------------------------------------------------------------
{
  const half = KEYS.map((k) => M[k].u * (1 + W.increase_with_margin["Burke H2"][k]));
  const cs = corners(BURKE, half, BURKE.box_low, BURKE.box_high);
  const lowC = cs.reduce((m, c) => (c.x[0] < m.x[0] ? c : m)), highC = cs.reduce((m, c) => (c.x[0] > m.x[0] ? c : m));
  const D = W.direct_ends["Burke H2"];
  handSlide("By hand: the verified range of a in Burke", [
    line("Burke needs no increase, so each band is ± u. The lowest and the highest a are corners of the set: two limit lines meet there.", { bold: true }),
    ...cramerLines("Low end", lowC), ...cramerLines("High end", highC),
    line("Direct simulation of the two ends (miss / increased u):", { bold: true }),
    eq(`low end:  A ${fs_(D.a_low.A.direct, 2)}, B ${fs_(D.a_low.B.direct, 2)}, C ${fs_(D.a_low.C.direct, 2)};  high end: A ${fs_(D.a_high.A.direct, 2)}, B ${fs_(D.a_high.B.direct, 2)}, C ${fs_(D.a_high.C.direct, 2)}`),
  ], "verified_ranges.py solves the same with SLSQP on the surrogates; every pair of limits is tried here and the corners inside the set kept.", { fontSize: 13 });
}

// 16 ------------------------------------------------------------------------------------------------------------------
s = content("Step 10B. Proven ranges: an outer bound");
s.addImage({ path: FIG("fig_w_proven.png"), x: 0.5, y: 1.3, w: 6.3, h: 5.3, altText: "Burke set and its proven outline" });
table(s, [head(["", "Verified a", "Proven a", "Verified b", "Proven b"]),
  ...NAMES.map((n) => [{ text: SHORT[n], options: { bold: true } }, range(W.verified[n].a, 2), range(W.proven[n].a, 2),
    range(W.verified[n].b, 2), range(W.proven[n].b, 2)])],
  { x: 6.9, y: 1.5, w: 6.2, colW: [0.9, 1.325, 1.325, 1.325, 1.325], fontSize: 12 });
text(s, [
  line("Each increased uncertainty is made wider by the surrogate error e (here 0.1 u, the limit of step 8b): dashed outline.", { bold: true }),
  line(" "),
  line("No point outside the outline can fit, even if the surrogate is wrong by e everywhere. The verified range lies inside the proven range.", { breakLine: false }),
], { x: 7.0, y: 3.9, w: 5.9, h: 2.9, fontSize: 16 });
notes(s, "proven_ranges.py solves this with a convex (semidefinite) relaxation for quadratic surrogates.");

// H13 ----------------------------------------------------------------------------------------------------------------
{
  const half = KEYS.map((k) => M[k].u * (1 + W.increase_with_margin["Burke H2"][k]) + 0.1 * M[k].u);
  const cs = corners(BURKE, half, BURKE.box_low, BURKE.box_high);
  const lowC = cs.reduce((m, c) => (c.x[0] < m.x[0] ? c : m));
  handSlide("By hand: the proven range widens each band by e", [
    line("Each half-width grows by e = 0.1 u:", { bold: true }),
    ...KEYS.map((k, i) => eq(`${k}: ${M[k].u.toFixed(4)} + 0.1 × ${M[k].u.toFixed(4)} = ${half[i].toFixed(4)}`)),
    ...cramerLines("Proven low end of a", lowC),
    line(`Verified low end ${f(W.verified["Burke H2"].a[0])}, proven ${f(lowC.x[0])}: the proven range is wider, as it must be.`, { color: BLUE, breakLine: false }),
  ], "proven_ranges.py: the same bound with quadratic surrogates, by a convex (semidefinite) relaxation.", { fontSize: 14 });
}

// 17 ------------------------------------------------------------------------------------------------------------------
s = content("Step 9C. The Bayesian posterior");
text(s, [
  line("Likelihood: Gaussian in ln τ with σ_i = λ_s u_i / 2. Each source s has a factor λ_s ≥ 1, prior log-uniform from 1 to 30.", { bold: true }),
  line("Prior of the rates: uniform in the allowed box. Here the posterior is computed exactly on a grid, with each λ integrated out.", { breakLine: false }),
], { x: 0.6, y: 1.4, w: 12.1, h: 1.1, fontSize: 16 });
table(s, [head(["", "λ_A", "λ_B", "λ_C", "95 % interval of a", "95 % interval of b"]),
  ...NAMES.map((n) => { const P = W.posterior[n]; return [{ text: SHORT[n], options: { bold: true } },
    ...KEYS.map((k) => ({ text: P.lambda[k].toFixed(1), options: { color: P.lambda[k] > 4 ? RED : BLACK, bold: P.lambda[k] > 4 } })),
    range(P.a, 2), range(P.b, 2)]; })],
  { x: 0.6, y: 2.7, w: 12.1, colW: [1.5, 1.2, 1.2, 1.2, 3.5, 3.5] });
text(s, [
  line("A conflicts with the other points, so its λ is large (red) and it gets less weight: 1/λ² of its stated weight."),
  line("Each source here has only one point, so λ is weakly fixed and the intervals are wide. In the real data a source has 4 to 143 points.", { breakLine: false }),
], { x: 0.6, y: 4.6, w: 12.1, h: 2.0, fontSize: 16 });
notes(s, "posterior.py (step 9C) samples the same posterior with MCMC on the surrogates; values are changes from each published value.");

// H14 ----------------------------------------------------------------------------------------------------------------
{
  const LK = W.likelihood_at_start;
  handSlide("By hand: the likelihood of option C at one point", [
    line("Burke, at its start point. For one measurement with miss m and σ = λ u / 2:", { bold: true }),
    eq("L(m | λ) = exp(−½ (m / σ)²) / (√(2π) σ)"),
    eq("λ that fits best: λ̂ = max(1, |m| / (u/2))"),
    eq("with λ integrated over its prior (log-uniform, 1 to 30): L(m) = mean of L(m | λ) over equal steps of ln λ"),
    line(" "),
    ...KEYS.map((k) => { const v = LK[k], s1 = v.u / 2; return eq(`${k}: m = ${fs_(v.miss)}, u/2 = ${s1.toFixed(4)}, |m|/(u/2) = ${(Math.abs(v.miss) / s1).toFixed(2)} → λ̂ = ${v.lambda_hat.toFixed(2)};  L(m|1) = exp(−½×${sq(v.miss / s1).toFixed(3)}) / (2.5066×${s1.toFixed(4)}) = ${v.L_lambda_1.toFixed(3)};  L(m) = ${v.L_integrated.toFixed(3)}`); }),
    line(" "),
    line("The posterior at a point (a, b) is the product L_A × L_B × L_C (the prior is flat in the box). The intervals of the result slide sum it over a 251 × 251 grid and read the 2.5 % and 97.5 % points of each parameter.", { breakLine: false }),
  ], "hand_example_workflow.point_likelihood and posterior; posterior.py (step 9C) uses MCMC instead of a grid.", { fontSize: 14 });
}

// 18 ------------------------------------------------------------------------------------------------------------------
s = content("Step 11. Combine the mechanisms");
s.addImage({ path: FIG("fig_w_combine.png"), x: 0.5, y: 1.3, w: 7.2, h: 5.47, altText: "B ranges, C intervals and the overlap" });
const OV = W.overlap, VA = W.verified_absolute;
const setter = (k, end) => NAMES.reduce((best, n) => (end === 0 ? VA[n][k][0] > VA[best][k][0] : VA[n][k][1] < VA[best][k][1]) ? n : best, NAMES[0]);
text(s, [
  line("B: the overlap of the verified ranges (black).", { bold: true }),
  line(OV ? `ln k0(Ar): ${range(OV.a)}` : "empty"),
  line(OV ? `ln k: ${range(OV.b)}` : ""),
  line(OV ? `Low end of ln k0(Ar) from ${SHORT[setter(0, 0)]}, high end from ${SHORT[setter(0, 1)]}.` : ""),
  line(" "),
  line("C: the 95 % intervals of the three mechanisms, side by side (thin).", { bold: true }),
  line(" "),
  line("GRI's increase widens only its own range; Burke and Glarborg keep the narrow ranges of their stated data.", { breakLine: false }),
], { x: 7.9, y: 1.5, w: 5.0, h: 5.2, fontSize: 16 });
notes(s, "combine.py: highest low end to lowest high end of the B ranges; C intervals are reported per mechanism.");

// H15 ----------------------------------------------------------------------------------------------------------------
{
  const VAb = W.verified_absolute;
  const lows = (k) => NAMES.map((n) => VAb[n][k][0]), highs = (k) => NAMES.map((n) => VAb[n][k][1]);
  handSlide("By hand: the overlap of the three mechanisms", [
    line("Overlap = the highest low end to the lowest high end (absolute ln k = published value + change):", { bold: true }),
    ...NAMES.map((n) => eq(`${SHORT[n].padEnd(9)} a: ${f(W.published[n][0])} + (${range(W.verified[n].a)}) = ${range(VAb[n][0])}`)),
    eq(`overlap a: max(${lows(0).map((v) => f(v)).join(", ")}) = ${f(Math.max(...lows(0)))}  to  min(${highs(0).map((v) => f(v)).join(", ")}) = ${f(Math.min(...highs(0)))}`, { bold: true }),
    line(" "),
    ...NAMES.map((n) => eq(`${SHORT[n].padEnd(9)} b: ${f(W.published[n][1])} + (${range(W.verified[n].b)}) = ${range(VAb[n][1])}`)),
    eq(`overlap b: max(${lows(1).map((v) => f(v)).join(", ")}) = ${f(Math.max(...lows(1)))}  to  min(${highs(1).map((v) => f(v)).join(", ")}) = ${f(Math.min(...highs(1)))}`, { bold: true }),
    line(" "),
    line(`In k: e^${f(Math.max(...lows(0)))} to e^${f(Math.min(...highs(0)))} = ${Math.exp(Math.max(...lows(0))).toExponential(3)} to ${Math.exp(Math.min(...highs(0))).toExponential(3)} cm6/mol2/s.`, { breakLine: false }),
  ], "combine.py.", { fontSize: 14 });
}

// 19 ------------------------------------------------------------------------------------------------------------------
s = content("Why each mechanism has its own increase");
const width = (x) => x[1] - x[0];
const own = (n) => VA[n][0], sharedA = (n) => W.shared.ranges[n].a;
const ov = (src) => [Math.max(...NAMES.map((n) => src(n)[0])), Math.min(...NAMES.map((n) => src(n)[1]))];
table(s, [head(["", "a range, own increase (used)", "a range, one shared increase", "Shared / own width"]),
  ...NAMES.map((n) => [{ text: SHORT[n], options: { bold: true } }, range(own(n)), range(sharedA(n)), (width(sharedA(n)) / width(own(n))).toFixed(1)]),
  [{ text: "Overlap", options: { bold: true } }, range(ov(own)), range(ov(sharedA)), (width(ov(sharedA)) / width(ov(own))).toFixed(1)]],
  { x: 0.6, y: 1.5, w: 12.1, colW: [1.6, 3.6, 3.6, 3.3] });
text(s, [
  line(`One shared increase would be r_A = ${W.shared.increase.A.toFixed(2)}, r_C = ${W.shared.increase.C.toFixed(2)} for every mechanism, because GRI needs it.`, { bold: true }),
  line("Burke and Glarborg would then lose most of what A tells them, and their ranges would grow 7 to 8 times. With its own increase, each mechanism keeps the information of the data it can fit.", { breakLine: false }),
], { x: 0.6, y: 4.3, w: 12.1, h: 2.2, fontSize: 16 });
notes(s, "For comparison only: hand_example_workflow.shared_increase (one linear program over all mechanisms). Values in ln k.");

// 20 ------------------------------------------------------------------------------------------------------------------
s = content("Step 12. What the report gives for each parameter");
text(s, [
  line("B: the verified and the proven range in k units, and the overlap of the mechanisms", { bullet: true }),
  line("C: the 95 % interval of each mechanism, and the factor λ of each source", { bullet: true }),
  line("Inside, narrower than or outside the Nagy 2015 range", { bullet: true }),
  line("The increase r_i of each measurement in each mechanism, by source", { bullet: true }),
  line("The measurements that hold each end, and the other parameters at an end of their allowed range", { bullet: true, breakLine: false }),
], { x: 0.6, y: 1.6, w: 12.1, h: 4.0, fontSize: 20, paraSpaceAfter: 12 });
notes(s, "report.py (step 12).");

// 21 ------------------------------------------------------------------------------------------------------------------
s = content("What the small example hides");
const FD = N.full_data, CF = N.conflict, T8 = W.step8a_test;
table(s, [head(["All parameters, all 650 measurements (linear)", "Burke", "Glarborg", "GRI"]),
  ["Best possible largest miss (u)", ...NAMES.map((n) => ({ text: FD[n].best_largest_miss.toFixed(2), options: { color: RED, bold: true } }))],
  ["Points that need an increase (each alone)", ...NAMES.map((n) => String(FD[n].points_widened))],
  ["Total increase (u, each alone)", ...NAMES.map((n) => FD[n].total_widening.toFixed(0))]],
  { x: 0.6, y: 1.5, w: 8.0, colW: [4.4, 1.2, 1.2, 1.2] });
text(s, [
  line(T8 ? "Step 8a laptop test (10 to 15 active parameters, own increase, direct simulation): total increase " + NAMES.map((n) => `${SHORT[n]} ${T8[n].total.toFixed(0)} u at ${T8[n].points} points`).join(", ") + "." : "The step 8a laptop test with one increase per mechanism is running.", { bold: true }),
  line(" "),
  line(`Example of a conflict: ${CF.source} at ${CF.T_K.toFixed(0)} K misses by ${f(CF.miss)} (u = ${f(CF.u)}); b would have to be ${fs_(CF.b_needed, 2)}, and the box ends at ${fs_(BURKE.box_high[1], 2)}.`),
  line(" "),
  line("The full run moves all 66 to 73 active parameters, so its increase will be smaller than in the test."),
  line("The step 8b laptop test compares the axis and the ridge regions on the real data; its result is not in this deck yet.", { breakLine: false }),
], { x: 0.6, y: 3.8, w: 12.1, h: 3.0, fontSize: 16 });
notes(s, "Linear numbers: hand_example_numbers.full_data; test numbers: results/start_point_test/increases.csv.");

(async () => {
  await pres.writeFile({ fileName: OUT });
  await applyTheme(OUT, THEME);
  console.log("wrote", OUT);
})();
