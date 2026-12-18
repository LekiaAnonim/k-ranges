// Write the Word document of the trade-offs of GRI-Mech 3.0 from the JSON file of tradeoffs/tradeoff_document.py.
// Every number comes from the JSON file. Run through tradeoffs/tradeoff_document.py, or:
//   NODE_PATH=<folder with node_modules/docx> node tradeoffs/build_tradeoff_document.js <json> <docx>
const fs = require("fs");
const {
  Document, Packer, Paragraph, TextRun, Table, TableRow, TableCell, WidthType, ShadingType, AlignmentType,
  HeadingLevel, PageOrientation, LevelFormat, BorderStyle, TableLayoutType,
} = require("docx");

const [jsonPath, docxPath] = process.argv.slice(2);
const data = JSON.parse(fs.readFileSync(jsonPath, "utf8"));
const FONT = "Arial";
const PORTRAIT_WIDTH = 12240 - 2 * 1080;      // US Letter, 0.75 inch margins
const LANDSCAPE_WIDTH = 15840 - 2 * 1080;
const OPPOSES = "D6E9F5", SAME = "FBE1CC", HEAD = "E6E6E6", NARROWS = "D9F0E3";
const pct = (x) => `${x >= 0 ? "+" : "−"}${Math.abs(100 * x).toFixed(0)} %`;
const times = (x) => `×${x.toFixed(2)}`;
const name = (row) => data.names[String(row)];

function text(content, options = {}) {
  return new TextRun({ text: content, font: FONT, size: options.size || 22, bold: options.bold, italics: options.italics });
}
function para(content, options = {}) {
  const runs = Array.isArray(content) ? content : [text(content, options)];
  return new Paragraph({ children: runs, spacing: { after: options.after ?? 120 }, alignment: options.align,
                         keepNext: options.keepNext, pageBreakBefore: options.newPage });
}
function heading(content, level) {
  return new Paragraph({ heading: level, children: [new TextRun({ text: content, font: FONT })] });
}
function bullet(content) {
  const runs = Array.isArray(content) ? content : [text(content)];
  return new Paragraph({ numbering: { reference: "bullets", level: 0 }, children: runs, spacing: { after: 80 } });
}
function cell(content, width, options = {}) {
  const lines = String(content).split("\n");
  return new TableCell({
    width: { size: width, type: WidthType.DXA },
    shading: options.fill ? { fill: options.fill, type: ShadingType.CLEAR, color: "auto" } : undefined,
    margins: { top: 40, bottom: 40, left: 70, right: 70 },
    children: lines.map((line) => new Paragraph({
      alignment: options.align || AlignmentType.LEFT,
      children: [text(line, { size: options.size || 18, bold: options.bold })] })),
  });
}
function table(widths, header, rows, options = {}) {
  const size = options.size || 18;
  const make = (values, isHeader, fills) => new TableRow({
    tableHeader: isHeader,
    cantSplit: true,
    children: values.map((v, i) => cell(v, widths[i], {
      bold: isHeader || (options.boldFirst && i === 0), fill: isHeader ? HEAD : fills && fills[i], size,
      align: options.align && options.align[i] })),
  });
  return new Table({
    width: { size: widths.reduce((a, b) => a + b, 0), type: WidthType.DXA },
    columnWidths: widths,
    layout: TableLayoutType.FIXED,
    rows: [make(header, true), ...rows.map((r) => make(r.values, false, r.fills))],
  });
}

// --- part 1: purpose, words, overview --------------------------------------------------------------------------
const entries = data.entries;
const wide = entries.filter((e) => e.wide);
const intro = [
  heading(`Trade-offs between the ${data.parameters} active parameters of ${data.mechanism}`, HeadingLevel.TITLE),
  para(`${data.run.charAt(0).toUpperCase()}${data.run.slice(1)}, ${data.measurements} ignition delay measurements of the ` +
       `H2/O2 group. Made by tradeoffs/tradeoff_document.py; every number comes from the result files.`,
       { italics: true, size: 20 }),
  heading("1. What this document gives", HeadingLevel.HEADING_1),
  para(`For each of the ${data.parameters} parameters, the document gives its verified range, what stops each end ` +
       `of the range, every partner that changes with it, and how much a new direct measurement would narrow the ` +
       `range. Section 4 shows all the partner links in two tables. Section 5 says how a theorist, an ` +
       `experimentalist and a modeller can use the results. Section 6 gives the full data of each parameter.`),
  para(`${wide.length} of the ${data.parameters} ranges are wide: the high value is 1.5 times the low value or more. ` +
       `Each of these wide ranges has between ${Math.min(...wide.map((e) => e.main_partners))} and ` +
       `${Math.max(...wide.map((e) => e.main_partners))} main partners (an effect of ` +
       `${(100 * data.partner_effect).toFixed(0)} % or more). Thus a parameter usually has several partners, ` +
       `not one.`),
  heading("2. Words used", HeadingLevel.HEADING_1),
  table([2400, PORTRAIT_WIDTH - 2400], ["Word", "Meaning"], [
    ["Verified range", "The lowest and the highest value of the parameter at points where all " +
      `${data.measurements} measurements fit within their uncertainty (2σ). The walks found these points. The true ` +
      `range can be wider (a walk stops after ${data.rounds} rounds at most).`],
    ["Range factor (×)", `High value / low value of a range. ×${data.example.factor.toFixed(2)} (row ${data.example.row}) ` +
      `means that the high value is ${data.example.factor.toFixed(2)} times the low value.`],
    ["End point", "The full set of 17 parameter values where the parameter has its lowest (low end) or highest (high end) value."],
    ["Allowed limit", "The limit that we set before the walks: the wider of (lowest published value ÷ 2, highest × 2) " +
      "and the evaluated uncertainty of Nagy et al. 2015, where it exists. No walk can go past it."],
    ["Stopped by", "What stops an end. Its own allowed limit: the parameter is within 1 % of the allowed width from its " +
      "limit. The data: measurements are at the limit of their uncertainty (|miss| / u ≥ 0.99). Other " +
      "parameters at their limit: other parameters sit at their own allowed limits at the same end point."],
    ["Partner", "Another parameter that changes between the low end point and the high end point of the range."],
    ["Change of the partner", "Value of the partner at the high end point / value at the low end point."],
    ["Effect", "The effect of the change of the partner on the ignition delays, as a percentage of the effect of the " +
      "change of the range parameter itself. −100 % means that the partner undoes the full effect. A positive value " +
      "means that the partner pushes the delays in the same direction, and other partners must undo more. " +
      "From the slopes at the start point: an approximation."],
    ["Range if measured", `The range of the parameter when one parameter is known within ${data.band} of its value at ` +
      "the start point (a direct measurement or a theory value). From a linear model of the misses at the start point."],
  ].map((v) => ({ values: v })), { boldFirst: true }),
  heading(`3. All ${data.parameters} parameters`, HeadingLevel.HEADING_1),
  para("The table lists the parameters from the widest range to the narrowest. 'Data (n)' means n measurements at the " +
       "limit of their uncertainty; '+ limits' means that other parameters are also at their allowed limits."),
];
const stop = (end) => end.stopped_by === "its own allowed bound" ? "own allowed limit" :
  `data (${end.measurements_at_edge})${end.others_at_limit ? " + limits" : ""}`;
intro.push(table([700, 3080, 2000, 800, 1100, 1100, 650, 650],
  ["Row", "Parameter", "Verified range", "Factor", "Low end stopped by", "High end stopped by", "Main partners",
   "At its limit elsewhere"],
  entries.map((e) => ({ values: [String(e.row), e.name, `${e.ends[0].value}\nto ${e.ends[1].value}`, times(e.factor),
                                 stop(e.ends[0]), stop(e.ends[1]), String(e.main_partners),
                                 String(e.at_limit_elsewhere.length)],
                        fills: [null, null, null, e.wide ? SAME : null] })),
  { size: 16 }));
intro.push(para(`Shaded factor: a wide range. 'At its limit elsewhere': the number of the ${data.ends_total - 2} ` +
                "range ends of the other parameters where this parameter sits at its allowed limit.", { size: 18 }));

// --- part 2: the partner matrices (landscape) ------------------------------------------------------------------
const order = data.matrix_rows;
const first = 1500, rest = Math.floor((LANDSCAPE_WIDTH - first) / order.length);
const widths = [first, ...order.map(() => rest)];
const center = widths.map((_, i) => (i ? AlignmentType.CENTER : AlignmentType.LEFT));
const effectRows = order.map((row, a) => ({
  values: [`row ${row}`, ...order.map((_, b) => {
    const v = data.effect_matrix[a][b];
    return v === null ? "—" : Math.abs(v) >= data.listed_effect ? pct(v) : "";
  })],
  fills: [null, ...order.map((_, b) => {
    const v = data.effect_matrix[a][b];
    return v === null || Math.abs(v) < data.listed_effect ? null : v < 0 ? OPPOSES : SAME;
  })],
}));
const nowOf = Object.fromEntries(entries.map((e) => [e.row, e.linear_factor]));
const impactRows = order.map((row, a) => ({
  values: [`row ${row} (${times(nowOf[row])})`, ...order.map((_, b) => {
    const v = data.impact_matrix[a][b];
    return v === null ? "—" : times(v);
  })],
  fills: [null, ...order.map((_, b) => {
    const v = data.impact_matrix[a][b];
    return v !== null && Math.log(v) <= 0.9 * Math.log(nowOf[row]) ? NARROWS : null;
  })],
}));
const header = ["Range of ↓ / partner →", ...order.map((r) => `row ${r}`)];
const matrices = [
  heading("4. Who partners with whom", HeadingLevel.HEADING_1),
  para("Table 4.1. Each line is one range: the walk moves that parameter from its low end to its high end. A cell " +
       "gives the effect of the partner in the column on the ignition delays, as a percentage of the effect of the " +
       `line parameter. Blue: the partner undoes the effect. Orange: the partner pushes the same way. The table shows ` +
       `effects of ${(100 * data.listed_effect).toFixed(0)} % or more. A line with several shaded cells is a ` +
       "trade-off with several partners. The names of the rows are in section 3 and under Table 4.2.", { size: 20 }),
  table(widths, header, effectRows, { size: 16, align: center, boldFirst: true }),
  para("", { after: 200 }),
  para(`Table 4.2. A cell gives the range of the line parameter when the column parameter is measured within ` +
       `${data.band}. The value in brackets is the range now (linear model). Green: the measurement narrows the ` +
       "range by 10 % or more in ln. A line without green cells is a range that only a measurement of the " +
       "parameter itself can narrow.", { size: 20, keepNext: true, newPage: true }),
  table(widths, header, impactRows, { size: 16, align: center, boldFirst: true }),
  para("", { after: 120 }),
  para("Rows: " + order.map((r) => `${r} = ${name(r)}`).join("; ") + ".", { size: 16 }),
];

// --- part 3: use, the H + HO2 case, limits, each parameter ----------------------------------------------------
const h = data.h_ho2;
const use = [
  heading("5. How to use the trade-offs", HeadingLevel.HEADING_1),
  heading("5.1 A theorist", HeadingLevel.HEADING_2), ...data.use.theorist.map((t) => bullet(t)),
  heading("5.2 An experimentalist", HeadingLevel.HEADING_2), ...data.use.experimentalist.map((t) => bullet(t)),
  heading("5.3 A modeller", HeadingLevel.HEADING_2), ...data.use.modeller.map((t) => bullet(t)),
  heading("5.4 Example: the two channels of H + HO2 at 1000 K", HeadingLevel.HEADING_2),
  para(`H + HO2 gives H2 + O2 (row 6, ${(100 * h.fractions[0]).toFixed(0)} % of the total at the start point) or ` +
       `OH + OH (row 12, ${(100 * h.fractions[1]).toFixed(0)} %). The table compares three new measurements ` +
       `(each within ${data.band}).`),
  table([3400, 2200, 2200, 2280], ["Channel", "Range now", "Total rate measured", "Channel itself measured"],
    [0, 1].map((c) => ({ values: [name(h.rows[c]), times(h.range_now[c]), times(h.range_total_measured[c]),
                                 times(h.range_itself[c])] })), { size: 18 }),
  para("", { after: 120 }),
  heading("5.5 Parameters at our allowed limits", HeadingLevel.HEADING_2),
  para("These parameters sit at their allowed limit at end points of other ranges. A different limit for them " +
       "changes those ranges."),
  table([700, 3000, 700, PORTRAIT_WIDTH - 4400], ["Row", "Parameter", "Ends", "Where"],
    data.at_limits.map((a) => ({ values: [String(a.row), name(a.row), String(a.count), a.where.join("; ")] })),
    { size: 16 }),
  heading("5.6 Limits of these numbers", HeadingLevel.HEADING_2),
  bullet(`The verified ranges are inner bounds: ${data.walks_all_rounds} of the ${data.ends_total} range ends come ` +
         `from walks that used all ${data.rounds} rounds, and the true range can be wider.`),
  bullet("The effects use the slopes at the start point. They are approximate, and a sum over the partners is not " +
         "exactly −100 %."),
  bullet("The 'range if measured' values use a linear model of the misses at the start point. Its ranges are " +
         `${data.linear_ratio[0].toFixed(2)} to ${data.linear_ratio[1].toFixed(2)} times the verified ranges in ln.` +
         " A measured value is centred at the start point; a real " +
         "measurement can have a different centre."),
  heading("6. Each parameter", HeadingLevel.HEADING_1),
];
for (const e of entries) {
  use.push(heading(`Row ${e.row}: ${e.name}`, HeadingLevel.HEADING_2));
  use.push(para([text("Verified range: ", { bold: true }), text(`${e.ends[0].value} to ${e.ends[1].value} ` +
    `(${times(e.factor)}). `), text("GRI-Mech 3.0: ", { bold: true }), text(`${e.published}. `),
    text("Allowed: ", { bold: true }), text(`${e.allowed[0]} (${e.allowed_from[0]}) to ${e.allowed[1]} ` +
    `(${e.allowed_from[1]}).`)]));
  use.push(para("What stops each end", { bold: true, keepNext: true, after: 60 }));
  use.push(table([700, 1500, 1700, 3480, 1700, 1000],
    ["End", "Value", "Stopped by", "Measurements at the limit of their uncertainty", "Other parameters at their limit",
     "Walk stop"],
    e.ends.map((end) => ({ values: [end.side, end.value, end.stopped_by,
      end.measurements_at_edge ? `${end.measurements_at_edge}: ${end.sources}` : "none",
      end.others_at_limit || "none", end.walk_stop] })), { size: 16 }));
  use.push(para("", { after: 80 }));
  use.push(para(`Partners (from the largest effect; range now ${times(e.linear_factor)} in the linear model)`,
                { bold: true, keepNext: true, after: 60 }));
  use.push(table([4200, 1700, 2000, 2180],
    ["Partner", "Change of the partner", "Effect on the delays", `Range if the partner is measured (${data.band})`],
    e.partners.map((p) => ({ values: [`row ${p.row}: ${p.name}`, times(p.factor), pct(p.effect), times(p.range_if_measured)],
      fills: [null, null, Math.abs(p.effect) < data.listed_effect ? null : p.effect < 0 ? OPPOSES : SAME,
              Math.log(p.range_if_measured) <= 0.9 * Math.log(e.linear_factor) ? NARROWS : null] })),
    { size: 16 }));
  use.push(para("", { after: 60 }));
  use.push(para([text("If measured: ", { bold: true }),
    text(`the parameter itself ${times(e.itself[1])} (${times(e.itself[0])} within ×/÷ 1.1); the best partner, ` +
         `row ${e.best_partner.row}, ${times(e.best_partner.range)}; the best pair, rows ${e.best_pair.rows.join(" and ")}, ` +
         `${times(e.best_pair.range)}. `),
    text("At its allowed limit elsewhere: ", { bold: true }),
    text(e.at_limit_elsewhere.length ? `${e.at_limit_elsewhere.length} ends (${e.at_limit_elsewhere.join("; ")}).` : "none.")],
    { after: 240 }));
}

// --- the document --------------------------------------------------------------------------------------------
const portrait = { page: { size: { width: 12240, height: 15840 }, margin: { top: 1080, bottom: 1080, left: 1080, right: 1080 } } };
const landscape = { page: { size: { width: 12240, height: 15840, orientation: PageOrientation.LANDSCAPE },
                            margin: { top: 1080, bottom: 1080, left: 1080, right: 1080 } } };
const doc = new Document({
  styles: {
    default: { document: { run: { font: FONT, size: 22 } } },
    paragraphStyles: [
      { id: "Title", name: "Title", basedOn: "Normal", run: { font: FONT, size: 36, bold: true },
        paragraph: { spacing: { before: 0, after: 120 }, keepNext: true } },
      { id: "Heading1", name: "Heading 1", basedOn: "Normal", next: "Normal", quickFormat: true,
        run: { font: FONT, size: 30, bold: true }, paragraph: { spacing: { before: 300, after: 120 }, keepNext: true, outlineLevel: 0 } },
      { id: "Heading2", name: "Heading 2", basedOn: "Normal", next: "Normal", quickFormat: true,
        run: { font: FONT, size: 24, bold: true }, paragraph: { spacing: { before: 220, after: 100 }, keepNext: true, outlineLevel: 1 } },
    ],
  },
  numbering: { config: [{ reference: "bullets", levels: [{ level: 0, format: LevelFormat.BULLET, text: "•",
    alignment: AlignmentType.LEFT, style: { paragraph: { indent: { left: 540, hanging: 270 } } } }] }] },
  sections: [
    { properties: portrait, children: intro },
    { properties: landscape, children: matrices },
    { properties: portrait, children: use },
  ],
});
Packer.toBuffer(doc).then((buffer) => fs.writeFileSync(docxPath, buffer));
