// Build the Word document of step 8.1: the largest group and the start point of the three mechanisms.
// Input: group.json from reports/largest_group_extract.py. Output: the .docx path given as the second argument.
const fs = require("fs");
const {
  Document, Packer, Paragraph, TextRun, Table, TableRow, TableCell, WidthType, ShadingType, AlignmentType,
  HeadingLevel, BorderStyle, LevelFormat, PageBreak, Footer, PageNumber,
} = require("docx");

const data = JSON.parse(fs.readFileSync(process.argv[2], "utf8"));
const outPath = process.argv[3];
const NAMES = data.mechanisms.map((m) => m.name);
const PAGE_WIDTH = 12240, MARGIN = 1080, TEXT_WIDTH = PAGE_WIDTH - 2 * MARGIN; // US Letter, 0.75 in margins
const FONT = "Arial";
const HEADER_FILL = "1F3B57", OUT_FILL = "FBE3D6", ZEBRA_FILL = "F3F6F9";
const border = { style: BorderStyle.SINGLE, size: 4, color: "A6B3C0" };
const borders = { top: border, bottom: border, left: border, right: border };

function fmt(x, digits) { return x.toFixed(digits); }
function quantity(p) {
  if (p.anchor === null) return p.kind;
  return `${p.kind} at ${Math.round(p.anchor)} K`;
}
function reaction(key) { return key.replace("<=>", "→"); }

function cell(text, width, opts = {}) {
  return new TableCell({
    borders, width: { size: width, type: WidthType.DXA },
    shading: opts.fill ? { fill: opts.fill, type: ShadingType.CLEAR, color: "auto" } : undefined,
    margins: { top: 40, bottom: 40, left: 80, right: 80 },
    children: [new Paragraph({
      alignment: opts.align || AlignmentType.LEFT,
      children: [new TextRun({ text: String(text), bold: !!opts.bold, color: opts.color, size: opts.size || 18,
                               font: opts.mono ? "Courier New" : FONT })],
    })],
  });
}

function table(headers, rows, widths, opts = {}) {
  const total = widths.reduce((a, b) => a + b, 0);
  const headerRow = new TableRow({
    tableHeader: true,
    children: headers.map((h, j) => cell(h, widths[j], { bold: true, color: "FFFFFF", fill: HEADER_FILL,
                                                       align: j >= (opts.firstNumeric ?? 99) ? AlignmentType.RIGHT : AlignmentType.LEFT })),
  });
  const body = rows.map((r, i) => new TableRow({
    cantSplit: true,
    children: r.map((v, j) => {
      const spec = typeof v === "object" && v !== null ? v : { text: v };
      const zebra = i % 2 === 1 ? ZEBRA_FILL : undefined;
      return cell(spec.text, widths[j], { fill: spec.fill || zebra, bold: spec.bold,
                                          align: j >= (opts.firstNumeric ?? 99) ? AlignmentType.RIGHT : AlignmentType.LEFT });
    }),
  }));
  return new Table({ width: { size: total, type: WidthType.DXA }, columnWidths: widths, rows: [headerRow, ...body] });
}

function para(text, opts = {}) {
  const runs = Array.isArray(text) ? text : [new TextRun({ text })];
  return new Paragraph({ spacing: { after: 120 }, ...opts, children: runs });
}
function caption(text) {
  return new Paragraph({ spacing: { before: 200, after: 80 }, keepNext: true,
                         children: [new TextRun({ text, bold: true, size: 20 })] });
}
function note(text) {
  return new Paragraph({ spacing: { before: 60, after: 200 }, children: [new TextRun({ text, size: 16, italics: true })] });
}

// ---- Table 1: summary
const summaryRows = data.mechanisms.map((m) => [
  m.name, String(m.parameters.length), String(m.measurements), String(m.history[0]), { text: String(m.group), bold: true },
  String(m.measurements - m.group), String(m.history.length - 1), m.history.join(" → "),
]);
const summary = table(
  ["Mechanism", "Active param­eters", "Measure­ments", "Fit at the published point", "Fit at the start point (group)",
   "Outside the group", "Kept rounds", "Measurements that fit after each kept round"],
  summaryRows, [1350, 1150, 1250, 1050, 1100, 950, 800, 2430], { firstNumeric: 1 });

// ---- Tables 2-4: start point of each mechanism
function startTable(m) {
  const rows = m.parameters.map((p) => [
    String(p.row), reaction(p.key), quantity(p), fmt(p.published, 3), { text: fmt(p.start, 3), bold: true },
    fmt(p.start - p.published, 3), fmt(p.low, 3), fmt(p.high, 3),
  ]);
  return table(["Row", "Reaction", "Quantity", "Published", "Start point", "Change", "Allowed low", "Allowed high"],
               rows, [550, 2250, 2300, 1100, 1000, 900, 980, 1000], { firstNumeric: 3 });
}

// ---- Table 5: the group by data file
const byFile = new Map();
for (const r of data.measurements) {
  if (!byFile.has(r.file)) byFile.set(r.file, { file: r.file, points: 0, counts: Object.fromEntries(NAMES.map((n) => [n, 0])) });
  const f = byFile.get(r.file);
  f.points += 1;
  for (const n of NAMES) if (Math.abs(r[n]) <= 1) f.counts[n] += 1;
}
const fileRows = [...byFile.values()].map((f) => [
  f.file.replace(".yaml", ""), String(f.points),
  ...NAMES.map((n) => ({ text: String(f.counts[n]), fill: f.counts[n] < f.points ? OUT_FILL : undefined })),
]);
const totals = ["All files", String(data.measurements.length), ...NAMES.map((n) => String(data.measurements.filter((r) => Math.abs(r[n]) <= 1).length))];
fileRows.push(totals.map((t) => ({ text: t, bold: true })));
const fileTable = table(["Data file", "Points", ...NAMES.map((n) => `In the group, ${n}`)], fileRows,
                        [3880, 900, 1700, 1700, 1900], { firstNumeric: 1 });

// ---- Table 6: every measurement
const measurementRows = data.measurements.map((r) => [
  String(r.row), r.file.replace(".yaml", ""), String(r.index), fmt(r.T, 0), fmt(r.p_atm, 2),
  ...NAMES.map((n) => ({ text: fmt(r[n], 2), fill: Math.abs(r[n]) > 1 ? OUT_FILL : undefined })),
]);
const measurementTable = table(["Row", "Data file", "Datapoint index", "T (K)", "p (atm)", ...NAMES.map((n) => `miss / u, ${n}`)],
                               measurementRows, [600, 2580, 1100, 800, 900, 1350, 1350, 1400], { firstNumeric: 2 });

const doc = new Document({
  creator: "k_ranges",
  title: "Step 8.1: the largest group and the start point",
  styles: {
    default: { document: { run: { font: FONT, size: 22 } } },
    paragraphStyles: [
      { id: "Title", name: "Title", basedOn: "Normal", run: { font: FONT, size: 36, bold: true },
        paragraph: { spacing: { before: 0, after: 160 }, keepNext: true } },
      { id: "Heading1", name: "Heading 1", basedOn: "Normal", next: "Normal", quickFormat: true,
        run: { font: FONT, size: 28, bold: true, color: HEADER_FILL },
        paragraph: { spacing: { before: 320, after: 120 }, keepNext: true, outlineLevel: 0 } },
      { id: "Heading2", name: "Heading 2", basedOn: "Normal", next: "Normal", quickFormat: true,
        run: { font: FONT, size: 24, bold: true },
        paragraph: { spacing: { before: 240, after: 100 }, keepNext: true, outlineLevel: 1 } },
    ],
  },
  numbering: { config: [{ reference: "steps", levels: [{ level: 0, format: LevelFormat.DECIMAL, text: "%1.",
    alignment: AlignmentType.LEFT, style: { paragraph: { indent: { left: 540, hanging: 360 } } } }] }] },
  sections: [{
    properties: { page: { size: { width: PAGE_WIDTH, height: 15840 },
                          margin: { top: MARGIN, bottom: MARGIN, left: MARGIN, right: MARGIN } } },
    footers: { default: new Footer({ children: [new Paragraph({ alignment: AlignmentType.CENTER,
      children: [new TextRun({ children: ["Page ", PageNumber.CURRENT], size: 16 })] })] }) },
    children: [
      new Paragraph({ heading: HeadingLevel.TITLE, children: [new TextRun("Step 8.1: the largest group and the start point")] }),
      para("Hydrogen ignition delays, 650 shock-tube measurements. Results of the cluster run of 2026-12-10 (job 12540682, active limit 3)."),
      new Paragraph({ heading: HeadingLevel.HEADING_1, children: [new TextRun("What step 8.1 does")] }),
      para("No point of the allowed box fits all 650 measurements. Step 8.1 (minimal/largest_group.py) finds the largest group of measurements that fit at one point. It does not change a measurement or an uncertainty."),
      ...[
        "The search starts at the published point of the mechanism.",
        "In each round, direct simulation gives the miss of each measurement, and forward differences give the slopes.",
        "A mixed-integer linear program finds the step, inside a trust square and the allowed box, that fits the most measurements in the linear model.",
        "Direct simulation at the new point decides. The search keeps the step only when more measurements fit. Otherwise, the trust square becomes half as large.",
        "The search stops when the trust square is smaller than 0.01. The last point is the start point of the corner walk (step 8.2). The measurements that fit there are the group.",
      ].map((t) => new Paragraph({ numbering: { reference: "steps", level: 0 }, spacing: { after: 60 }, children: [new TextRun(t)] })),
      para("A measurement fits when |miss| ≤ u. The miss is ln(simulated delay / measured delay), and u is the 2σ uncertainty in the same units.", { spacing: { before: 120, after: 120 } }),
      caption("Table 1. The search from the published point to the start point"),
      summary,
      note("Each kept round is one step of the mixed-integer linear program that direct simulation accepted."),

      new Paragraph({ heading: HeadingLevel.HEADING_1, pageBreakBefore: true, children: [new TextRun("The start points")] }),
      para("The tables give the active parameters of each mechanism at the published point and at the start point. The quantity column gives the temperature of each value. Values of ln k and ln k0 are in ln of cm3, mol and s units; F_cent and the ratios ln k0(X)/k0(Ar) have no units. The row is the row of the parameter table of step 4."),
      ...data.mechanisms.flatMap((m, i) => [
        caption(`Table ${i + 2}. Start point of ${m.name} (${m.parameters.length} active parameters, ${m.group} of ${m.measurements} measurements fit)`),
        startTable(m),
        note("Change = start point − published value. A change of 0.693 is a factor of 2 in k."),
      ]),

      new Paragraph({ heading: HeadingLevel.HEADING_1, pageBreakBefore: true, children: [new TextRun("The group, by data file")] }),
      para("The table gives the number of points of each data file that are in the group of each mechanism. A shaded cell shows a file with points outside the group."),
      caption(`Table 5. Points in the group, by data file (${byFile.size} files)`),
      fileTable,

      new Paragraph({ heading: HeadingLevel.HEADING_1, pageBreakBefore: true, children: [new TextRun("Appendix: every measurement")] }),
      para("The table gives miss / u at the start point of each mechanism. A measurement is in the group when |miss / u| ≤ 1. A shaded cell shows a measurement outside the group. The row is the row of results/measurements.csv. The datapoint index is the position of the point in the datapoints list of its ChemKED file, counted from 0."),
      caption("Table 6. miss / u of each measurement at the start points"),
      measurementTable,
    ],
  }],
});

Packer.toBuffer(doc).then((buffer) => { fs.writeFileSync(outPath, buffer); console.log("wrote", outPath); });
