// Build the manuscript .docx. Usage: node build.js <results_dir> <out.docx>
const fs = require("fs");
const path = require("path");
const {
  Document, Packer, Paragraph, TextRun, HeadingLevel, AlignmentType, Footer, PageNumber, ImageRun, Table, TableRow,
  TableCell, WidthType, BorderStyle, ShadingType, LineNumberRestartFormat, PageBreak, TabStopType,
} = require("docx");

const RES = process.argv[2];
const OUT = process.argv[3];
const C = require("./content.js");
const V = JSON.parse(fs.readFileSync(path.join(__dirname, "values.json"), "utf8"));
const TB = JSON.parse(fs.readFileSync(path.join(__dirname, "tables.json"), "utf8"));
const CR = JSON.parse(fs.readFileSync(path.join(__dirname, "refs_crossref.json"), "utf8"));

const FONT = "Times New Roman";
const BODY = 24; // half-points
const LINE = 480; // double spacing

// ---------- placeholders ----------
function fill(s) {
  return s.replace(/\{\{([A-Z0-9_]+)\}\}/g, (m, k) => {
    if (!(k in V)) throw new Error("missing value " + k);
    return V[k];
  });
}

// ---------- citations ----------
const order = [];
function citeNums(keys) {
  const nums = keys.map((k) => {
    if (!(k in CR)) throw new Error("unknown reference " + k);
    if (!order.includes(k)) order.push(k);
    return order.indexOf(k) + 1;
  }).sort((a, b) => a - b);
  // compress runs of 3+ into ranges
  const out = [];
  let i = 0;
  while (i < nums.length) {
    let j = i;
    while (j + 1 < nums.length && nums[j + 1] === nums[j] + 1) j++;
    if (j - i >= 2) out.push(`${nums[i]}–${nums[j]}`);
    else for (let k = i; k <= j; k++) out.push(String(nums[k]));
    i = j + 1;
  }
  return "[" + out.join(", ") + "]";
}

// ---------- inline markup -> runs ----------
function runs(text, base = {}) {
  text = fill(text).replace(/\[(@[a-z0-9]+(?:,\s*@[a-z0-9]+)*)\]/g, (m, g) =>
    citeNums(g.split(",").map((s) => s.trim().slice(1))));
  const out = [];
  const re = /(\*[^*]+\*|\^[^^]+\^|~[^~]+~)/g;
  let last = 0, m;
  while ((m = re.exec(text)) !== null) {
    if (m.index > last) out.push(new TextRun({ text: text.slice(last, m.index), font: FONT, ...base }));
    const tok = m[0];
    const inner = tok.slice(1, -1);
    if (tok[0] === "*") out.push(new TextRun({ text: inner, italics: true, font: FONT, ...base }));
    else if (tok[0] === "^") out.push(new TextRun({ text: inner, superScript: true, font: FONT, ...base }));
    else out.push(new TextRun({ text: inner, subScript: true, font: FONT, ...base }));
    last = m.index + tok.length;
  }
  if (last < text.length) out.push(new TextRun({ text: text.slice(last), font: FONT, ...base }));
  return out;
}

const P = (text, opts = {}) => new Paragraph({
  children: runs(text, opts.run || {}),
  spacing: { line: opts.line || LINE, after: opts.after ?? 0, before: opts.before ?? 0 },
  indent: opts.indent,
  alignment: opts.align || AlignmentType.LEFT,
  keepNext: opts.keepNext,
});

function blockToParas(b, first) {
  if (b.h1) return [new Paragraph({ heading: HeadingLevel.HEADING_1, children: [new TextRun({ text: b.h1, font: FONT })] })];
  if (b.h2) return [new Paragraph({ heading: HeadingLevel.HEADING_2, children: [new TextRun({ text: b.h2, font: FONT })] })];
  return [P(b.p, { indent: first ? undefined : { firstLine: 360 } })];
}

function bodyParas(blocks) {
  const out = [];
  let prevHeading = true;
  for (const b of blocks) {
    out.push(...blockToParas(b, prevHeading));
    prevHeading = !!(b.h1 || b.h2);
  }
  return out;
}

// ---------- references ----------
function clean(s) { return s.replace(/<[^>]+>/g, "").replace(/\s+/g, " ").trim(); }
function initials(given) {
  return given.split(/[\s]+/).filter(Boolean).map((w) =>
    w.split("-").map((p) => (p.replace(/\./g, "")[0] || "").toUpperCase() + ".").join("-")).join(" ");
}
function refString(k) {
  const r = CR[k];
  const names = r.authors.map(([g, f, n]) => (n && !f ? n : `${initials(g)} ${f}`.trim()));
  let au;
  if (r.authors.length && r.authors[0][2] && !r.authors[0][1]) au = r.authors[0][2]; // consortium as first author
  else if (names.length === 1) au = names[0];
  else if (names.length === 2) au = names[0] + " and " + names[1];
  else if (names.length <= 6) au = names.slice(0, -1).join(", ") + ", and " + names[names.length - 1];
  else au = names.slice(0, 3).join(", ") + ", et al.";
  const year = r.year_print || r.year_online || r.year_issued;
  const title = clean(r.title).replace(/\b(COL1A1\/2|COL1A1|COL1A2)\b/g, "*$1*");
  if (r.type === "posted-content") return `${au}, "${title}," medRxiv (${year}), preprint, https://doi.org/${r.doi}.`;
  const iss = r.issue ? `, no. ${r.issue}` : "";
  const pages = (r.page || "").replace("-", "–");
  return `${au}, "${title}," ${clean(r.journal)} ${r.volume}${iss} (${year}): ${pages}, https://doi.org/${r.doi}.`;
}

// ---------- tables ----------
const border = { style: BorderStyle.SINGLE, size: 4, color: "000000" };
const none = { style: BorderStyle.NONE, size: 0, color: "FFFFFF" };
function cell(text, w, { bold = false, align = AlignmentType.LEFT, top = false, bottom = false, shade = false } = {}) {
  return new TableCell({
    width: { size: w, type: WidthType.DXA },
    borders: { top: top ? border : none, bottom: bottom ? border : none, left: none, right: none },
    shading: shade ? { fill: "F2F2F2", type: ShadingType.CLEAR, color: "auto" } : undefined,
    margins: { top: 40, bottom: 40, left: 80, right: 80 },
    children: [new Paragraph({ alignment: align, spacing: { line: 240 }, children: runs(text, { size: 20, bold }) })],
  });
}
function makeTable(header, rows, widths) {
  const total = widths.reduce((a, b) => a + b, 0);
  const trs = [new TableRow({ tableHeader: true, children: header.map((h, i) => cell(h, widths[i], { bold: true, top: true, bottom: true, align: i ? AlignmentType.CENTER : AlignmentType.LEFT })) })];
  rows.forEach((r, ri) => trs.push(new TableRow({ children: r.map((c, i) => cell(c, widths[i], { bottom: ri === rows.length - 1, align: i ? AlignmentType.CENTER : AlignmentType.LEFT })) })));
  return new Table({ width: { size: total, type: WidthType.DXA }, columnWidths: widths, rows: trs });
}
const tcap = (t) => {
  const m = t.match(/^\*\*(.+?)\*\*\s*(.*)$/);
  return new Paragraph({ spacing: { line: 276, after: 120 }, keepNext: true,
    children: [new TextRun({ text: m[1] + " ", bold: true, font: FONT, size: 22 }), ...runs(m[2], { size: 22 })] });
};
const tnote = (t) => new Paragraph({ spacing: { line: 276, before: 80 }, children: runs(t, { size: 18 }) });

const tables = [
  {
    cap: "**Table 1.** Variants, substitution units and labels by chain.",
    header: ["", "α1(I) (*COL1A1*)", "α2(I) (*COL1A2*)", "Total"],
    rows: TB.t1, widths: [4560, 1600, 1600, 1600],
    note: "POS, classified pathogenic, likely pathogenic or pathogenic/likely pathogenic in ClinVar; POP, allele count of at least one in gnomAD v4. A unit is a unique combination of gene, protein position and substituting residue. Lethal-specific tags are counted over all POS units, including overlap. The holdout comprised seven 10-triplet blocks per chain.",
  },
  {
    cap: "**Table 2.** Discrimination of POS-only from POP-only substitutions by baseline and augmented models.",
    header: ["Model", "AUROC", "AUPRC (POP)", "Log-loss", "Brier", "Calibration slope", "Holdout AUROC"],
    rows: TB.t2, widths: [3060, 1050, 1150, 1000, 900, 1150, 1050],
    note: `Development values are means over 20 repetitions of 10-fold cross-validation over blocks (${V.DEV_POS} POS-only, ${V.DEV_POP} POP-only units). AUPRC treats POP-only as the positive class (prevalence ${(Number(V.DEV_POP) / (Number(V.DEV_POP) + Number(V.DEV_POS))).toFixed(3)}). Holdout values come from one fit on all development units (${V.HO_POS} POS-only, ${V.HO_POP} POP-only units). Penalties were tuned on log-loss as pre-registered; this choice lowers AUROC for B2 (see text).`,
  },
  {
    cap: "**Table 3.** Change in AUROC from adding F1 (H1) or F2 (H2) to the base model, with 95% block-bootstrap intervals.",
    header: ["Analysis", "POS / POP", "H1: + F1", "H2: + F2"],
    rows: TB.t3, widths: [3300, 1300, 2380, 2380],
    note: "Intervals resample 10-triplet blocks of out-of-fold predictions without refitting; the permutation check (Figure 4B) shows that they are too narrow. Holdout intervals resample the 14 holdout blocks.",
  },
  {
    cap: "**Table 4.** Exploratory analyses and added checks. Predictions were recorded before each test.",
    header: ["Field", "Test", "Prediction", "Result", "Outcome"],
    rows: TB.t4, widths: [1650, 2150, 1250, 3010, 1300],
    note: "All results are hypothesis-generating. AC, allele count; CV, coefficient of variation; OR, odds ratio from the N- to the C-terminal end of the helix. Development-set results that met the pre-specified criterion were tested once on the holdout.",
  },
];

// ---------- figures ----------
function pngSize(file) {
  const b = fs.readFileSync(file);
  return { w: b.readUInt32BE(16), h: b.readUInt32BE(20) };
}
const FIG = path.join(RES, "figures");
const figures = [
  { file: "fig4_helix_map.png", legend: "**Figure 1.** Substitution sites along the α1(I) (top) and α2(I) (bottom) triple helices. Vertical ticks mark helix positions of POS-only (ClinVar pathogenic or likely pathogenic, not in gnomAD), overlap and POP-only (gnomAD only) substitution units; triangles mark POS units with a lethal-specific ClinVar condition. Grey columns are holdout blocks. Dotted lines mark multiples of 234 residues and the grey curve shows sin 2πφ, the D-phase feature. Bars above the α1(I) panel show the regions described in 2007 (positions 1 to 200, 691 to 823 and 910 to 964)." },
  { file: "fig1_positive_controls.png", legend: "**Figure 2.** Positive controls. (Left) Share of the non-constant variance of the glycine indicator of each full helix captured by S~q~, q = 1 to 24 (log scale); the residual outside q = 3 comes from three glycines at X or Y positions per chain. (Middle, right) Normalised energy in the exact-period subspace S~p~ for hydropathy and for charge over candidate D-periods p = 150 to 320 residues. The grey band marks 230 to 236 residues, dotted segments the 95th percentile of the maximum over that band under 2,000 X-Y pair permutations, and the dashed line the white-noise level." },
  { file: "fig2_forest_delta_auroc.png", legend: "**Figure 3.** Change in AUROC (95% block-bootstrap interval) for H1 (F1 added) and H2 (F2 added), for the primary development analysis (blue), the single holdout evaluation (orange), and sensitivity and reference comparisons (grey). S1, POS with assertion criteria; S2 and S3, overlap counted as POS or POP; S4, POP with allele count of at least two; S5, gradient-boosted trees; S6, B3 as base model; S7, D-periods of 232.3 and 233 residues; S8, transition indicator added to B0." },
  { file: "fig5_period_scan_and_calibration.png", legend: "**Figure 4.** Added checks. (A) Change in AUROC when sin and cos of position with the stated period are added to B2 (primary labels); the D-period (234 residues) is shown in blue. (B) Change in AUROC when permuted copies of F1 or F2, with no link to the labels, are added to B2 (grey points, 10 copies each), with the observed H1 and H2 values (horizontal bars)." },
  { file: "fig3_h3_alpha2_spectrum.png", legend: "**Figure 5.** Ramanujan period spectrum of α2(I) triplets carrying a POS unit with a lethal-specific tag (blue), with pointwise 95th percentiles under random relabelling among POS triplets (dashed) and circular block shuffling (dotted), and the 95th percentile of the maximum under relabelling (dash-dot). Grey bars mark 78/k triplets (D/k for k = 1 to 3)." },
];

// ---------- assemble ----------
const titleSection = [
  new Paragraph({ spacing: { after: 240, line: 360 }, children: runs(C.title, { bold: true, size: 32 }) }),
  P(`Running title: ${C.runningTitle}`, { after: 240 }),
  P(C.authors, { after: 120 }),
  ...C.affiliations.map((a) => P(a, { after: 120 })),
  P(C.correspondence, { after: 240 }),
  P(`Keywords: ${C.keywords}`, { after: 240 }),
];

const abstractText = fill(C.abstract).replace(/\*/g, "");
const absWords = abstractText.split(/\s+/).filter(Boolean).length;
const mainWords = C.body.filter((b) => b.p).map((b) => fill(b.p).replace(/\[@[^\]]+\]/g, "")).join(" ").split(/\s+/).filter(Boolean).length;
titleSection.push(P(`Word counts: abstract ${absWords}; main text ${mainWords.toLocaleString("en-US")} (Introduction to Conclusions, excluding references, tables and legends). Display items: 4 tables, 5 figures.`, { after: 0 }));

const abstractSection = [
  new Paragraph({ heading: HeadingLevel.HEADING_1, children: [new TextRun({ text: "Abstract", font: FONT })] }),
  P(C.abstract),
];

const bodySection = bodyParas(C.body);
const backSection = bodyParas(C.backMatter);

// references (order fixed after body/back are built)
const refSection = [new Paragraph({ heading: HeadingLevel.HEADING_1, children: [new TextRun({ text: "References", font: FONT })] })];

const tableSection = [];
tables.forEach((t, i) => {
  if (i > 0) tableSection.push(new Paragraph({ children: [new PageBreak()] }));
  tableSection.push(tcap(t.cap));
  tableSection.push(makeTable(t.header, t.rows, t.widths));
  tableSection.push(tnote(t.note));
});

const figSection = [];
figures.forEach((f) => {
  const fp = path.join(FIG, f.file);
  if (!fs.existsSync(fp)) { console.warn("MISSING FIGURE " + f.file); figSection.push(new Paragraph({ children: [new PageBreak()] })); figSection.push(P("[missing figure " + f.file + "]")); return; }
  const { w, h } = pngSize(fp);
  const W = 624; // px at 96 dpi = 6.5 in
  figSection.push(new Paragraph({ children: [new PageBreak()] }));
  figSection.push(new Paragraph({ alignment: AlignmentType.CENTER, spacing: { after: 160 },
    children: [new ImageRun({ type: "png", data: fs.readFileSync(fp), transformation: { width: W, height: Math.round(W * h / w) },
      altText: { title: f.file, description: f.legend.replace(/\*\*/g, "").slice(0, 200), name: f.file } })] }));
  const leg = f.legend.match(/^\*\*(.+?)\*\*\s*(.*)$/);
  figSection.push(new Paragraph({ spacing: { line: 360 }, children: [new TextRun({ text: leg[1] + " ", bold: true, font: FONT, size: 22 }), ...runs(leg[2], { size: 22 })] }));
});


refSection.push(...order.map((k, i) => new Paragraph({
  spacing: { line: 360, after: 80 }, indent: { left: 480, hanging: 480 },
  children: [new TextRun({ text: `[${i + 1}]\t`, font: FONT }), ...runs(refString(k))],
  tabStops: [{ type: TabStopType.LEFT, position: 480 }],
})));
const unused = Object.keys(CR).filter((k) => !order.includes(k));
if (unused.length) console.warn("Unused references:", unused.join(", "));

const footer = new Footer({ children: [new Paragraph({ alignment: AlignmentType.CENTER, children: [new TextRun({ children: [PageNumber.CURRENT], font: FONT, size: 20 })] })] });
const page = { size: { width: 12240, height: 15840 }, margin: { top: 1440, bottom: 1440, left: 1440, right: 1440 } };

const doc = new Document({
  creator: "G. M. Gloeb",
  title: C.title,
  styles: {
    default: { document: { run: { font: FONT, size: BODY } } },
    paragraphStyles: [
      { id: "Heading1", name: "Heading 1", basedOn: "Normal", next: "Normal", quickFormat: true,
        run: { font: FONT, size: 26, bold: true }, paragraph: { spacing: { before: 360, after: 120, line: 360 }, keepNext: true, outlineLevel: 0 } },
      { id: "Heading2", name: "Heading 2", basedOn: "Normal", next: "Normal", quickFormat: true,
        run: { font: FONT, size: 24, bold: true, italics: true }, paragraph: { spacing: { before: 240, after: 60, line: 360 }, keepNext: true, outlineLevel: 1 } },
    ],
  },
  sections: [
    { properties: { page }, footers: { default: footer }, children: titleSection },
    { properties: { page, lineNumbers: { countBy: 1, restart: LineNumberRestartFormat.CONTINUOUS } }, footers: { default: footer },
      children: [...abstractSection, new Paragraph({ children: [new PageBreak()] }), ...bodySection, ...backSection, new Paragraph({ children: [new PageBreak()] }), ...refSection] },
    { properties: { page }, footers: { default: footer }, children: [...tableSection, ...figSection] },
  ],
});

Packer.toBuffer(doc).then((buf) => {
  fs.writeFileSync(OUT, buf);
  console.log(`wrote ${OUT}; abstract ${absWords} words; main text ${mainWords} words; ${order.length} references`);
});
