// Word files (Navid's format): shape figure + parameter tables + prompt.
const fs = require("fs");
const path = require("path");
const sizeOf = (p) => { const b = fs.readFileSync(p); return { w: b.readUInt32BE(16), h: b.readUInt32BE(20) }; };
const {
  Document, Packer, Paragraph, TextRun, ImageRun, Table, TableRow, TableCell,
  AlignmentType, WidthType, ShadingType, BorderStyle, HeadingLevel,
} = require("docx");

const HERE = __dirname;
const OUT = path.join(HERE, "out_docx");
fs.mkdirSync(OUT, { recursive: true });

const FONT = "Calibri";
const border = { style: BorderStyle.SINGLE, size: 4, color: "9AA3AF" };
const borders = { top: border, bottom: border, left: border, right: border };
const TW = 9360; // content width (A4 with 1" margins ~ 9026; use letter-safe 9026)

function cell(text, w, opts = {}) {
  const runs = Array.isArray(text) ? text : [new TextRun({ text: String(text), bold: !!opts.bold, font: FONT, size: 20 })];
  return new TableCell({
    borders, width: { size: w, type: WidthType.DXA },
    shading: opts.head ? { fill: "E8EDF4", type: ShadingType.CLEAR, color: "auto" } : undefined,
    margins: { top: 60, bottom: 60, left: 100, right: 100 },
    children: [new Paragraph({ children: runs })],
  });
}
function table(header, rows, widths) {
  const total = widths.reduce((a, b) => a + b, 0);
  return new Table({
    width: { size: total, type: WidthType.DXA }, columnWidths: widths,
    rows: [
      new TableRow({ tableHeader: true, children: header.map((h, i) => cell(h, widths[i], { head: true, bold: true })) }),
      ...rows.map((r) => new TableRow({ children: r.map((c, i) => cell(c, widths[i])) })),
    ],
  });
}
const P = (text, opts = {}) => new Paragraph({ spacing: { before: opts.before ?? 120, after: opts.after ?? 120 }, alignment: opts.align,
  children: [new TextRun({ text, font: FONT, size: opts.size ?? 22, bold: !!opts.bold, italics: !!opts.italics, color: opts.color })] });
const H = (text) => new Paragraph({ heading: HeadingLevel.HEADING_2, spacing: { before: 240, after: 120 }, children: [new TextRun({ text, font: FONT })] });

const W4 = [1300, 4060, 1700, 2300];
const MAT = [
  ["E1", "Young's modulus along the fibres", "171400 MPa", "CFRP_LAMINA[0]"],
  ["E2", "Young's modulus across the fibres", "9080 MPa", "CFRP_LAMINA[1]"],
  ["ν12", "Poisson's ratio", "0.32", "CFRP_LAMINA[2]"],
  ["G12", "in-plane shear modulus", "5290 MPa", "CFRP_LAMINA[3]"],
  ["G13", "transverse shear modulus", "5290 MPa", "CFRP_LAMINA[4]"],
  ["G23", "transverse shear modulus", "2645 MPa", "CFRP_LAMINA[5]"],
];
const ISO = [["E", "Young's modulus", "200000 MPa", "ISO_ELASTIC[0]"], ["ν", "Poisson's ratio", "0.3", "ISO_ELASTIC[1]"]];
const SYM1 = "[45/−45/−45/45], 4 plies × 0.25 mm = 1.0 mm";
const ANALYSIS = [
  ["L", "column length (along Z)", "500 mm", "LENGTH"],
  ["BC", "end conditions: SS = both ends simply supported, CC = both clamped (rigid end plates), CS = clamped at Z = 0, simply supported at Z = L", "SS", "BC"],
  ["—", "material model used in the run: orthotropic (lay-up) or isotropic", "orthotropic", "MATERIAL_TYPE ('composite' / 'isotropic')"],
  ["P", "total axial compressive load (the first eigenvalue is then P_cr in N)", "1 N", "TOTAL_AXIAL_LOAD"],
];

const SECTIONS = [
  { key: "C", name: "C-section (channel)", py: "C_section_Abaqus.py", fig: "C", isNew: false,
    geo: [["h", "web height (mid-line)", "50 mm", "WEB_HEIGHT"], ["b", "width of each flange (mid-line)", "20 mm", "FLANGE_WIDTH"],
          ["t", "wall thickness, isotropic case (orthotropic: from the lay-up)", "1.0 mm", "TOTAL_THICK"]],
    lay: [["Lay-up (all walls)", "Sym1 " + SYM1, "PLIES"]] },
  { key: "T", name: "T-section", py: "T_section_Abaqus.py", fig: "T", isNew: false,
    geo: [["h", "web height (mid-line)", "50 mm", "WEB_HEIGHT"], ["b", "flange width (mid-line)", "20 mm", "FLANGE_WIDTH"],
          ["t", "wall thickness, isotropic case (orthotropic: from the lay-up)", "1.0 mm", "TOTAL_THICK"]],
    lay: [["Lay-up (all walls)", "Sym1 " + SYM1, "PLIES"]] },
  { key: "I", name: "I-section", py: "I_section_Abaqus.py", fig: "I", isNew: false,
    geo: [["h", "web height (mid-line)", "50 mm", "WEB_HEIGHT"], ["b", "width of each flange (mid-line)", "20 mm", "FLANGE_WIDTH"],
          ["t", "wall thickness, isotropic case (orthotropic: from the lay-up)", "1.0 mm", "TOTAL_THICK"]],
    lay: [["Lay-up (all walls)", "Sym1 " + SYM1, "PLIES"]] },
  { key: "Z", name: "Z-section", py: "Z_section_Abaqus.py", fig: "Z", isNew: false,
    geo: [["h", "web height (mid-line)", "50 mm", "WEB_HEIGHT"], ["b", "width of each flange (mid-line)", "20 mm", "FLANGE_WIDTH"],
          ["t", "wall thickness, isotropic case (orthotropic: from the lay-up)", "1.0 mm", "TOTAL_THICK"]],
    lay: [["Lay-up (all walls)", "Sym1 " + SYM1, "PLIES"]] },
  { key: "RHS", name: "RHS (rectangular hollow section)", py: "RHS_section_Abaqus.py", fig: "RHS", isNew: false,
    geo: [["H", "height (mid-line)", "50 mm", "SEC_HEIGHT"], ["B", "width (mid-line)", "20 mm", "SEC_WIDTH"],
          ["t", "wall thickness, isotropic case (orthotropic: from the lay-up)", "1.0 mm", "TOTAL_THICK"]],
    lay: [["Lay-up (all walls)", "Sym1 " + SYM1, "PLIES"]] },
  { key: "L", name: "L-section (angle)", py: "L_section_Abaqus.py", fig: "L", isNew: true,
    geo: [["a", "horizontal leg (mid-line)", "20 mm", "LEG_A"], ["b", "vertical leg (mid-line)", "50 mm", "LEG_B"],
          ["t", "wall thickness, isotropic case (orthotropic: from the lay-up)", "1.0 mm", "TOTAL_THICK"]],
    lay: [["Lay-up (both legs)", "Sym1 " + SYM1, "PLIES"]] },
  { key: "HAT", name: "Single hat (top-hat stiffener on a base plate)", py: "Single_hat_Abaqus.py", fig: "HAT", isNew: true,
    geo: [["a", "base plate width", "50 mm", "BASE_A"], ["b", "hat height (base mid-line to top mid-line)", "100 mm", "HEIGHT_B"],
          ["a1", "top width (between the top corners)", "20 mm", "TOP_A1"], ["a2", "inner base (between the leg feet)", "30 mm", "INNER_A2"],
          ["tb", "base plate thickness, isotropic case", "1.0 mm", "T_BASE"], ["ts", "stiffener thickness, isotropic case (feet: tb + ts)", "1.0 mm", "T_STIFF"]],
    lay: [["Lay-up of the base plate", "Sym1 " + SYM1, "PLIES_BASE"], ["Lay-up of the hat stiffener", "Sym1 " + SYM1, "PLIES_STIFF"],
          ["Lay-up of the feet", "base plies, then stiffener plies (8 plies, 2.0 mm)", "(automatic)"]] },
  { key: "DHAT", name: "Double hat (two top-hat stiffeners on one base plate)", py: "Double_hat_Abaqus.py", fig: "DHAT", isNew: true,
    geo: [["a", "base plate width per hat (total base 2a)", "50 mm", "BASE_A"], ["b", "hat height (base mid-line to top mid-line)", "100 mm", "HEIGHT_B"],
          ["a1", "top width of each hat", "20 mm", "TOP_A1"], ["a2", "inner base of each hat (between its leg feet)", "30 mm", "INNER_A2"],
          ["tb", "base plate thickness, isotropic case", "1.0 mm", "T_BASE"], ["ts", "stiffener thickness, isotropic case (feet: tb + ts)", "1.0 mm", "T_STIFF"]],
    lay: [["Lay-up of the base plate", "Sym1 " + SYM1, "PLIES_BASE"], ["Lay-up of the hat stiffeners", "Sym1 " + SYM1, "PLIES_STIFF"],
          ["Lay-up of the feet", "base plies, then stiffener plies (8 plies, 2.0 mm)", "(automatic)"]] },
];

for (const BCX of ["SS", "CC", "CS"]) for (const S of SECTIONS) {
  const PY = S.py.replace("_Abaqus.py", "_" + BCX + "_Abaqus.py");
  const ANA = ANALYSIS.map((r) => r[0] === "BC" ? [r[0], r[1], BCX, r[3]] : r);
  const figPath = path.join(HERE, "figs", S.fig + ".png");
  const { w, h } = sizeOf(figPath);
  const maxW = S.key === "DHAT" ? 520 : (S.key === "HAT" ? 330 : 280), maxH = 380;
  let sc = Math.min(maxW / w, maxH / h);
  const img = new ImageRun({ type: "png", data: fs.readFileSync(figPath), transformation: { width: Math.round(w * sc), height: Math.round(h * sc) },
    altText: { title: S.name, description: "Cross-section of the " + S.name + " with its parameters", name: S.key } });

  const children = [
    new Paragraph({ heading: HeadingLevel.HEADING_1, spacing: { after: 120 }, children: [new TextRun({ text: S.name + " column (" + BCX + "): parameters for the Abaqus model", font: FONT })] }),
    P("Linear buckling of a thin-walled column under axial compression, " + ({SS: "simply supported ends (SS)", CC: "clamped ends (CC)", CS: "clamped at Z = 0 and simply supported at Z = L (CS)"}[BCX]) + ". Python file: " + PY + ".", { color: "4B5563" }),
  ];
  if (S.isNew) children.push(P("Note: this Abaqus script is new (same rules as the validated C-section script) and has not yet been compared with GBT; check it once before using its results.", { italics: true, color: "9A3412" }));
  children.push(
    new Paragraph({ alignment: AlignmentType.CENTER, spacing: { before: 200, after: 80 }, children: [img] }),
    P("Figure 1. Cross-section of the " + S.name + " (wall mid-lines). The column length L runs along Z." + (S.key === "HAT" || S.key === "DHAT" ? " The feet are one wall with the stacked lay-up of base plate and stiffener flange; all walls are modelled at their mid-lines, as in the GBT code." : ""), { align: AlignmentType.CENTER, size: 20, italics: true }),
    H("Geometry"),
    table(["Symbol", "Meaning", "Value", "Name in the Python file"], S.geo, W4),
    H("Material: orthotropic (CFRP ply)"),
    table(["Symbol", "Meaning", "Value", "Name in the Python file"], MAT, W4),
    P("", { before: 60, after: 60 }),
    table(["Lay-up", "Value (0° = along the column)", "Name in the Python file"], S.lay, [2600, 4460, 2300]),
    H("Material: isotropic"),
    table(["Symbol", "Meaning", "Value", "Name in the Python file"], ISO, W4),
    H("Analysis"),
    table(["Symbol", "Meaning", "Value", "Name in the Python file"], ANA, W4),
    H("Prompt"),
    P("The attached Python file models a thin-walled " + S.name + " column in ABAQUS 2017 (linear buckling under axial compression). Assume the material is Isotropic/Orthotropic and update the geometry, material properties, lay-up, length and boundary condition regarding the attached WORD file. Change only the parameter block at the top of the file (the names are given in the tables) and keep the rest of the model unchanged. At the end return the updated Python file to me."),
  );

  const doc = new Document({
    styles: { default: { document: { run: { font: FONT, size: 22 } } },
      paragraphStyles: [
        { id: "Heading1", name: "Heading 1", basedOn: "Normal", next: "Normal", quickFormat: true, run: { size: 30, bold: true, color: "1F2A44" }, paragraph: { spacing: { before: 120, after: 120 }, outlineLevel: 0 } },
        { id: "Heading2", name: "Heading 2", basedOn: "Normal", next: "Normal", quickFormat: true, run: { size: 24, bold: true, color: "1F2A44" }, paragraph: { spacing: { before: 240, after: 120 }, outlineLevel: 1 } },
      ] },
    sections: [{ properties: { page: { size: { width: 11906, height: 16838 }, margin: { top: 1134, bottom: 1134, left: 1134, right: 1134 } } }, children }],
  });
  const fname = PY.replace("_Abaqus.py", "_parameters.docx");
  Packer.toBuffer(doc).then((buf) => { fs.writeFileSync(path.join(OUT, fname), buf); console.log("written", fname); });
}
