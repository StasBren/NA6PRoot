// K2A signal-response deck, NA60+ MWPC. Visual system of the avalanche deck (Public Sans, dark title, off-white content).
const pptxgen = require("pptxgenjs");
const fs = require("fs");
const { applyTheme } = require("/root/.claude/skills/synced/40fa6195-ed1c-488b-8003-1ed866607756_7c481322-ac30-49de-9e37-048a12729e85/pptx/scripts/apply_theme.js");

const FIG = "/home/claude/pres/fig/";
const SZ = JSON.parse(fs.readFileSync("/home/claude/pres/an/figsizes.json"));
const THEME = {
  name: "NA60 K2A", headFontFace: "Public Sans", bodyFontFace: "Public Sans",
  colors: { dk1: "15191F", lt1: "FBFBF8", dk2: "3A414A", lt2: "F1F2EF", accent1: "C8102E", accent2: "1F4E9E",
            accent3: "D9822B", accent4: "2E7D38", accent5: "8A9099", accent6: "4A525C", hlink: "1F4E9E", folHlink: "4A525C" },
};
const INK = "15191F", INK2 = "4A525C", INK3 = "3A414A", MUTED = "8A9099", RULE = "C9CED4", RED = "C8102E", LRED = "E57A8A",
  BG = "FBFBF8", DARK = "15191F", DTXT = "F1F2EF", DSUB = "C9CED4", TINT = "F1F2EF";
const X0 = 0.889, W = 11.556, FOOT = "NA60+ MWPC · K2A fast cathode response · 2100 V, B = 0, idealized 9-anode cell";

const pres = new pptxgen();
pres.layout = "LAYOUT_WIDE";
pres.theme = { headFontFace: "Public Sans", bodyFontFace: "Public Sans" };
pres.title = "K2A fast cathode response for the NA60+ MWPC";
pres.author = "NA60+ MWPC simulation";

pres.defineSlideMaster({
  title: "DARK", background: { color: DARK },
  objects: [],
});
pres.defineSlideMaster({
  title: "CONTENT", background: { color: BG },
  objects: [
    { text: { text: FOOT, options: { x: X0, y: 6.856, w: 9.0, h: 0.228, fontFace: "Public Sans", fontSize: 12, color: MUTED, margin: 0 } } },
    { placeholder: { options: { name: "title", type: "title", x: X0, y: 1.172, w: 11.902, h: 0.46, fontFace: "Public Sans", fontSize: 26,
                                bold: true, color: INK, margin: 0, valign: "top", align: "left" }, text: "" } },
  ],
  slideNumber: { x: 11.95, y: 6.856, w: 0.5, h: 0.228, fontFace: "Public Sans", fontSize: 12, color: MUTED, align: "right", margin: 0 },
});

// ---------- helpers
function eqRuns(s, base) {
  // "K_{0}" -> subscript, "x^{2}" -> superscript, **bold** spans
  const runs = []; const re = /(_\{[^}]*\}|\^\{[^}]*\}|\*\*[^*]+\*\*)/g; let last = 0, m;
  while ((m = re.exec(s)) !== null) {
    if (m.index > last) runs.push({ text: s.slice(last, m.index), options: { ...base } });
    const t = m[0];
    if (t.startsWith("_")) runs.push({ text: t.slice(2, -1), options: { ...base, subscript: true } });
    else if (t.startsWith("^")) runs.push({ text: t.slice(2, -1), options: { ...base, superscript: true } });
    else runs.push({ text: t.slice(2, -2), options: { ...base, bold: true } });
    last = m.index + t.length;
  }
  if (last < s.length) runs.push({ text: s.slice(last), options: { ...base } });
  return runs;
}
function para(lines, base) { // array of strings -> runs with breaks
  const out = [];
  lines.forEach((l, i) => {
    const r = eqRuns(l, base);
    if (i < lines.length - 1) r[r.length - 1].options.breakLine = true;
    out.push(...r);
  });
  return out;
}
function kicker(s, text, dark) {
  s.addText(text, { x: X0, y: 0.889, w: 11.902, h: 0.228, fontSize: 12, bold: true, color: dark ? LRED : RED, margin: 0, charSpacing: 1, isTextBox: true, objectName: "kicker" });
}
let APPX = false, BN = 0;
function content(kick, title, sec) {
  if (APPX) sec = "Backup";
  const s = pres.addSlide({ masterName: "CONTENT", sectionTitle: sec });
  if (APPX && !/^A\d/.test(kick)) { BN += 1; kick = `B${BN} · ` + kick.replace(/^\d+ · /, ""); }
  kicker(s, kick);
  s.addText(title, { placeholder: "title" });
  return s;
}
function img(s, name, x, y, maxW, maxH, align) {
  const [w0, h0] = SZ[name]; const k = Math.min(maxW / w0, maxH / h0); const w = w0 * k, h = h0 * k;
  const xx = align === "right" ? x + maxW - w : align === "center" ? x + (maxW - w) / 2 : x;
  s.addImage({ path: FIG + name + ".png", x: xx, y, w, h, altText: name.replace(/_/g, " "), objectName: name });
  return { x: xx, y, w, h };
}
function stat(s, x, y, w, value, label, opts = {}) {
  s.addShape(pres.shapes.LINE, { x, y, w, h: 0, line: { color: opts.rule || INK, width: 1 } });
  s.addText(value, { x, y: y + 0.07, w, h: 0.42, fontSize: opts.vsize || 24, bold: true, color: opts.color || INK, margin: 0, isTextBox: true, valign: "top" });
  s.addText(eqRuns(label, { fontSize: 12, color: INK2 }), { x, y: y + 0.5, w, h: opts.lh || 0.46, margin: 0, isTextBox: true, valign: "top" });
}
function note(s, x, y, w, h, lines, size) {
  s.addShape(pres.shapes.LINE, { x: x + 0.014, y, w: 0, h, line: { color: RED, width: 1.25 } });
  s.addText(para(lines, { fontSize: size || 12, color: INK2 }), { x: x + 0.164, y, w: w - 0.164, h, margin: 0, isTextBox: true, valign: "top", paraSpaceAfter: 2 });
}
function rows(s, x, y, w, labW, items, opt = {}) {
  // items: [label, text] ; horizontal rules between
  const rh = opt.rh || 0.62, fs = opt.fs || 13;
  items.forEach(([lab, txt], i) => {
    const yy = y + i * rh;
    s.addShape(pres.shapes.LINE, { x, y: yy, w, h: 0, line: { color: RULE, width: 0.75 } });
    s.addText(eqRuns(lab, { fontSize: opt.lfs || 14, bold: true, color: opt.lcol || INK }), { x, y: yy + 0.08, w: labW - 0.1, h: rh - 0.12, margin: 0, isTextBox: true, valign: "top" });
    s.addText(eqRuns(txt, { fontSize: fs, color: INK3 }), { x: x + labW, y: yy + 0.08, w: w - labW, h: rh - 0.12, margin: 0, isTextBox: true, valign: "top" });
  });
}
function box(s, x, y, w, h, head, body, opt = {}) {
  s.addShape(pres.shapes.RECTANGLE, { x, y, w, h, fill: { color: opt.fill || "FFFFFF" }, line: { color: opt.line || RULE, width: 1 } });
  s.addText(eqRuns(head, { fontSize: opt.hfs || 12, bold: true, color: opt.hcol || INK }), { x: x + 0.12, y: y + 0.08, w: w - 0.24, h: 0.26, margin: 0, isTextBox: true, valign: "top" });
  if (body) s.addText(para(body, { fontSize: opt.bfs || 11, color: INK2 }), { x: x + 0.12, y: y + 0.36, w: w - 0.24, h: h - 0.42, margin: 0, isTextBox: true, valign: "top" });
}
function arrow(s, x1, y1, x2, y2, col) {
  s.addShape(pres.shapes.LINE, { x: Math.min(x1, x2), y: Math.min(y1, y2), w: Math.abs(x2 - x1), h: Math.abs(y2 - y1),
    flipH: x2 < x1, flipV: y2 < y1, line: { color: col || INK2, width: 1.25, endArrowType: "triangle" } });
}
const N = (s, t) => s.addNotes(t);

// ===================================================================================================== SIMPLE MAIN DECK (v2)
function bigStat(s, x, y, w, value, label, color) {
  s.addText(value, { x, y, w, h: 0.62, fontSize: 36, bold: true, color: color || INK, margin: 0, isTextBox: true, valign: "top" });
  s.addText(eqRuns(label, { fontSize: 14, color: INK2 }), { x, y: y + 0.66, w, h: 0.62, margin: 0, isTextBox: true, valign: "top" });
}
function flow(s, items, y, h, opt = {}) {
  const n = items.length, gap = opt.gap || 0.42, w = (W - gap * (n - 1)) / n;
  items.forEach(([head, body, hl], i) => {
    const x = X0 + i * (w + gap);
    s.addShape(pres.shapes.RECTANGLE, { x, y, w, h, fill: { color: hl ? TINT : "FFFFFF" }, line: { color: hl === "red" ? RED : hl ? INK : RULE, width: 1.25 } });
    s.addText(head, { x: x + 0.15, y: y + 0.15, w: w - 0.3, h: 0.36, fontSize: opt.hfs || 16, bold: true, color: hl === "red" ? RED : INK, margin: 0, isTextBox: true });
    s.addText(eqRuns(body, { fontSize: opt.bfs || 13, color: INK2 }), { x: x + 0.15, y: y + 0.58, w: w - 0.3, h: h - 0.7, margin: 0, isTextBox: true, valign: "top" });
    if (i < n - 1) arrow(s, x + w + 0.04, y + h / 2, x + w + gap - 0.04, y + h / 2, INK);
  });
}
function bullets(s, x, y, w, h, head, color, L, fs) {
  s.addText(head, { x, y, w, h: 0.34, fontSize: 15, bold: true, color, margin: 0, isTextBox: true });
  s.addShape(pres.shapes.LINE, { x, y: y + 0.4, w, h: 0, line: { color, width: 1.25 } });
  const runs = [];
  L.forEach((t, i) => {
    const r = eqRuns(t, { fontSize: fs || 12.5, color: INK3 });
    r[0].options.bullet = true;
    if (i < L.length - 1) r[r.length - 1].options.breakLine = true;
    runs.push(...r);
  });
  s.addText(runs, { x, y: y + 0.52, w, h: h - 0.52, margin: 0, isTextBox: true, valign: "top", paraSpaceAfter: 5 });
}

function gif(s, name, x, y, maxW, maxH) {
  const [w0, h0] = SZ[name]; const k = Math.min(maxW / w0, maxH / h0); const w = w0 * k, h = h0 * k;
  s.addImage({ path: FIG + name + ".gif", x: x + (maxW - w) / 2, y, w, h, altText: name.replace(/_/g, " "), objectName: name });
}
// 1 title
pres.addSection({ title: "Main" });
{
  const s = pres.addSlide({ masterName: "DARK", sectionTitle: "Main" });
  s.addShape(pres.shapes.RECTANGLE, { x: X0, y: 2.181, w: 1.111, h: 0.042, fill: { color: RED }, line: { color: RED, width: 0 } });
  s.addText([{ text: "Fast cathode response", options: { breakLine: true } }, { text: "for the NA60+ MWPC" }], { x: X0, y: 2.45, w: 11.9, h: 1.45, fontSize: 46, bold: true, color: DTXT, margin: 0, isTextBox: true, valign: "top" });
  s.addText("Can ten numbers per ion cloud replace the full Garfield++ signal calculation?", { x: X0, y: 4.0, w: 11.9, h: 0.45, fontSize: 24, color: DTXT, margin: 0, isTextBox: true });
  s.addText("2100 V · B = 0 · Ar/CO₂ 70:30 · idealized 9-anode cell · 192 Garfield++ muons", { x: X0, y: 4.62, w: 11.9, h: 0.365, fontSize: 18, color: DSUB, margin: 0, isTextBox: true });
  s.addText("Development validation on non-sealed events; the sealed holdout is still closed · November 2026", { x: X0, y: 6.367, w: 11.9, h: 0.272, fontSize: 13, color: MUTED, margin: 0, isTextBox: true });
  N(s, "This talk continues the avalanche study. That study gave us where the positive ions are born; today is about the signal those ions induce on the U and V cathode strips.\n\nThe plan: first, how one ion makes a strip signal. Second, how the full Garfield++ calculation does this for a whole muon, and how far we can trust it. Third, the fast model K2A, which replaces the full calculation by ten numbers per ion cloud and a table, and how well it reproduces the full calculation.\n\nEverything is at one setup, 2100 V without magnetic field, and it is a development test: the sealed holdout events have not been opened.");
}
// 1b geometry
{
  const s = content("THE DETECTOR", "The cell: nine anode wires between two strip cathodes", "Main");
  img(s, "geometry", X0, 1.75, 11.556, 3.6, "center");
  rows(s, X0, 5.48, 11.556, 1.3, [
    ["Anodes", "9 wires along w, 30 µm diameter, 3 mm apart, at v = 0, +2100 V; gas Ar/CO₂ 70:30, B = 0"],
    ["Cathodes", "grounded planes at v = ±3 mm, cut into 1.7 mm strips: U on the upper plane, V on the lower"],
    ["Stereo", "strips almost perpendicular to the wires, tilted ±5.7°: U = w − 0.1u, V = w + 0.1u → w = (U + V)/2, u = (V − U)/0.2"],
  ], { rh: 0.43, fs: 11.5, lfs: 12 });
  N(s, "Before the signal, the geometry, because everything later refers to it. The coordinates: w runs along the anode wires, u across them in the wire plane, and v perpendicular to the planes.\n\nIn the middle, the cross-section: nine anode wires, 30 µm thick (drawn much bigger here), 3 mm apart, held at +2100 V, halfway between two grounded cathode planes 3 mm above and below. The upper cathode carries the U strips, the lower one the V strips. Ions born above a wire drift up to U, ions born below drift down to V. The three red wires, −1, 0 and +1, are the ones the K2A response table currently covers; clouds on the other wires are refused. This nine-wire cell is a simulation model; the real chamber has many more wires, and the outermost wires of the model feel its artificial edge.\n\nOn the right, the view from above. The strips are 1.7 mm wide and run almost perpendicular to the wires, so a strip number measures the position along the wire, w. The U strips are tilted by +5.7° and the V strips by −5.7°: tan of the angle is 0.1. Because of the opposite tilts, the same point has slightly different U and V strip coordinates, U = w − 0.1u and V = w + 0.1u. Adding them gives w, subtracting them gives u: that is how the two planes together measure both coordinates. The difference is small, 0.2 times u, which is why the position across the wires is less precise than along them.\n\nOn the left, the same in 3D, with five of the nine wires.");
}
// 2 one ion
{
  const s = content("THE SIGNAL", "One ion: the strip signal is induced while the ion drifts", "Main");
  img(s, "one_ion", X0, 1.8, 11.556, 4.3, "center");
  note(s, X0, 6.18, 11.5, 0.58, ["Induced charge on a strip = ion charge × change of that strip's **weighting potential** along the ion path (Shockley–Ramo). Both planes see the ion at first; only the plane it reaches keeps the charge. The electrons go ≈ 3 µm to the wire: a prompt step of ≈ 1.4 % of e per plane."], 12);
  N(s, "This is the basic mechanism, for a single positive ion born 2.8 µm above the anode surface, at the top of the wire, which is where the avalanche ends.\n\nLeft: the ion follows the field line straight up to the U cathode and arrives after 43 µs. Most of the time is spent far from the wire: after 100 ns it is only 85 µm from the wire axis, after 7 µs at 0.9 mm.\n\nThe induced charge on a strip is given by the Shockley–Ramo theorem: the ion charge times the change of the strip's weighting potential along the path. The weighting potential is the potential you get with that strip at 1 V and every other conductor, including the anode wires, at 0 V.\n\nMiddle: the strip directly above the ion collects the full elementary charge when the ion lands. Its neighbour first rises and then returns to zero as the ion approaches the centre strip, so its current is bipolar. The strip on the opposite plane rises too, because at first the ion is still close to the wire and both cathodes see it equally, and then goes back to zero as the ion moves away from it.\n\nRight: summed over each plane. Within the first 7 µs both planes have a similar signal; only later does the U plane take all of it. Only about 17 % of the final charge on the collecting strip is induced in the first 7 µs.\n\nThe electrons: each electron is created next to its ion and moves only about 3 µm to the wire, in well under a nanosecond. Their contribution is a prompt step equal to the weighting potential at the birth point, about 1.4 % of e per plane. Ion plus electrons give exactly one elementary charge on the landing strip and zero elsewhere, as charge conservation requires. In real events the electron step is 3 to 6 % of the strip signal in the first 7 µs. The primary electrons drifting from the track to the wire are not multiplied, so their induced signal is smaller by the gas gain and is neglected.\n\nThis figure is computed with the same field, ion mobility and weighting field as the full calculation, by the independent Python code of backup B1, which reproduces the Garfield++ result.");
}
// 2b animation one ion
{
  const s = content("THE SIGNAL · ANIMATION", "One ion on its way to the cathode", "Main");
  gif(s, "anim_one", X0, 1.75, 11.556, 4.75);
  note(s, X0, 6.55, 11.5, 0.3, ["Plays in slideshow mode. Time runs on a log scale; same calculation as the previous slide."], 11);
  N(s, "The same ion as on the previous slide, now in motion. On the left, we look along the wire, so the U strips above and the V strips below are seen side by side; the strips darken as they collect induced charge. In the middle, a zoom that follows the ion, and the clock. On the right, the induced charge and the current on the strip above (U0), its neighbour, and the strips below.\n\nThings to watch: at the very beginning the green dot, the electron, reaches the wire surface within a tenth of a nanosecond; that is the small prompt step. Then the ion moves out: very fast at first, it covers its first 100 µm in about 100 ns, then slower and slower; it needs 43 µs to cross the 3 mm gap. The charge on U0 grows by roughly the same amount per decade of time, which is why the time axis is logarithmic. The neighbour and the V strip rise and then fall back; their current changes sign, shown dashed.");
}
// 3 full calculation
{
  const s = content("THE FULL CALCULATION", "Garfield++ repeats this for every ion of a muon: ≈ 85 s per event", "Main");
  flow(s, [["Muon", "Geant4 track; Heed primary electrons in the gas"],
           ["Avalanche", "Garfield++ microscopic avalanche: ion birth points, ≤ 256 sampled ions per primary, archived"],
           ["Ion drift", "Garfield++ drift of every sampled ion in the 2100 V field, Ar⁺ mobility table", true],
           ["Weighting field", "U/V strip weighting potentials of the cell, wires included", true],
           ["Strip signals", "sum over all ions + prompt electron step, 10 ns bins"]], 1.95, 2.2, { hfs: 15, bfs: 12.5 });
  bigStat(s, X0, 4.55, 3.6, "≈ 85 s", "per muon on one CPU for the shaded steps");
  bigStat(s, 4.85, 4.55, 3.6, "40–100 µs", "for the ions to reach the cathode: long, slow signals");
  bigStat(s, 8.85, 4.55, 3.6, "3–6 %", "of the 0–7 µs strip signal comes from the electrons");
  note(s, X0, 6.2, 11.5, 0.5, ["Numerics cross-checked: an independent re-implementation of the field and ion drift reproduces it to 0.3 % (backup B1). Physics inputs, above all the Ar⁺ mobility, are not yet checked against data."], 11.5);
  N(s, "This is the full calculation, the reference for everything that follows; in the code it is called S0.\n\nA Geant4 muon crosses the chamber; Heed gives the primary electrons. Each primary electron drifts to a wire and makes an avalanche, simulated microscopically with Garfield++; this was the subject of the avalanche talk, and the ion birth points were archived. To keep the files manageable, at most 256 ions per primary electron are stored, each with a weight.\n\nThen, for the signal, every stored ion is drifted by Garfield++ to the cathode in the electric field of the cell, and along each path the weighting potential of every U and V strip is evaluated. Summing over all ions, plus the prompt electron step, gives the strip currents in 10 ns bins.\n\nThe two shaded steps are the expensive part: about 85 seconds per muon. The ions need 40 to 100 µs to reach the cathode, depending on where they start. The electron step is small but not negligible: 3 to 6 % of the strip signal in the first 7 µs, measured in three example events.");
}
// 3b animation avalanche
{
  const s = content("THE FULL CALCULATION · ANIMATION", "An avalanche: many ions, each on its own path", "Main");
  gif(s, "anim_cloud", X0, 1.75, 11.556, 4.75);
  note(s, X0, 6.55, 11.5, 0.3, ["Plays in slideshow mode. 60 ions, 80 % born above the wire and 20 % below; positions schematic."], 11);
  N(s, "An avalanche is many such ions at once. Here 60 ions, most of them born on the upper side of the wire and some on the lower side. Each follows its own field line: the upper ones go to the U cathode, the lower ones curve around to V. The full calculation does exactly this for every stored ion of every avalanche of a muon, and evaluates the weighting potential of every strip along every path; that is where the 85 seconds go.\n\nOn the right, the charge on the strips summed over the ions. Because a fifth of the ions go down, the V strip ends up with real charge too. Early on, both planes see the cloud almost equally; the split between U and V develops only as the ions move away from the wire. This split is exactly what K2A's angular numbers must get right.");
}
// 5 idea
{
  const s = content("THE IDEA", "K2A summarises each ion cloud and looks up its signal in a table", "Main");
  flow(s, [["Ion cloud", "all ions of one primary electron on one anode"],
           ["10 numbers", "charge, time, radius, strip position, angular shape (2 harmonics), up/down asymmetry", true],
           ["Response table", "single-ion signals computed once with the same ion paths and weighting field as the full calculation", true],
           ["Strip signals", "U and V currents on absolute strips"]], 2.05, 1.95);
  note(s, X0, 4.45, 11.5, 1.6, ["Why these ten numbers: the avalanche study showed that clouds are short in time and small along the wire, that ions are born ≈ 17.5 µm from the anode axis, and that most clouds sit on one side of it.",
    "Whether they are enough is measured, not assumed: the largest approximation is using one radius per cloud (backup B4); the next slides show the table and the ten numbers."], 15);
  N(s, "The idea of K2A: instead of following every ion, describe each ion cloud, all ions from one primary electron on one wire, by ten numbers: its charge, its time, an effective radius, its position in strip coordinates, two angular harmonics and the up/down asymmetry.\n\nThe response table is exactly the one-ion signal of slide 2, computed once for a grid of start points around the wire: radius, angle and strip offset, up to 8 µs, with the same ion paths and the same weighting field as the full calculation. For each cloud K2A combines the table entries according to its ten numbers; summing all clouds gives the U and V strip currents.\n\nThe choice of the ten numbers comes from the avalanche study. Whether they are enough is a measured question; the largest single approximation turns out to be using one radius per cloud.");
}
// 5a the table
{
  const s = content("THE TABLE", "Single-ion signals are computed once and stored", "Main");
  img(s, "table_coverage", X0, 1.72, 11.556, 4.05, "center");
  note(s, X0, 5.92, 11.5, 0.85, ["**3 wires × 1,008 start points × 121 strip offsets × 200 times (0–8 µs)**, U and V: ≈ 585 MB, built once from Garfield++ ion paths and the weighting field. Each entry is one ion's signal on one strip. For K2A the 72 angles are pre-combined into 6 kernels: 57 MB (slide 14). Nothing between the wires is sampled."], 11.5);
  N(s, "This is the single-ion table K2A is built from. It is not a map of the gas volume. It is a table of single-ion signals, for ions starting very close to three wires: −1, 0 and +1.\n\nPanel (a): the red lines are the ion paths in the table, from start points around those three wires to the cathodes. Each table entry follows such a path and records the induced charge on every strip along the way, so the whole region between wire and cathode is covered by the stored paths, not by a grid. Wires ±2 to ±4 have no entries; an event with clouds there is refused today. Since the field repeats from wire to wire, those wires can be added by reusing the central table with the stereo shift, which is the planned fix.\n\nPanel (b): the start points around one wire: 14 radii from the wire surface out to 135 µm, times 72 angles, 1,008 points per wire. Real clouds use only the innermost two or three rings; avalanches all happen within a few micrometres of the surface.\n\nPanel (c): along the wire nothing changes, so the table only needs strip offsets within ±10.2 mm of the cloud. A cloud anywhere along the wire is handled as: which strip it is over, a whole-number shift of the result, plus where on that strip it sits, from the table.\n\nIn total 3 wires × 1,008 start points × 121 strip offsets × 200 times, for both planes: about 585 MB, computed once. K2A does not read it directly: for each wire, radius, strip offset and time, the 72 angles are combined in advance into six kernels (a ring, top-minus-bottom, left-minus-right, two concentration terms and an up/down correction), which is the 57 MB file K2A reads; slide 14 shows them.");
}
// 5b ten numbers: anatomy
{
  const s = content("THE TEN NUMBERS", "What K2A keeps from each ion cloud", "Main");
  img(s, "cloud_anatomy", X0, 1.78, 11.556, 4.05, "center");
  note(s, X0, 5.93, 11.5, 0.85, ["**N** charge · **t** birth time of the primary electron · **r**_{eff} = exp⟨ln r⟩ · **D**_{U}, **D**_{V} position along the wire in the U and V strip frames · **C**_{n}, **S**_{n} = ⟨cos nθ⟩, ⟨sin nθ⟩ for n = 1, 2 · **A** = ⟨sign sin θ⟩ = (charge above − charge below)/N. All averages are charge-weighted over the ions of one cloud = one primary electron on one anode."], 11.5);
  N(s, "This slide shows what the ten numbers are, on two clouds with the same charge. The ion positions are schematic, but every number printed under the panels is computed from these points with exactly the formulas in the code (p3_birth_moments and cathode_engine).\n\nA cloud is all the ions of one primary electron on one anode wire. Its position around the wire is described in polar coordinates about the wire centre: r is the distance from the wire axis, θ the angle measured from the u direction towards +v, so θ = 90° is straight towards the U cathode.\n\nN is the charge of the cloud in fC. t is one time for the whole cloud: the charge-weighted mean birth time of the primary's ions; a single avalanche lasts only about 66 ps, so one time is enough. r_eff is the geometric mean radius, exp of the mean of ln r: 17.3 µm for the compact cloud, 20.5 µm for the wide one. D_U and D_V are where the cloud sits along the wire, measured in the U and V strip frames, shown in the top view on the right: the U and V strips are almost perpendicular to the wires and tilted by ±5.7°, so the same point has different coordinates in the two frames.\n\nThe angular shape is described by the first two Fourier harmonics: C1, S1 give the mean direction, the arrow; C2, S2 how elongated or two-sided the cloud is. The grey curve is the angular shape that these four numbers keep. Finally A is the charge above the wire minus the charge below, divided by N: +1 for cloud 1, which lies completely on the upper side, −0.1 for the wrapped cloud 2. A matters because the half of the cloud above the wire drifts to the U cathode and the half below to V.\n\nWhat is thrown away: the individual ion positions, the spread of radii within a cloud, angular structure beyond the second harmonic, and the spread of birth times within a primary.");
}
// 5c ten numbers: effects
{
  const s = content("THE TEN NUMBERS", "What each number does to the signal", "Main");
  img(s, "param_effects", X0, 1.8, 11.556, 3.3, "center");
  rows(s, X0, 5.2, 11.556, 1.75, [
    ["N, t", "scale the signal and shift it in time (not shown)"],
    ["r_{eff}, angles, D", "r_{eff} changes the early signal (−40 % to +13 % at 1 ns, < 6 % at 7 µs); angles and A set the U/V split; D the sharing between strips"],
    ["Ten vs all", "the wide cloud 2 from its ten numbers vs ion by ion: 0.2 % difference"],
  ], { rh: 0.5, fs: 11.5, lfs: 12 });
  N(s, "Now what each number does, computed with the same field, ion drift and weighting field as the one-ion slide. All curves are the induced charge, ion term, on the strip directly above the wire, from 1 ns to 7 µs.\n\nN multiplies the signal and t shifts it in time; that needs no plot.\n\nFirst panel, the radius. The same cloud shape, moved so that r_eff is 16, 17.5, 20 or 25 µm, shown relative to 17.5 µm. An ion born further from the wire has less distance left in the strong field near the wire, so its early signal is smaller: −40 % at 1 ns for 25 µm. But by 7 µs the difference is below 6 %. The reason for the logarithmic average: near the wire the field and the weighting potential both go like ln r, so once an ion has moved well beyond its birth radius, its induced charge depends on ln r0 linearly, and the mean of ln r0 is then exact. At the earliest times, while the ion is still near its birth point, this is not true; that is where the one-radius approximation causes K2A's early residual, 10 to 50 ns. In real clouds r_eff is 17.5 µm with a spread of only 0.17 µm between clouds; the approximation is about the spread of radii inside one cloud.\n\nSecond panel, the angles. A cloud on the upper side gives the U strip a large signal; the same cloud mirrored to the lower side gives a small one that turns over, because those ions drift away to V; a uniform ring is in between. So the angular numbers decide how the charge splits between the U and V planes. Why A on top of the harmonics: the fraction of charge above the wire is 1/2 + (2/π)(S1 + S3/3 + S5/5 + ...); keeping only n ≤ 2 drops S3, S5 and would move charge between U and V. The hemisphere term restores the exact up/down split. In the code, its coefficient β is A minus what the truncated harmonics already give, divided by the overlap of the hemisphere function with its part orthogonal to the kept harmonics.\n\nThird panel, D: moving the cloud along the wire by half a strip or one strip changes how the charge is shared between neighbouring strips.\n\nLast panel: the wide, wrapped cloud 2 computed ion by ion from its 60 ions, and computed from its ten numbers with the K2A formula at its r_eff. The difference is 0.18 % on the U strip and 0.12 % on V. This isolates the compression itself; the table interpolation used by the real K2A adds to it.");
}
// W1-W5 worked example: one primary electron -> cloud (ten numbers) -> K2A table -> strip signals
function recordBox(s, x, y, w, rowsIn, head, planned) {
  s.addText(head, { x, y, w, h: 0.32, fontSize: 13, bold: true, color: planned ? RED : INK, margin: 0, isTextBox: true });
  rows(s, x, y + 0.4, w, w * 0.4, rowsIn, { rh: 0.36, fs: 11.5, lfs: 11.5 });
}
{
  const s = content("WORKED EXAMPLE", "From one primary electron to the strip signals", "Main");
  flow(s, [["1 · Primary", "Heed: one electron at (u, v, w, t_{0})"],
           ["2 · Its avalanche", "→ one ion cloud, described by ten numbers", true],
           ["3 · Locate", "wire, r_{eff}, D: where to read the K2A table"],
           ["4 · Mix", "6 stored kernels × 1, C_{1}, S_{1}, C_{2}, S_{2}, β"],
           ["5 · Scale, shift, add", "× N, shifted by t; add all clouds of the muon", "red"]], 1.95, 1.75, { hfs: 14, bfs: 12, gap: 0.3 });
  rows(s, X0, 4.0, W, 2.35, [
    ["Step 2 today", "the Garfield++ microscopic avalanche (up to 256 stored ions per primary) → the ten numbers; this is what was validated"],
    ["Step 2 planned", "one random draw from a **primary LUT**: per start cell, stored 2100 V outcomes (wire, delay, Δw, N, shape); not built yet"],
    ["Steps 3–5", "K2A as validated: per cloud and strip, 6 kernels × 4 table points × 200 times = 4,800 multiply-adds; no loop over ions or angles"],
    ["Example", "one primary, followed with real numbers on the next four slides (cloud = the compact example cloud of the ten-numbers slides)"],
  ], { rh: 0.58, fs: 12, lfs: 12.5 });
  N(s, "The next slides follow one primary electron all the way to the strip signals, with real numbers, so that it is clear how the ten numbers and the precomputed table come together.\n\nThe chain has five steps. Heed gives a primary electron somewhere in the gas. It drifts to a wire and makes an avalanche; the avalanche's ions form a cloud, and K2A describes that cloud by ten numbers. Those numbers tell K2A where to read its table, the wire, the radius and the strip offset, and how to mix the six signals stored there. Finally the result is scaled by the cloud's charge, shifted to the cloud's time, and added up over all the clouds of the muon.\n\nStep 2 is where today and the plan differ. Today the ten numbers come from the Garfield++ microscopic avalanche: tens of thousands of electrons simulated, up to 256 ions stored per primary, and the ten numbers computed from them. That is the chain that was validated. The plan is to replace it by a table of primaries: for each start cell around a wire, a list of real 2100 V avalanche outcomes from the archives; for a new primary we draw one of them at random. That table does not exist yet.\n\nSteps 3 to 5 are K2A exactly as validated. The cost per cloud and strip is fixed: six kernels, four table points for the interpolation in radius and strip offset, 200 times. There is no loop over ions or over angles at run time; the angles were summed when the table was built.");
}
{
  const s = content("WORKED EXAMPLE · STEPS 1–2", "Steps 1–2: a primary, its start cell, and its avalanche", "Main");
  img(s, "worked_primary", X0, 1.75, 7.6, 3.6);
  recordBox(s, 8.75, 1.8, 3.7, [["survived", "yes (not attached)"], ["wire", "start wire + 0 → wire 0"], ["Δw", "+0.05 mm"], ["delay", "38 ns"],
    ["N", "6.0 fC"], ["r_{eff}", "17.3 µm"], ["C_{1}, S_{1}", "0.30, 0.93"], ["C_{2}, S_{2}", "−0.75, 0.53"], ["A", "1.00 (all above the wire)"]], "Drawn record (one avalanche)", false);
  note(s, X0, 5.55, 11.5, 1.2, ["**Step 1:** Heed puts a primary at u = +0.33 mm, v = +0.87 mm, w = 12.35 mm, t_{0} = 2 ns. Nearest wire 0; relative to it, start cell (18, 19) of a 30 × 30 grid of 0.1 × 0.2 mm cells.",
    "**Step 2:** its avalanche, as one record. Today: computed by Garfield++. Planned primary LUT: drawn at random from the few hundred archived 2100 V outcomes of primaries that started in this cell (not built yet). Values shown = the example cloud."], 11.5);
  N(s, "Step 1. Heed has produced a primary electron at u = +0.33 mm, v = +0.87 mm, so 0.33 mm to the side of wire 0 and 0.87 mm above the wire plane, at w = 12.35 mm along the wire and at time 2 ns. On the left, the cross-section of one wire cell with a grid of 0.1 by 0.2 mm cells, the same grid as LUT500. The primary is the green star; it falls in cell (18, 19). The position along the wire does not select a cell, because nothing changes along the wire.\n\nThe green line is its path to the wire, the electric field line; in reality the electron diffuses around it. It arrives on the upper right of the wire and the avalanche develops there. On the right, the zoom: the ions of the avalanche sit in a thin crescent on top of the wire, 2 to 3 µm from its surface.\n\nStep 2 is what that avalanche looks like as one record, the table on the right. The primary survived; it was collected on wire 0; the cloud sits 0.05 mm further along the wire than the start; it formed 38 ns after the primary was created, mostly drift time; it carries 6 fC; and its shape is described by r_eff and the angular numbers, which say: on top of the wire, slightly to the right, concentrated.\n\nToday this record is computed by Garfield++. In the planned fast chain it would be drawn at random from the outcomes of real archived primaries that started in the same cell; another draw would give another gain and a slightly different shape, which is how the fluctuations enter. The values shown are the example cloud of the earlier slides, which is typical of archived 2100 V clouds.");
}
{
  const s = content("WORKED EXAMPLE · STEP 3", "Step 3: the record says where to read the table", "Main");
  img(s, "worked_topview", X0, 1.72, W, 3.55, "center");
  rows(s, X0, 5.4, W, 2.1, [
    ["Cloud position", "wire 0 (u = 0), w = 12.35 + 0.05 = **12.40 mm**, time t = 2 + 38 = **40 ns**, radius r_{eff} = 17.3 µm"],
    ["Strips", "U = w − 0.1u = 12.40 → strip U7 (centre 11.90): **D = +0.50 mm**; U8: −1.20; U6: +2.20 (V the same here, since u = 0)"],
    ["Weights", "1, C_{1} = 0.30, S_{1} = 0.93, C_{2} = −0.75, S_{2} = 0.53, β = −0.014 (computed from A)"],
  ], { rh: 0.44, fs: 11.5, lfs: 12 });
  N(s, "Step 3 turns the record into the cloud's ten numbers, and these say where in the K2A table to read.\n\nThe cloud is on wire 0, so at u = 0. Along the wire it sits at 12.35 plus 0.05, 12.40 mm. Its time is the primary's 2 ns plus the 38 ns delay, 40 ns. Its radius is r_eff, 17.3 µm.\n\nThe pictures are the two cathode planes seen from above: the U strips on the upper cathode on the left, the V strips on the lower cathode on the right, tilted in opposite directions; the red vertical line is wire 0. The strip coordinate is U = w − 0.1u; at u = 0 that is 12.40 mm. U strips are 1.7 mm wide, so the cloud is over strip U7, whose centre is at 11.90 mm, 0.50 mm away: D = +0.50 mm. For the neighbours, D is the distance from their centres: U8 is 1.2 mm away on the other side, U6 is 2.2 mm away. Here V gives the same numbers because the cloud is at u = 0; on wire k the U and V coordinates differ by 0.6 times k millimetres, and that difference is how the two planes measure u.\n\nFinally the mixing weights: 1, then C1, S1, C2, S2 directly from the record, and β, which is computed from A so that the charge above and below the wire is exactly right. So: four of the ten numbers, wire, r_eff, D_U and D_V, select where to read; five, the angular numbers, set the weights; and N and t come last.");
}
{
  const s = content("WORKED EXAMPLE · STEP 4", "Step 4: read six stored kernels and mix them", "Main");
  img(s, "worked_lookup", X0, 1.72, W, 3.65, "center");
  formula(s, 5.5, "U7, τ = 7 µs:  0.0948 + 0.30·0.0012 + 0.93·0.0626 − 0.75·(−0.0093) + 0.53·0.0006 − 0.014·0.022 = **0.1606** e per ion  (ion by ion 0.1602)", 12.5);
  note(s, X0, 6.12, 11.5, 0.65, ["The table holds, for each wire, radius, strip offset and time, six signals: a uniform ring (K_{0}), the extra signal of a top/bottom (Ks_{1}) or left/right (Kc_{1}) imbalance, of concentration (Kc_{2}, Ks_{2}), and the up/down correction (K_{A}). The 72 start angles were summed into these six once, when the table was built."], 11);
  N(s, "Step 4 is the table lookup itself, for strip U7.\n\nLeft: at wire 0, radius 17.3 µm and strip offset +0.50 mm, the table holds six curves over time. These are the six stored kernels. The black one, K0, is the signal a uniform ring of ions around the wire would give. The orange solid one, Ks1, is the extra signal if the ions sit more on top than at the bottom; the others are the left-right imbalance, the concentration terms and the small up/down correction. The table does not store ions at 72 angles any more; the angles were summed into these six combinations once, when the table was built. In the real code the radius and the offset fall between table nodes, so the four nearest entries are interpolated.\n\nRight: each kernel multiplied by its weight from the cloud. The ring term is the base; the top-bottom term, S1 = 0.93 times Ks1, adds the most, because this cloud sits on top of the wire and its ions will drift towards the U cathode. The others are small. The red sum is the signal on U7 per ion of the cloud. The thick grey line under it is the same computed ion by ion from the 60 ions of the cloud: they agree within 0.3 % at 7 µs.\n\nThe formula at the bottom is that sum at 7 µs, with the numbers.");
}
{
  const s = content("WORKED EXAMPLE · STEP 5", "Step 5: scale by the charge, shift to the cloud's time", "Main");
  img(s, "worked_signals", X0, 1.72, W, 3.65, "center");
  note(s, X0, 5.55, 11.5, 1.2, ["**Scale and shift:** U7 = 6.0 fC × 0.1606 placed at 40 ns + 7 µs, plus the electrons' prompt step at 40 ns (6.0 × 0.0036 = 0.02 fC, from the same table). Each strip reads its own D row: U8 gets more than U6 because the cloud is 0.5 mm towards U8. V stops growing after ≈ 1 µs because the ions drift up, away from V.",
    "**Repeat:** the same for every primary of the muon (≈ 44 clouds), adding per strip; then the electronics shaping. Cost per cloud: 2 planes × 11 strips × ≈ 9,000 operations."], 11.5);
  N(s, "Step 5. The mix gives the signal per ion of the cloud. Multiply by the cloud's charge, 6 fC, and place it on the clock: the table's time τ counts from the avalanche, and this avalanche happened at 40 ns, so the value for τ = 7 µs belongs at 7.04 µs. At 40 ns there is also the small prompt step from the avalanche electrons, 0.02 fC on U7, read from the same table.\n\nThe left plot shows the U strips: U7 reaches about 1 fC at 7 µs. U8 gets more than U6, because the cloud sits 0.5 mm from U7's centre towards U8. The right plot shows the V strips on the other cathode: they rise at first, because while the ions are close to the wire both cathodes see them, and then stop growing after about a microsecond, as the ions drift up towards U.\n\nThat is the whole calculation for one cloud: for each of the 11 strips around it, in both planes, one table read of six kernels, one mix, one scale and shift. A muon has about 44 such clouds; the strip signals are the sums. Then the electronics shaping is applied.\n\nToday, in the validated chain, only step 2 is expensive, because the ten numbers come from the Garfield++ avalanche. With the planned primary LUT, step 2 becomes a table draw as well.");
}
// 6 test
{
  const s = content("THE TEST", "Same avalanches, two calculations, criteria fixed in advance", "Main");
  flow(s, [["Garfield++ avalanche", "archived ion births of one muon (no regeneration)"],
           ["Full calculation", "every ion drifted, weighting field ion by ion (slide 3)"],
           ["K2A: 10 numbers", "fast prediction per cloud; uses nothing from the full calculation", "red"],
           ["Compare", "waveforms, charge, position, timing, threshold decisions"]], 2.05, 1.85);
  bigStat(s, X0, 4.35, 3.6, "192", "independent muons, all stations and channels");
  bigStat(s, 4.85, 4.35, 3.6, "9", "acceptance criteria, frozen before the comparison (27 Nov)");
  bigStat(s, 8.85, 4.35, 3.6, "20", "sealed holdout events, not opened", RED);
  N(s, "To test K2A we take archived Garfield++ avalanches and compute the strip signal twice: once with the full calculation, once with K2A. Both start from the same ion births, so the only difference is the signal model.\n\nWe compare what reconstruction would use: the waveforms after a shaping stand-in, the charge per plane, the U/V charge ratio, the position from the strip centroids, the timing at threshold, and which strips are above threshold.\n\nNine acceptance criteria were written down and frozen on 27 November, before the comparisons. This talk uses 192 independent muons. A separate set of 20 sealed events is kept untouched for the final test.");
}
// 7 waveforms
{
  const s = content("RESULT · SIGNALS", "The signals agree strip by strip", "Main");
  img(s, "waves_typical", X0, 1.84, 11.556, 4.45, "center");
  note(s, X0, 6.36, 11.5, 0.42, ["A typical event: black = full Garfield++ calculation, red dashed = K2A. Difference below 0.3 % of the peak; K2A is slightly late on the rising edge."], 12);
  N(s, "A typical event: the three largest strips in each plane after shaping. Black is the full calculation, red dashed is K2A; on this scale you cannot separate them.\n\nThe small panels show the difference relative to the peak. It is below 0.3 % everywhere. There is a small systematic dip on the rising edge: K2A peaks about 0.1 ns later and 0.14 % lower. This comes from describing each cloud with one radius, and it is the same in all events.");
}
// 8 criteria
{
  const s = content("RESULT · CRITERIA", "All 192 events pass; charge is the tightest criterion", "Main");
  img(s, "criteria_margin", X0, 1.86, 7.6, 4.5);
  bigStat(s, 8.85, 1.95, 3.6, "192 / 192", "events pass all frozen criteria");
  bigStat(s, 8.85, 3.3, 3.6, "0.18 %", "typical waveform difference after shaping");
  bigStat(s, 8.85, 4.65, 3.6, "99 %", "of the charge limit used by the worst event: no margin left", RED);
  N(s, "For every criterion, how much of its allowed limit each event uses. Zero means perfect agreement with the full calculation; 100 % means right at the limit.\n\nAll 192 events pass every criterion. Position and timing use only a few percent of their limits, the waveform difference about 20 %.\n\nThe weak point is charge: the charge in the comparison window differs by up to 0.5 %, which is exactly the limit, and the U/V charge ratio uses up to 93 %. They pass, but with no margin, and we do not yet know why. That is the first thing to fix.");
}
// 9 speed
{
  const s = content("RESULT · SPEED", "K2A computes the signal about 50,000 times faster", "Main");
  img(s, "runtime", X0, 1.84, 11.556, 4.25, "center");
  note(s, X0, 6.2, 11.5, 0.55, ["Full calculation ≈ 85 s per event; K2A ≈ 1.6 ms to evaluate (≈ 12 ms including reading the file). The avalanche itself is not included in either."], 12);
  N(s, "Left: time per event. The full calculation takes about 85 seconds; K2A needs 7 ms to read the file, 2.5 ms to build the ten numbers and 1.6 ms to compute the signal.\n\nRight: the speedup for each event. Computing the signal alone is about 54,000 times faster; including file reading and building the numbers it is about 7,600 times faster.\n\nThese numbers are only for the signal calculation. Generating the avalanche is a separate cost, handled later by the fast avalanche model Fast4.");
}
// 10 limits
{
  const s = content("LIMITS", "What is not shown yet", "Main");
  img(s, "selection_bias", X0, 1.84, 6.4, 3.95);
  rows(s, 7.6, 1.95, 4.85, 1.7, [
    ["Small events", "tested up to 26 clouds; 38 % of events are that small"],
    ["First 7 µs", "the table ends there: ≈ 15 % of the final charge"],
    ["One setup", "2100 V, B = 0, ideal cell; other conditions need new tables"],
    ["Charge", "passes, but at the limit; cause unknown"],
    ["Reference", "K2A is checked against Garfield++, not against data; ion mobility provisional"],
    ["Readout", "stand-in shaper, not the real VMM3a"],
  ], { rh: 0.7, fs: 12.5, lfs: 13.5 });
  N(s, "Where the result does not yet apply.\n\nThe plot compares the tested events, red, with all events, grey. The test queue runs small events first, so we have only shown it for events with up to 26 clouds, about 38 % of the sample. Two much larger events also pass, but two is not a statistic.\n\nThe response table stops at 8 µs, and in the first 7 µs only about 15 % of the final charge has arrived; the slow tail is not modelled yet. Everything is at one setup, 2100 V without magnetic field. The charge criterion is at its limit.\n\nAnd as discussed in backup B1: K2A reproduces the full Garfield++ calculation; whether that calculation reproduces the detector, in particular the ion time scale, needs the right ion mobility and eventually a measured signal. The shaping is a placeholder for the real electronics.");
}
// 11 summary + next
{
  const s = content("SUMMARY", "K2A reproduces the full calculation; next: charge, domain, and data", "Main");
  s.addText("Shown", { x: X0, y: 1.9, w: 5.5, h: 0.4, fontSize: 18, bold: true, color: INK, margin: 0, isTextBox: true });
  s.addText("Next", { x: 6.95, y: 1.9, w: 5.5, h: 0.4, fontSize: 18, bold: true, color: RED, margin: 0, isTextBox: true });
  const shown = ["Ten numbers per cloud reproduce the full Garfield++ signal in all 192 tested events", "Waveforms agree to ≈ 0.2 %, positions to ≈ 1 µm, timing to 0.1 ns",
                 "The signal calculation is ≈ 50,000 times faster", "The full calculation is numerically sound: an independent code reproduces it"];
  const next = ["Find the cause of the charge difference", "Extend the table: more wires, larger radii, longer times; then the 20 sealed events",
                "Ion mobility for Ar/CO₂; compare with a measured signal", "Connect the fast avalanche model (Fast4) and real electronics"];
  [[shown, X0, INK], [next, 6.95, RED]].forEach(([L, x, c]) => {
    s.addShape(pres.shapes.LINE, { x, y: 2.38, w: 5.5, h: 0, line: { color: c, width: 1.25 } });
    s.addText(L.map((t, i) => ({ text: t, options: { bullet: true, breakLine: i < L.length - 1 } })),
      { x, y: 2.55, w: 5.5, h: 3.8, fontSize: 16, color: INK3, margin: 0, isTextBox: true, valign: "top", paraSpaceAfter: 12 });
  });
  N(s, "To answer the question of the talk: yes, within what we tested. Ten numbers per ion cloud and a precomputed table reproduce the full Garfield++ signal calculation in all 192 events: waveforms to about 0.2 %, positions to about a micrometre, timing to a tenth of a nanosecond, at about 50,000 times the speed. The full calculation itself is numerically sound: an independent implementation reproduces its single-ion response.\n\nNext: first understand the charge difference, because that criterion has no margin. Then extend the table to more wires, larger radii and longer times, test larger events, and run the sealed events once. On the physics side, the ion mobility for Ar/CO2 should replace the pure-argon table, and eventually a measured signal should check the full calculation itself. The last step is connecting the fast avalanche model and the real electronics response.");
}

// ===================================================================================================== BACKUP
pres.addSection({ title: "Backup" });
APPX = true;
{
  const s = pres.addSlide({ masterName: "DARK", sectionTitle: "Backup" });
  kicker(s, "BACKUP", true);
  s.addText("Technical detail for questions", { x: X0, y: 1.172, w: 11.6, h: 0.6, fontSize: 26, bold: true, color: DTXT, margin: 0, isTextBox: true });
  const items = ["B1  How far the full calculation can be trusted (independent cross-check)", "B2  A real strip signal over the full 100 µs", "B3  The ten cloud quantities and their motivation", "B4  K2A construction and the measured approximation budget",
                 "B5  Workflow and what depends on detector conditions", "B6  Validation design and execution gates", "B7  Error distributions and complexity", "B8  Detector observables", "B9  Validity domain in detail", "B10–B15  Why ten numbers and six kernels are enough: ion by ion → 72 angle bins → Fourier weights → six kernels",
                 "A1–A11  Criteria table, definitions, response table, reproducibility, thresholds, time collapse, worst event, residual and horizon, runtime, provenance, domain",
                 "Naming: \"full calc.\" = the full Garfield++ calculation (S0 in the code); T1 = one birth time per primary electron, T0 = each ion at its own birth time"];
  s.addText(items.map((t, i) => ({ text: t, options: { breakLine: i < items.length - 1 } })), { x: X0, y: 2.2, w: 11.3, h: 4.3, fontSize: 16, color: DSUB, margin: 0, isTextBox: true, paraSpaceAfter: 8, valign: "top" });
  N(s, "Backup slides: the full technical version of the talk.");
}
// ===================================================================================================== B1 trust
{
  const s = content("THE FULL CALCULATION", "How far we can trust it: numerics checked, physics inputs not yet", "Main");
  img(s, "crosscheck", X0, 1.84, 5.3, 4.1);
  bullets(s, 6.55, 1.86, 5.9, 2.35, "Checked: the numerics", INK, [
    "Field and ion drift re-implemented independently in Python (same weighting table): single-ion response agrees to 0.3 % (< 0.1 % after 100 ns); drift times 43–98 µs agree",
    "Weighting table: interpolation 1.5 × 10⁻⁵, series truncation 4 × 10⁻⁸; zero on the wires; strips add up to the whole-plane potential",
    "All 3,024 table ion paths end on the cathode (within 3 nm)",
  ], 12);
  bullets(s, 6.55, 4.25, 5.9, 2.1, "Assumed: not validated", RED, [
    "Ion mobility: Ar⁺ in pure Ar, used for Ar/CO₂ 70:30 → the time scale is provisional",
    "Electrons: a prompt step, no electron current",
    "Ideal cell: infinite planes, contiguous strips, B = 0, no space charge; no comparison with measured signals yet",
  ], 12);
  note(s, X0, 6.1, 5.3, 0.65, ["ALICE TPC: measured MWPC signal shapes agree with Garfield once the measured ion mobility is used; with an assumed ion species the timing was off by ≈ 15 % (JINST 19 (2024) P02038)."], 10.5);
  N(s, "Since everything later is a comparison with the full calculation, the obvious question is whether the full calculation itself is right. I separate two questions.\n\nFirst, numerics: does the code compute what we think it computes? I re-implemented the electric field of the nine wires between the two cathodes, and the ion drift with the same Ar+ mobility table, in Python, without any Garfield++ code; the weighting-potential table is the same one, so this checks the Garfield++ part. The plot compares the single-ion response, averaged over the birth angle, on the strip above the wire, with the table built from the Garfield++ ion paths, for two birth radii. They agree to 0.3 % overall and to better than 0.1 % after 100 ns; the small difference in the first tens of nanoseconds is not from the mobility interpolation, which I tested, and is not yet explained. The drift times to the cathode, 43 to 98 µs, are the same. The weighting-potential table has its own checks: its interpolation and series truncation errors are 10^-5 and below, it is zero on the anode wires, and the strips add up to the potential of the whole plane, which I also checked against an independent solution, to about 10^-3, the accuracy of that simpler check.\n\nSecond, physics inputs, and these are not validated. The ion mobility is the one for Ar+ in pure argon; in Ar/CO2 the drifting ion species is different, so the absolute time scale of the ion signal is provisional. The electron term is a prompt step. The cell is idealized. And there is no comparison with a measured signal yet.\n\nFor orientation from the literature: ALICE measured the MWPC signal shapes of their TPC readout chambers and compared them with Garfield simulations. With an assumed ion species, a feature of the ion tail came at about 22 µs in simulation instead of 26 µs in data; with the measured ion mobility and the wire-position spread included, the agreement became excellent. The ion mobility is exactly our weak input. So the comparison in this talk tests K2A against Garfield++, not Garfield++ against the detector.");
}
// ===================================================================================================== B1 real signal
{
  const s = content("01 · SIGNAL", "A real collecting-strip signal: fast start, slow 40–100 µs tail", "Backup");
  img(s, "signal_anatomy", X0, 1.86, 7.4, 4.5);
  bigStat(s, 8.85, 2.05, 3.6, "≈ 15 %", "of the final collecting-strip charge is induced in the first 7 µs");
  bigStat(s, 8.85, 3.65, 3.6, "40–100 µs", "until the last ions reach the cathode");
  N(s, "One strip signal of a real muon from the full calculation, ion term only. Left: the fast current in the first microsecond, while the ions leave the wire. Right: the induced charge keeps growing until the ions arrive, after 40 to 100 µs. In the first 7 µs, the window K2A models, about 15 % of the final charge is induced; this matches the single-ion picture of slide 2.");
}
// =====================================================================================================  6 moments
{
  const s = content("02 · MODEL", "Ten numbers per ion cloud, motivated by the avalanche study", "02 Model");
  img(s, "moments", X0, 1.86, 5.4, 4.2);
  rows(s, 6.55, 1.86, 5.9, 1.65, [
    ["N", "cloud charge (fC); gain is Pólya-like, so N varies strongly"],
    ["t", "T1: the primary's weighted-mean birth time (σ_{t} of one avalanche ≈ 66 ps)"],
    ["r_{eff}", "exp⟨ln r⟩ about the anode; here 17.53 ± 0.17 µm"],
    ["D_{U}, D_{V}", "strip coordinates of the cloud (avalanche ≈ 12 µm along the wire)"],
    ["C_{1}, S_{1}, C_{2}, S_{2}", "⟨cos nθ⟩, ⟨sin nθ⟩, n ≤ 2: angular spread 10–16°"],
    ["A", "⟨sign sin θ⟩: up/down polarisation, RMS 0.88 here (0.87 per avalanche)"],
  ], { rh: 0.57, fs: 12, lfs: 13 });
  note(s, 6.55, 5.38, 5.9, 0.95, ["Cloud = (Heed primary, nearest anode). All moments are charge-weighted over the K256 sample. Stored but not used by the evaluator: t_{rms} (zero by construction after the T1 collapse), raw time RMS, clearance, row count. Derived at evaluation: hemisphere coefficient β, per-primary strip recentring, stereo term."], 10.5);
  N(s, "A cloud is one Heed primary on one anode. For each cloud K2A stores ten numbers: the charge, one time, one effective radius, two strip coordinates, the first two angular harmonics, and the up/down asymmetry A. All are charge-weighted means over the archived births.\n\nThe avalanche study is the motivation for this choice. A single avalanche is short in time, about 66 ps, and small along the wire, about 12 µm, so one time and one strip coordinate per cloud are natural. The ions are born within about 20 µm of the anode: r_eff is 17.5 µm with an RMS of only 0.17 µm across 3,214 clouds. The angular spread of 10 to 16 degrees suggests that low harmonics carry most of the angular information, and the strong up/down polarisation, RMS of A of 0.88 here, is why a separate hemisphere term exists.\n\nThis is motivation, not proof. Whether two harmonics plus the hemisphere term, one radius and one D are enough is decided by the measured comparisons on the next slide and in the accuracy section.\n\nThe moment file also contains diagnostic columns that the evaluator never reads, among them t_rms, which is zero by construction after the time collapse. That column is relevant later for events 0790 and 0877.");
}
// =====================================================================================================  7 construction
{
  const s = content("02 · MODEL", "Exact at the table nodes; each approximation is measured separately", "02 Model");
  const L = [
    "**Green table** (frozen RKF paths and LUT, as in full calc.):",
    "   G(k, r, θ, D, τ) = φ_{s}(x(t_{0}+τ)) − φ_{s}(x(t_{0}))",
    "   3 anodes × 14 radii × 72 angles; D step 0.17 mm; τ to 8 µs",
    "**Harmonic kernels** (θ_{m}, m = 1…72):",
    "   K_{0} = Σ G_{m}/M,   Kc_{n} = 2Σ cos(nθ_{m}) G_{m}/M,",
    "   Ks_{n} = 2Σ sin(nθ_{m}) G_{m}/M,   K_{A} = Σ s⊥_{m} G_{m}",
    "**Per cloud:**",
    "   Q_{s}(τ) = N [K_{0} + Σ_{n≤2} (C_{n} Kc_{n} + S_{n} Ks_{n}) + β K_{A}]",
    "   at (r_{eff}, D): 4 corners in (ln r, D), linear in τ at the 10 ns bin edges",
  ];
  s.addText(para(L, { fontSize: 12, color: INK3 }), { x: X0, y: 1.88, w: 5.9, h: 2.8, margin: 0, isTextBox: true, valign: "top", paraSpaceAfter: 2 });
  rows(s, X0, 4.72, 5.9, 1.25, [
    ["Exact", "basis sum ≡ sum over the 72 θ nodes; table nodes reproduce full calc. (float32 storage)"],
    ["Approximate", "n ≤ 2 + hemisphere; one r_{eff}, one D, one time per cloud; θ, r, D, τ interpolation"],
  ], { rh: 0.62, fs: 11.5, lfs: 12.5 });
  img(s, "closure_budget", 6.95, 1.86, 5.5, 4.1, "right");
  note(s, 6.95, 6.08, 5.5, 0.65, ["Measured on 5 reference muons (S-ladder): one radius per cloud dominates; n ≤ 2 with the hemisphere term costs 0.09 %."], 11);
  N(s, "The construction has a numerical part and an approximation part, and I want to keep them apart.\n\nNumerically, the Green table G is the change of the weighting potential along a frozen RKF ion path started from each table node: three anodes, 14 radii, 72 angles, D in 0.17 mm steps and τ up to 8 µs, with the same field model and the same LUT as full calc.. At a node the table reproduces full calc. up to float32 storage. Projecting the 72 angles onto harmonics is exact linear algebra: the basis sum equals a weighted sum over the angle nodes.\n\nThe approximations are physical: keeping only harmonics up to n = 2 plus the hemisphere term, giving each cloud one radius, one D and one time, and interpolating between nodes. The truncated harmonic representation is not exact for an arbitrary cloud.\n\nThe bar chart measures each approximation on the five reference muons, unshaped ion term, 0 to 7 µs. Table nodes plus interpolation cost about 0.24 %. One D per cloud is negligible. Angular truncation to n ≤ 2 costs 0.14 %, and 0.09 % with the hemisphere term. The single radius r_eff is by far the largest single item at about 0.52 %, and the full K2A comes out at 0.50 % against full calc.. This is the comparison evidence that n ≤ 2 plus the hemisphere term is sufficient at this level; the avalanche angular spread only motivated it.");
}
// =====================================================================================================  8 workflow
{
  const s = content("02 · MODEL", "One algorithm; voltage, gas, field and geometry enter through tables", "02 Model");
  const yb = 1.95, bw = 2.05, gap = 0.31;
  const chain = [["Heed primaries", ["Geant4 / Heed", "(unchanged)"], "FFFFFF", RULE],
                 ["Avalanche model", ["Fast4: GOAL", "calibrated at 1800 V"], "FFFFFF", RED],
                 ["Cloud moments", ["10 numbers per cloud", "full births or K256"], "FFFFFF", INK],
                 ["K2A evaluator", ["kernel r14t72edge5", "absolute U/V strips"], TINT, INK],
                 ["Readout", ["shaping, thresholds", "provisional stand-in"], "FFFFFF", RULE]];
  chain.forEach(([h, b, f, l], i) => {
    const x = X0 + i * (bw + gap);
    box(s, x, yb, bw, 1.0, h, b, { fill: f, line: l, bfs: 10.5, hcol: i === 1 ? RED : INK });
    if (i < chain.length - 1) arrow(s, x + bw, yb + 0.5, x + bw + gap, yb + 0.5);
  });
  s.addText(eqRuns("Validated today: Garfield++ K256 archive → moments (p3_birth_moments) → compiled K2A. The Fast4 → K2A interface is not yet built or validated.", { fontSize: 12, color: INK2 }),
    { x: X0, y: 3.05, w: 11.5, h: 0.3, margin: 0, isTextBox: true });
  const hdr = { bold: true, color: INK, fontSize: 11.5, fill: { color: TINT } };
  const c = (t, o = {}) => ({ text: t, options: { fontSize: 11, color: INK3, ...o } });
  s.addTable([
    [c("Layer", hdr), c("Content", hdr), c("Depends on", hdr), c("Change of conditions", hdr)],
    [c("Avalanche (Fast4)", { bold: true }), c("LUT500 transport, avalanche library"), c("voltage, gas, B, cell geometry"), c("recalibrate (needed for 2100 V)")],
    [c("Ion transport", { bold: true }), c("RKF Green grid paths"), c("voltage, gas (mobility), geometry"), c("re-run grid paths, re-tabulate")],
    [c("Weighting field", { bold: true }), c("spectral U/V LUT"), c("strip pitch, stereo, gap"), c("regenerate LUT")],
    [c("Response kernel", { bold: true }), c("K(basis, side, wire, r, D, τ)"), c("the two tables above"), c("rebuild; ranges are data")],
    [c("Algorithm", { bold: true }), c("moments → kernel sum"), c("—"), c("unchanged, except: asymmetric gaps, non-contiguous strips, field wires")],
  ], { x: X0, y: 3.55, w: 11.556, colW: [2.1, 2.9, 2.9, 3.656], rowH: 0.36, border: { type: "solid", color: RULE, pt: 0.75 }, fill: { color: "FFFFFF" }, margin: 0.05 });
  note(s, X0, 5.95, 11.5, 0.75, ["Only one configuration is validated: 2100 V, B = 0, Ar/CO₂ 70:30, the idealized nine-anode cell. A magnetic field acts mainly on electron drift and the avalanche position (Fast4's domain); its effect on the ion paths is an estimate, not a validated statement."], 11);
  N(s, "This is the intended chain. Heed primaries go into a fast avalanche model, Fast4, which should produce the cloud moments directly; K2A turns them into U/V strip currents, and the readout model shapes and digitises them.\n\nWhat is validated today is shorter: the moments are built from the archived Garfield++ births, and the compiled K2A evaluates them. Fast4 exists but was calibrated at 1800 V, and the interface to K2A has not been built or validated. So the Fast4 box is a goal, not a result.\n\nThe table is the portability argument. Voltage, gas and geometry enter through tables: the ion-path grid, the weighting-field LUT and the kernel built from them. Changing conditions means regenerating tables, not rewriting the algorithm, with three exceptions where the representation itself breaks: asymmetric gaps, non-contiguous strips and field wires.\n\nNone of the accuracy numbers in this talk transfer automatically to another voltage, gas, field or geometry; each new table set needs its own validation.");
}
// =====================================================================================================  9 validation design
{
  const s = content("03 · ACCURACY", "Paired comparison on identical avalanches; criteria frozen in advance", "03 Accuracy");
  const fl = [["980 non-sealed muons", "977 with preflight moments; 20 sealed events excluded"],
              ["195 processed slots", "5 pilot + 6 extension + 184 from the 800-muon queue"],
              ["192 accuracy set", "VALID execution, independent of the kernel build"]];
  fl.forEach(([h, b], i) => {
    const y = 1.88 + i * 0.95;
    box(s, X0, y, 3.6, 0.78, h, [b], { bfs: 10.5, fill: i === 2 ? TINT : "FFFFFF", line: i === 2 ? INK : RULE });
    if (i < 2) arrow(s, X0 + 1.8, y + 0.78, X0 + 1.8, y + 0.95);
  });
  box(s, X0, 4.8, 3.6, 1.12, "Not in the accuracy set", ["0782: intended out-of-domain, refused", "0790, 0877: execution FAIL on the", "t_{rms} diagnostic (appendix A4)"], { bfs: 10.5, line: RED, hcol: RED });
  s.addText(eqRuns("Sealed 20-event holdout: not opened", { fontSize: 11, bold: true, color: RED }), { x: X0, y: 6.05, w: 3.6, h: 0.3, margin: 0, isTextBox: true });
  const cx = 4.85, cw = 3.6;
  const refs = [["full (T1)", "detailed, primary-mean birth times: decisive reference", INK],
                ["full (T0)", "detailed, true per-ion birth times", INK2],
                ["K2A", "prediction: own production grouping, nothing from full calc.", RED],
                ["K2Aimp", "diagnostic: full calc. grouping imposed", MUTED]];
  s.addText("Signals compared", { x: cx, y: 1.88, w: cw, h: 0.28, fontSize: 13, bold: true, color: INK, margin: 0, isTextBox: true });
  refs.forEach(([h, b, col], i) => {
    const y = 2.25 + i * 0.62;
    s.addShape(pres.shapes.LINE, { x: cx, y, w: cw, h: 0, line: { color: RULE, width: 0.75 } });
    s.addText(h, { x: cx, y: y + 0.07, w: 1.0, h: 0.4, fontSize: 13, bold: true, color: col, margin: 0, isTextBox: true, valign: "top" });
    s.addText(b, { x: cx + 1.05, y: y + 0.07, w: cw - 1.05, h: 0.5, fontSize: 11, color: INK3, margin: 0, isTextBox: true, valign: "top" });
  });
  s.addText(para(["Components: **model** = full (T1) vs K2A; **total** = full (T0) vs K2A; **time collapse** = full (T0) vs full (T1).",
                  "Ion term + electron step is decisive; ion-only is reported alongside."], { fontSize: 11, color: INK2 }),
    { x: cx, y: 4.85, w: cw, h: 1.1, margin: 0, isTextBox: true, valign: "top", paraSpaceAfter: 4 });
  const gx = 8.8, gw = 3.64;
  s.addText("Gates and definitions", { x: gx, y: 1.88, w: gw, h: 0.28, fontSize: 13, bold: true, color: INK, margin: 0, isTextBox: true });
  rows(s, gx, 2.25, gw, 1.25, [
    ["Identity", "compiled vs Python K2A ≤ 10^{−12}: 194/194"],
    ["Moments", "archive vs export 10^{−9}: 193/195 (2 FAIL)"],
    ["Grouping", "production = full calc. grouping, bit-identical: 192/192"],
    ["Time grid", "identical 10 ns bins in every comparison"],
    ["Criteria v1", "frozen 27 Nov 2026; 9 observables, both planes, Tp 100 and 200 ns"],
    ["Windows", "unshaped 0–7 µs; shaped 0–6 µs; CR-RC³ stand-in, not VMM3a"],
  ], { rh: 0.6, fs: 10.5, lfs: 11.5 });
  N(s, "The design isolates the model error. Both sides start from the same archived Garfield++ avalanche, so there is no sampling difference between them.\n\nThe sample: 980 non-sealed muons, of which 195 have been processed, and 192 form the accuracy set. Three are outside it. 0782 was selected on purpose as an out-of-domain event and K2A correctly refuses it. 0790 and 0877 failed an execution-consistency check on a diagnostic moment; I explain that in the appendix, and their frozen outcome stays FAIL. The sealed holdout has not been opened.\n\nFour signals are compared. full (T1) is the decisive reference. full (T0) uses true per-ion birth times. K2A is the prediction and uses its own production grouping, receiving nothing from full calc.. K2Aimp imposes the full-calculation grouping and is a diagnostic only. Production and full calc. grouping turned out identical in all 192 events.\n\nThe gates on the right are consistency checks, not accuracy: identical results from compiled and Python K2A, identical moments from two independent paths, identical time grids. The criteria were frozen on 27 November before these comparisons. Unshaped comparisons cover 0 to 7 µs, shaped ones 0 to 6 µs, with a CR-RC³ stand-in shaper at 100 and 200 ns, which is not the VMM3a response.");
}
// =====================================================================================================  11 distributions
{
  const s = content("03 · ACCURACY", "Shaped errors are 0.18 % per plane, with no trend in the tested range", "03 Accuracy");
  img(s, "dists", X0, 1.84, 6.35, 4.45);
  img(s, "complexity", 7.45, 1.84, 5.0, 4.45, "right");
  note(s, X0, 6.32, 11.5, 0.45, ["Tested range: 7–26 clouds per event, all six stations, three channels. Ion-only shaped L2 (no electron step): mean 0.19 %, max 0.31 %."], 11);
  N(s, "Left, the error distributions over the 192 events for both planes. Shaped L2 at 100 ns: mean 0.178 % for U and 0.179 % for V, RMS across events about 0.023 %; at 200 ns slightly smaller. The unshaped current L2 is larger, about 0.52 %, because the unshaped current keeps the early high-frequency structure where the single-radius closure matters; shaping suppresses it. The window charge difference is centred on zero with an RMS of 0.22 %; that one matters for the charge criteria.\n\nWith the electron step removed, the ion-only shaped L2 is slightly larger, mean 0.19 % and maximum 0.31 %, so the electron step does not hide the ion error.\n\nRight, the dependence on event complexity: shaped L2 against the number of clouds, and the mean per station and channel. There is no visible trend; the rank correlation with the number of clouds is −0.06. But the tested range is narrow, 7 to 26 clouds, because the queue runs small events first. Larger events are a separate statement; the two high-multiplicity stress events in the appendix pass, but they are only two.");
}
// =====================================================================================================  12 observables
{
  const s = content("03 · ACCURACY", "Centroids and timing are far inside the limits; charge is not", "03 Accuracy");
  img(s, "observables", X0, 1.84, 6.75, 4.5);
  const x = 7.95, w = 4.49;
  stat(s, x, 1.89, w, "0.34 µm", "RMS of Δu (max 1.7 µm; limit 50 µm); u amplifies strip-centroid differences 10× relative to w", { lh: 0.55 });
  stat(s, x, 3.0, w, "0.03 µm", "RMS of Δw (max 0.14 µm; limit 10 µm)");
  stat(s, x, 3.98, w, "+0.10 ns", "systematic Δt at the 10 % threshold, RMS 0.01 ns (limit 1 ns)");
  stat(s, x, 4.96, w, "≤ 0.50 %", "window charge per plane, |ΔQ|/Q: limit 0.5 %; 4 events above 80 % of it", { color: RED });
  note(s, X0, 6.36, 11.5, 0.42, ["Δu, Δw are differences of the peak-weighted U/V strip centroid between K2A and full calc., not tracking resolution."], 11);
  N(s, "These are the observables that feed reconstruction, as defined in the frozen criteria.\n\nPosition: the peak-weighted strip centroids of U and V are converted to w along the wires and u across them. Because the stereo angle is small, u = 1.7 mm × (V − U)/0.2, so any centroid difference is amplified about ten times more in u than in w. Even so the RMS difference is 0.34 µm in u and 0.03 µm in w, against limits of 50 and 10 µm. These are differences between two simulations, not a position resolution.\n\nTiming: the 10 % threshold crossing is systematically 0.10 ns later in K2A with an RMS of only 0.01 ns, and the lead peak is 0.14 % lower. Both are the single-radius effect seen in the waveforms.\n\nCharge is the weak point. The charge collected per plane in the window differs by up to 0.50 %, essentially at the limit, and four events use more than 80 % of it; the U/V charge ratio reaches 0.93 % against 1 %. All pass, but there is no margin. I do not yet know the cause. Candidates are the D and radial interpolation of the table at late times, which the kernel probe estimates at a few tenths of a percent, and the closure itself; this needs to be resolved before the sealed run.");
}
// =====================================================================================================  14 limits
{
  const s = content("04 · LIMITS", "Validity is shown for small events, 0–7 µs, 2100 V and B = 0", "04 Cost and limits");
  img(s, "selection_bias", X0, 1.84, 6.3, 3.9);
  note(s, X0, 5.85, 6.3, 0.85, ["The queue runs the smallest events of each station × channel first: the 192 events cover ≤ 26 clouds, where 38 % of the non-sealed population lies. Two stress events (141 and 304 clouds) pass but have separate provenance."], 10.5);
  rows(s, 7.45, 1.86, 5.0, 1.32, [
    ["Domain", "929 / 977 events evaluable: 0664, 0599 need anodes outside −1…1; 46 have one cloud above the radial grid (< 10^{−5} of the charge)"],
    ["Horizon", "tables end at 8 µs; 0–7 µs holds ≈ 15 % of the collecting-strip charge; the 43–98 µs tail is not modelled"],
    ["Early residual", "single r_{eff} dominates the unshaped error (0637: 10–50 ns)"],
    ["Charge", "window charge and U/V ratio near their limits; cause not identified"],
    ["Execution", "0790, 0877: t_{rms} diagnostic above its 10^{−5} ns guard (numerical cancellation, likely); FAIL kept"],
    ["References", "electron step approximate in full calc. and K2A; CR-RC³ stand-in, not VMM3a"],
  ], { rh: 0.78, fs: 10.5, lfs: 11.5 });
  N(s, "Where the result does not yet apply.\n\nSample: the left plot compares the processed events with all non-sealed events. The queue processes the smallest events of each station and channel first, so the 192 events have at most 26 clouds and at most about 6,700 archived ion samples; 38 % of the population lies in that range and the median event has 32 clouds. The two stress events with 141 and 304 clouds pass, but they were run from a different commit and are reported separately.\n\nDomain: 929 of 977 events are inside the kernel table. Two events, 0664 and 0599, have most of their charge on anodes the table does not cover, because the table holds only anodes −1 to +1. Forty-six events have a single cloud just above the radial grid, carrying less than 10^-5 of the charge; K2A refuses them rather than clamping.\n\nHorizon: the tables stop at 8 µs, and within 7 µs only about 15 % of the collecting-strip charge has been induced; the remaining tail up to about 100 µs is not modelled. Whether that matters depends on the electronics window and the pile-up rate, which are not fixed yet.\n\nEarly residual: the closure anatomy of 0637 shows that the single radius dominates the unshaped error, concentrated in 10 to 50 ns.\n\nCharge criteria: nearly saturated, cause open. Execution: 0790 and 0877 failed a diagnostic check, explained in the appendix. References: the electron term is an instantaneous step on both sides, and the shaper is a stand-in.");
}
const hdrC = { bold: true, color: INK, fontSize: 11, fill: { color: TINT } };
const cell = (t, o = {}) => ({ text: t, options: { fontSize: 10.5, color: INK3, ...o } });
// B10-B15 (backup) from the table to a cloud's signal: overview + five steps on one worked example
function formula(s, y, text, fs) {
  s.addShape(pres.shapes.RECTANGLE, { x: X0, y, w: W, h: 0.5, fill: { color: TINT }, line: { color: TINT, width: 0 } });
  s.addText(eqRuns(text, { fontSize: fs || 15, color: INK }), { x: X0 + 0.2, y, w: W - 0.4, h: 0.5, margin: 0, isTextBox: true, valign: "middle", align: "center" });
}
function stepSlide(kick, title, fig, eq, lines, notes, eqfs) {
  const s = content(kick, title, "Main");
  const r = img(s, fig, X0, 1.72, W, 3.45, "center");
  const y = r.y + r.h + 0.12;
  formula(s, y, eq, eqfs);
  note(s, X0, y + 0.62, 11.5, 6.75 - (y + 0.62), lines, 11.5);
  N(s, notes);
  return s;
}
{
  const s = content("FROM TABLE TO SIGNAL", "How a cloud's signal is built from single-ion signals: five steps", "Main");
  flow(s, [["1 · Add the ions", "cloud signal = sum of the tabulated signals of its ions"],
           ["2 · Sort by angle", "72 angle bins: weight a_{m} × table signal"],
           ["3 · Fourier series", "the 72 weights → 1, C_{1}, S_{1}, C_{2}, S_{2}, A", true],
           ["4 · Swap the sums", "pre-sum the table with the same cos/sin patterns: 6 kernels, once", true],
           ["5 · Run time", "6 kernel reads × weights × N, shifted by t", "red"]], 1.95, 1.75, { hfs: 14, bfs: 12, gap: 0.3 });
  rows(s, X0, 4.0, W, 2.3, [
    ["Example", "the compact cloud of the ten-numbers slide: 60 ions above wire 0, r_{eff} = 17.3 µm, 0.5 mm from the strip centre; signal per ion on U0 (strip above) and V0 (strip below)"],
    ["Exact", "steps 1, 4 and 5: step 1 is the definition, steps 4 and 5 only re-order a sum"],
    ["Approximations", "step 2: one radius per cloud, 5° bins (0.06 % at 7 µs here) · step 3: only harmonics n ≤ 2 + up/down (0.3 %) · real K2A also interpolates the table in r and D"],
    ["Cost per strip", "60 table reads (one per ion) → 72 (one per bin) → 6 (one per kernel), independent of the number of ions"],
  ], { rh: 0.6, fs: 12, lfs: 12.5 });
  N(s, "The question these slides answer: we have a table of single-ion signals, and we describe each ion cloud by ten numbers, including a Fourier series. How do these two come together?\n\nThe short answer: the Fourier series describes the weights with which tabulated single-ion signals are added, and because adding is linear, the table can be summed in advance with the same cos and sin patterns. Then each cloud needs only six table reads per strip, however many ions it has.\n\nWe go through it in five steps, always on the same example: the compact cloud from the ten-numbers slide, 60 ions on the upper side of the central wire, sitting 0.5 mm away from the centre of the strip. We look at the strip directly above, U0, and the strip directly below, V0, and quote the induced charge per ion at 7 µs, so you can follow the numbers from slide to slide.\n\nWhere the approximations are: step 1 is exact, it is just the definition. Step 2 puts all ions at one radius and into 5-degree bins; step 3 keeps only the lowest harmonics plus the up/down term. Steps 4 and 5 only re-order the sum and introduce no further approximation. In the real K2A there is one more ingredient, interpolation of the table between radius and strip-offset nodes. The signals here are computed with the same field, ion drift and weighting field as the full calculation, using the independent code of backup B1, at the exact r_eff of the cloud.");
}
stepSlide("FROM TABLE TO SIGNAL · STEP 1 OF 5", "Step 1: a cloud's signal is the sum of its ions' signals", "steps_1_sum",
  "Q_{strip}(τ) = Σ_{ions i} q_{i} · G(wire, r_{i}, θ_{i}, D; τ)        G = one ion's tabulated signal",
  ["Exact, because induced signals simply add (Shockley–Ramo is linear). Each ion has its own start point, so its own table entry: in the example 60 different curves; their average is the cloud's signal per ion, **0.1602 e on U0** and **0.0437 e on V0** at 7 µs.",
   "Cost: one table read per ion and strip, and up to 256 stored ions per primary electron. This is essentially what the full calculation does, only with paths computed on the fly."],
  "Step 1 is the starting point and it is exact. The signals of different ions simply add; that is the linearity of the Shockley–Ramo theorem. So the signal of a cloud on a strip is the sum over its ions of the ion charge times that ion's single-ion signal G, which is exactly what the table stores: for a start point given by the wire, the radius r and the angle θ around the wire, and the strip offset D, the induced charge versus time τ.\n\nPanel (a): the example cloud, 60 ions just above the anode; four of them are marked in colour. Panels (b) and (c): each ion's signal on the strip above and the strip below, in grey, the four marked ones in colour. The ion on the left side of the cloud, the purple one, and the one on the right, blue, differ: an ion that starts more to the side gives less to the U strip above and more to the V strip below. The thick black line is the average, the cloud's signal per ion: 0.1602 e on U0 and 0.0437 e on V0 at 7 µs. Multiply by the cloud's charge N to get the strip signal.\n\nThe problem is cost: one table read per ion and per strip and time. In the archived avalanches there are up to 256 stored ions per primary electron. This is what the full calculation does, except that it computes each path on the fly instead of reading it from a table.");
stepSlide("FROM TABLE TO SIGNAL · STEP 2 OF 5", "Step 2: sort the ions into 72 angle bins", "steps_2_bins",
  "Q_{strip}(τ) ≈ N · Σ_{m=1..72} a_{m} · G(wire, r_{eff}, θ_{m}, D; τ)        a_{m} = fraction of the cloud's charge in angle bin m",
  ["The ions of one avalanche differ mainly in their angle around the wire, so put all of them at one radius, r_{eff}, and count them in the table's 72 angle bins. Panel (b): the table signal depends smoothly on the angle, high on the side facing the strip.",
   "Result at 7 µs: **0.1601 e** (U0) and **0.0437 e** (V0), within 0.07 % of step 1. Still 72 weights per cloud."],
  "Step 2 groups the ions. All ions of one avalanche are born within a few micrometres of the wire surface, at about the same time and the same position along the wire. They differ mainly in their angle around the wire. So we place them all at one radius, the cloud's r_eff, and sort them into the table's 72 angle bins of 5 degrees each.\n\nPanel (a): the red bars around the wire are the bin contents a_m: the fraction of the cloud's charge in each bin. For our compact cloud, only about 15 bins on the top side are filled.\n\nPanel (b) is the key picture for the next steps. It shows the table: the signal of one ion at 7 µs on the strip above, blue, and on the strip below, orange, as a function of the angle where the ion starts. An ion starting at the top, 90 degrees, gives most to U0; one starting at the bottom, 270 degrees, gives most to V0. The curve is smooth. The pink bars are our cloud's weights.\n\nThe cloud's signal is now the sum of bar height times curve value, over the 72 bins: N times sum of a_m times G at angle θ_m. Panel (c): this agrees with the ion-by-ion signal of step 1 to 0.06 % at 7 µs, 0.1601 e versus 0.1602 e. The small difference comes from putting all ions at one radius and at the bin centres; it is the one-radius approximation that also gives K2A's small early residual.\n\nBut each cloud still needs 72 weights and 72 table reads per strip.");
stepSlide("FROM TABLE TO SIGNAL · STEP 3 OF 5", "Step 3: describe the 72 weights by a short Fourier series", "steps_3_fourier",
  "a_{m} ≈ (1/72) · [1 + 2(C_{1} cos θ_{m} + S_{1} sin θ_{m} + C_{2} cos 2θ_{m} + S_{2} sin 2θ_{m})] + β · s⊥_{m}        C_{n}, S_{n}: averages of cos nθ, sin nθ over the ions",
  ["Six fixed patterns over the angle (a); the cloud only sets how much of each: its ten numbers. The series is a smooth version of the bars (b). β fixes the charge above vs below the wire to the exact A.",
   "Why this is enough (c): one ion's signal vs angle is itself a smooth wave; harmonics n ≤ 2 reproduce it to 1.1 % of its peak. In Σ a_{m} G(θ_{m}) only the parts of a_{m} that G also contains survive, so the cloud's n ≤ 2 averages carry the signal."],
  "Step 3 compresses the 72 weights. We write them as a short Fourier series: a constant, the first harmonic cos θ and sin θ, the second harmonic cos 2θ and sin 2θ. Panel (a) shows these patterns; they are fixed, the same for every cloud. The cloud only decides how much of each pattern to take, and these amounts are exactly its numbers: C1 is the average of cos θ over its ions, S1 the average of sin θ, and so on. For our cloud S1 = 0.93: it sits almost straight on top; C2 = −0.75: it is concentrated, not spread around.\n\nThe last pattern is the up/down term. The truncated series does not put exactly the right fraction of charge above and below the wire, and that fraction matters because ions above drift to U and ions below to V. The up/down pattern s-perp is a step at 0 and 180 degrees made orthogonal to the other five patterns, so it changes nothing else; its amount β is chosen so that the up/down split equals the measured A exactly. For this cloud β is small, −0.014.\n\nPanel (b): the grey bars are the 72 weights from step 2, and the curves are the series with more and more terms. The series cannot follow every bar, and it does not need to.\n\nPanel (c) is the reason. The quantity we need is the sum over bins of weight times table signal. The table signal as a function of angle, the dots, is itself a smooth wave: harmonics up to n = 2 reproduce it to 1.1 % of its peak. When you multiply two functions and sum over the full circle, only the harmonics that both contain survive; that is the orthogonality of sines and cosines. Because G contains almost only n ≤ 2, only the cloud's n ≤ 2 averages matter, and finer detail of the cloud's shape is invisible to the strip.", 12.5);
stepSlide("FROM TABLE TO SIGNAL · STEP 4 OF 5", "Step 4: swap the sums, and pre-sum the table once", "steps_4_kernels",
  "Q = N · [ K_{0} + C_{1}Kc_{1} + S_{1}Ks_{1} + C_{2}Kc_{2} + S_{2}Ks_{2} + β·K_{A} ]      K_{0} = (1/72) Σ_{m} G(θ_{m}),  Kc_{n} = (2/72) Σ_{m} cos nθ_{m} · G(θ_{m}), …",
  ["Insert the series of step 3 into the sum of step 2 and collect the terms. Each K contains only table entries, nothing about a cloud: K_{0} is the signal of a uniform ring of ions, Ks_{1} is the extra signal of an up-down imbalance, and so on.",
   "So the K's are computed once, for every wire, radius, strip offset and time: the stored **57 MB kernel** (7 kernels: these 6, plus one for the simpler K1A variant). The 72-angle table (≈ 585 MB) is only an intermediate."],
  "Step 4 is the trick that makes K2A fast, and it is just algebra. Put the Fourier series of step 3 for a_m into the sum of step 2, and collect everything that multiplies C1, everything that multiplies S1, and so on. The sum over the 72 angles moves inside each term.\n\nWhat comes out are six kernels. K0 is the plain average of the 72 table signals: the signal of a uniform ring of ions around the wire. Kc1 is the table summed with weight cos θ, Ks1 with weight sin θ, and so on; K_A is the table summed with the up/down pattern. None of them knows anything about a particular cloud; they are fixed combinations of table entries.\n\nPanel (a): the 72 table signals on U0 for one radius, coloured by start angle: blue for ions starting on top, red for ions starting at the bottom. Panels (b) and (c): the six kernels for U0 and V0. K0, black, is the same for U and V: a ring is symmetric. Ks1, orange, is positive on U0 and negative on V0: an imbalance towards the top adds to U and takes from V. The cos θ and sin 2θ kernels are nearly zero: they describe left-right asymmetry, and the strips run almost perpendicular to the wires, so left or right of the wire hardly matters for one strip; only the 5.7 degree tilt breaks the symmetry.\n\nBecause the kernels do not depend on the cloud, they are computed once, for every wire, radius, strip offset and time, and stored. That is the 57 MB file K2A reads. The full 72-angle table, about 585 MB, is only an intermediate step in building it. The file actually holds seven kernels: these six, and a second up/down kernel used by a simpler model variant with only the first harmonic, K1A.", 13);
stepSlide("FROM TABLE TO SIGNAL · STEP 5 OF 5", "Step 5: at run time, six table reads per cloud and strip", "steps_5_eval",
  "U0 at 7 µs, per ion:  1 × 0.0948 + 0.30 × 0.0012 + 0.93 × 0.0626 − 0.75 × (−0.0093) + 0.53 × 0.0006 − 0.014 × 0.022 ≈ 0.1606 e   (ion by ion 0.1602 e)", 
  ["Per cloud and strip: read the 6 kernels at the cloud's wire, r_{eff} and strip offset D (interpolated between the 2 nearest radii and offsets), multiply by 1, C_{1}, S_{1}, C_{2}, S_{2}, β, scale by N, shift by the cloud's time t, add to the strip.",
   "In the example the ring alone is 41 % low on U0 and 117 % high on V0; the direction (S_{1}) does most of the correction; with all terms **+0.3 % / −0.3 %**. Radius, position and time are handled by **where** the table is read, the angle by **how** the reads are weighted."],
  "Step 5 is what K2A actually does for every cloud. For each strip near the cloud: read the six kernels at the cloud's wire, its r_eff and its strip offset D. Because r_eff and D rarely fall exactly on a table node, K2A interpolates between the two nearest radii, linearly in ln r, and the two nearest strip offsets. Multiply the six kernels by 1, C1, S1, C2, S2 and β, add them, scale by the cloud's charge N, shift by its time t, and add to that strip. Then the next cloud. No loop over ions and no loop over angles.\n\nThe formula at the top is the example with numbers, on U0 at 7 µs per ion. The ring term gives 0.0948 e. The direction term, S1 = 0.93 times Ks1 = 0.063, adds 0.0585: this is where most of the difference between U and V comes from. The second harmonic adds 0.007. The left-right terms and the up/down correction contribute only a few times 10^-4 each. The total, 0.1606 e, is within 0.3 % of the ion-by-ion value 0.1602 e from step 1.\n\nPanel (a) shows the same as a waterfall for U0, blue, and V0, orange: for V0 the direction term subtracts instead of adding. Panels (b) and (c) show the partial sums over the whole time range: the ring alone is 41 % too low on U0 and more than twice too high on V0, because it spreads half the ions to the wrong side; with the direction it is 4 % and 18 % off; with the second harmonic 0.5 % and 1 %; with the up/down term 0.3 %.\n\nOne sentence to remember: radius, position and time are handled by where you read the table, the angle by how you weight what you read. This is what the earlier slides mean by ten numbers and a table.", 11.5);
// A1
{
  const s = content("A1 · CRITERIA", "Frozen criteria v1 against the observed values (192 events)", "Appendix");
  const M = JSON.parse(fs.readFileSync("/home/claude/pres/an/margin.json"));
  const pct = (r) => `${(100 * r).toFixed(0)} %`;
  const R = [[cell("Observable (each plane, Tp 100 and 200 ns)", hdrC), cell("Limit", hdrC), cell("Median use", hdrC), cell("Max use", hdrC), cell("Worst event", hdrC)]];
  const rowsA = [["shaped_L2_ceiling", "shaped relative L2", "≤ 1 %"], ["window_charge", "window charge per plane |ΔQ|/Q", "≤ 0.5 %"],
                 ["UV_charge_ratio", "U/V charge ratio", "≤ 1 % rel."], ["threshold_time_f0.1", "time at 10 % threshold", "≤ 1 ns"],
                 ["second_over_lead", "second / lead peak", "≤ 0.005"], ["u_centroid", "u centroid", "≤ 50 µm"], ["w_centroid", "w centroid", "≤ 10 µm"]];
  rowsA.forEach(([k, lab, lim]) => {
    const m = M[k];
    R.push([cell(lab), cell(lim), cell(pct(m.median_ratio)), cell(pct(m.max_ratio), m.max_ratio > 0.8 ? { color: RED, bold: true } : {}), cell(`${m.worst_slot} (${m.worst_key.split("_")[0] === "UV" ? "U/V" : m.worst_key.split("_")[0]}, Tp ${m.worst_Tp})`)]);
  });
  R.push([cell("lead-strip identity"), cell("no change"), cell("—"), cell("0 of 768 decisions"), cell("—")]);
  R.push([cell("hit flips at 5 % and 10 %"), cell("0, marginal exempt"), cell("—"), cell("2 of 1,536 (both exempt)"), cell("0011 U 5 %, 0646 V 10 %, Tp 200")]);
  s.addTable(R, { x: X0, y: 1.9, w: 11.556, colW: [3.9, 1.7, 1.5, 2.3, 2.156], rowH: 0.38, border: { type: "solid", color: RULE, pt: 0.75 }, fill: { color: "FFFFFF" }, margin: 0.05 });
  note(s, X0, 5.95, 11.5, 0.75, ["Use = |K2A − full (T1)| / limit, worst plane and Tp per event. Thresholds fixed from the full-calculation lead peak (2, 5, 10, 20, 50 %); exemptions are defined from full calc. only (full calc. peak within ±2 % of the threshold). Coverage requirement for the sealed run: ≥ 17 of 20 events in domain."], 10.5);
  N(s, "The full table of the frozen criteria with what the 192 events actually use. The binding observables are the two charge criteria. All others use at most 30 % of their limits.");
}
// A2
{
  const s = content("A2 · DEFINITIONS", "Definitions and conventions", "Appendix");
  rows(s, X0, 1.88, 11.556, 2.3, [
    ["Cloud", "(Heed primary i, anode k = rint(u/3 mm), half to even); u in the nine-anode patch frame, r and θ = atan2(v, u − 3k) about anode k"],
    ["Strip frame", "U = w − 0.1 u, V = w + 0.1 u; pitch 1.7 mm; D_{U}, D_{V} without the ∓0.1 u term (added per anode by the kernel); absolute strips via per-primary recentring"],
    ["Signals", "ion term = Shockley–Ramo along frozen RKF paths; electron term = instantaneous step at the birth point; 10 ns bins; sign as in the full-calculation replay"],
    ["Shaping", "unit-peak CR-RC³, τ = Tp/3, Tp = 100 and 200 ns, applied to the 0–6 µs current; output in fC-equivalent peak (stand-in, not VMM3a)"],
    ["L2", "‖y_{K2A} − y_{full}‖ / ‖y_{full}‖ over all strips of a plane and the window; unshaped: current, 0–7 µs"],
    ["Centroid", "peak-weighted strip centroid of strips above the lowest threshold; w = 0.85 mm (U + V), u = 8.5 mm (V − U) in strip units"],
    ["T1 / T0", "T1: all ions of a primary at its ion-weighted mean birth time; T0: each ion at its own birth time"],
  ], { rh: 0.64, fs: 11, lfs: 12 });
  N(s, "Reference for the conventions. Note the centroid conversion: in strip units, w = 0.85 mm × (U + V) and u = 8.5 mm × (V − U), which is the factor of ten leverage of u relative to w.");
}
// A3
{
  const s = content("A3 · RESPONSE TABLE", "The response table and its numerical accuracy", "Appendix");
  img(s, "kernel", X0, 1.84, 11.556, 3.4, "center");
  rows(s, X0, 5.32, 11.556, 2.4, [
    ["Axes", "anodes −1, 0, 1 · r 15.0–135.2 µm, 14 log nodes (×1.184) · θ 72 · D −10.2…10.2 mm, step 0.17 · τ 0, 0.01 ns…8 µs, 200 nodes (7.1 %) · 57 MB float32"],
    ["Probe (read-only)", "τ interpolation ≤ 0.11 % of the early bin; radial leave-one-out 1.2 % at 10 ns → 0.02 % at 7 µs (mid-interval ≈ ¼); D leave-one-out ≈ 0.43–0.50 %"],
  ], { rh: 0.68, fs: 10.5, lfs: 11.5 });
  N(s, "Left: the monopole kernel, the induced charge per unit ion charge on the strip above a cloud, for several birth radii. Right: the same kernel relative to its value at 15 µm, as a function of radius, at four times. Early on, the response depends strongly on the birth radius; that is why one effective radius per cloud is the dominant approximation early and becomes harmless later.\n\nThe probe numbers are leave-one-out estimates of the interpolation error, an upper bound; the error at mid-interval is roughly a quarter of it. The D interpolation at late τ, around half a percent leave-one-out, is one candidate for the charge residual.");
}
// A4
{
  const s = content("A4 · REPRODUCIBILITY", "Execution gates, and the two moment-check failures", "Appendix");
  const R = [[cell("Gate", hdrC), cell("Tolerance", hdrC), cell("Result", hdrC)],
             [cell("compiled K2A vs Python K2A"), cell("10⁻¹²"), cell("194 / 194 PASS (max ion L2 7 × 10⁻¹⁵)")],
             [cell("responses from archive vs export moments"), cell("10⁻⁷"), cell("194 / 194 PASS (max 8 × 10⁻¹⁵)")],
             [cell("cloud moments, archive vs export path"), cell("10⁻⁹; t_rms: |t_rms| < 10⁻⁵ ns"), cell("193 / 195 PASS; 0790, 0877 FAIL", { color: RED })],
             [cell("time grid of all compared signals"), cell("identical"), cell("195 / 195 PASS")],
             [cell("production vs full calc. grouping"), cell("bit-identical"), cell("192 / 192 (AGREE in all 195 slots)")],
             [cell("repeated K2A evaluations"), cell("bit-identical"), cell("195 / 195")]];
  s.addTable(R, { x: X0, y: 1.9, w: 11.556, colW: [4.3, 3.0, 4.256], rowH: 0.37, border: { type: "solid", color: RULE, pt: 0.75 }, fill: { color: "FFFFFF" }, margin: 0.05 });
  rows(s, X0, 4.45, 11.556, 2.1, [
    ["0790, 0877", "only t_{rms} differs (6.2 × 10⁻⁷ and 8.2 × 10⁻⁷ ns); t ≤ 1.2 × 10⁻¹³ ns, r_{eff} ≤ 8 × 10⁻¹⁶ rel., harmonics ≤ 3 × 10⁻¹⁶; N, D, A identical"],
    ["Why", "t_{rms} is the square root of (mean t² − (mean t)²); after the T1 collapse it is zero by construction, so only rounding cancellation remains, growing with t. In 0790 it reached ≈ 1.07 × 10⁻⁵ ns, above the 10⁻⁵ ns guard. t_{rms} is not an evaluator input; responses from both moment paths agree to 3 × 10⁻¹⁵. Likely numerical cancellation; root cause under investigation"],
    ["Outcome", "frozen execution outcome FAIL kept; not evaluated for accuracy"],
  ], { rh: 0.72, fs: 10.5, lfs: 11.5 });
  N(s, "The gates check that the pipeline computes what it claims, independently of accuracy.\n\nThe two failures are in the comparison of cloud moments built along two independent paths, from the archive and from the frozen export. Only the diagnostic t_rms column differs. After the time collapse every ion of a cloud has the same time, so t_rms is zero by construction; the computed value is the square root of a rounding-level cancellation and grows with the cloud time. In 0790 it reached about 1.07 × 10^-5 ns, just above the absolute guard of 10^-5 ns. 0877 shows the same signature; its guard value is not in the collected files. All physical moments agree to floating-point precision, and the K2A responses computed from the two moment paths agree to 3 × 10^-15. This is most likely numerical cancellation, not an accuracy failure, but the frozen outcome stays FAIL and the events stay out of the accuracy set.");
}
// A5
{
  const s = content("A5 · THRESHOLDS", "Decisions flip only where the reference sits on a threshold", "Appendix");
  const R = [[cell("Event", hdrC), cell("Decision", hdrC), cell("full calc. peak / threshold", hdrC), cell("Effect", hdrC), cell("In criteria?", hdrC)],
             [cell("0011"), cell("U hit at 5 %, Tp 200 ns"), cell("0.99984 (0.016 % below)"), cell("one strip crosses in K2A only"), cell("yes: marginal exemption")],
             [cell("0646"), cell("V hit at 10 %, Tp 200 ns"), cell("0.99986 (0.014 % below)"), cell("one strip crosses in K2A only"), cell("yes: marginal exemption")],
             [cell("0960"), cell("centroid membership at 2 %, ion only, Tp 100 ns"), cell("0.99995 (0.005 % below)"), cell("Δu = 230 µm, Δw = 23 µm; with fixed membership Δu = 0.26 µm"), cell("no (ion-only diagnostic)")]];
  s.addTable(R, { x: X0, y: 1.9, w: 11.556, colW: [1.0, 3.0, 2.3, 3.2, 2.056], rowH: 0.5, border: { type: "solid", color: RULE, pt: 0.75 }, fill: { color: "FFFFFF" }, margin: 0.05 });
  note(s, X0, 4.4, 11.5, 1.2, ["Threshold decisions and centroid membership are discontinuous: a 0.01 % amplitude difference can flip them when the reference is within 0.01 % of the threshold. The frozen criteria exempt such cases using full calc. alone. With the electron step included (the decisive signal), the largest Δu is 1.7 µm."], 11.5);
  N(s, "Why perfect agreement of every discrete decision is not expected. In all three cases the full-calculation peak lies within two hundredths of a percent of the threshold, and K2A, being about 0.01 % different, lands on the other side. 0960 is not part of the criteria: in the ion-only signal one strip sits at the 2 % centroid-inclusion threshold, and including it moves the u centroid by 230 µm; with the membership fixed from full calc. the difference is 0.26 µm.");
}
// A6
{
  const s = content("A6 · TIME COLLAPSE", "One time per primary costs ≤ 0.1 % after shaping", "Appendix");
  const st = JSON.parse(fs.readFileSync("/home/claude/pres/an/stats.json"));
  const R = [[cell("Comparison (192 events)", hdrC), cell("Shaped L2, Tp 100 ns: median", hdrC), cell("max", hdrC), cell("Unshaped ion L2: median", hdrC), cell("max", hdrC)],
             [cell("full (T0) vs full (T1) (time collapse alone)"), cell("0.0011 %"), cell("0.10 %"), cell("0.010 %"), cell("0.18 %")],
             [cell("full (T1) vs K2A (model, decisive)"), cell("0.17 %"), cell("0.27 %"), cell("0.56 %"), cell("0.92 %")],
             [cell("full (T0) vs K2A (total)"), cell("0.17 %"), cell("0.27 %"), cell("0.56 %"), cell("0.91 %")]];
  s.addTable(R, { x: X0, y: 1.9, w: 11.556, colW: [3.8, 2.4, 1.4, 2.556, 1.4], rowH: 0.42, border: { type: "solid", color: RULE, pt: 0.75 }, fill: { color: "FFFFFF" }, margin: 0.05 });
  note(s, X0, 4.0, 11.5, 1.0, ["The collapse matters mainly in the unshaped ion+electron signal (median 0.011 %, max 3.5 %), because the electron step moves in time; after shaping it stays ≤ 0.1 %. All 192 events also pass criteria v1 against full (T0) (information only)."], 11.5);
  N(s, "Full (T0) keeps every ion's own birth time; full (T1) puts all ions of a primary at one time, like K2A. The difference between them is the cost of the time collapse alone, and it is small after shaping. The unshaped ion-plus-electron difference can reach a few percent in individual events because the instantaneous electron step moves by up to tens of nanoseconds, but the shaper integrates that away.");
}
// A7
{
  const s = content("A7 · WORST EVENT", "The event with the largest shaped L2 (0581) looks like the typical one", "Appendix");
  img(s, "waves_worst", X0, 1.84, 11.556, 4.4, "center");
  note(s, X0, 6.3, 11.5, 0.45, ["U plane L2 0.27 %, V plane 0.20 % (Tp = 100 ns). Same early-edge residual, ≈ 0.3 % of the lead peak."], 11);
  N(s, "For completeness, the event with the largest shaped L2 of the 192. The residual has the same shape as in the typical event, slightly larger. Nothing qualitatively new happens in the tail of the distribution.");
}
// A8
{
  const s = content("A8 · RESIDUAL AND HORIZON", "The early residual is the radial closure; most charge arrives after 7 µs", "Appendix");
  img(s, "early_0637", X0, 1.84, 5.7, 4.45);
  img(s, "horizon", 6.75, 1.84, 5.7, 4.45, "right");
  note(s, X0, 6.32, 11.5, 0.45, ["0637 per-group synthesis: SR vs G (one r_{eff}) ≈ K2A vs full calc., both concentrated in 10–50 ns; angular truncation (S3A) small. Right: ion term of three examples, 100 µs replay."], 10.5);
  N(s, "Left: the closure anatomy of 0637, the event with the most visible early residual. Replacing each ion's radius by the cloud's effective radius, SR versus G, gives almost the same error as the full K2A against full calc., and both sit in the first 10 to 50 ns. The angular truncation is small. This identifies the source of the early residual; a second radial moment is the natural fix if an observable ever needs it.\n\nRight: cumulative collecting-strip charge for three events over the full 100 µs full calc. replay. About 15 % of the final charge is induced by 7 µs. The rest arrives as the ions approach the cathode, which K2A does not model at present.");
}
// A9
{
  const s = content("A9 · RUNTIME", "Runtime definitions (medians over 192 events, seconds)", "Appendix");
  const R = [[cell("Quantity", hdrC), cell("Definition", hdrC), cell("Median", hdrC)],
             [cell("full (T0) total"), cell("RKF export (archive read + ion drift) + grouping + weighting replay (chosen single pass) + electron step + local sum"), cell("84.6 s")],
             [cell("K2A archive I/O"), cell("read and validate the K256 archive (minimum of 5 repeats)"), cell("7.4 ms")],
             [cell("K2A moments"), cell("moment construction from the births (minimum of 5 repeats)"), cell("2.5 ms")],
             [cell("K2A evaluation"), cell("warm kernel evaluation, all strips, 700 bins (median of 20 repeats, bit-identical)"), cell("1.6 ms")],
             [cell("Kernel open"), cell("verify sha256 and map 57 MB (once per job)"), cell("0.16 s")],
             [cell("Speedup: evaluation"), cell("(full (T0) total − approximate archive read) / K2A evaluation"), cell("54,180×")],
             [cell("Speedup: + moments"), cell("same numerator / (moments + evaluation)"), cell("21,228×")],
             [cell("Speedup: end to end"), cell("full (T0) total / (archive I/O + moments + evaluation)"), cell("7,568×")]];
  s.addTable(R, { x: X0, y: 1.9, w: 11.556, colW: [2.6, 7.4, 1.556], rowH: 0.4, border: { type: "solid", color: RULE, pt: 0.75 }, fill: { color: "FFFFFF" }, margin: 0.05 });
  note(s, X0, 5.75, 11.5, 0.95, ["One CPU process per step on the same laptop. Avalanche generation excluded on both sides. A few sub-second full calc. steps are recorded with small negative wall times (timing artefact, |t| < 3 s, negligible against 85 s); event 0262 had a 12,000 s RKF wall time (not investigated)."], 10.5);
  N(s, "Exact definitions behind the speedup numbers. The archive read subtracted from full calc. is approximate because the frozen exporter reads and drifts in one process. Some small full calc. steps have negative recorded times, an artefact of the timing, at most a few seconds against a total of 85 s; it does not change any median.");
}
// A10
{
  const s = content("A10 · PROVENANCE", "Snapshot, new aggregate and stress events are kept separate", "Appendix");
  const R = [[cell("Report", hdrC), cell("Slots", hdrC), cell("Accuracy set", hdrC), cell("Shaped L2 median U / V", hdrC), cell("max |Δu|", hdrC), cell("Speedup eval / e2e", hdrC), cell("Commit", hdrC)],
             [cell("snapshot 2026-11-28 11:51"), cell("155"), cell("153 PASS"), cell("0.173 / 0.176 %"), cell("1.20 µm"), cell("54,500× / 7,610×"), cell("437946a")],
             [cell("new aggregate 14:34 (this talk)", { bold: true }), cell("195"), cell("192 PASS"), cell("0.173 / 0.175 %"), cell("1.49 µm"), cell("54,180× / 7,568×"), cell("437946a")],
             [cell("stress: 0758 (304 clouds)"), cell("1"), cell("PASS"), cell("0.196 / 0.179 %"), cell("—"), cell("full calc. 1,520 s; K2A eval 27 ms"), cell("b87f710")],
             [cell("stress: 0004 (141 clouds)"), cell("1"), cell("PASS"), cell("0.184 / 0.223 %"), cell("—"), cell("full calc. 680 s; K2A eval 12 ms"), cell("b87f710")]];
  s.addTable(R, { x: X0, y: 1.9, w: 11.556, colW: [2.75, 0.75, 1.3, 1.9, 1.1, 2.4, 1.356], rowH: 0.42, border: { type: "solid", color: RULE, pt: 0.75 }, fill: { color: "FFFFFF" }, margin: 0.05 });
  note(s, X0, 4.3, 11.5, 1.6, ["All runs: one kernel (kernel_r14t72edge5), one strip-evaluator build, one birth-moment binary, criteria v1 sha256 efb4c833…; the stress events ran from a later harness commit and are not merged with the 192.",
    "Collected upload: 12,742 files, manifest sha256 per file; 0 essential items missing; sealed slots never copied.",
    "Max |Δu| of the new aggregate is at Tp = 100 ns (1.7 µm at Tp = 200 ns)."], 11);
  N(s, "Provenance. The original 153-event snapshot is unchanged and agrees with the new aggregate within the statistical spread. The two high-multiplicity stress events pass but were produced with a later commit of the harness, so they stay separate until equivalence is shown.");
}
// A11
{
  const s = content("A11 · DOMAIN", "48 of 977 events are refused, never clamped", "Appendix");
  const R = [[cell("Cause", hdrC), cell("Events", hdrC), cell("Charge affected", hdrC), cell("Fix", hdrC)],
             [cell("anode outside the table (−1…1)"), cell("2 (0664, 0599)"), cell("78 % and 50 % of the event"), cell("add anodes ±2, ±3 (strict superset)")],
             [cell("r_eff above the radial grid"), cell("46 (one cloud each)"), cell("< 10⁻⁵ of the event; r_eff / r_max 1.07–2.6"), cell("extend radii outward")],
             [cell("evaluated"), cell("929 (95.1 %)"), cell("—"), cell("—")]];
  s.addTable(R, { x: X0, y: 1.9, w: 11.556, colW: [3.3, 2.2, 3.4, 2.656], rowH: 0.42, border: { type: "solid", color: RULE, pt: 0.75 }, fill: { color: "FFFFFF" }, margin: 0.05 });
  note(s, X0, 3.85, 11.5, 1.3, ["0664 (station 5, φ): charge on patch anodes 0–3, 60 % on anode 2 · 0599 (station 1, ω, θ_{u} = 11.9°): 31 % on anode 2, 19 % on anode 3. The kernel's anode range follows from the five development muons used to build it. All 3,024 grid paths end on the physical cathode (|v| = 3 mm within 3 × 10⁻⁶ mm), drift 43–98 µs."], 11);
  N(s, "The domain scan ran K2A alone over all 977 non-sealed events. Every refused event is listed with its cause; nothing is clamped or silently dropped. The two wire-domain events need the strict-superset kernel; the radial outliers are single clouds with negligible charge.");
}

pres.writeFile({ fileName: "/home/claude/pres/deck/K2A_signal_response_v2.pptx" }).then(async (f) => {
  await applyTheme(f, THEME);
  console.log("written", f);
});
