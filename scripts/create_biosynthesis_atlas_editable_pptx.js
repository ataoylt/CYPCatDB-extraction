const pptxgen = require('pptxgenjs');
const path = require('path');

const root = path.resolve(__dirname, '..');
const base = path.join(root, 'outputs', 'reference_biosynthetic_pathway_panel_v1_20261203');
const out = path.join(root, 'deliverables', 'PCYPCatDB_BIOSYNTHETIC_REFERENCE_ATLAS_V1_20261206', 'PCYPCatDB_Biosynthetic_Reference_Atlas_V1_EDITABLE.pptx');
const pptx = new pptxgen();
pptx.author = 'PCYPCatDB project';
pptx.subject = 'Editable presentation based on independent reference biosynthetic pathways';
pptx.title = 'PCYPCatDB Biosynthetic Reference Atlas V1';
pptx.company = 'PCYPCatDB';
pptx.lang = 'en-US';
pptx.theme = { headFontFace: 'Cambria', bodyFontFace: 'Arial', lang: 'en-US' };
pptx.defineLayout({ name: 'CUSTOM_WIDE', width: 13.333, height: 7.5 });
pptx.layout = 'CUSTOM_WIDE';

const C = { forest: '143C32', green: '28735A', sage: 'EAF3ED', mint: 'F3F8F5', ink: '172C37', slate: '526671', amber: 'C87900', purple: '775B90', gray: '75828A', white: 'FFFFFF', pale: 'F7FAF8' };
const W = 13.333, H = 7.5;
const routes = [
  ['Artemisinin', 'Sesquiterpene lactone', 12, 11, 2, 'master_six_pathway_atlas/PANEL_01_ARTEMISININ.svg', 'Artemisia annua'],
  ['Glycyrrhizin', 'Triterpene saponin', 6, 5, 2, 'master_six_pathway_atlas/PANEL_02_GLYCYRRHIZIN.svg', 'Glycyrrhiza uralensis'],
  ['Sesamin', 'Lignan', 4, 3, 2, 'master_six_pathway_atlas/PANEL_03_SESAMIN.svg', 'Sesamum indicum'],
  ['Glucobrassicin', 'Indole glucosinolate', 7, 6, 2, 'master_six_pathway_atlas/PANEL_04_GLUCOBRASSICIN.svg', 'Arabidopsis thaliana'],
  ['Natural berberine', 'Benzylisoquinoline alkaloid', 12, 12, 0, 'master_six_pathway_atlas/PANEL_05_BERBERINE.svg', 'Coptis japonica'],
  ['MIA / Vindoline', 'Monoterpene indole alkaloid', 8, 7, 1, 'master_six_pathway_atlas/PANEL_06_VINDOLINE.svg', 'Catharanthus roseus'],
];

function addHeader(slide, title, subtitle) {
  slide.background = { color: C.white };
  slide.addShape(pptx.ShapeType.rect, { x: 0, y: 0, w: W, h: .76, fill: { color: C.forest }, line: { color: C.forest } });
  slide.addText(title, { x: .45, y: .15, w: 9.8, h: .34, fontFace: 'Cambria', fontSize: 25, bold: true, color: C.white, margin: 0 });
  slide.addText(subtitle, { x: .47, y: .52, w: 11.9, h: .16, fontFace: 'Arial', fontSize: 8.5, color: 'DDEBE1', margin: 0 });
  slide.addText('PCYPCatDB independent reference layer', { x: 10.0, y: .22, w: 2.8, h: .2, fontFace: 'Arial', fontSize: 8.7, color: 'DDEBE1', align: 'right', margin: 0 });
}

function addFooter(slide, text) {
  slide.addText(text, { x: .46, y: 7.18, w: 12.35, h: .14, fontFace: 'Arial', fontSize: 7.5, color: C.slate, margin: 0, align: 'center' });
}

function addCard(slide, x, y, w, h, num, title, sub, nodes, edges, maps) {
  slide.addShape(pptx.ShapeType.roundRect, { x, y, w, h, rectRadius: .10, fill: { color: C.mint }, line: { color: 'BFD3C6', width: 1 } });
  slide.addShape(pptx.ShapeType.ellipse, { x: x + .2, y: y + .18, w: .38, h: .38, fill: { color: C.green }, line: { color: C.green } });
  slide.addText(String(num), { x: x + .2, y: y + .245, w: .38, h: .15, fontFace: 'Arial', fontSize: 10, bold: true, color: C.white, align: 'center', margin: 0 });
  slide.addText(title, { x: x + .7, y: y + .18, w: w - .9, h: .24, fontFace: 'Cambria', fontSize: 16, bold: true, color: C.ink, margin: 0 });
  slide.addText(sub, { x: x + .7, y: y + .49, w: w - .9, h: .17, fontFace: 'Arial', fontSize: 9.4, color: C.slate, italic: true, margin: 0 });
  slide.addText(`${nodes} reference nodes`, { x: x + .25, y: y + .92, w: 1.35, h: .18, fontFace: 'Arial', fontSize: 9, color: C.green, bold: true, margin: 0 });
  slide.addText(`${edges} reference edges`, { x: x + 1.66, y: y + .92, w: 1.45, h: .18, fontFace: 'Arial', fontSize: 9, color: C.green, bold: true, margin: 0 });
  slide.addText(`${maps} frozen Event annotation${maps === 1 ? '' : 's'}`, { x: x + .25, y: y + 1.21, w: w - .5, h: .18, fontFace: 'Arial', fontSize: 8.7, color: maps ? C.green : C.amber, margin: 0 });
}

// Slide 1: fully native overview.
let slide = pptx.addSlide();
slide.background = { color: C.pale };
slide.addShape(pptx.ShapeType.rect, { x: 0, y: 0, w: W, h: 1.45, fill: { color: C.forest }, line: { color: C.forest } });
slide.addText('PCYPCatDB Biosynthetic Reference Atlas V1', { x: .55, y: .37, w: 8.8, h: .4, fontFace: 'Cambria', fontSize: 29, bold: true, color: C.white, margin: 0 });
slide.addText('Six evidence-bounded plant biosynthetic pathways', { x: .58, y: .86, w: 8.5, h: .23, fontFace: 'Arial', fontSize: 14, color: 'DDEBE1', margin: 0 });
slide.addText('Independent reference layer · frozen PCYPCatDB Event IDs are read-only annotations', { x: .58, y: 1.12, w: 10.7, h: .16, fontFace: 'Arial', fontSize: 8.7, color: 'DDEBE1', margin: 0 });
slide.addShape(pptx.ShapeType.roundRect, { x: 9.75, y: .29, w: 2.85, h: .84, rectRadius: .12, fill: { color: 'E3F0E7', transparency: 8 }, line: { color: 'E3F0E7', transparency: 100 } });
slide.addText('49', { x: 9.96, y: .43, w: .7, h: .29, fontFace: 'Cambria', fontSize: 25, bold: true, color: C.white, margin: 0, align: 'center' });
slide.addText('reference nodes', { x: 10.68, y: .52, w: 1.55, h: .15, fontFace: 'Arial', fontSize: 8, color: C.white, margin: 0 });
slide.addText('44 reference edges · 13 CYP reference edges', { x: 10.02, y: .82, w: 2.3, h: .14, fontFace: 'Arial', fontSize: 7.3, color: C.white, margin: 0, align: 'center' });
routes.forEach((r, i) => addCard(slide, .58 + (i % 3) * 4.22, 1.84 + Math.floor(i / 3) * 2.08, 3.85, 1.62, i + 1, r[0], r[1], r[2], r[3], r[4]));
slide.addText('Interpretive boundary', { x: .68, y: 6.27, w: 2.1, h: .23, fontFace: 'Cambria', fontSize: 15, bold: true, color: C.ink, margin: 0 });
slide.addText('The atlas supplies biological context for CYP transformations. It does not create Events, alter V3 evidence grades, assert complete pathways, calculate database coverage, or perform reaction ablation.', { x: .7, y: 6.58, w: 11.9, h: .32, fontFace: 'Arial', fontSize: 11, color: C.slate, margin: 0, breakLine: false });
addFooter(slide, 'All slide titles, cards, counts and boundary statements are native editable PowerPoint objects.');
slide.addNotes('Overview slide. Numerical values are from CROSS_PATHWAY_INTEGRATION_V1 and are descriptive, not coverage estimates.');

// Slide 2: master atlas as original vector source, plus native context.
slide = pptx.addSlide();
addHeader(slide, 'Six-pathway visual atlas', 'Vector source figure; each detail slide that follows preserves the original individual pathway SVG.');
slide.addImage({ path: path.join(base, 'master_six_pathway_atlas', 'MASTER_PATHWAY_ATLAS_V3_A_3x2_A1.svg'), x: .28, y: .88, w: 12.77, h: 5.94 });
addFooter(slide, 'The atlas SVG is a vector source asset. It can be converted to shapes in PowerPoint; it is not a raster screenshot.');
slide.addNotes('Vector overview. The vector source contains the actual panel graphics. Do not interpret green mapping annotations as a common coverage denominator.');

// Slides 3–8: source vector pathways, native title and route summary.
routes.forEach((r, i) => {
  const [name, cls, nodes, edges, maps, relSvg, species] = r;
  slide = pptx.addSlide();
  addHeader(slide, `${i + 1}. ${name} biosynthesis`, `${species} · ${cls} · ${nodes} reference nodes · ${edges} reference edges · ${maps} frozen Event annotation${maps === 1 ? '' : 's'}`);
  slide.addShape(pptx.ShapeType.roundRect, { x: .28, y: .93, w: 12.78, h: 5.94, rectRadius: .06, fill: { color: 'FFFFFF' }, line: { color: 'BFD3C6', width: 1 } });
  slide.addImage({ path: path.join(base, relSvg), x: .38, y: 1.02, w: 12.58, h: 5.73 });
  addFooter(slide, 'Vector pathway source; frozen Event IDs are annotation-only. Unresolved placeholders remain unresolved.');
  slide.addNotes(`${name} pathway. The diagram is the original SVG source file. It remains vector-based; in PowerPoint, use Convert to Shape/Ungroup if individual vector editing is needed.`);
});

// Slide 9: native editable integration statistics.
slide = pptx.addSlide();
addHeader(slide, 'Cross-pathway CYP-position analysis', 'Native editable summary; values report the six reference ledgers and retain evidence/database boundaries.');
const stats = [
  ['Reference nodes', '49', C.green], ['Reference edges', '44', C.green], ['CYP reference edges', '13', C.forest], ['Frozen Event annotations', '9', C.green],
];
stats.forEach((s, i) => {
  const x = .62 + i * 3.13;
  slide.addShape(pptx.ShapeType.roundRect, { x, y: 1.1, w: 2.72, h: 1.23, rectRadius: .10, fill: { color: C.mint }, line: { color: 'C4D9CA', width: 1 } });
  slide.addText(s[1], { x: x + .15, y: 1.32, w: .78, h: .38, fontFace: 'Cambria', fontSize: 31, bold: true, color: s[2], align: 'center', margin: 0 });
  slide.addText(s[0], { x: x + 1.02, y: 1.49, w: 1.45, h: .17, fontFace: 'Arial', fontSize: 10.3, color: C.ink, margin: 0 });
});
slide.addText('CYP functional positions represented in the six reference ledgers', { x: .62, y: 2.75, w: 7.0, h: .25, fontFace: 'Cambria', fontSize: 18, bold: true, color: C.ink, margin: 0 });
const positions = [
  ['Scaffold oxidation', 4], ['Bridge formation', 2], ['Precursor / defence activation', 2], ['Alkaloid decoration / closure', 4], ['Late product decoration', 1],
];
positions.forEach((p, i) => {
  const y = 3.22 + i * .48; const w = p[1] * 1.25;
  slide.addText(p[0], { x: .68, y: y + .08, w: 2.5, h: .15, fontFace: 'Arial', fontSize: 10.5, color: C.ink, margin: 0 });
  slide.addShape(pptx.ShapeType.roundRect, { x: 3.23, y, w, h: .30, rectRadius: .05, fill: { color: '356C8A' }, line: { color: '356C8A' } });
  slide.addText(String(p[1]), { x: 3.25 + w, y: y + .07, w: .28, h: .14, fontFace: 'Arial', fontSize: 9.5, bold: true, color: C.ink, margin: 0, align: 'right' });
});
slide.addShape(pptx.ShapeType.roundRect, { x: 8.0, y: 2.76, w: 4.5, h: 2.9, rectRadius: .10, fill: { color: 'F5F8FA' }, line: { color: 'C9D2D7', width: 1 } });
slide.addText('Evidence boundary', { x: 8.3, y: 3.07, w: 2.2, h: .23, fontFace: 'Cambria', fontSize: 18, bold: true, color: C.ink, margin: 0 });
slide.addText('11', { x: 8.35, y: 3.60, w: .55, h: .25, fontFace: 'Cambria', fontSize: 23, bold: true, color: C.green, margin: 0 });
slide.addText('direct / direct-net CYP edges', { x: 9.02, y: 3.69, w: 2.7, h: .14, fontFace: 'Arial', fontSize: 10.1, color: C.slate, margin: 0 });
slide.addText('2', { x: 8.35, y: 4.18, w: .55, h: .25, fontFace: 'Cambria', fontSize: 23, bold: true, color: C.amber, margin: 0 });
slide.addText('route-context CYP edges', { x: 9.02, y: 4.27, w: 2.7, h: .14, fontFace: 'Arial', fontSize: 10.1, color: C.slate, margin: 0 });
slide.addText('0', { x: 8.35, y: 4.76, w: .55, h: .25, fontFace: 'Cambria', fontSize: 23, bold: true, color: C.gray, margin: 0 });
slide.addText('unresolved CYP edges in this 13-edge tally', { x: 9.02, y: 4.85, w: 3.05, h: .14, fontFace: 'Arial', fontSize: 10.1, color: C.slate, margin: 0 });
slide.addText('This scope excludes unresolved non-CYP steps and intermediates. Nine annotations are read-only overlays, not a database coverage estimate.', { x: .66, y: 6.33, w: 11.8, h: .3, fontFace: 'Arial', fontSize: 11, color: C.slate, margin: 0 });
addFooter(slide, 'All statistical bars, cards and labels on this slide are native editable PowerPoint objects.');
slide.addNotes('Cross-pathway integration. Values: 49 reference nodes, 44 reference edges, 13 CYP reference edges, 11 direct/direct-net, 2 route context, 9 frozen Event annotations and 4 without frozen Event annotation. Not a coverage analysis.');

pptx.writeFile({ fileName: out });
