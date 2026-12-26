const pptxgen = require('pptxgenjs');
const path = require('path');

const root = path.resolve(__dirname, '..');
const input = '/var/folders/7z/pwzxbphs7jn4vwmrz4q3zz0r0000gn/T/codex-clipboard-342aa1dc-b4e0-499b-be0b-b885c29b2508.png';
const output = path.join(root, 'deliverables', 'PCYPCatDB_BIOSYNTHETIC_REFERENCE_ATLAS_V1_20261206', 'PCYPCatDB_Biosynthetic_Reference_Atlas_V1.pptx');

const pptx = new pptxgen();
pptx.layout = 'LAYOUT_4x3';
pptx.author = 'PCYPCatDB project';
pptx.subject = 'Six evidence-bounded plant biosynthetic reference pathways';
pptx.title = 'Representative plant biosynthetic pathways and PCYPCatDB-supported CYP steps';
pptx.company = 'PCYPCatDB';
pptx.lang = 'en-US';
pptx.theme = {
  headFontFace: 'Cambria',
  bodyFontFace: 'Arial',
  lang: 'en-US',
};

const slide = pptx.addSlide();
slide.background = { color: 'FFFFFF' };
slide.addImage({ path: input, x: 0, y: 0, w: 10, h: 7.5 });
slide.addNotes('Single-slide conversion of the supplied atlas image. The image is embedded at its native 4:3 aspect ratio without cropping, rescaling distortion, or alteration of chemical structures, labels, or Event annotations.');

pptx.writeFile({ fileName: output });
