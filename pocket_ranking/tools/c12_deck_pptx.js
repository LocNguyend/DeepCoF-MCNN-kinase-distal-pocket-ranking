// C12 (phan 2): bo cuc do c12_deck_pptx.py doc tu Chrome -> .pptx. 1920 px = 13.333 inch, nen 144 px/inch va 1 px = 0.5 pt.
const fs = require('fs');
const [lib, layoutPath, panelsPng, out] = process.argv.slice(2);
const PptxGenJS = require(lib);
const slides = JSON.parse(fs.readFileSync(layoutPath, 'utf8'));
const IN = v => +(v / 144).toFixed(4), PT = v => +(v * 0.5).toFixed(2);
const REG = 'Segoe UI', SEMI = 'Segoe UI Semibold';

const pres = new PptxGenJS();
pres.layout = 'LAYOUT_WIDE';
pres.title = 'Kinase pocket ranking: abstract, framework and reasons for the change';
pres.theme = { headFontFace: SEMI, bodyFontFace: REG };

// mot layout cho moi (mau nen, vi tri tieu de), de moi slide co tieu de that trong PowerPoint
const layouts = new Map();
function layoutFor(s, title) {
  const key = s.bg + (title ? `-${Math.round(title.y)}-${title.size}` : '');
  if (!layouts.has(key)) {
    const name = `L${layouts.size + 1}`;
    const objects = title ? [{ placeholder: { options: { name: 'title', type: 'title', x: IN(title.x), y: IN(title.y), w: IN(title.w), h: IN(title.h) + 0.05,
      fontFace: SEMI, fontSize: PT(title.size), color: title.runs[0].color, align: title.align, valign: 'top', margin: 0, bold: false }, text: '' } }] : [];
    pres.defineSlideMaster({ title: name, background: { color: s.bg }, objects });
    layouts.set(key, name);
  }
  return layouts.get(key);
}

const boxes = [];   // de buoc tu kiem do lai do rong chu
function textRuns(t) {
  const runs = [];
  t.runs.forEach(r => {
    if (r.br) { if (runs.length) runs[runs.length - 1].options.breakLine = true; return; }
    const bold = r.weight >= 700;
    runs.push({ text: r.t, options: { color: r.color, bold, fontFace: !bold && (t.semi || r.weight >= 600) ? SEMI : REG } });
  });
  return runs;
}

slides.forEach((s, index) => {
  const title = s.items.find(i => i.kind === 'text' && (i.tag === 'H2' || i.tag === 'H1'));
  const slide = pres.addSlide({ masterName: layoutFor(s, title) });
  s.items.forEach(it => {
    if (it.kind === 'box') {
      const shape = it.ellipse ? pres.ShapeType.ellipse : it.radius >= 2 ? pres.ShapeType.roundRect : pres.ShapeType.rect;
      const o = { x: IN(it.x), y: IN(it.y), w: IN(it.w), h: IN(it.h) };
      o.fill = it.fill ? { color: it.fill } : { color: 'FFFFFF', transparency: 100 };
      o.line = it.border ? { color: it.border.color, width: PT(it.border.w), dashType: it.border.dash ? 'dash' : 'solid' } : { type: 'none' };
      if (shape === pres.ShapeType.roundRect) o.rectRadius = Math.min(IN(it.radius), IN(Math.min(it.w, it.h)) / 2);
      slide.addShape(shape, o);
    } else if (it.kind === 'rule') {
      slide.addShape(pres.ShapeType.line, { x: IN(it.x), y: IN(it.y), w: IN(it.w), h: 0, line: { color: it.color, width: PT(it.width) } });
    } else if (it.kind === 'arrow') {
      slide.addShape(pres.ShapeType.rightArrow, { x: IN(it.x), y: IN(it.y), w: IN(it.w), h: IN(it.h), fill: { color: it.fill }, line: { type: 'none' } });
    } else if (it.kind === 'img') {
      slide.addImage({ path: panelsPng, x: IN(it.x), y: IN(it.y), w: IN(it.w), h: IN(it.h), altText: it.alt });
    } else if (it.kind === 'table') {
      const rows = it.rows.map(r => r.cells.map(c => ({ text: c.runs.map(x => x.t || ' ').join(''), options: {
        fontFace: c.semi ? SEMI : REG, fontSize: PT(c.size), color: c.runs[0] ? c.runs[0].color : '12262E', align: c.align, valign: 'middle',
        fill: c.fill ? { color: c.fill } : undefined } })));
      slide.addTable(rows, { x: IN(it.x), y: IN(it.y), w: IN(it.w), colW: it.rows[0].cells.map(c => IN(c.w)), rowH: it.rows.map(r => IN(r.h)),
        margin: 0.04, border: { type: 'solid', pt: 0.5, color: 'CBD6D2' } });
    } else if (it.kind === 'text') {
      if (!it.runs.length) return;
      // phai dat giian dong, neu khong PowerPoint dung giian dong mac dinh va tieu de 2 dong de len chu ben duoi
      // voi placeholder, pptxgenjs bo qua tuy chon o cap o chu, nen dat tren tung doan
      if (it === title) { slide.addText(textRuns(it).map(r => ({ text: r.text, options: Object.assign(r.options, { lineSpacing: PT(it.lh) }) })), { placeholder: 'title' }); }
      // them cho trong ben phai (hoac hai ben) de PowerPoint khong ngat dong som hon Chrome
      const one = it.lines === 1;
      let slack = one ? Math.max(14, it.w * 0.08) : Math.max(6, it.w * 0.015);
      let x = it.x, w = it.w + slack;
      if (it.align === 'center') x -= slack / 2; else if (it.align === 'right') x -= slack;
      if (x + w > 1916) w = 1916 - x;
      let indent = 0;
      if (it.bullet) { indent = 32; x -= indent; w += indent; }
      const text = it.runs.map(r => r.t || ' ').join('');
      boxes.push({ slide: index + 1, text, w: w - indent, size: it.size, spacing: it.spacing, lines: it.lines,
        file: it.semi ? 'seguisb.ttf' : 'segoeui.ttf' });
      if (it === title) return;
      const runs = textRuns(it);
      if (it.bullet && runs.length) runs[0].options.bullet = { indent: PT(indent) };
      const o = { x: IN(x), y: IN(it.y), w: IN(w), h: IN(it.h) + 0.04, fontSize: PT(it.size), fontFace: it.semi ? SEMI : REG, align: it.align,
        valign: 'top', margin: 0, isTextBox: true, wrap: true, lineSpacing: PT(it.lh) };
      if (it.spacing) o.charSpacing = PT(it.spacing);
      slide.addText(runs, o);
    }
  });
  if (!s.cover) slide.addText(String(index + 1), { x: IN(1920 - 128 - 80), y: IN(1080 - 64 - 32), w: IN(80), h: IN(34), fontSize: 12, fontFace: REG,
    color: s.dark ? '9FB3B8' : '66767C', align: 'right', margin: 0, isTextBox: true });
  slide.addNotes(s.notes);
});

fs.writeFileSync(out.replace(/\.pptx$/, '.boxes.json'), JSON.stringify(boxes));
pres.writeFile({ fileName: out }).then(() => console.log('pptxgenjs ghi xong'));
