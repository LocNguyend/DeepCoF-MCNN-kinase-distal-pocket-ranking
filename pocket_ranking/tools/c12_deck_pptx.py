"""C12: deck 15 slide (HTML) -> PowerPoint co chu va hinh sua duoc.

  python -I -X utf8 pocket_ranking/tools/c12_deck_pptx.py <thu muc node_modules>/pptxgenjs <thu muc tam>
Vao : presentation/deck_2026-12-01_v2/project, results/c3_aurka_panels_2026-12-01_v3.svg
Ra  : presentation/Kinase_pocket_ranking_2026-12-01.pptx
Cach lam: Chrome (an) dan trang tung slide voi font Segoe UI (co san trong Windows, thay cho Inter va Space Grotesk),
mot doan JS doc vi tri/mau/chu cua tung phan tu, roi c12_deck_pptx.js dung lai bang pptxgenjs.
Tu kiem sau khi ghi: 15 slide, moi chu tren slide HTML co trong pptx, du note, khong hinh nao ra ngoai trang,
va do bang font that xem o chu nao co the xuong nhieu dong hon ban Chrome.
"""
import base64, html as H, json, pathlib, re, subprocess, sys, zipfile
from xml.etree import ElementTree as ET

from PIL import ImageFont

HERE = pathlib.Path(__file__).resolve().parent
BASE = HERE.parent
DECK = BASE / "presentation" / "deck_2026-12-01_v2" / "project"
SVG = BASE / "results" / "c3_aurka_panels_2026-12-01_v3.svg"
OUT = BASE / "presentation" / "Kinase_pocket_ranking_2026-12-01.pptx"
CHROME = r"C:\Program Files\Google\Chrome\Application\chrome.exe"
BLOB = "/_blob/62434e85d5cdffe40b34b226d5c9943b"

OVERRIDE = """
*{box-sizing:border-box} body{margin:0;font-family:'Segoe UI'!important}
section{width:1920px;height:1080px;position:relative;overflow:hidden;font-family:'Segoe UI'}
section::after{content:none!important}
h1,h2,h3,.q-text,.anchor-big,.stat,.stat-amber,.big-old,.big-new,.eq,.mf-t{font-family:'Segoe UI Semibold','Segoe UI'!important;font-weight:600}
x-shape{display:block;flex:none} aside{display:none} #out{display:none}
"""

EXTRACT = r"""
const rgb = c => { const m = c.match(/[\d.]+/g); if (!m) return null; const a = m.length > 3 ? +m[3] : 1; if (a === 0) return null;
  return m.slice(0, 3).map(v => (+v).toString(16).padStart(2, '0')).join('').toUpperCase(); };
const out = [...document.querySelectorAll('section')].map(sec => {
  const O = sec.getBoundingClientRect(), items = [];
  const rel = r => ({ x: r.left - O.left, y: r.top - O.top, w: r.width, h: r.height });
  const inline = el => [...el.children].every(c => ['SPAN', 'B', 'I', 'BR', 'A'].includes(c.tagName) && inline(c));
  const runs = el => { const list = []; const walk = n => { if (n.nodeType === 3) { const s = getComputedStyle(n.parentElement);
        let t = n.textContent.replace(/\s+/g, ' '); if (s.textTransform === 'uppercase') t = t.toUpperCase();
        if (t) list.push({ t, color: rgb(s.color), weight: +s.fontWeight }); }
      else if (n.tagName === 'BR') list.push({ br: 1 }); else n.childNodes.forEach(walk); };
    el.childNodes.forEach(walk);
    if (list.length && list[0].t) list[0].t = list[0].t.replace(/^ /, '');
    const last = list[list.length - 1]; if (last && last.t) last.t = last.t.replace(/ $/, '');
    return list.filter(r => r.br || r.t); };
  const textBox = (el, extra) => { const s = getComputedStyle(el), r = rel(el.getBoundingClientRect()), p = k => parseFloat(s[k]) || 0;
    const size = p('fontSize'), lh = parseFloat(s.lineHeight) || size * 1.25;
    const x = r.x + p('paddingLeft') + p('borderLeftWidth'), y = r.y + p('paddingTop') + p('borderTopWidth');
    const w = r.w - p('paddingLeft') - p('paddingRight') - p('borderLeftWidth') - p('borderRightWidth');
    const h = r.h - p('paddingTop') - p('paddingBottom') - p('borderTopWidth') - p('borderBottomWidth');
    return Object.assign({ kind: 'text', x, y, w, h, size, lh, lines: Math.max(1, Math.round(h / lh)), align: s.textAlign === 'right' ? 'right' : s.textAlign === 'center' ? 'center' : 'left',
      spacing: parseFloat(s.letterSpacing) || 0, semi: +s.fontWeight >= 600 || /Semibold/.test(s.fontFamily), runs: runs(el), tag: el.tagName }, extra || {}); };
  const walk = el => {
    for (const c of el.children) {
      const s = getComputedStyle(c), tag = c.tagName;
      if (tag === 'ASIDE' || s.display === 'none') continue;
      const r = rel(c.getBoundingClientRect());
      if (tag === 'IMG') { items.push(Object.assign({ kind: 'img', alt: c.alt }, r)); continue; }
      if (tag === 'X-SHAPE') { items.push(Object.assign({ kind: 'arrow', fill: rgb(s.backgroundColor) }, r)); continue; }
      if (tag === 'TABLE') {
        const rows = [...c.rows].map(tr => ({ h: tr.getBoundingClientRect().height, cells: [...tr.cells].map(td => { const t = textBox(td);
          return { w: td.getBoundingClientRect().width, runs: t.runs, size: t.size, align: t.align, semi: t.semi, fill: rgb(getComputedStyle(tr).backgroundColor) || rgb(getComputedStyle(td).backgroundColor) }; }) }));
        items.push(Object.assign({ kind: 'table', rows }, r)); continue; }
      const fill = rgb(s.backgroundColor);
      const side = k => ({ w: parseFloat(s['border' + k + 'Width']) || 0, color: rgb(s['border' + k + 'Color']), dash: s['border' + k + 'Style'] === 'dashed' });
      let top = side('Top'), left = side('Left');
      // vien ve bang box-shadow (0 0 0 Npx mau) cung la vien
      const ring = s.boxShadow.match(/^(rgb[^)]*\)) 0px 0px 0px ([\d.]+)px$/);
      if (ring && !top.w) top = left = { w: +ring[2], color: rgb(ring[1]), dash: false };
      if (fill || (top.w && left.w)) {
        const round = s.borderTopLeftRadius.endsWith('%') ? r.w * parseFloat(s.borderTopLeftRadius) / 100 : parseFloat(s.borderTopLeftRadius) || 0;
        items.push(Object.assign({ kind: 'box', fill, radius: round, ellipse: round >= Math.min(r.w, r.h) / 2 - .5 && Math.abs(r.w - r.h) < 1,
          border: top.w && left.w ? top : null }, r));
      } else if (top.w && !left.w) items.push({ kind: 'rule', x: r.x, y: r.y, w: r.w, color: top.color, width: top.w });
      const hasText = [...c.childNodes].some(n => n.nodeType === 3 && n.textContent.trim());
      if (tag === 'UL' || tag === 'OL') { [...c.children].forEach(li => items.push(textBox(li, { bullet: true }))); continue; }
      if ((hasText || (c.children.length && ['P', 'H1', 'H2', 'H3'].includes(tag))) && inline(c)) items.push(textBox(c));
      else walk(c);
    }
  };
  walk(sec);
  const a = sec.querySelector('aside');
  return { id: sec.id, bg: rgb(getComputedStyle(sec).backgroundColor), dark: sec.classList.contains('dark'), cover: sec.classList.contains('cover'),
    notes: a ? a.textContent.trim() : '', items };
});
const pre = document.createElement('pre'); pre.id = 'out';
pre.textContent = btoa(unescape(encodeURIComponent(JSON.stringify(out)))); document.body.appendChild(pre);
"""


def chrome(tmp, *args):
    return subprocess.run([CHROME, "--headless=new", "--disable-gpu", "--no-first-run", f"--user-data-dir={tmp / 'chrome-profile'}",
                           "--allow-file-access-from-files", *args], capture_output=True, text=True, encoding="utf-8", timeout=90, check=True).stdout


def layout(tmp):
    png = tmp / "panels.png"
    page = tmp / "panels.html"
    page.write_text(f"<!doctype html><body style='margin:0;background:#F7F8F5'><img src='{SVG.as_uri()}' style='width:1664px;height:425px;object-fit:contain;display:block'>", encoding="utf-8")
    chrome(tmp, "--force-device-scale-factor=2", "--window-size=1664,425", f"--screenshot={png}", page.as_uri())
    assert png.stat().st_size > 20000, png.stat().st_size
    order = json.loads((DECK / "deck.json").read_text(encoding="utf-8"))["order"]
    assert len(order) == 15
    sections = "".join((DECK / "slides" / f"{i}.html").read_text(encoding="utf-8").replace(BLOB, png.as_uri()) for i in order)
    doc = f"<!doctype html><meta charset=utf-8><style>{(DECK / 'deck.css').read_text(encoding='utf-8')}{OVERRIDE}</style><body>{sections}<script>{EXTRACT}</script>"
    src = tmp / "deck.html"
    src.write_text(doc, encoding="utf-8")
    dom = chrome(tmp, "--window-size=1920,1080", "--dump-dom", src.as_uri())
    blob = re.search(r'<pre id="out">([^<]*)</pre>', dom)
    assert blob, "Chrome khong tra ve bo cuc"
    slides = json.loads(base64.b64decode(blob.group(1)).decode("utf-8"))
    assert [s["id"] for s in slides] == order
    return slides, png, order


# ------------------------------------------------------------------ kiem file pptx
A = "{http://schemas.openxmlformats.org/drawingml/2006/main}"
P = "{http://schemas.openxmlformats.org/presentationml/2006/main}"


def squash(t):
    return re.sub(r"\s+", "", t).lower()


def check(order, slides):
    z = zipfile.ZipFile(OUT)
    for n in z.namelist():
        if n.endswith(".xml") or n.endswith(".rels"):
            ET.fromstring(z.read(n))
    names = [n for n in z.namelist() if re.fullmatch(r"ppt/slides/slide\d+\.xml", n)]
    assert len(names) == 15, len(names)
    W, Hh = 12192000, 6858000
    for i, sid in enumerate(order, 1):
        root = ET.fromstring(z.read(f"ppt/slides/slide{i}.xml"))
        have = squash("".join(t.text or "" for t in root.iter(A + "t")))
        body = re.sub(r"<aside>.*?</aside>", " ", (DECK / "slides" / f"{sid}.html").read_text(encoding="utf-8"), flags=re.S)
        for piece in re.split(r"<[^>]+>", body):
            piece = H.unescape(piece).strip()
            assert not piece or squash(piece) in have, (sid, "thieu chu", piece[:60])
        for xfrm in list(root.iter(A + "xfrm")) + list(root.iter(P + "xfrm")):
            off, ext = xfrm.find(A + "off"), xfrm.find(A + "ext")
            if off is None or ext is None:
                continue
            x, y, w, h = int(off.get("x")), int(off.get("y")), int(ext.get("cx")), int(ext.get("cy"))
            assert x >= -20000 and y >= -20000 and x + w <= W + 60000 and y + h <= Hh + 60000, (sid, "ra ngoai trang", x, y, w, h)
        for sp in root.iter(P + "sp"):
            ph = sp.find(f".//{P}ph")
            if ph is not None and ph.get("type") == "title":       # tieu de phai co gian dong, neu khong 2 dong se de len nhau
                assert sp.find(f".//{A}lnSpc/{A}spcPts") is not None, (sid, "tieu de thieu gian dong")
        note = z.read(f"ppt/notesSlides/notesSlide{i}.xml")
        text = squash("".join(t.text or "" for t in ET.fromstring(note).iter(A + "t")))
        aside = re.search(r"<aside>(.*?)</aside>", (DECK / "slides" / f"{sid}.html").read_text(encoding="utf-8"), flags=re.S)
        assert aside and squash(H.unescape(aside.group(1)))[:80] in text, (sid, "thieu note")
    # o chu co the xuong them dong: do bang font that, voi be rong pptx
    fonts, risky = {}, []
    wmap = json.loads(OUT.with_suffix(".boxes.json").read_text(encoding="utf-8"))
    for b in wmap:
        key = (b["file"], round(b["size"]))
        font = fonts.setdefault(key, ImageFont.truetype(rf"C:\Windows\Fonts\{key[0]}", key[1]))
        lines, cur = 1, ""
        for word in b["text"].split(" "):
            trial = (cur + " " + word).strip()
            if cur and font.getlength(trial) + b["spacing"] * len(trial) > b["w"]:
                lines, cur = lines + 1, word
            else:
                cur = trial
        if lines > b["lines"]:
            risky.append((b["slide"], b["lines"], lines, b["text"][:50]))
    print(f"selftest ok: 15 slide, du chu va note, khong phan tu nao ra ngoai trang; {len(wmap)} o chu da do, {len(risky)} o co the xuong them dong")
    for r in risky:
        print("   slide %s: Chrome %d dong, uoc tinh %d: %s" % r)


def main():
    lib, tmp = pathlib.Path(sys.argv[1]).resolve(), pathlib.Path(sys.argv[2]).resolve()
    tmp.mkdir(parents=True, exist_ok=True)
    slides, png, order = layout(tmp)
    (tmp / "layout.json").write_text(json.dumps(slides), encoding="utf-8")
    subprocess.run(["node", str(HERE / "c12_deck_pptx.js"), str(lib), str(tmp / "layout.json"), str(png), str(OUT)], check=True)
    check(order, slides)
    OUT.with_suffix(".boxes.json").unlink()
    print("wrote", OUT, OUT.stat().st_size, "bytes")


if __name__ == "__main__":
    main()
