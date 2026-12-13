"""Figure 1 candidate (2026-12-09): the biology of a protein kinase in three steps, one continuous scene for the manuscript.
(1) Phosphorylation: ATP gives a phosphate to a target protein (kinase on the arrow; products ADP and a phosphorylated target; the target is switched on).
(2) A drug takes the kinase out of work: a drug in the ATP pocket keeps ATP out; a drug away from the ATP pocket changes the shape of the kinase.
(3) Which pocket: the ATP pocket is alike in all kinases, pockets away from it can differ between kinases; the model ranks candidate pockets (1, 2, 3).
Icons: BioRender icon sheet generated on 2026-12-09 (figures_assets/biorender_kinase_sheet_2026-12-09.jpg, AI draft, schematic bean-shaped kinase, not a real
structure), cut with figures_code/f01_icons_cut.py.  ATP, ADP, phosphate, arrows, rings and text are plain SVG.  No result numbers are drawn.
Output (new files): figures_out/f01_kinase_biology_v1.{svg,pdf,png} and f01_kinase_biology_v1_provenance.json.
  python -X utf8 figures_code/f01_kinase_biology.py --selftest
  python -X utf8 figures_code/f01_kinase_biology.py
"""
import argparse, base64, hashlib, io, json, pathlib, sys
import xml.etree.ElementTree as ET
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import f02_framework as F  # noqa: E402
from f02_framework import Fig, HUE, CREAM, INK, GREY, OUT, ROOT  # noqa: E402
from f02_framework_v3 import mix  # noqa: E402
from PIL import Image  # noqa: E402

PR = ROOT / "pocket_ranking"
ICONS = PR / "figures_assets" / "icons_kinase"
SHEET = PR / "figures_assets" / "biorender_kinase_sheet_2026-12-09.jpg"
W, H = 1400, 780
ZX = (20, 480, 940); ZW, ZY, ZH = 440, 40, 720
ZHUE = (HUE["data"][0], HUE["net"][0], HUE["pock"][0])
ZTINT = ("#EEF5FB", "#FCF3E8", "#F6EEF5")
ATPB, ATPG = "#0072B2", "#009E73"                      # ATP pocket blue, pocket away from it green (as in the AURKA figure)
RED = "#B3261E"; PY, PYS = "#F2C230", "#A97C00"


def img(f, name, cx, top, w):
    im = Image.open(ICONS / (name + ".png")); h = w * im.height / im.width
    im = im.resize((int(w * 2.5), int(h * 2.5)), Image.LANCZOS); b = io.BytesIO(); im.save(b, "PNG", optimize=True)
    f.add('<image x="%s" y="%s" width="%s" height="%s" xlink:href="data:image/png;base64,%s"/>' % (cx - w / 2, top, w, h, base64.b64encode(b.getvalue()).decode()))
    return h


def zone(f, k, title):
    hue = ZHUE[k]
    f.group("zone%d" % (k + 1), ZX[k], ZY)
    f.rect(0, 0, ZW, ZH, fill=ZTINT[k], stroke=hue, sw=4, rx=22)
    tw = len(title) * 14.6 + 56
    f.rect(26, -27, tw, 54, fill=hue, stroke=hue, sw=4, rx=14)
    f.text(26 + tw / 2, 10, title, 26, True, "middle", "#ffffff", maxw=tw - 20)


def harrow(f, x, y0, y1, hue, w=26, hw=54, hl=32):
    f.add('<polygon points="%s,%s %s,%s %s,%s %s,%s %s,%s %s,%s %s,%s" fill="#ffffff" stroke="%s" stroke-width="3.5" stroke-linejoin="round"/>' % (
        x - w / 2, y0, x + w / 2, y0, x + w / 2, y1 - hl, x + hw / 2, y1 - hl, x, y1, x - hw / 2, y1 - hl, x - w / 2, y1 - hl, hue))


def pcirc(f, x, y, r=14):
    f.circ(x, y, r, fill=PY, stroke=PYS, sw=2.5); f.text(x, y + 7, "P", 20, True, "middle", INK)


def atp(f, x, y, label="ATP", nP=3, cross=False):
    f.rect(x, y - 20, 78, 40, fill=CREAM, stroke="#C9A227", sw=2.5, rx=20)
    f.text(x + 39, y + 7, label, 20, True, "middle", INK)
    for i in range(nP): pcirc(f, x + 100 + 30 * i, y)
    if cross:
        e = 14 + 30 * (nP - 1) if nP else 0
        x1, x2 = x - 8, x + 78 + 8 + (24 + 30 * (nP - 1) if nP else 0)
        f.add('<path d="M%s %sL%s %s" stroke="%s" stroke-width="6" stroke-linecap="round" opacity="0.85"/>' % (x1, y + 26, x2, y - 26, RED))


def build():
    f = Fig()
    f.defs.append("")
    f.add('<rect width="%d" height="%d" fill="#ffffff"/>' % (W, H))
    # ---- zone 1: phosphorylation
    zone(f, 0, "1  Phosphorylation"); h1 = ZHUE[0]
    img(f, "substrate", 80, 70, 96); f.text(80, 224, "target protein", 20, False, "middle", INK, maxw=150)
    atp(f, 230, 112)
    harrow(f, 220, 250, 330, h1)
    h = img(f, "kinase_open", 220, 336, 112); f.text(292, 392, "protein", 22, True, "start", INK, maxw=140); f.text(292, 420, "kinase", 22, True, "start", INK, maxw=140)
    harrow(f, 220, 336 + h + 6, 336 + h + 86, h1)
    img(f, "substrate_P", 120, 548, 110); f.text(120, 672, "phosphorylated target,", 20, False, "middle", INK, maxw=230); f.text(120, 698, "switched on", 20, False, "middle", INK, maxw=230)
    atp(f, 270, 596, label="ADP", nP=0); pcirc(f, 390, 596); f.text(330, 652, "ADP + P", 20, False, "middle", INK, maxw=150)
    f.end()
    # ---- zone 2: a drug takes the kinase out of work
    zone(f, 1, "2  A drug blocks it"); h2 = ZHUE[1]
    img(f, "kinase_drug_cleft", 100, 70, 128)
    f.text(190, 106, "Drug in the", 22, True, "start", INK, maxw=240); f.text(190, 134, "ATP pocket", 22, True, "start", INK, maxw=240)
    atp(f, 190, 190, nP=1, cross=True); f.text(190, 250, "ATP cannot enter", 20, False, "start", INK, maxw=240)
    f.line(24, 300, ZW - 24, 300, h2, 2, dash="8 6")
    img(f, "kinase_drug_distal", 100, 340, 150)
    f.text(190, 372, "Drug away from", 22, True, "start", INK, maxw=240); f.text(190, 400, "the ATP pocket", 22, True, "start", INK, maxw=240)
    f.text(190, 440, "the kinase changes", 20, False, "start", INK, maxw=240); f.text(190, 466, "shape and stops", 20, False, "start", INK, maxw=240)
    f.line(24, 540, ZW - 24, 540, h2, 2, dash="8 6")
    img(f, "substrate", 70, 566, 70); f.line(34, 570, 106, 640, RED, 6); f.line(34, 640, 106, 570, RED, 6)
    f.text(140, 598, "No phosphate", 22, True, "start", INK, maxw=290); f.text(140, 626, "is passed on", 22, True, "start", INK, maxw=290)
    f.end()
    # ---- zone 3: which pocket
    zone(f, 2, "3  Which pocket?"); h3 = ZHUE[2]
    kh = img(f, "kinase_open", 200, 80, 170)
    f.circ(257, 80 + kh * 0.40, 30, stroke=ATPB, sw=4, dash="8 6")
    f.circ(150, 80 + kh * 0.73, 36, stroke=ATPG, sw=4, dash="8 6")
    f.line(285, 80 + kh * 0.40 - 8, 300, 80 + kh * 0.40 - 22, ATPB, 3)
    f.circ(310, 80 + kh * 0.40 - 28, 9, fill=ATPB)
    f.text(325, 80 + kh * 0.40 - 20, "ATP", 22, True, "start", INK, maxw=100)
    f.text(300, 80 + kh * 0.40 + 8, "pocket", 22, True, "start", INK, maxw=130)
    f.text(300, 80 + kh * 0.40 + 38, "alike in", 20, False, "start", GREY, maxw=130); f.text(300, 80 + kh * 0.40 + 62, "all kinases", 20, False, "start", GREY, maxw=130)
    y3 = 80 + kh + 40
    f.circ(36, y3 - 6, 10, fill=ATPG); f.text(56, y3, "Pocket away from ATP", 22, True, "start", INK, maxw=270)
    f.text(56, y3 + 28, "differs between kinases", 20, False, "start", GREY, maxw=270)
    harrow(f, 220, y3 + 54, y3 + 124, h3)
    f.text(220, y3 + 168, "The model ranks", 22, True, "middle", INK, maxw=400); f.text(220, y3 + 196, "the candidate pockets", 22, True, "middle", INK, maxw=400)
    for i, (dash, xx) in enumerate(((None, 150), ("9 6", 220), ("3 7", 290))):
        f.circ(xx, y3 + 252, 26, fill="#ffffff", stroke=INK, sw=3.5, dash=dash); f.text(xx, y3 + 261, str(i + 1), 24, True, "middle", INK)
    f.text(220, y3 + 318, "Is a drug site in the top 3?", 20, False, "middle", INK, maxw=400)
    f.end()
    return f


def svg_text(f):
    return ('<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="180mm" height="%.2fmm" viewBox="0 0 %d %d" font-family="%s"><defs>%s</defs>' % (
        180 * H / W, W, H, F.FONT, "".join(f.defs))) + "".join(f.o) + "</svg>"


def check():
    f = build(); txt = svg_text(f); ET.fromstring(txt)
    assert not f.warn, f.warn
    assert min(f.sizes) >= F.MINFONT
    assert txt.count("<image") == 7, txt.count("<image")
    return f, txt


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true"); ap.add_argument("--force", action="store_true")
    a = ap.parse_args(); f, txt = check()
    if a.selftest:
        print("selftest OK: valid SVG %dx%d (%.0f mm at 180 mm wide), %d text items, smallest font %d px, 7 icons embedded" % (W, H, 180 * H / W, len(f.sizes), min(f.sizes))); return
    OUT.mkdir(exist_ok=True)
    stem = OUT / "f01_kinase_biology_v1"
    paths = [stem.with_suffix(e) for e in (".svg", ".pdf", ".png")] + [OUT / "f01_kinase_biology_v1_provenance.json"]
    if not a.force and any(p.exists() for p in paths): sys.exit("refusing to overwrite: " + ", ".join(p.name for p in paths if p.exists()))
    paths[0].write_text(txt, encoding="utf-8")
    import f03_aurka_structure3d as T
    T.render(paths[0], paths[2], paths[1], 180 * H / W * 10)
    sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
    prov = dict(figure="Biology of a protein kinase in three steps (schematic), candidate Figure 1", script=pathlib.Path(__file__).name, renderer="headless Microsoft Edge",
                inputs={"BioRender icon sheet (AI draft, generated 2026-12-09, session 0a297e61-d5bc-4b04-a712-4a1cf1052f1c)": dict(path=str(SHEET.relative_to(ROOT)), sha256=sha(SHEET))},
                notes=["icons are schematic: a bean-shaped kinase, not a real structure", "ATP pocket blue and pockets away from it green, as in the AURKA figure", "no result numbers drawn", "BioRender licence for journal use to be checked by the authors"],
                height_mm_at_180_mm_width=round(180 * H / W))
    paths[3].write_text(json.dumps(prov, indent=1, ensure_ascii=False), encoding="utf-8"); print("written:", ", ".join(p.name for p in paths))


if __name__ == "__main__":
    main()
