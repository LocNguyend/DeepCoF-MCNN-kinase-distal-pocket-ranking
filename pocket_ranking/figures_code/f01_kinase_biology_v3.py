"""Figure 1 candidate, version 3 (2026-12-13): version 2 with flat 2D icons and a target protein that reads as a protein.
Loc: the shaded icons "look too AI", make them like the visuals of the teaching video; the grey blob "I do not know what it is".
Icons: a new BioRender sheet, flat fills and thin outlines (kinase peach, target green, phosphatase blue, drug purple).  The target protein carries
a chain of beads (its amino acids), its name under it, and the phosphate sits on it when it is active.
Output (new files): figures_out/f01_kinase_biology_v3.{svg,pdf,png} and _provenance.json.  Versions 1 and 2 are kept.
  python -X utf8 figures_code/f01_kinase_biology_v3.py [--selftest] [--force]
"""
import argparse, base64, hashlib, io, json, math, pathlib, sys
import xml.etree.ElementTree as ET
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import f02_framework as F  # noqa: E402
from f02_framework import Fig, arrow, INK, GREY, OUT, ROOT  # noqa: E402
from f01_kinase_biology import ATPB, ATPG, RED, atp, pcirc  # noqa: E402
from PIL import Image, ImageOps  # noqa: E402

ICONS = ROOT / "pocket_ranking" / "figures_assets" / "icons_kinase_flat"
SHEET = ICONS.parent / "biorender_kinase_flat_2026-12-13.jpg"
W, H = 1400, 900
KIN, TGT, PPT = "#A5643C", "#3F7A50", "#3E6C9E"          # label colours follow the actor
TINTS = ((None, None), ("#8a3b2e", "#f0a290"), ("#8a5a12", "#f3c878"), ("#2f6b4a", "#9fd3b3"), ("#5b3d80", "#c3a9e0"), ("#1f6b73", "#98d3da"))


def img(f, name, cx, top, w, tint=None):
    im = Image.open(ICONS / (name + ".png")).convert("RGBA"); h = w * im.height / im.width
    if tint and tint[0]:
        a = im.getchannel("A"); g = ImageOps.colorize(im.convert("L"), black=tint[0], white="#ffffff", mid=tint[1], midpoint=205).convert("RGBA"); g.putalpha(a); im = g
    im = im.resize((int(w * 2.5), int(h * 2.5)), Image.LANCZOS); b = io.BytesIO(); im.save(b, "PNG", optimize=True)
    f.add('<image x="%.1f" y="%.1f" width="%.1f" height="%.1f" xlink:href="data:image/png;base64,%s"/>' % (cx - w / 2, top, w, h, base64.b64encode(b.getvalue()).decode()))
    return h


def target(f, cx, top, w, active=False):
    """The same green protein in both states: a chain of amino acids inside; active = red glow and a phosphate on it."""
    h = w * 325 / 508
    if active: f.circ(cx, top + h * 0.5, w * 0.68, fill="url(#glow)")
    img(f, "target", cx, top, w)
    pts = [(cx - w * 0.32 + w * 0.08 * k, top + h * (0.64 + 0.13 * math.sin(k * math.pi / 2))) for k in range(9)]
    f.path("M" + " L".join("%.1f %.1f" % p for p in pts), stroke=TGT, sw=w * 0.015)
    for x, y in pts: f.circ(x, y, w * 0.031, fill="#ffffff", stroke=TGT, sw=1.6)
    if active: pcirc(f, cx + w * 0.30, top + h * 0.08, 17)


def step(f, x, y, n, text):
    f.circ(x + 17, y - 8, 17, fill=INK); f.text(x + 17, y - 1, str(n), 20, True, "middle", "#ffffff")
    f.text(x + 46, y, text, 24, True, "start", INK, maxw=600)


def dots(f, d, col=GREY, sw=3):
    f.path(d, stroke=col, sw=sw, dash="2 8")


def head(f, x, y, ang, col):
    pts = {"r": ((0, 0), (-14, -8), (-14, 8)), "l": ((0, 0), (14, -8), (14, 8)), "d": ((0, 0), (-8, -14), (8, -14))}[ang]
    f.add('<polygon points="%s" fill="%s"/>' % (" ".join("%s,%s" % (x + a, y + b) for a, b in pts), col))


def build():
    f = Fig()
    f.defs.append('<radialGradient id="glow"><stop offset="0.45" stop-color="#ff5a4f" stop-opacity="0.55"/><stop offset="1" stop-color="#ff5a4f" stop-opacity="0"/></radialGradient>')
    f.add('<rect width="%d" height="%d" fill="#ffffff"/>' % (W, H))
    # ---- 1: a signal in the cell
    step(f, 24, 46, 1, "A signal in the cell")
    f.circ(220, 270, 178, fill="#EDF5FD", stroke="#9CC0E0", sw=4)
    f.circ(220, 372, 56, fill="#D8E9F7", stroke="#7FA9CE", sw=3)
    f.path("M188 372 q10 -24 22 0 t22 0 t22 0", stroke="#5F89B0", sw=3)
    f.rect(196, 82, 16, 42, fill="#E8A35B", stroke="#A86A24", sw=2, rx=8); f.rect(228, 82, 16, 42, fill="#E8A35B", stroke="#A86A24", sw=2, rx=8)
    f.circ(220, 76, 13, fill=RED)
    f.text(256, 80, "signal", 20, False, "start", RED, maxw=90)
    for i, (x, y) in enumerate(((220, 132), (170, 210), (232, 258))):
        img(f, "kinase_open", x, y, 46)
    for x1, y1, x2, y2 in ((216, 184, 188, 208), (198, 246, 214, 262), (230, 316, 224, 328)):
        dots(f, "M%s %s L%s %s" % (x1, y1, x2, y2), INK, 3.5)
    f.text(220, 476, "kinases pass it on to the nucleus", 20, False, "middle", GREY, maxw=400)
    # zoom from one kinase of the cell to scene 2
    f.circ(170, 238, 36, stroke=GREY, sw=2, dash="5 5")
    f.line(176, 202, 728, 84, "#BBBBBB", 1.5); f.line(196, 263, 728, 206, "#BBBBBB", 1.5)
    # ---- 2: phosphorylation
    step(f, 470, 46, 2, "A protein kinase switches its target on")
    img(f, "kinase_open", 790, 76, 120)
    f.text(866, 128, "protein kinase", 22, True, "start", KIN, maxw=200)
    atp(f, 1000, 182); f.text(1000, 232, "gives one phosphate", 20, False, "start", GREY, maxw=230)
    dots(f, "M1000 182 C 940 186, 910 220, 900 300", GREY); head(f, 900, 306, "d", GREY)
    target(f, 620, 272, 160); f.text(620, 404, "target protein", 22, True, "middle", TGT, maxw=220); f.text(620, 430, "inactive", 20, False, "middle", GREY, maxw=150)
    target(f, 1180, 272, 160, active=True); f.text(1180, 404, "target protein", 22, True, "middle", TGT, maxw=220); f.text(1180, 430, "active: signal on", 22, True, "middle", RED, maxw=230)
    dots(f, "M712 320 L1070 320", INK, 3.5); head(f, 1084, 320, "r", INK)
    f.text(790, 308, "phosphorylation", 20, False, "middle", INK, italic=True, maxw=200)
    f.text(1010, 350, "ADP remains", 20, False, "middle", GREY, maxw=120)
    dots(f, "M1090 428 C 1010 470, 800 470, 730 434", GREY); head(f, 718, 427, "l", GREY)
    img(f, "phosphatase", 776, 466, 50)
    f.text(812, 500, "a phosphatase takes the phosphate off", 20, False, "start", PPT, italic=True, maxw=440)
    # ---- 3: many kinases, one kind of ATP pocket
    step(f, 24, 560, 3, "Over 500 human kinases")
    for i, t in enumerate(TINTS):
        x, y = 100 + (i % 3) * 120, 590 + (i // 3) * 105
        img(f, "kinase_open", x, y, 74, t)
        f.circ(x + 11, y + 42, 15, stroke=ATPB, sw=3.5, dash="5 4")
    f.circ(48, 826, 9, fill=ATPB); f.text(64, 833, "a similar ATP pocket", 22, True, "start", ATPB, maxw=300)
    f.text(64, 862, "in all of them", 20, False, "start", GREY, maxw=300)
    # ---- 4: drugs
    step(f, 470, 560, 4, "A drug keeps the signal off")
    for x, icon, w, col, ring, t1, t2 in (
            (600, "kinase_drug_cleft", 138, ATPB, (21, 0.47, 30), "drug in the ATP pocket", "likely to hit many kinases"),
            (1070, "kinase_drug_distal", 150, ATPG, (-50, 0.88, 31), "drug in another pocket", "can be more selective")):
        h = img(f, icon, x, 584, w)
        f.circ(x + ring[0], 584 + h * ring[1], ring[2], stroke=col, sw=4, dash="8 6")
        dots(f, "M%s 664 L%s 664" % (x + 96, x + 150), INK, 3.5); head(f, x + 164, 664, "r", INK)
        target(f, x + 230, 636, 104)
        f.text(x + 230, 734, "stays inactive", 20, True, "middle", TGT, maxw=170)
        f.text(x - 70, 778, t1, 22, True, "start", col, maxw=320)
        f.text(x - 70, 806, t2, 20, False, "start", GREY, maxw=320)
    f.text(905, 866, "Which pocket away from ATP can hold a drug?", 24, True, "middle", ATPG, maxw=700)
    return f


def svg_text(f):
    return ('<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="180mm" height="%.2fmm" viewBox="0 0 %d %d" font-family="%s"><defs>%s</defs>' % (
        180 * H / W, W, H, F.FONT, "".join(f.defs))) + "".join(f.o) + "</svg>"


def check():
    f = build(); txt = svg_text(f); ET.fromstring(txt)
    assert not f.warn, f.warn
    assert min(f.sizes) >= F.MINFONT
    assert txt.count("<image") == 17, txt.count("<image")   # 3 relay + 1 + 2 targets + phosphatase + 6 family + 2 drug kinases + 2 targets
    return f, txt


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true"); ap.add_argument("--force", action="store_true")
    a = ap.parse_args(); f, txt = check()
    if a.selftest:
        print("selftest OK: valid SVG %dx%d (%.0f mm at 180 mm wide), %d text items, smallest font %d px" % (W, H, 180 * H / W, len(f.sizes), min(f.sizes))); return
    OUT.mkdir(exist_ok=True)
    stem = OUT / "f01_kinase_biology_v3"
    paths = [stem.with_suffix(e) for e in (".svg", ".pdf", ".png")] + [OUT / "f01_kinase_biology_v3_provenance.json"]
    if not a.force and any(p.exists() for p in paths): sys.exit("refusing to overwrite: " + ", ".join(p.name for p in paths if p.exists()))
    paths[0].write_text(txt, encoding="utf-8")
    import f03_aurka_structure3d as T
    T.render(paths[0], paths[2], paths[1], 180 * H / W * 10)
    prov = dict(figure="Protein kinase signalling and drug pockets, storyboard (schematic), candidate Figure 1", script=pathlib.Path(__file__).name, renderer="headless Microsoft Edge",
                inputs={"BioRender flat icon sheet (AI draft, 2026-12-13, session 62388ad4-1cf6-47c9-8e22-0b524049b64c)": dict(path=str(SHEET.relative_to(ROOT)), sha256=hashlib.sha256(SHEET.read_bytes()).hexdigest())},
                notes=["visual devices after AMBOSS youtube D4QXR8Exzjo; no artwork copied", "icons are schematic, family tints are recolourings of one icon", "statements 'over 500 human kinases', 'likely to hit many kinases', 'can be more selective' need a citation in the caption"])
    paths[3].write_text(json.dumps(prov, indent=1, ensure_ascii=False), encoding="utf-8"); print("written:", ", ".join(p.name for p in paths))


if __name__ == "__main__":
    main()
