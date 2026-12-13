"""Figure 1 candidate, version 4 (2026-12-13): version 3 with the step Loc found missing, the kinase itself moves the phosphate.
Scene 2 has three states of one event: (a) the kinase holds ATP in its cleft next to the target protein; (b) it moves the last phosphate of ATP
onto the target; (c) it lets go of ADP and the target, which is now switched on.  A phosphatase takes the phosphate off again.
Everything else is version 3.  ATP is drawn as A (adenosine) with three phosphates, ADP with two.
Output (new files): figures_out/f01_kinase_biology_v4.{svg,pdf,png} and _provenance.json.  Versions 1 to 3 are kept.
  python -X utf8 figures_code/f01_kinase_biology_v4.py [--selftest] [--force]
"""
import argparse, base64, hashlib, io, json, math, pathlib, sys
import xml.etree.ElementTree as ET
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import f02_framework as F  # noqa: E402
from f02_framework import Fig, arrow, CREAM, INK, GREY, OUT, ROOT  # noqa: E402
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


def nucleotide(f, x, y, n):
    """ATP (n = 3) or ADP (n = 2): adenosine A and its phosphates in a row."""
    f.circ(x, y, 17, fill=CREAM, stroke="#C9A227", sw=2.5); f.text(x, y + 7, "A", 20, True, "middle", INK)
    for i in range(n): pcirc(f, x + 29 + 25 * i, y, 13)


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
    f.line(176, 202, 462, 122, "#BBBBBB", 1.5); f.line(196, 263, 462, 272, "#BBBBBB", 1.5)
    # ---- 2: the kinase moves a phosphate from ATP to the target
    step(f, 470, 46, 2, "A kinase moves a phosphate from ATP")
    TOP, KW = 118, 130
    cy = TOP + 0.49 * KW * 598 / 498                                    # height of the cleft of the kinase icon
    A, B, C = 455, 770, 1085                                            # left edge of the three states
    for x in (A, B, C): img(f, "kinase_open", x + KW / 2, TOP, KW)
    f.text(A + 118, TOP - 2, "protein kinase", 22, True, "start", KIN, maxw=200)
    # (a) ATP in the cleft, target beside it
    target(f, A + 225, cy - 35, 110)
    nucleotide(f, A + 76, cy, 3); f.text(A + 112, cy - 30, "ATP", 22, True, "middle", INK, maxw=60)
    # (b) the last phosphate goes over to the target
    target(f, B + 225, cy - 35, 110)
    nucleotide(f, B + 76, cy, 2)
    pcirc(f, B + 201, cy - 34, 13)
    f.path("M%s %s C %s %s, %s %s, %s %s" % (B + 126, cy - 16, B + 134, cy - 60, B + 176, cy - 66, B + 192, cy - 50), stroke=RED, sw=3.5)
    f.add('<polygon points="%s,%s %s,%s %s,%s" fill="%s"/>' % (B + 197, cy - 44, B + 183, cy - 48, B + 193, cy - 60, RED))
    # (c) ADP leaves, the target leaves switched on
    target(f, C + 228, cy - 35, 110, active=True)
    nucleotide(f, C + 30, cy - 92, 2); f.text(C + 118, cy - 85, "ADP leaves", 20, False, "start", GREY, maxw=130)
    dots(f, "M%s %s Q %s %s %s %s" % (C + 70, cy - 4, C + 26, cy - 24, C + 42, cy - 64), GREY)
    f.add('<polygon points="%s,%s %s,%s %s,%s" fill="%s"/>' % (C + 50, cy - 72, C + 35, cy - 66, C + 46, cy - 56, GREY))
    for x1 in (B - 40, C - 40):
        dots(f, "M%s %s L%s %s" % (x1 + 8, cy, x1 + 22, cy), INK, 3.5); head(f, x1 + 36, cy, "r", INK)
    f.text(A + 225, cy + 66, "target protein", 20, True, "middle", TGT, maxw=160); f.text(A + 225, cy + 90, "inactive", 20, False, "middle", GREY, maxw=100)
    f.text(C + 228, cy + 66, "target protein", 20, True, "middle", TGT, maxw=160); f.text(C + 228, cy + 90, "active", 20, True, "middle", RED, maxw=100)
    for x, t in ((A, "a  holds ATP and target"), (B, "b  moves one phosphate"), (C, "c  lets both go")):
        f.text(x, 332, t, 22, True, "start", INK, maxw=300)
    f.text(B + 24, 358, "this is phosphorylation", 20, False, "start", GREY, italic=True, maxw=280)
    dots(f, "M%s 368 C %s 468, %s 468, %s 374" % (C + 228, C + 80, A + 370, A + 232), GREY); head(f, A + 225, 364, "l", GREY)
    img(f, "phosphatase", 700, 462, 50)
    f.text(736, 496, "later, a phosphatase takes the phosphate off", 20, False, "start", PPT, italic=True, maxw=470)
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
    assert txt.count("<image") == 20, txt.count("<image")   # 3 relay + 3 kinases + 3 targets + phosphatase + 6 family + 2 drug kinases + 2 targets
    return f, txt


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true"); ap.add_argument("--force", action="store_true")
    a = ap.parse_args(); f, txt = check()
    if a.selftest:
        print("selftest OK: valid SVG %dx%d (%.0f mm at 180 mm wide), %d text items, smallest font %d px" % (W, H, 180 * H / W, len(f.sizes), min(f.sizes))); return
    OUT.mkdir(exist_ok=True)
    stem = OUT / "f01_kinase_biology_v4"
    paths = [stem.with_suffix(e) for e in (".svg", ".pdf", ".png")] + [OUT / "f01_kinase_biology_v4_provenance.json"]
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
