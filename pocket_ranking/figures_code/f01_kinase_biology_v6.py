"""Figure 1 candidate, version 6 (2026-12-13): framed panels, after Loc's three comments on version 5.
(2) the cycle sits in one panel with a kinase half and a phosphatase half joined by two thick arrows; step letters are badges apart from the text.
(4) the two main groups of protein kinases (Ser/Thr and Tyr).
(5) how an inhibitor stops the phosphate transfer, and why the 3D shape of another pocket can give selectivity.
Drawing helpers come from version 5.  Output: figures_out/f01_kinase_biology_v6.{svg,pdf,png} and _provenance.json.  Versions 1 to 5 are kept.
  python -X utf8 figures_code/f01_kinase_biology_v6.py [--selftest] [--force]
"""
import argparse, hashlib, json, pathlib, sys
import xml.etree.ElementTree as ET
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import f02_framework as F  # noqa: E402
from f02_framework import Fig, INK, GREY, OUT, ROOT  # noqa: E402
from f01_kinase_biology import ATPB, ATPG, RED, pcirc  # noqa: E402
from f01_kinase_biology_v5 import img, target, arrowhead, nucleotide, dots, head, SHEET, KIN, TGT, PPT, TINTS  # noqa: E402

W, H = 1400, 1690
BLUE, GREEN, ORANGE, PURPLE, DARK = "#0072B2", "#007A5A", "#B35C00", "#9E4A7E", "#44445A"   # panel header hues, as in Figure 2
TRACK = "#6E6E80"


def panel(f, x, y, w, h, n, title, col):
    """Framed panel with a filled header band that carries the number and the title."""
    f.rect(x, y, w, h, fill="#ffffff", stroke=col, sw=2.5, rx=16)
    f.add('<path d="M%s %s v-40 q0 -16 16 -16 h%s q16 0 16 16 v40 z" fill="%s"/>' % (x, y + 56, w - 32, col))
    f.circ(x + 34, y + 28, 17, fill="#ffffff"); f.text(x + 34, y + 35, str(n), 20, True, "middle", col)
    f.text(x + 64, y + 37, title, 24, True, "start", "#ffffff", maxw=w - 80)


def badge(f, x, y, letter, text, col, maxw=260):
    f.circ(x, y - 7, 16, fill=col); f.text(x, y, letter, 20, True, "middle", "#ffffff")
    f.text(x + 28, y, text, 22, True, "start", INK, maxw=maxw)


def mark(f, x, y, ok):
    """A drawn tick (fits) or cross (does not fit)."""
    d = "M%s %s l8 9 l16 -18" % (x - 12, y) if ok else "M%s %s l18 18 m0 -18 l-18 18" % (x - 9, y - 9)
    f.path(d, stroke=ATPG if ok else RED, sw=5)


def thick(f, d, tip, direction):
    f.path(d, stroke=TRACK, sw=8); arrowhead(f, tip[0], tip[1], direction[0], direction[1], TRACK, 26)


def step_arrow(f, x1, y, x2):
    """Short dotted arrow from x1 to x2."""
    s = 1 if x2 > x1 else -1
    dots(f, "M%s %s L%s %s" % (x1, y, x2 - 16 * s, y), INK, 4); head(f, x2, y, "r" if s > 0 else "l", INK)


def cell(f):
    f.circ(218, 270, 178, fill="#EDF5FD", stroke="#9CC0E0", sw=4)
    f.circ(218, 372, 56, fill="#D8E9F7", stroke="#7FA9CE", sw=3)
    f.path("M186 372 q10 -24 22 0 t22 0 t22 0", stroke="#5F89B0", sw=3)
    for x in (194, 226): f.rect(x, 82, 16, 42, fill="#E8A35B", stroke="#A86A24", sw=2, rx=8)
    f.circ(218, 76, 13, fill=RED); f.text(254, 80, "signal", 20, False, "start", RED, maxw=90)
    for x, y in ((218, 132), (168, 210), (230, 258)): img(f, "kinase_open", x, y, 46)
    for x1, y1, x2, y2 in ((214, 184, 186, 208), (196, 246, 212, 262), (228, 316, 222, 328)):
        dots(f, "M%s %s L%s %s" % (x1, y1, x2, y2), INK, 3.5)
    f.circ(168, 238, 36, stroke=GREY, sw=2.5, dash="5 5")
    f.text(218, 484, "kinases pass the signal", 20, False, "middle", GREY, maxw=360)
    f.text(218, 510, "on to the nucleus", 20, False, "middle", GREY, maxw=360)
    f.text(218, 562, "one step of this is panel 2", 20, True, "middle", INK, maxw=360)


def cycle(f):
    f.rect(448, 86, 924, 298, fill="#FCF3EC", stroke="none", sw=0, rx=14)
    f.rect(448, 440, 924, 282, fill="#EEF4FB", stroke="none", sw=0, rx=14)
    A, B, C = 480, 765, 1055
    # kinase half: left to right
    f.text(470, 118, "the kinase adds the phosphate (phosphorylation)", 22, True, "start", KIN, maxw=580)
    cy = 220
    for x in (A, B, C): img(f, "kinase_open", x + 59, 150, 118)
    nucleotide(f, A + 68, cy, 3); f.text(A + 104, cy - 30, "ATP", 22, True, "middle", INK, maxw=60)
    target(f, A + 208, cy - 29, 90)
    nucleotide(f, B + 68, cy, 2)
    target(f, B + 208, cy - 29, 90); pcirc(f, B + 188, cy - 32, 13)
    f.path("M%s %s C %s %s, %s %s, %s %s" % (B + 122, cy - 16, B + 130, cy - 62, B + 166, cy - 68, B + 178, cy - 50), stroke=RED, sw=3.5)
    arrowhead(f, B + 183, cy - 43, 1, 1.6, RED)
    target(f, C + 208, cy - 29, 90, p=True)
    nucleotide(f, C + 26, cy - 80, 2); f.text(C + 110, cy - 73, "ADP leaves", 20, False, "start", GREY, maxw=130)
    dots(f, "M%s %s Q %s %s %s %s" % (C + 66, cy - 6, C + 28, cy - 24, C + 38, cy - 50), GREY)
    arrowhead(f, C + 44, cy - 62, 0.6, -1, GREY)
    step_arrow(f, B - 28, cy, B - 1); step_arrow(f, C - 36, cy, C - 5)
    for x, state, col, bold in ((A, "no phosphate", GREY, False), (C, "phosphorylated", INK, True)):
        f.text(x + 208, cy + 60, "target protein", 20, True, "middle", TGT, maxw=160)
        f.text(x + 208, cy + 84, state, 20, bold, "middle", col, maxw=170)
    for x, l, t in ((A, "a", "holds ATP and target"), (B, "b", "moves one phosphate"), (C, "c", "lets both go")):
        badge(f, x + 26, 360, l, t, KIN)
    # the two joints that close the loop
    f.text(910, 420, "one cycle: the phosphate goes on, then comes off", 22, True, "middle", TRACK, maxw=600)
    thick(f, "M1340 246 C 1374 300, 1382 450, 1318 512", (1302, 527), (-1, 0.9))
    thick(f, "M536 566 C 448 548, 440 330, 468 278", (480, 260), (0.6, -1))
    # phosphatase half: right to left
    ry = 570
    f.text(500, 474, "a protein phosphatase takes it off (dephosphorylation)", 22, True, "start", PPT, maxw=700)
    for x in (A, B, C): img(f, "phosphatase", x + (216 if x == A else 188), ry - 40, 74)
    target(f, C + 110, ry - 29, 90, p=True)
    target(f, B + 110, ry - 29, 90); pcirc(f, B + 180, ry - 52, 13)
    f.path("M%s %s Q %s %s %s %s" % (B + 132, ry - 38, B + 146, ry - 70, B + 164, ry - 60), stroke=PPT, sw=3.5)
    arrowhead(f, B + 170, ry - 54, 1, 1, PPT)
    target(f, A + 110, ry - 29, 90)
    pcirc(f, A + 196, ry - 62, 13); f.text(A + 216, ry - 55, "free phosphate", 20, False, "start", GREY, maxw=150)
    step_arrow(f, C + 20, ry, C - 16); step_arrow(f, B + 12, ry, B - 24)
    for x, l, t in ((C, "d", "grips the target"), (B, "e", "takes the phosphate"), (A, "f", "lets both go")):
        badge(f, x + 56, 666, l, t, PPT)


def outcomes(f):
    for y, label in ((856, "switches it on"), (948, "switches it off"), (1038, "starts a chain")):
        f.text(40, y + 8, label, 22, True, "start", INK, maxw=230)
    for y, before, after in ((856, dict(), dict(active=True, p=True)), (948, dict(active=True), dict(off=True, p=True))):
        for x, kw in ((340, before), (612, after)):
            target(f, x, y - 26, 80, **kw)
            on = kw.get("active", False)
            f.text(x + 56, y + 7, "active" if on else "inactive", 20, on, "start", RED if on else GREY, maxw=100)
        step_arrow(f, 496, y, 546)
    y = 1038
    for i, t in enumerate((TINTS[0], TINTS[3], TINTS[4])):
        x = 320 + 130 * i
        img(f, "kinase_open", x, y - 30, 50, t)
        if i: pcirc(f, x + 20, y - 26, 12)
        dots(f, "M%s %s L%s %s" % (x + 38, y, x + 70, y), RED, 3.5); head(f, x + 86, y, "r", RED)
    f.circ(728, y, 26, fill="#D8E9F7", stroke="#7FA9CE", sw=3); f.path("M712 %s q5 -11 11 0 t11 0 t11 0" % y, stroke="#5F89B0", sw=2.5)
    f.text(300, y + 52, "each kinase phosphorylates the next", 20, False, "start", GREY, maxw=420)


def groups(f):
    f.text(1106, 840, "over 500 human kinases", 22, False, "middle", GREY, maxw=400)
    f.line(1106, 858, 1106, 1040, "#D5D5DD", 2)
    for cx, title, tint, residues, t1, t2 in (
            (966, "Ser/Thr kinases", None, ("S", "T"), "on serine or threonine", "most of them: Aurora A"),
            (1246, "Tyrosine kinases", TINTS[5], ("Y",), "on tyrosine", "about 90 of them: EGFR")):
        f.text(cx, 882, title, 22, True, "middle", PURPLE, maxw=260)
        img(f, "kinase_open", cx - 44, 896, 82, tint)
        f.circ(cx - 32, 896 + 46, 15, stroke=ATPB, sw=3.5, dash="5 4")
        ys = (922, 966) if len(residues) == 2 else (944,)
        for r, y in zip(residues, ys):
            f.circ(cx + 40, y, 19, fill="#CFE5D5", stroke=TGT, sw=2.5); f.text(cx + 40, y + 7, r, 20, True, "middle", INK)
            pcirc(f, cx + 72, y - 6, 13)
        f.text(cx, 1022, t1, 20, False, "middle", INK, maxw=270)
        f.text(cx, 1048, t2, 20, False, "middle", GREY, maxw=270)
    f.circ(890, 1083, 9, fill=ATPB); f.text(908, 1090, "all hold ATP in a similar pocket", 22, True, "start", ATPB, maxw=440)


def inhibitors(f):
    f.line(700, 1204, 700, 1620, "#D5D5DD", 2)
    for hx, col, icon, title, how in (
            (16, ATPB, "kinase_drug_cleft", "inhibitor in the ATP pocket", "it takes the place of ATP"),
            (700, ATPG, "kinase_drug_distal", "inhibitor in another (allosteric) pocket", "it changes the 3D shape of the kinase")):
        f.text(hx + 30, 1218, title, 22, True, "start", col, maxw=630)
        h = img(f, icon, hx + 120, 1232, 130)
        dx, dy, r = (20, 0.47, 30) if icon == "kinase_drug_cleft" else (-43, 0.88, 28)
        f.circ(hx + 120 + dx, 1232 + h * dy, r, stroke=col, sw=4, dash="8 6")
        nucleotide(f, hx + 218, 1262, 3); mark(f, hx + 196, 1296, False)
        f.text(hx + 240, 1304, "ATP cannot be used", 20, True, "start", RED, maxw=230)
        step_arrow(f, hx + 236, 1340, hx + 470)
        f.text(hx + 353, 1370, "no phosphate moved", 20, False, "middle", GREY, maxw=240)
        target(f, hx + 556, 1308, 100)
        f.text(hx + 556, 1396, "stays unchanged", 20, True, "middle", TGT, maxw=200)
        f.text(hx + 30, 1416, how, 20, False, "start", INK, maxw=430)
    # selectivity: the same drug tried on three kinases
    f.text(46, 1456, "one drug fits many kinases", 22, True, "start", INK, maxw=600)
    f.text(730, 1456, "one drug can fit only one kinase", 22, True, "start", INK, maxw=600)
    for i, t in enumerate((TINTS[0], TINTS[3], TINTS[4])):
        x = 150 + 180 * i
        h = img(f, "kinase_open", x, 1470, 72, t)
        img(f, "drug", x + 12, 1470 + h * 0.47 - 12, 30)
        mark(f, x + 62, 1520, True)
    x = 834
    h = img(f, "kinase_drug_distal", x, 1470, 78); f.circ(x - 26, 1470 + h * 0.88, 17, stroke=ATPG, sw=3.5, dash="6 4")
    mark(f, x + 62, 1520, True)
    for i, t in enumerate((TINTS[3], TINTS[4])):
        x = 1014 + 180 * i
        img(f, "kinase_open", x, 1470, 72, t); img(f, "drug", x - 46, 1528, 30); mark(f, x + 62, 1520, False)
    f.text(46, 1594, "their ATP pockets have very similar 3D shapes", 20, False, "start", GREY, maxw=620)
    f.text(730, 1594, "the 3D shape of this pocket differs more between kinases,", 20, False, "start", GREY, maxw=640)
    f.text(730, 1618, "so the inhibitor can be more selective", 20, False, "start", GREY, maxw=640)
    f.text(700, 1652, "Which pocket away from ATP can hold a drug?", 24, True, "middle", ATPG, maxw=800)


def build():
    f = Fig()
    f.defs.append('<radialGradient id="glow"><stop offset="0.45" stop-color="#ff5a4f" stop-opacity="0.55"/><stop offset="1" stop-color="#ff5a4f" stop-opacity="0"/></radialGradient>')
    f.add('<rect width="%d" height="%d" fill="#ffffff"/>' % (W, H))
    panel(f, 16, 16, 408, 720, 1, "A signal in the cell", BLUE)
    panel(f, 436, 16, 948, 720, 2, "A kinase and a phosphatase work as a cycle", GREEN)
    panel(f, 16, 752, 796, 360, 3, "What the phosphate does to the target", ORANGE)
    panel(f, 828, 752, 556, 360, 4, "Two main groups of kinases", PURPLE)
    panel(f, 16, 1128, 1368, 546, 5, "An inhibitor stops the kinase from moving the phosphate", DARK)
    f.add('<g transform="translate(0,130)">'); cell(f); f.add('</g>')
    cycle(f); outcomes(f); groups(f); inhibitors(f)
    return f


def svg_text(f):
    return ('<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="180mm" height="%.2fmm" viewBox="0 0 %d %d" font-family="%s"><defs>%s</defs>' % (
        180 * H / W, W, H, F.FONT, "".join(f.defs))) + "".join(f.o) + "</svg>"


def check():
    f = build(); txt = svg_text(f); ET.fromstring(txt)
    assert not f.warn, f.warn
    assert min(f.sizes) >= F.MINFONT and 180 * H / W <= 225          # readable at 180 mm and fits one journal page
    assert txt.count("<image") == 39, txt.count("<image")   # cell 3, cycle 12, outcomes 7, groups 2, inhibitors 4 + 6 + 5
    return f, txt


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true"); ap.add_argument("--force", action="store_true")
    a = ap.parse_args(); f, txt = check()
    if a.selftest:
        print("selftest OK: valid SVG %dx%d (%.0f mm at 180 mm wide), %d text items, smallest font %d px" % (W, H, 180 * H / W, len(f.sizes), min(f.sizes))); return
    OUT.mkdir(exist_ok=True)
    stem = OUT / "f01_kinase_biology_v6"
    paths = [stem.with_suffix(e) for e in (".svg", ".pdf", ".png")] + [OUT / "f01_kinase_biology_v6_provenance.json"]
    if not a.force and any(p.exists() for p in paths): sys.exit("refusing to overwrite: " + ", ".join(p.name for p in paths if p.exists()))
    paths[0].write_text(txt, encoding="utf-8")
    import f03_aurka_structure3d as T
    T.render(paths[0], paths[2], paths[1], 180 * H / W * 10)
    prov = dict(figure="Protein kinase signalling, kinase groups and inhibitors, framed panels (schematic), candidate Figure 1", script=pathlib.Path(__file__).name,
                renderer="headless Microsoft Edge",
                inputs={"BioRender flat icon sheet (AI draft, 2026-12-13, session 62388ad4-1cf6-47c9-8e22-0b524049b64c)": dict(path=str(SHEET.relative_to(ROOT)), sha256=hashlib.sha256(SHEET.read_bytes()).hexdigest())},
                notes=["icons are schematic, colour tints are recolourings of one icon",
                       "to cite in the caption: over 500 human kinases and about 90 tyrosine kinases; phosphorylation activates or inactivates; ATP-site inhibitors hit many kinases and allosteric ones can be more selective"])
    paths[3].write_text(json.dumps(prov, indent=1, ensure_ascii=False), encoding="utf-8"); print("written:", ", ".join(p.name for p in paths))


if __name__ == "__main__":
    main()
