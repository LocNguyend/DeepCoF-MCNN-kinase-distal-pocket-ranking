"""Figure 1 candidate, version 7 (2026-12-13): version 6 after Loc's next comments.
The phosphatase takes the phosphate in its mouth (as in the teaching video, about 85 s) instead of sitting on the target; the zoom lines from
the cell to panel 2 are back; panels 4 and 5 have fewer words; panel 5 reads as: an inhibitor blocks the kinase, it can bind in two places,
and the question whether a pocket outside the ATP cleft can be found.
Drawing helpers come from version 5.  Output: figures_out/f01_kinase_biology_v7.{svg,pdf,png} and _provenance.json.  Versions 1 to 6 are kept.
  python -X utf8 figures_code/f01_kinase_biology_v7.py [--selftest] [--force]
"""
import argparse, hashlib, json, pathlib, sys
import xml.etree.ElementTree as ET
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import f02_framework as F  # noqa: E402
from f02_framework import Fig, INK, GREY, OUT, ROOT  # noqa: E402
from f01_kinase_biology import ATPB, ATPG, RED, pcirc  # noqa: E402
from f01_kinase_biology_v5 import img, target, arrowhead, nucleotide, dots, head, SHEET, KIN, TGT, PPT, TINTS  # noqa: E402

W, H = 1400, 1752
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


def gripper(f, px, py, w=84):
    """Phosphatase placed so that the phosphate at (px, py) lies in its mouth (the cavity is at 0.30 of the width, half the height)."""
    img(f, "phosphatase", px + 0.20 * w, py - 0.505 * w * 459 / 428, w)
    pcirc(f, px, py, 13)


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
    thick(f, "M1340 246 C 1376 310, 1384 420, 1290 482", (1272, 492), (-2, 1.1))
    thick(f, "M520 566 C 450 540, 446 400, 492 314", (505, 292), (0.55, -1))
    # phosphatase half: right to left
    ry = 570
    f.text(500, 474, "a protein phosphatase takes it off (dephosphorylation)", 22, True, "start", PPT, maxw=700)
    # d: the mouth of the phosphatase closes around the phosphate of the target
    target(f, C + 110, ry - 29, 90)
    gripper(f, C + 137, ry - 24)
    # e: it pulls the phosphate off and holds it
    target(f, B + 90, ry - 29, 90)
    gripper(f, B + 184, ry - 14)
    dots(f, "M%s %s L%s %s" % (B + 122, ry - 30, B + 160, ry - 19), PPT, 3.5); arrowhead(f, B + 170, ry - 16, 1, 0.3, PPT)
    pcirc(f, B + 184, ry - 14, 13)
    # f: it lets the phosphate go
    target(f, A + 90, ry - 29, 90)
    img(f, "phosphatase", A + 208, ry - 45, 84)
    pcirc(f, A + 178, ry - 68, 13); f.text(A + 198, ry - 61, "free phosphate", 20, False, "start", GREY, maxw=150)
    step_arrow(f, C + 40, ry, C + 4); step_arrow(f, B + 24, ry, B - 12)
    for x, l, t in ((C, "d", "grips the phosphate"), (B, "e", "takes the phosphate"), (A, "f", "lets both go")):
        badge(f, x + 56, 666, l, t, PPT)


def outcomes(f):
    for y, label in ((850, "switches it on"), (938, "switches it off"), (1026, "starts a chain")):
        f.text(40, y + 8, label, 22, True, "start", INK, maxw=230)
    for y, before, after in ((850, dict(), dict(active=True, p=True)), (938, dict(active=True), dict(off=True, p=True))):
        for x, kw in ((340, before), (612, after)):
            target(f, x, y - 26, 80, **kw)
            on = kw.get("active", False)
            f.text(x + 56, y + 7, "active" if on else "inactive", 20, on, "start", RED if on else GREY, maxw=100)
        step_arrow(f, 496, y, 546)
    y = 1026
    for i, t in enumerate((TINTS[0], TINTS[3], TINTS[4])):
        x = 320 + 130 * i
        img(f, "kinase_open", x, y - 30, 50, t)
        if i: pcirc(f, x + 20, y - 26, 12)
        dots(f, "M%s %s L%s %s" % (x + 38, y, x + 70, y), RED, 3.5); head(f, x + 86, y, "r", RED)
    f.circ(728, y, 26, fill="#D8E9F7", stroke="#7FA9CE", sw=3); f.path("M712 %s q5 -11 11 0 t11 0 t11 0" % y, stroke="#5F89B0", sw=2.5)


def groups(f):
    f.line(1106, 832, 1106, 1008, "#D5D5DD", 2)
    for cx, title, tint, residues in ((966, "Ser/Thr kinases", None, ("S", "T")), (1246, "Tyr kinases", TINTS[5], ("Y",))):
        f.text(cx, 850, title, 22, True, "middle", PURPLE, maxw=260)
        h = img(f, "kinase_open", cx - 44, 876, 100, tint)
        f.circ(cx - 29, 876 + h * 0.47, 18, stroke=ATPB, sw=3.5, dash="5 4")
        for r, y in zip(residues, (912, 960) if len(residues) == 2 else (936,)):
            f.circ(cx + 40, y, 19, fill="#CFE5D5", stroke=TGT, sw=2.5); f.text(cx + 40, y + 7, r, 20, True, "middle", INK)
            pcirc(f, cx + 72, y - 6, 13)
    f.circ(948, 1041, 9, fill=ATPB); f.text(966, 1048, "similar ATP pocket", 22, True, "start", ATPB, maxw=300)


def inhibitors(f):
    # 1: an inhibitor blocks the kinase
    img(f, "drug", 180, 1208, 56)
    f.text(268, 1243, "+", 36, True, "middle", INK)
    img(f, "kinase_open", 360, 1170, 100)
    step_arrow(f, 434, 1232, 510)
    h = img(f, "kinase_drug_cleft", 590, 1170, 100)
    f.circ(605, 1170 + h * 0.47, 23, stroke=DARK, sw=3.5, dash="6 4")
    f.path("M668 1232 L876 1232", stroke=RED, sw=4, dash="2 9")
    pcirc(f, 772, 1194, 16); mark(f, 772, 1232, False)
    target(f, 960, 1198, 110)
    f.text(1060, 1240, "signal stops", 24, True, "start", RED, maxw=240)
    for x, t in ((180, "inhibitor"), (360, "kinase"), (590, "blocked"), (960, "no phosphate")):
        f.text(x, 1316, t, 20, False, "middle", GREY, maxw=180)
    # 2: two places it can bind
    f.text(700, 1352, "two places to bind", 22, True, "middle", DARK, maxw=300)
    for x1, x2 in ((590, 420), (810, 980)):
        f.path("M%s 1345 Q %s 1345 %s 1372" % (x1, x2, x2), stroke=DARK, sw=3.5); arrowhead(f, x2, 1384, 0, 1, DARK)
    f.line(700, 1398, 700, 1558, "#D5D5DD", 2)
    f.text(350, 1412, "ATP pocket", 22, True, "middle", ATPB, maxw=300)
    f.text(1050, 1412, "another pocket", 22, True, "middle", ATPG, maxw=300)
    for i, t in enumerate((TINTS[0], TINTS[3], TINTS[4])):
        x = 150 + 180 * i
        h = img(f, "kinase_open", x, 1428, 76, t)
        img(f, "drug", x + 13, 1428 + h * 0.47 - 13, 32)
        mark(f, x + 64, 1480, True)
    h = img(f, "kinase_drug_distal", 850, 1428, 82); f.circ(850 - 27, 1428 + h * 0.88, 18, stroke=ATPG, sw=3.5, dash="6 4")
    mark(f, 914, 1480, True)
    for i, t in enumerate((TINTS[3], TINTS[4])):
        x = 1030 + 180 * i
        img(f, "kinase_open", x, 1428, 76, t); img(f, "drug", x - 48, 1490, 32); mark(f, x + 64, 1480, False)
    f.text(350, 1554, "same shape: hits many kinases", 20, False, "middle", INK, maxw=520)
    f.text(1050, 1554, "different shapes: can be selective", 20, False, "middle", INK, maxw=520)
    # 3: the question of the study
    f.rect(110, 1584, 1180, 128, fill="#E8F6F0", stroke=ATPG, sw=3, rx=18)
    h = img(f, "kinase_open", 230, 1594, 90)
    f.circ(244, 1594 + h * 0.47, 17, stroke=ATPB, sw=3.5, dash="5 4")
    for x, y in ((206, 1618), (204, 1682)):
        f.circ(x, y, 17, fill="#ffffff", stroke=ATPG, sw=3.5, dash="5 4"); f.text(x, y + 7, "?", 22, True, "middle", ATPG)
    f.text(340, 1658, "Can we find a drug pocket outside the ATP cleft?", 32, True, "start", ATPG, maxw=930)


def build():
    f = Fig()
    f.defs.append('<radialGradient id="glow"><stop offset="0.45" stop-color="#ff5a4f" stop-opacity="0.55"/><stop offset="1" stop-color="#ff5a4f" stop-opacity="0"/></radialGradient>')
    f.add('<rect width="%d" height="%d" fill="#ffffff"/>' % (W, H))
    panel(f, 16, 16, 408, 720, 1, "A signal in the cell", BLUE)
    panel(f, 436, 16, 948, 720, 2, "A kinase and a phosphatase work as a cycle", GREEN)
    panel(f, 16, 752, 796, 328, 3, "What the phosphate does to the target", ORANGE)
    panel(f, 828, 752, 556, 328, 4, "500+ kinases, two main groups", PURPLE)
    panel(f, 16, 1096, 1368, 640, 5, "An inhibitor blocks the kinase", DARK)
    f.add('<g transform="translate(0,130)">'); cell(f); f.add('</g>')
    cycle(f); outcomes(f); groups(f); inhibitors(f)
    f.line(178, 333, 482, 152, "#AAAAAA", 2); f.line(198, 398, 482, 262, "#AAAAAA", 2)
    return f


def svg_text(f):
    return ('<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="180mm" height="%.2fmm" viewBox="0 0 %d %d" font-family="%s"><defs>%s</defs>' % (
        180 * H / W, W, H, F.FONT, "".join(f.defs))) + "".join(f.o) + "</svg>"


def check():
    f = build(); txt = svg_text(f); ET.fromstring(txt)
    assert not f.warn, f.warn
    assert min(f.sizes) >= F.MINFONT and 180 * H / W <= 226          # readable at 180 mm and fits one journal page
    assert txt.count("<image") == 40, txt.count("<image")   # cell 3, cycle 12, outcomes 7, groups 2, inhibitors 4 + 6 + 5 + 1
    return f, txt


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true"); ap.add_argument("--force", action="store_true")
    a = ap.parse_args(); f, txt = check()
    if a.selftest:
        print("selftest OK: valid SVG %dx%d (%.0f mm at 180 mm wide), %d text items, smallest font %d px" % (W, H, 180 * H / W, len(f.sizes), min(f.sizes))); return
    OUT.mkdir(exist_ok=True)
    stem = OUT / "f01_kinase_biology_v7"
    paths = [stem.with_suffix(e) for e in (".svg", ".pdf", ".png")] + [OUT / "f01_kinase_biology_v7_provenance.json"]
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
