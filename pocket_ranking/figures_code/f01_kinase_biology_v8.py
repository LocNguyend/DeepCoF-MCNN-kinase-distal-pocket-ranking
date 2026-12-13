"""Figure 1 candidate, version 8 (2026-12-13): the content of version 7 in the journal style Loc showed (HLA class I pathway figure):
bold "a." headings on white, no header bands, soft compartment tints with a double-line membrane, circled step numbers, thin solid black arrows,
a lightly shadowed card for the zoomed view, coloured-border boxes for parallel cases, one box for the final question.  Panel 4 (kinase groups)
is dropped and its "similar ATP pocket" note moves into the inhibitor panel.
Output: figures_out/f01_kinase_biology_v8.{svg,pdf,png} and _provenance.json.  Versions 1 to 7 are kept.
  python -X utf8 figures_code/f01_kinase_biology_v8.py [--selftest] [--force]
"""
import argparse, hashlib, json, pathlib, sys
import xml.etree.ElementTree as ET
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import f02_framework as F  # noqa: E402
from f02_framework import Fig, INK, GREY, OUT, ROOT  # noqa: E402
from f01_kinase_biology import RED, pcirc  # noqa: E402
from f01_kinase_biology_v5 import img, target, arrowhead, nucleotide, SHEET, TINTS  # noqa: E402
from f01_kinase_biology_v7 import gripper, mark  # noqa: E402

W, H = 1400, 1740
BLACK = "#111111"
MEM = "#A8707C"                                            # membrane lines
TEAL, GREYB, REDB, BLUEB, GREENB = "#1F7A6D", "#9A9AA5", "#C0463C", "#2F6DA8", "#2E8B57"


def title(f, x, y, letter, text, maxw):
    f.text(x, y, "%s. %s" % (letter, text), 28, True, "start", BLACK, maxw=maxw)


def flow(f, d, tip, direction, sw=2.5):
    """Thin solid connector ending in a small filled head."""
    f.path(d, stroke=BLACK, sw=sw); arrowhead(f, tip[0], tip[1], direction[0], direction[1], BLACK, 13)


def line_arrow(f, x1, y1, x2, y2):
    dx, dy = x2 - x1, y2 - y1; n = (dx * dx + dy * dy) ** 0.5
    flow(f, "M%s %s L%.1f %.1f" % (x1, y1, x2 - 10 * dx / n, y2 - 10 * dy / n), (x2, y2), (dx, dy))


def num(f, x, y, n, text, maxw=250, bold=True):
    """Circled step number and its label, centred on the baseline y."""
    f.circ(x, y - 7, 16, fill="#ffffff", stroke=BLACK, sw=2); f.text(x, y, str(n), 20, True, "middle", BLACK)
    f.text(x + 26, y, text, 22, bold, "start", BLACK, maxw=maxw)


def box(f, x, y, w, h, col, sw=4):
    f.rect(x, y, w, h, fill="#ffffff", stroke=col, sw=sw, rx=18)


def nucleus(f, x, y, r):
    f.circ(x, y, r, fill="#D8E6F5", stroke="#6C93BF", sw=3)
    k = r / 56
    f.path("M%s %s q%s %s %s 0 t%s 0 t%s 0" % (x - 33 * k, y, 11 * k, -24 * k, 22 * k, 22 * k, 22 * k), stroke="#4F7AA6", sw=3)


def panel_a(f):
    title(f, 20, 44, "a", "Signalling in the cell", 440)
    f.rect(20, 70, 430, 100, fill="url(#outside)")
    f.rect(20, 170, 430, 560, fill="url(#inside)")
    for y in (162, 180): f.line(20, y, 450, y, MEM, 5)
    for x in (206, 236): f.rect(x, 130, 18, 78, fill="#4C8FBF", stroke="#2C628C", sw=2, rx=8)
    f.circ(230, 118, 15, fill=RED)
    num(f, 276, 124, 1, "signal", 100)
    f.text(34, 222, "cytosol", 20, False, "start", BLACK, maxw=90)
    for x, y in ((190, 242), (165, 372), (185, 498)): img(f, "kinase_open", x, y, 64)
    line_arrow(f, 222, 212, 204, 240); line_arrow(f, 182, 330, 172, 366); line_arrow(f, 170, 460, 182, 494); line_arrow(f, 188, 578, 196, 612)
    num(f, 288, 390, 2, "kinases", 130); f.text(314, 418, "pass it on", 22, True, "start", BLACK, maxw=130)
    f.circ(165, 410, 50, stroke=BLACK, sw=2, dash="6 5")
    nucleus(f, 200, 658, 44)
    num(f, 288, 660, 3, "nucleus", 130); f.text(314, 688, "responds", 22, True, "start", BLACK, maxw=130)


def panel_b(f):
    title(f, 500, 44, "b", "The phosphorylation cycle", 700)
    f.rect(506, 76, 880, 660, fill="#000000", stroke="none", sw=0, rx=14); f.o[-1] = f.o[-1].replace('fill="#000000"', 'fill="#000000" fill-opacity="0.07"')
    f.rect(500, 70, 880, 660, fill="#ffffff", stroke="#D3D3DA", sw=2, rx=14)
    f.line(202, 368, 500, 82, "#8A8A94", 2); f.line(202, 452, 500, 718, "#8A8A94", 2)                  # zoom from the circled kinase of a
    A, B, C = 540, 815, 1090
    f.text(540, 118, "a protein kinase adds the phosphate", 22, True, "start", BLACK, maxw=600)
    cy = 216
    for x in (A, B, C): img(f, "kinase_open", x + 56, 150, 112)
    nucleotide(f, A + 64, cy, 3); f.text(A + 100, cy - 30, "ATP", 22, True, "middle", BLACK, maxw=60)
    target(f, A + 200, cy - 27, 86)
    nucleotide(f, B + 64, cy, 2)
    target(f, B + 200, cy - 27, 86); pcirc(f, B + 182, cy - 30, 13)
    f.path("M%s %s C %s %s, %s %s, %s %s" % (B + 118, cy - 16, B + 126, cy - 60, B + 160, cy - 66, B + 172, cy - 48), stroke=RED, sw=3.5)
    arrowhead(f, B + 177, cy - 41, 1, 1.6, RED)
    target(f, C + 200, cy - 27, 86, p=True)
    nucleotide(f, C + 24, cy - 80, 2); f.text(C + 108, cy - 73, "ADP leaves", 20, False, "start", BLACK, maxw=130)
    flow(f, "M%s %s Q %s %s %s %s" % (C + 62, cy - 6, C + 28, cy - 22, C + 36, cy - 52), (C + 42, cy - 62), (0.6, -1), 2)
    for x in (A, B, C): f.text(x + 200, cy + 60, "target protein", 20, False, "middle", BLACK, maxw=160)
    line_arrow(f, B - 28, cy, B + 2, cy); line_arrow(f, C - 34, cy, C - 4, cy)
    for x, n, t in ((590, 1, "holds ATP and target"), (868, 2, "moves one phosphate"), (1158, 3, "lets both go")):
        num(f, x, 350, n, t, 252)
    flow(f, "M1338 214 C 1372 280, 1374 430, 1300 500", (1286, 512), (-1.2, 1))
    flow(f, "M575 580 C 514 560, 512 390, 556 308", (566, 292), (0.6, -1))
    f.text(940, 424, "one cycle", 24, True, "middle", GREY, maxw=200)
    ry = 576
    f.text(620, 488, "a protein phosphatase removes it", 22, True, "start", BLACK, maxw=600)
    target(f, C + 100, ry - 29, 90); gripper(f, C + 127, ry - 24)
    target(f, B + 90, ry - 29, 90); gripper(f, B + 184, ry - 14)
    flow(f, "M%s %s L%s %s" % (B + 120, ry - 31, B + 158, ry - 20), (B + 168, ry - 17), (1, 0.3), 2)
    pcirc(f, B + 184, ry - 14, 13)
    target(f, A + 90, ry - 29, 90); img(f, "phosphatase", A + 208, ry - 45, 84)
    pcirc(f, A + 178, ry - 68, 13); f.text(A + 198, ry - 61, "free phosphate", 20, False, "start", BLACK, maxw=150)
    line_arrow(f, C + 34, ry, C + 2, ry); line_arrow(f, B + 24, ry, B - 10, ry)
    for x, n, t in ((C, 4, "grips the phosphate"), (B, 5, "pulls it off"), (A, 6, "lets both go")):
        num(f, x + 30, 682, n, t, 252)


def panel_c(f):
    title(f, 20, 790, "c", "What the phosphate changes", 700)
    for x0, col, head_, before, after, words in (
            (20, REDB, "switches the target on", dict(), dict(active=True, p=True), ("inactive", "active")),
            (480, GREYB, "switches the target off", dict(active=True), dict(off=True, p=True), ("active", "inactive"))):
        box(f, x0, 812, 440, 232, col)
        f.text(x0 + 220, 850, head_, 22, True, "middle", BLACK, maxw=400)
        for dx, kw, word in ((110, before, words[0]), (330, after, words[1])):
            target(f, x0 + dx, 900, 100, **kw)
            f.text(x0 + dx, 1016, word, 22, kw.get("active", False), "middle", BLACK, maxw=150)
        line_arrow(f, x0 + 180, 932, x0 + 260, 932)
    box(f, 940, 812, 440, 232, TEAL)
    f.text(1160, 850, "starts a chain", 22, True, "middle", BLACK, maxw=400)
    for i, t in enumerate((TINTS[0], TINTS[3], TINTS[4])):
        x = 990 + 112 * i
        img(f, "kinase_open", x, 896, 60, t)
        if i: pcirc(f, x + 23, 900, 12)
        line_arrow(f, x + 36, 932, x + 76, 932)
    nucleus(f, 1340, 932, 24)
    f.text(1160, 1016, "kinase after kinase", 22, False, "middle", BLACK, maxw=300)


def panel_d(f, question=True):
    title(f, 20, 1092, "d", "An inhibitor blocks the kinase", 700)
    img(f, "drug", 170, 1150, 56)
    f.text(258, 1186, "+", 36, True, "middle", BLACK)
    img(f, "kinase_open", 350, 1112, 100)
    line_arrow(f, 424, 1174, 508, 1174)
    h = img(f, "kinase_drug_cleft", 590, 1112, 100)
    f.circ(605, 1112 + h * 0.47, 23, stroke=BLACK, sw=2, dash="6 5")
    line_arrow(f, 672, 1174, 880, 1174)
    pcirc(f, 776, 1140, 16); mark(f, 776, 1174, False)
    target(f, 960, 1142, 110)
    f.text(1056, 1182, "signal stops", 24, True, "start", BLACK, maxw=240)
    for x, t in ((170, "inhibitor"), (350, "kinase"), (590, "blocked"), (960, "no phosphate")):
        f.text(x, 1256, t, 20, False, "middle", BLACK, maxw=180)
    f.text(700, 1298, "two places to bind", 22, True, "middle", BLACK, maxw=300)
    flow(f, "M560 1290 L372 1290 Q355 1290 355 1307 L355 1324", (355, 1336), (0, 1))
    flow(f, "M840 1290 L1028 1290 Q1045 1290 1045 1307 L1045 1324", (1045, 1336), (0, 1))
    box(f, 20, 1340, 670, 224, BLUEB); box(f, 710, 1340, 670, 224, GREENB)
    f.text(355, 1378, "in the ATP pocket", 22, True, "middle", BLACK, maxw=400)
    f.text(1045, 1378, "in another pocket", 22, True, "middle", BLACK, maxw=400)
    for i, t in enumerate((TINTS[0], TINTS[3], TINTS[4])):
        x = 150 + 190 * i
        h = img(f, "kinase_open", x, 1400, 76, t)
        img(f, "drug", x + 13, 1400 + h * 0.47 - 13, 32)
        mark(f, x + 64, 1452, True)
    h = img(f, "kinase_drug_distal", 850, 1400, 82); f.circ(850 - 27, 1400 + h * 0.88, 18, stroke=GREENB, sw=2.5, dash="6 4")
    mark(f, 914, 1452, True)
    for i, t in enumerate((TINTS[3], TINTS[4])):
        x = 1045 + 185 * i
        img(f, "kinase_open", x, 1400, 76, t); img(f, "drug", x - 48, 1462, 32); mark(f, x + 64, 1452, False)
    f.text(355, 1538, "similar ATP pocket: hits many kinases", 20, False, "middle", BLACK, maxw=620)
    f.text(1045, 1538, "differs between kinases: can be selective", 20, False, "middle", BLACK, maxw=620)
    if not question: return
    # the two cases lead to the question of the study
    f.path("M355 1564 L355 1580 Q355 1596 372 1596 L1028 1596 Q1045 1596 1045 1580 L1045 1564", stroke=BLACK, sw=2.5)
    line_arrow(f, 700, 1596, 700, 1628)
    box(f, 150, 1630, 1100, 100, BLACK, 2.5)
    h = img(f, "kinase_open", 250, 1638, 70)
    f.circ(261, 1638 + h * 0.47, 13, stroke=BLUEB, sw=3, dash="4 3")
    for x, y in ((231, 1656), (229, 1708)):
        f.circ(x, y, 15, fill="#ffffff", stroke=GREENB, sw=2.5, dash="5 3"); f.text(x, y + 7, "?", 20, True, "middle", GREENB)
    f.text(340, 1691, "Can we find a drug pocket outside the ATP cleft?", 30, True, "start", BLACK, maxw=880)


def build():
    f = Fig()
    f.defs.append('<radialGradient id="glow"><stop offset="0.45" stop-color="#ff5a4f" stop-opacity="0.55"/><stop offset="1" stop-color="#ff5a4f" stop-opacity="0"/></radialGradient>')
    f.defs.append('<linearGradient id="outside" x1="0" y1="0" x2="0" y2="1"><stop offset="0" stop-color="#ffffff"/><stop offset="1" stop-color="#E9E2F2"/></linearGradient>')
    f.defs.append('<linearGradient id="inside" x1="0" y1="0" x2="0" y2="1"><stop offset="0" stop-color="#F6DFE2"/><stop offset="0.75" stop-color="#FAEDEE"/><stop offset="1" stop-color="#ffffff"/></linearGradient>')
    f.add('<rect width="%d" height="%d" fill="#ffffff"/>' % (W, H))
    panel_a(f); panel_b(f); panel_c(f); panel_d(f)
    return f


def svg_text(f):
    return ('<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="180mm" height="%.2fmm" viewBox="0 0 %d %d" font-family="%s"><defs>%s</defs>' % (
        180 * H / W, W, H, F.FONT, "".join(f.defs))) + "".join(f.o) + "</svg>"


def check():
    f = build(); txt = svg_text(f); ET.fromstring(txt)
    assert not f.warn, f.warn
    assert min(f.sizes) >= F.MINFONT and 180 * H / W <= 225          # readable at 180 mm and fits one journal page
    assert txt.count("<image") == 38, txt.count("<image")   # a 3, b 12, c 7, d 4 + 11 + 1
    return f, txt


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true"); ap.add_argument("--force", action="store_true")
    a = ap.parse_args(); f, txt = check()
    if a.selftest:
        print("selftest OK: valid SVG %dx%d (%.0f mm at 180 mm wide), %d text items, smallest font %d px" % (W, H, 180 * H / W, len(f.sizes), min(f.sizes))); return
    OUT.mkdir(exist_ok=True)
    stem = OUT / "f01_kinase_biology_v8"
    paths = [stem.with_suffix(e) for e in (".svg", ".pdf", ".png")] + [OUT / "f01_kinase_biology_v8_provenance.json"]
    if not a.force and any(p.exists() for p in paths): sys.exit("refusing to overwrite: " + ", ".join(p.name for p in paths if p.exists()))
    paths[0].write_text(txt, encoding="utf-8")
    import f03_aurka_structure3d as T
    T.render(paths[0], paths[2], paths[1], 180 * H / W * 10)
    prov = dict(figure="Protein kinase signalling and inhibitors (schematic), candidate Figure 1", script=pathlib.Path(__file__).name, renderer="headless Microsoft Edge",
                inputs={"BioRender flat icon sheet (AI draft, 2026-12-13, session 62388ad4-1cf6-47c9-8e22-0b524049b64c)": dict(path=str(SHEET.relative_to(ROOT)), sha256=hashlib.sha256(SHEET.read_bytes()).hexdigest())},
                notes=["icons are schematic, colour tints are recolourings of one icon",
                       "to cite in the caption: phosphorylation activates or inactivates; ATP-site inhibitors hit many kinases and allosteric ones can be more selective"])
    paths[3].write_text(json.dumps(prov, indent=1, ensure_ascii=False), encoding="utf-8"); print("written:", ", ".join(p.name for p in paths))


if __name__ == "__main__":
    main()
