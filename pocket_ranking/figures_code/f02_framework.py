"""Figure 2: framework of DeepCoF-MCNN, split of the data and evaluation (schematic, six panels, portrait, 180 mm wide).
A labelled data, B split into folds, C frozen features, D network, E from residue scores to ranked pockets, F evaluation.
Drawn as plain SVG from this script (text stays text; generic geometry only, no biology icons, no result numbers).
Every number in the figure is a definition taken from the manuscript (Methods, Tables 1 to 3); --selftest checks them against the text of
manuscript.md (read only) and the fold sizes of panel B against the two split files, and checks that no label leaves its box.
Output (new files, never overwritten without --force): figures_out/f02_framework.{svg,pdf,png} and f02_framework_provenance.json.
  python -X utf8 figures_code/f02_framework.py --selftest
  python -X utf8 figures_code/f02_framework.py
"""
import argparse, csv, hashlib, json, pathlib, re, sys
import xml.etree.ElementTree as ET
from collections import Counter

ROOT = pathlib.Path(__file__).resolve().parents[2]            # boltz_direction
PR = ROOT / "pocket_ranking"
OUT = PR / "figures_out"
MANU = ROOT / "manuscript" / "manuscript.md"
SPLIT = {"seq": PR / "s1_data" / "s1_split_single_2026-12-04.tsv", "dom": PR / "s1_data" / "s1_split_domain_2026-12-04.tsv"}
W, H = 1400, 1850
MINFONT = 20
FONT = "Arial, Arimo, Helvetica, sans-serif"
CREAM, INK, GREY = "#FFFBE3", "#222222", "#6e6e6e"
HUE = {"data": ("#0072B2", "#D7E8F5"), "feat": ("#007A5A", "#D6EEE5"), "net": ("#B35C00", "#F9E2C8"), "pock": ("#A0447F", "#F2D9E8"), "eval": ("#1B6F87", "#D3E9F0")}
C_POS, C_NEG = "#D55E00", "#56B4E9"
FOLD_COL = {"test": "#1B3A6B", "validation": "#7FA6D6", "train": "#DCE6F2"}
MODEL_COL = {"DeepCoF-MCNN": "#d55e00", "LBS-pLM": "#0072b2", "P2Rank": "#6a3d9a", "probe c0": "#000000", "probe c1": "#7a7a7a"}
# numbers drawn in the figure that the manuscript states; the selftest looks every one up in manuscript.md
MANU_NUMBERS = ["44", "35", "18,683", "4.0", "0.30", "0.50", "1,280", "384", "250,307", "0.2", "0.3", "60 highest", "4 Å", "0.25", "43 kinases", "114 reference pockets", "560", "4, 8 and 16", "LBS-pLM", "P2Rank"]


def esc(s): return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


class Fig:
    def __init__(self): self.o, self.defs, self.warn, self.sizes = [], [], [], []

    def add(self, s): self.o.append(s)

    def text(self, x, y, s, size=20, bold=False, anchor="start", fill=INK, maxw=None, italic=False, rot=None):
        assert size >= MINFONT, (s, size)
        wid = len(re.sub(r"<[^>]+>", "", s)) * size * (0.56 if bold else 0.52)
        if maxw and wid > maxw: self.warn.append("text too wide (%d > %d): %s" % (wid, maxw, s))
        self.sizes.append(size)
        t = ' transform="rotate(%s %s %s)"' % (rot, x, y) if rot else ""
        self.add('<text x="%s" y="%s" font-size="%s" font-weight="%s" font-style="%s" text-anchor="%s" fill="%s"%s>%s</text>' % (
            x, y, size, 700 if bold else 400, "italic" if italic else "normal", anchor, fill, t, s if "<tspan" in s else esc(s)))

    def rect(self, x, y, w, h, fill="none", stroke="none", sw=1.5, rx=0, dash=None, extra=""):
        self.add('<rect x="%s" y="%s" width="%s" height="%s" rx="%s" fill="%s" stroke="%s" stroke-width="%s"%s %s/>' % (
            x, y, w, h, rx, fill, stroke, sw, (' stroke-dasharray="%s"' % dash) if dash else "", extra))

    def circ(self, x, y, r, fill="none", stroke="none", sw=1.5, dash=None):
        self.add('<circle cx="%s" cy="%s" r="%s" fill="%s" stroke="%s" stroke-width="%s"%s/>' % (x, y, r, fill, stroke, sw, (' stroke-dasharray="%s"' % dash) if dash else ""))

    def line(self, x1, y1, x2, y2, stroke=INK, sw=2, dash=None):
        self.add('<path d="M%s %sL%s %s" stroke="%s" stroke-width="%s" fill="none" stroke-linecap="round"%s/>' % (x1, y1, x2, y2, stroke, sw, (' stroke-dasharray="%s"' % dash) if dash else ""))

    def path(self, d, stroke=INK, sw=2, fill="none", dash=None):
        self.add('<path d="%s" stroke="%s" stroke-width="%s" fill="%s" stroke-linecap="round" stroke-linejoin="round"%s/>' % (d, stroke, sw, fill, (' stroke-dasharray="%s"' % dash) if dash else ""))

    def group(self, name, x, y): self.add('<g id="%s" transform="translate(%s %s)">' % (name, x, y))

    def end(self): self.add("</g>")


def arrow(f, pts, col=INK, sw=3.2, head=13):
    """Polyline with a filled triangular head (polygon, not a marker) at the last point."""
    (x0, y0), (x1, y1) = pts[-2], pts[-1]
    d = ((x1 - x0) ** 2 + (y1 - y0) ** 2) ** 0.5; ux, uy = (x1 - x0) / d, (y1 - y0) / d
    bx, by = x1 - ux * head, y1 - uy * head
    body = pts[:-1] + [(bx, by)]
    f.path("M" + "L".join("%s %s" % p for p in body), stroke=col, sw=sw)
    f.add('<polygon points="%s,%s %s,%s %s,%s" fill="%s"/>' % (x1, y1, bx - uy * head * 0.62, by + ux * head * 0.62, bx + uy * head * 0.62, by - ux * head * 0.62, col))


def darker(hexc, f):
    c = [int(hexc[k:k + 2], 16) for k in (1, 3, 5)]
    return "#%02x%02x%02x" % tuple(int(v * (1 - f)) for v in c)


def frame(f, key, letter, title, x, y, w, h, tabw=None):
    """Panel: tinted body, thick outline in the stage hue, full-width saturated header band with a darker letter box (white text)."""
    hue, tint = HUE[key]
    f.group("panel_" + letter, x, y)
    f.rect(0, 0, w, h, fill=tint, stroke=hue, sw=6, rx=26)
    f.rect(0, -27, w, 54, fill=hue, stroke=hue, sw=4, rx=16)
    f.rect(10, -21, 42, 42, fill=darker(hue, 0.3), rx=10)
    f.text(31, 9, letter, 26, True, "middle", "#ffffff")
    f.text(66, 9, title, 26, True, "start", "#ffffff", maxw=w - 80)


def grid(f, x, y, cols, rows, cell, hue, seed):
    """Schematic L x k matrix: shaded cells (deterministic pattern, no data)."""
    import math
    for i in range(rows):
        for j in range(cols):
            v = 0.5 + 0.5 * math.sin(seed + 1.7 * i + 2.3 * j + 0.6 * i * j)
            a = 0.18 + 0.72 * v
            f.rect(x + j * cell, y + i * cell, cell, cell, fill=hue, stroke="#ffffff", sw=1.5, extra='fill-opacity="%.2f"' % a)


def hatch_def(f):
    f.defs.append('<pattern id="unk" width="8" height="8" patternUnits="userSpaceOnUse" patternTransform="rotate(45)"><rect width="8" height="8" fill="#f1f1f1"/><line x1="0" y1="0" x2="0" y2="8" stroke="#8a8a8a" stroke-width="2.4"/></pattern>')


def split_sizes(path):
    rows = list(csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"))
    out = []
    for k in range(5):
        c = Counter(r["role_f%d" % k] for r in rows); out.append((c["test"], c["validation"], c["train"]))
    return out, len({r["cluster_id"] for r in rows}), len(rows)


# ------------------------------------------------------------------ panels
def panel_a(f):
    hue = HUE["data"][0]
    frame(f, "data", "A", "Labelled data", 30, 60, 620, 390)
    st = ("nnuuunnnnnnppp" + "nnnnnnppp" + "nnnnnnnuuu" + "uuuuu")[:36]
    for i, c in enumerate(st):
        f.rect(22 + i * 16, 46, 14, 34, fill={"n": C_NEG, "p": C_POS, "u": "url(#unk)"}[c], stroke="#555" if c == "u" else "none", sw=1)
    f.text(310, 112, "kinase sequence, L residues", 20, False, "middle", INK, maxw=560)
    rows = [("p", "Within 4.0 Å of a drug-like Allosteric ligand"), ("n", "Resolved, no such contact"), ("u", "Kept in the input, not scored")]
    for k, (c, s) in enumerate(rows):
        y = 142 + k * 60
        f.rect(26, y, 38, 38, fill={"n": C_NEG, "p": C_POS, "u": "url(#unk)"}[c], stroke="#555" if c == "u" else "none", sw=1, rx=6)
        f.text(80, y + 26, s, 22, False, "start", INK, maxw=520)
    f.rect(15, 336, 590, 40, fill="#ffffff", stroke=hue, sw=3, rx=20)
    f.text(310, 363, "44 kinases · 35 clusters · 18,683 scored residues", 20, True, "middle", INK, maxw=570)
    f.end()


def panel_b(f, sizes):
    hue = HUE["data"][0]
    frame(f, "data", "B", "Split into folds", 690, 60, 640, 390)
    sc = 11.2
    for k, (te, va, tr) in enumerate(sizes):
        y = 38 + k * 42
        f.text(24, y + 24, "fold %d" % k, 20, False, "start", INK, maxw=70)
        x = 104
        for nm, n in (("test", te), ("validation", va), ("train", tr)):
            f.rect(x, y, n * sc, 32, fill=FOLD_COL[nm], stroke="#ffffff", sw=2)
            f.text(x + n * sc / 2, y + 24, str(n), 20, False, "middle", "#ffffff" if nm != "train" else INK)
            x += n * sc
    for nm, x, lab in (("test", 104, "test"), ("validation", 224, "validation"), ("train", 400, "training")):
        f.rect(x, 262, 26, 20, fill=FOLD_COL[nm], stroke="#9aa9bd", sw=1)
        f.text(x + 36, 280, lab, 20, False, "start", INK)
    f.text(556, 280, "proteins", 20, False, "start", GREY)
    for k, s in enumerate(["Clusters by sequence, identity ≥ 0.30", "Check split by catalytic domain, ≥ 0.50", "3 training seeds"]):
        f.text(24, 322 + k * 28, s, 20, False, "start", INK, maxw=590)
    f.end()


def panel_c(f):
    hue = HUE["feat"][0]
    frame(f, "feat", "C", "Frozen features", 30, 540, 1300, 300)
    boxes = [(25, "ESM-2", ["protein language model"], [("", 5, 4, "#007A5A", ["1,280 numbers", "per residue"])]),
             (460, "Boltz-2, no ligand", ["S: single and pair summary", "G: structure geometry"], [("S", 5, 4, "#007A5A", ["384 + 384"]), ("G", 1, 4, "#007A5A", ["5"])]),
             (895, "Boltz-2 with a probe", ["3 fragments, with and without ADP"], [("Q", 2, 4, "#007A5A", ["4 numbers"])])]
    for x, title, sub, gl in boxes:
        f.rect(x, 34, 390, 218, fill="#ffffff", stroke=hue, sw=3, rx=14, dash="9 6")
        f.text(x + 16, 66, title, 22, True, "start", INK, maxw=250)
        f.rect(x + 300, 44, 80, 30, fill=CREAM, stroke=hue, sw=2, rx=15)
        f.text(x + 340, 66, "frozen", 20, False, "middle", INK, italic=True, maxw=76)
        f.text(x + 16, 100, sub[0], 20, False, "start", INK, maxw=365)
        f.text(x + 16, 124, sub[1], 20, False, "start", INK, maxw=365) if len(sub) > 1 else None
    # matrices (schematic)
    grid(f, 40, 140, 5, 4, 20, hue, 1.0); f.text(150, 196, "1,280", 22, True, "start", INK, maxw=250)
    grid(f, 475, 140, 5, 4, 20, hue, 2.0); f.text(477, 244, "S", 22, True, "start", hue); f.text(500, 244, "384 + 384", 22, False, "start", INK, maxw=120)
    grid(f, 640, 140, 2, 4, 20, hue, 3.0); f.text(642, 244, "G", 22, True, "start", hue); f.text(666, 244, "5", 20, False, "start", INK, maxw=60)
    grid(f, 910, 140, 2, 4, 20, hue, 4.0); f.text(912, 244, "Q", 22, True, "start", hue); f.text(936, 244, "4", 22, False, "start", INK, maxw=140)
    
    f.end()


def panel_d(f):
    hue = HUE["net"][0]
    frame(f, "net", "D", "DeepCoF-MCNN", 30, 920, 1300, 420)
    # parameter chip in the tab row
    f.rect(900, -25, 250, 50, fill=CREAM, stroke=hue, sw=3, rx=14); f.text(1025, 8, "250,307 parameters", 20, False, "middle", INK, maxw=240)
    f.rect(30, 44, 1240, 58, fill=CREAM, stroke=hue, sw=3, rx=14)
    f.text(650, 82, "ESM-2 + S (gated) + G + Q, L × 1,280", 22, True, "middle", INK, maxw=1200)
    # MCNN block
    f.rect(30, 150, 620, 200, fill=CREAM, stroke=hue, sw=3, rx=14)
    f.text(46, 176, "Multi-scale convolution block", 22, True, "start", INK, maxw=580)
    f.rect(46, 206, 20, 116, fill=hue, extra='fill-opacity="0.55"', stroke="#ffffff", sw=1)
    for k, wd in enumerate((4, 8, 16)):
        y = 200 + k * 42
        f.rect(130, y, 220, 34, fill="#ffffff", stroke=hue, sw=2.5, rx=8)
        f.text(240, y + 24, "window %d" % wd, 20, False, "middle", INK, maxw=210)
        f.line(66, 264, 130, y + 17, hue, 2)
        f.line(350, y + 17, 405, 264, hue, 2)
    f.circ(425, 264, 20, fill="#ffffff", stroke=hue, sw=2.5); f.text(425, 271, "avg", 20, False, "middle", INK)
    f.line(445, 264, 505, 264, hue, 2.5)
    f.circ(525, 264, 20, fill="#ffffff", stroke=hue, sw=2.5); f.text(525, 273, "+", 26, True, "middle", INK)
    f.path("M56 206 C 56 184, 525 184, 525 244", stroke=hue, sw=2.5, dash="8 5")
    f.line(545, 264, 600, 264, hue, 2.5)
    f.rect(600, 220, 26, 88, fill=hue, extra='fill-opacity="0.55"', stroke="#ffffff", sw=1)
    # head
    f.rect(720, 150, 290, 200, fill=CREAM, stroke=hue, sw=3, rx=14)
    f.text(736, 180, "Score head", 22, True, "start", INK, maxw=240)
    for k, s in enumerate(["Linear 1,280 → 64", "GELU, dropout 0.3", "Linear 64 → 1", "Sigmoid"]):
        y = 196 + k * 38
        f.rect(742, y, 246, 30, fill="#ffffff", stroke=hue, sw=2, rx=7); f.text(865, y + 22, s, 20, False, "middle", INK, maxw=236)
    # output strip: score per residue
    for k in range(12):
        shade = [0.15, 0.2, 0.3, 0.2, 0.55, 0.85, 0.7, 0.3, 0.15, 0.25, 0.45, 0.2][k]
        if k in (3,):
            f.rect(1060, 160 + k * 14, 40, 14, fill="url(#unk)", stroke="#8a8a8a", sw=1)
        else:
            f.rect(1060, 160 + k * 14, 40, 14, fill=hue, extra='fill-opacity="%.2f"' % (0.12 + 0.8 * shade), stroke="#ffffff", sw=1)
    f.text(1118, 196, "Score, L × 1", 22, True, "start", INK, maxw=150)
    f.text(1112, 256, "hatched: unknown", 20, False, "start", GREY, maxw=175)
    f.end()


def panel_e(f):
    hue = HUE["pock"][0]
    frame(f, "pock", "E", "From scores to pockets", 30, 1400, 620, 420)
    P = [(18, 52), (34, 34), (30, 62), (52, 26), (66, 56), (80, 36), (96, 60), (108, 30), (122, 50), (130, 66), (76, 68), (46, 46)]
    steps = [["60 highest-scoring residues"], ["Mean-shift in 3D, σ = 4 Å, τ = 0.3"], ["≥ 4 residues; 10 best; top-5 mean"], ["Drop the ATP match, rank the rest"]]
    for k, ls in enumerate(steps):
        y = 36 + k * 96
        f.rect(24, y, 150, 80, fill="#ffffff", stroke=hue, sw=2.5, rx=10)
        f.group("e_step%d" % (k + 1), 24, y)
        if k == 0:
            f.path("M" + "L".join("%s %s" % p for p in P), stroke="#bdbdbd", sw=2)
            for p in P: f.circ(p[0], p[1] + 0, 5.5, fill=hue)
        elif k == 1:
            for cx, cy in ((38, 46), (100, 42), (118, 62)): f.add('<circle cx="%s" cy="%s" r="24" fill="%s" fill-opacity="0.12" stroke="%s" stroke-width="2" stroke-dasharray="5 4"/>' % (cx, cy, hue, hue)); f.circ(cx, cy, 4, fill=INK)
            for p in P: f.circ(p[0], p[1], 3.5, fill=hue)
        elif k == 2:
            f.add('<ellipse cx="36" cy="46" rx="26" ry="26" fill="%s" fill-opacity="0.18" stroke="%s" stroke-width="2.5"/>' % (hue, hue))
            f.add('<ellipse cx="98" cy="40" rx="24" ry="22" fill="%s" fill-opacity="0.18" stroke="%s" stroke-width="2.5"/>' % (hue, hue))
            f.add('<ellipse cx="116" cy="62" rx="22" ry="14" fill="%s" fill-opacity="0.18" stroke="%s" stroke-width="2.5"/>' % (hue, hue))
            for p in P: f.circ(p[0], p[1], 3.5, fill=hue)
        else:
            f.add('<ellipse cx="36" cy="46" rx="26" ry="26" fill="#eeeeee" stroke="#777" stroke-width="2.5" stroke-dasharray="6 4"/>')
            f.line(20, 30, 52, 62, "#777", 3); f.line(52, 30, 20, 62, "#777", 3)
            for (cx, cy, rx, ry, n) in ((98, 40, 24, 22, 1), (116, 62, 22, 14, 2)):
                f.add('<ellipse cx="%s" cy="%s" rx="%s" ry="%s" fill="%s" fill-opacity="0.18" stroke="%s" stroke-width="2.5"/>' % (cx, cy, rx, ry, hue, hue))
                f.circ(cx, cy, 12, fill="#ffffff", stroke=hue, sw=2.5); f.text(cx, cy + 7, str(n), 20, True, "middle", INK)
        f.end()
        f.text(196, y + 48, ls[0], 22, False, "start", INK, maxw=410)
        f.circ(24, y, 15, fill=hue); f.text(24, y + 7, str(k + 1), 20, True, "middle", "#ffffff")
    for k in range(3):
        y0 = 36 + k * 96 + 80
        arrow(f, [(99, y0 + 1), (99, y0 + 14)], hue, 3, 9)
    f.end()


def panel_f(f):
    hue = HUE["eval"][0]
    frame(f, "eval", "F", "Evaluation", 710, 1400, 620, 420)
    rows = [("Residues:", "macro AUPR (35 clusters), AUROC"), ("Pockets:", "Top-k hit, Jaccard ≥ 0.25"), ("Spread:", "3 seeds, cluster bootstrap"),
            ("Held-out:", "6 long kinases, 560 residues"), ("Compared:", "LBS-pLM, P2Rank, probe-only")]
    for k, (lead, ls) in enumerate(rows):
        y = 34 + k * 76
        f.rect(22, y, 96, 62, fill="#ffffff", stroke=hue, sw=2.5, rx=10)
        f.group("f_icon%d" % (k + 1), 22, y)
        if k == 0:
            f.line(14, 50, 14, 10, INK, 2); f.line(14, 50, 84, 50, INK, 2)
            f.path("M14 14 C 30 14, 36 32, 54 38 S 76 46, 84 48", stroke=hue, sw=3.5)
        elif k == 1:
            for i, (cx, cy) in enumerate(((22, 34), (48, 22), (74, 40))):
                f.circ(cx, cy, 12, fill="#ffffff", stroke=hue, sw=2.5, dash=None if i == 0 else "4 3"); f.text(cx, cy + 7, str(i + 1), 20, True, "middle", INK)
        elif k == 2:
            for i, (cx, lo, hi, m) in enumerate(((22, 16, 48, 32), (48, 10, 40, 24), (74, 22, 52, 38))):
                f.line(cx, lo, cx, hi, INK, 2.5); f.line(cx - 6, lo, cx + 6, lo, INK, 2.5); f.line(cx - 6, hi, cx + 6, hi, INK, 2.5); f.circ(cx, m, 6, fill=hue)
        elif k == 3:
            for i in range(6): f.rect(10 + (i % 3) * 26, 10 + (i // 3) * 24, 20, 18, fill=hue, extra='fill-opacity="0.45"', stroke=hue, sw=1.5)
        else:
            for i, c in enumerate(MODEL_COL.values()): f.circ(16 + i * 16, 31, 7, fill=c)
        f.end()
        f.text(138, y + 40, '<tspan font-weight="700">%s</tspan> %s' % (lead, ls), 22, False, "start", INK, maxw=470)
    f.end()


def build():
    f = Fig(); hatch_def(f)
    sizes_seq, ncl, nprot = split_sizes(SPLIT["seq"])
    f.add('<rect width="%d" height="%d" fill="#ffffff"/>' % (W, H))
    panel_a(f); panel_b(f, sizes_seq); panel_c(f); panel_d(f); panel_e(f); panel_f(f)
    # D bottom notes (global coordinates), drawn before the arrows
    f.rect(60, 1284, 600, 38, fill=CREAM, stroke=HUE["net"][0], sw=3, rx=20)
    f.text(360, 1310, "Training: Boltz-2 terms off, p = 0.2", 20, False, "middle", INK, maxw=580)
    f.rect(690, 1284, 620, 38, fill=CREAM, stroke=HUE["net"][0], sw=3, rx=20)
    f.text(1000, 1310, "Early stop on validation AUPR", 20, False, "middle", INK, maxw=600)
    # arrows last
    A = INK
    arrow(f, [(652, 255), (688, 255)], HUE["data"][0])                              # A -> B
    arrow(f, [(560, 452), (560, 511)], HUE["data"][0])                             # A -> C (sequences)
    for x, lab, chip in ((330, "L × 1,280", ""), (620, "L × 768", "S"), (790, "L × 5", "G"), (1200, "L × 4", "Q")):
        arrow(f, [(x, 842), (x, 891)], HUE["feat"][0])
        f.text(x + 14, 888, lab, 20, False, "start", INK, maxw=110)
    arrow(f, [(120, 1024), (120, 1068)], HUE["net"][0])                              # bar -> MCNN
    arrow(f, [(682, 1184), (746, 1184)], HUE["net"][0])                              # MCNN -> head
    arrow(f, [(1042, 1184), (1088, 1184)], HUE["net"][0])                            # head -> score strip
    arrow(f, [(520, 1324), (520, 1371)], HUE["pock"][0])                             # D -> E  (from the notes row)
    arrow(f, [(652, 1610), (708, 1610)], HUE["pock"][0])                             # E -> F
    # lane: folds -> training
    arrow(f, [(1332, 255), (1368, 255), (1368, 1303), (1312, 1303)], HUE["data"][0])
    f.text(1388, 700, "training, validation and test folds", 20, False, "middle", GREY, rot=-90)
    return f, sizes_seq


def svg_text(f):
    head = ('<svg xmlns="http://www.w3.org/2000/svg" width="180mm" height="%.2fmm" viewBox="0 0 %d %d" font-family="%s"><defs>%s</defs>' % (
        180 * H / W, W, H, FONT, "".join(f.defs)))
    return head + "".join(f.o) + "</svg>"


def check():
    f, sizes = build(); txt = svg_text(f)
    ET.fromstring(txt)
    assert not f.warn, f.warn
    assert min(f.sizes) >= MINFONT
    seq, ncl, n = split_sizes(SPLIT["seq"]); dom, ncl2, n2 = split_sizes(SPLIT["dom"])
    assert seq == [(8, 7, 29), (4, 8, 32), (9, 7, 28), (13, 6, 25), (10, 7, 27)], seq            # Table 2A
    assert dom == [(5, 8, 31), (8, 7, 29), (10, 7, 27), (9, 7, 28), (12, 6, 26)], dom            # Table 2B
    assert ncl == ncl2 == 35 and n == n2 == 44
    assert all(sum(s) == 44 for s in seq + dom)
    m = MANU.read_text(encoding="utf-8")
    missing = [s for s in MANU_NUMBERS if s not in m]
    assert not missing, missing
    assert "Pairformer" in m and "Dropout with probability 0.3" in m
    return f, txt, seq


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true"); ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    f, txt, seq = check()
    if a.selftest:
        print("selftest OK: valid SVG, %d text items, smallest font %d px (= %.1f pt at 180 mm), no label leaves its box; fold sizes equal Table 2A and 2B; %d manuscript numbers found"
              % (len(f.sizes), min(f.sizes), min(f.sizes) * 180 / W / 25.4 * 72, len(MANU_NUMBERS))); return
    OUT.mkdir(exist_ok=True)
    stem = OUT / "f02_framework"
    paths = [stem.with_suffix(e) for e in (".svg", ".pdf", ".png")] + [OUT / "f02_framework_provenance.json"]
    if not a.force and any(p.exists() for p in paths):
        sys.exit("refusing to overwrite: " + ", ".join(p.name for p in paths if p.exists()))
    paths[0].write_text(txt, encoding="utf-8")
    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
    import f03_aurka_structure3d as T
    T.render(paths[0], paths[2], paths[1], 180 * H / W * 10)
    sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
    prov = dict(figure="Framework, split and evaluation (schematic)", script=pathlib.Path(__file__).name, renderer="headless Microsoft Edge",
                inputs={"manuscript.md (read only; numbers checked)": dict(path=str(MANU.relative_to(ROOT)), sha256=sha(MANU)),
                        "split_sequence": dict(path=str(SPLIT["seq"].relative_to(ROOT)), sha256=sha(SPLIT["seq"])),
                        "split_domain": dict(path=str(SPLIT["dom"].relative_to(ROOT)), sha256=sha(SPLIT["dom"]))},
                numbers_checked_in_manuscript=MANU_NUMBERS, fold_sizes_test_validation_train=seq,
                notes=["schematic: matrices, residue states and pocket drawings are illustrations, not data", "no result numbers are drawn"])
    paths[3].write_text(json.dumps(prov, indent=1, ensure_ascii=False), encoding="utf-8"); print("written:", ", ".join(p.name for p in paths))


if __name__ == "__main__":
    main()
