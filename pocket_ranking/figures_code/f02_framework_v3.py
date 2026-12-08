"""Figure 2, version 3 (Loc, 2026-12-08): the framework redrawn in the style of the Ou-lab workflow figures (CFTR_TL, CaBind_MCNN, DeepEpiIL13,
MCNN_MC, NA_mCNN): portrait, four stacked sections with a title tab (Data collection, Feature extraction, Multi-window scanning, ...),
database/folder icons for the data chain, token chips -> dashed encoder box -> embedding matrix with its size, 3D slab with coloured
translucent windows and cones, and the rest of the model drawn as small blocks.  Like those papers, no evaluation section is drawn.
Every number is a definition from the manuscript; --selftest checks them against manuscript.md (read only), the fold sizes against the two
split files, and that no label leaves its box.  Matrices, residue states and pocket drawings are illustrations, not data.
Output (new files, never overwritten without --force): figures_out/f02_framework_v3.{svg,pdf,png} and f02_framework_v3_provenance.json.
  python -X utf8 figures_code/f02_framework_v3.py --selftest
  python -X utf8 figures_code/f02_framework_v3.py
"""
import argparse, hashlib, json, pathlib, sys
import xml.etree.ElementTree as ET
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import f02_framework as F  # noqa: E402
import f03_aurka as B  # noqa: E402
from f02_framework import Fig, arrow, grid, hatch_def, split_sizes, darker, HUE, CREAM, INK, GREY, C_POS, C_NEG, FOLD_COL, SPLIT, MANU, OUT, ROOT  # noqa: E402

W, H = 1400, 1740
SX, SW = 40, 1320                       # every section: left edge and width
WIN = (("#0072B2", 4, 16), ("#009E73", 8, 32), ("#E69F00", 16, 64))   # colour, window length, drawn width (ratio 1:2:4)
MANU_NUMBERS = ["835", "403", "44", "35", "18,683", "4.0", "0.30", "0.50", "1,280", "384", "250,307", "0.3", "60 highest", "4 Å", "4, 8 and 16", "Kincore"]


def sec(f, key, title, y, h):
    """Section: white body, dark outline, title tab in the stage hue (lab style).  Opens a group; the caller ends it."""
    hue, tint = HUE[key]
    f.group("sec_" + key, SX, y)
    f.rect(0, 0, SW, h, fill="#ffffff", stroke=darker(hue, 0.35), sw=4, rx=22)
    tw = len(title) * 14.6 + 56
    f.rect(26, -27, tw, 54, fill=hue, stroke=darker(hue, 0.35), sw=4, rx=14)
    f.text(26 + tw / 2, 10, title, 26, True, "middle", "#ffffff", maxw=tw - 20)


def cyl(f, x, y, w, h, hue, tint):
    e = h * 0.2
    f.add('<path d="M%s %s L%s %s A%s %s 0 0 0 %s %s L%s %s Z" fill="%s" stroke="%s" stroke-width="3"/>' % (x, y + e, x, y + h - e, w / 2, e, x + w, y + h - e, x + w, y + e, tint, hue))
    f.add('<ellipse cx="%s" cy="%s" rx="%s" ry="%s" fill="%s" stroke="%s" stroke-width="3"/>' % (x + w / 2, y + e, w / 2, e, "#ffffff", hue))


def folder(f, x, y, w, h, hue, tint):
    f.rect(x, y, w * 0.45, 14, fill=hue, rx=4)
    f.rect(x, y + 8, w, h - 8, fill=tint, stroke=hue, sw=3, rx=6)


def mix(hexc, f):
    c = [int(hexc[k:k + 2], 16) for k in (1, 3, 5)]
    return "#%02x%02x%02x" % tuple(int(round(v + (255 - v) * f)) for v in c)


def cmat(f, x, y, rows, hue, seed, cols=6, cw=28, ch=14):
    """Schematic feature matrix in the layout of the lab figures: columns = residues, rows = feature numbers; soft cell shading that
    changes smoothly across the matrix (illustration, not data)."""
    import math
    for i in range(rows):
        for j in range(cols):
            v = 0.5 + 0.4 * math.sin(0.55 * j + seed) * math.cos(0.8 * i + 0.5 * seed)
            f.rect(x + j * cw, y + i * ch, cw, ch, fill=mix(hue, 1 - (0.22 + 0.5 * v)), stroke="#ffffff", sw=1.5)
    f.rect(x, y, cols * cw, rows * ch, fill="none", stroke=hue, sw=2, rx=2)


def score_strip(f, x, y, w, hue):
    shade = [0.15, 0.2, 0.3, 0.2, 0.55, 0.85, 0.7, 0.3, 0.15, 0.25, 0.45, 0.2]
    stops = "".join('<stop offset="%.3f" stop-color="%s"/>' % ((k + 0.5) / 12, mix(hue, 1 - (0.12 + 0.8 * v))) for k, v in enumerate(shade))
    f.defs.append('<linearGradient id="scoreg" x1="0" y1="0" x2="0" y2="1">%s</linearGradient>' % stops)
    f.rect(x, y, w, 168, fill="url(#scoreg)", stroke=hue, sw=2, rx=3)
    f.rect(x, y + 3 * 14, w, 14, fill="url(#unk)", stroke="#8a8a8a", sw=1)


def structure_icon(f, x, y, w, h, c0="#9fe0c6", c1="#00513c"):
    """Calpha trace of the Boltz-2 apo model of AURKA (the case study), kinase domain only, orthographic view of the AURKA figure;
    colour runs from the first to the last residue drawn, far parts fade.  Real coordinates, drawn as a tube."""
    import numpy as np
    D = B.load(); assert D["n"] == 403 and D["xyz"].shape == (403, 3)
    P = D["xyz"] @ B.rotate_view(D).T
    first = min(D["keep"]); ids = np.arange(first - 1, 403); Q = P[ids]
    x0, x1, y0, y1 = Q[:, 0].min(), Q[:, 0].max(), Q[:, 1].min(), Q[:, 1].max()
    sc = min((w - 16) / (x1 - x0), (h - 12) / (y1 - y0)); ox = x + (w - (x1 - x0) * sc) / 2; oy = y + (h - (y1 - y0) * sc) / 2
    X = lambda i: ox + (Q[i, 0] - x0) * sc; Y = lambda i: oy + (y1 - Q[i, 1]) * sc
    z = Q[:, 2]; zl, zh = z.min(), z.max()
    c0 = [int(c0[k:k + 2], 16) for k in (1, 3, 5)]; c1 = [int(c1[k:k + 2], 16) for k in (1, 3, 5)]
    n = len(ids) - 1
    for i in sorted(range(n), key=lambda i: (z[i] + z[i + 1])):
        t = i / (n - 1); d = ((z[i] + z[i + 1]) / 2 - zl) / (zh - zl)
        col = "#%02x%02x%02x" % tuple(int(round(a + (b - a) * t)) for a, b in zip(c0, c1))
        col = mix(col, 0.5 * (1 - d))
        seg = "M%.1f %.1fL%.1f %.1f" % (X(i), Y(i), X(i + 1), Y(i + 1))
        f.add('<path d="%s" stroke="%s" stroke-width="5.2" stroke-linecap="round" fill="none"/>' % (seg, darker(col, 0.45)))
        f.add('<path d="%s" stroke="%s" stroke-width="3.0" stroke-linecap="round" fill="none"/>' % (seg, col))


def chips(f, x, y, hue, letters="MESNYT"):
    for i, c in enumerate(letters):
        f.rect(x + i * 44, y, 38, 44, fill="#ffffff", stroke=hue, sw=2.5, rx=8)
        f.text(x + i * 44 + 19, y + 30, c, 20, True, "middle", INK)
    f.text(x + len(letters) * 44 + 6, y + 30, "…", 22, True, "start", INK)


def frozen_box(f, x, y, w, h, hue, title):
    f.rect(x, y, w, h, fill="#ffffff", stroke=hue, sw=3, rx=14, dash="9 6")
    f.text(x + 16, y + 32, title, 22, True, "start", INK, maxw=w - 130)
    f.rect(x + w - 100, y - 15, 86, 30, fill=CREAM, stroke=hue, sw=2, rx=15)
    f.text(x + w - 57, y + 7, "frozen", 20, False, "middle", INK, italic=True, maxw=80)


def cellgrid(f, x, y, hue, rows=5, pitch=17, cell=14):
    """ESM-2 as a block of matrix cells (three columns, a few filled cells), after the lab's transformer icon."""
    dark = {(0, 0), (0, 2), (2, 1), (3, 0), (3, 2)}
    for r in range(rows):
        yy = y + r * pitch
        for c, xx in enumerate((x, x + 20, x + 40)):
            f.rect(xx, yy, cell, cell, fill=hue if (r, c) in dark else "#ffffff", stroke=hue if c != 1 else mix(hue, 0.45), sw=2, rx=2.5)


def sec_data(f, sizes):
    hue, tint = HUE["data"]
    sec(f, "data", "Data collection", 40, 460)
    srcs = [("Kincore", "", "cyl"), ("PDB", "835 entries", "cyl"), ("Allosteric", "403 entries", "fold"), ("44 kinases", "35 clusters", "fold")]
    for k, (t, sub, ic) in enumerate(srcs):
        x = 25 + k * 325
        (cyl if ic == "cyl" else folder)(f, x, 38, 52, 62, hue, tint)
        f.text(x + 66, 80 if not sub else 66, t, 22, True, "start", INK, maxw=136)
        if sub: f.text(x + 66, 94, sub, 20, False, "start", INK, maxw=150)
        if k < 3: arrow(f, [(x + 208, 70), (x + 306, 70)], hue, 4, 16)
    arrow(f, [(1026, 106), (1026, 122), (305, 122), (305, 138)], hue, 4, 16)
    # label
    f.rect(25, 140, 560, 290, fill="#ffffff", stroke=hue, sw=3, rx=14)
    f.text(41, 172, "Label per residue", 22, True, "start", INK, maxw=240)
    f.rect(300, 148, 270, 34, fill=CREAM, stroke=hue, sw=2.5, rx=17)
    f.text(435, 172, "18,683 scored residues", 20, False, "middle", INK, maxw=262)
    st = ("nnuuunnnnnnppp" + "nnnnnnppp" + "nnnnnnnuuu" + "uuuuu")[:34]
    for i, c in enumerate(st):
        f.rect(40 + i * 15.6, 198, 13.6, 34, fill={"n": C_NEG, "p": C_POS, "u": "url(#unk)"}[c], stroke="#555" if c == "u" else "none", sw=1)
    f.text(305, 256, "kinase sequence, L residues", 20, False, "middle", GREY, maxw=500)
    rows = [("p", "Positive", "within 4.0 Å of a ligand"), ("n", "Negative", "no contact"), ("u", "Unknown", "not scored")]
    for k, (c, nm, s) in enumerate(rows):
        y = 272 + k * 48
        f.rect(42, y, 36, 36, fill={"n": C_NEG, "p": C_POS, "u": "url(#unk)"}[c], stroke="#555" if c == "u" else "none", sw=1, rx=6)
        f.text(92, y + 26, nm, 22, True, "start", INK, maxw=110)
        f.text(214, y + 26, s, 20, False, "start", INK, maxw=360)
    arrow(f, [(595, 285), (675, 285)], hue, 4, 16)
    # split
    f.rect(685, 140, 610, 290, fill="#ffffff", stroke=hue, sw=3, rx=14)
    f.text(701, 172, "Five folds, no cluster in two parts", 22, True, "start", INK, maxw=560)
    sc = 10.0
    for k, (te, va, tr) in enumerate(sizes):
        y = 190 + k * 36
        f.text(701, y + 22, "fold %d" % k, 20, False, "start", INK, maxw=70)
        x = 776
        for nm, n in (("test", te), ("validation", va), ("train", tr)):
            f.rect(x, y, n * sc, 30, fill=FOLD_COL[nm], stroke="#ffffff", sw=2)
            f.text(x + n * sc / 2, y + 22, str(n), 20, False, "middle", "#ffffff" if nm != "train" else INK)
            x += n * sc
    for nm, x, lab in (("test", 776, "test"), ("validation", 886, "validation"), ("train", 1040, "training")):
        f.rect(x, 388, 24, 20, fill=FOLD_COL[nm], stroke="#9aa9bd", sw=1)
        f.text(x + 34, 406, lab, 20, False, "start", INK)
    f.text(1176, 406, "proteins", 20, False, "start", GREY)
    f.end()


def sec_features(f):
    hue, tint = HUE["feat"]
    sec(f, "feat", "Feature extraction", 558, 420)
    chips(f, 25, 166, hue); f.text(25, 232, "Sequence", 20, False, "start", INK)
    arrow(f, [(318, 188), (336, 188), (336, 80), (352, 80)], hue, 3.2, 12)
    arrow(f, [(318, 188), (336, 188), (336, 270), (352, 270)], hue, 3.2, 12)
    frozen_box(f, 355, 24, 270, 112, hue, "ESM-2")
    cellgrid(f, 508, 46, hue)
    frozen_box(f, 355, 158, 290, 246, hue, "Boltz-2, apo")
    f.defs.append('<clipPath id="clip_struct"><rect x="365" y="194" width="270" height="204"/></clipPath>')
    f.add('<g clip-path="url(#clip_struct)">'); structure_icon(f, 365, 194, 270, 204); f.add("</g>")
    rows = [("ESM-2", 78, [6], "L × 1,280"), ("S", 176, [6], "L × (384 + 384)"), ("G", 266, [2], "L × 5"), ("Q", 356, [2], "L × 4")]
    for k, (name, cy, bands, dim) in enumerate(rows):
        tot = sum(bands) * 14; y = cy - tot / 2
        for n in bands:
            cmat(f, 720, y, n, hue, 1.3 * k + 0.4 * n); y += n * 14
        if len(bands) > 1: f.line(720, cy, 720 + 168, cy, hue, 3.5)   # one matrix, two parts: single representation above, pair summary below
        for j, ch_ in enumerate("MESNYT" if k == 0 else ""):
            f.text(720 + j * 28 + 14, cy - tot / 2 - 6, ch_, 20, True, "middle", INK)
        f.text(720 + 168 + 14, cy + 7, name + ": " + dim, 20, True, "start", INK, maxw=210)
        f.line(1100, cy, 1130, cy, hue, 3.2)
        arrow(f, [(628 if k == 0 else 648, cy), (716, cy)], hue, 3, 11)
    f.line(1130, 78, 1130, 356, hue, 3.2)
    f.line(1130, 217, 1172, 217, hue, 3.2)
    f.end()


def sec_net(f):
    hue, tint = HUE["net"]
    sec(f, "net", "Multi-window scanning", 1036, 392)
    f.group("net_body", 0, 20)
    f.rect(1010, 16, 290, 36, fill=CREAM, stroke=hue, sw=2.5, rx=18); f.text(1155, 41, "250,307 parameters", 20, False, "middle", INK, maxw=280)
    f.text(40, 34, "ESM-2 + S (gated) + G + Q", 22, True, "start", INK, maxw=420)
    f.text(568, 34, "L × 1,280", 22, True, "end", INK)
    cw = 16.5
    cmat(f, 40, 66, 5, hue, 1.1, cols=32, cw=cw, ch=14)
    for (col, n, wd), c0 in zip(WIN, (1, 7, 16)):
        x, w = 40 + c0 * cw, n * cw; cx = x + w / 2; bwid = n * 14 - 2; x0 = cx - bwid / 2
        f.add('<polygon points="%s,136 %s,136 %s,196 %s,196" fill="%s" fill-opacity="0.16" stroke="%s" stroke-width="1.8" stroke-opacity="0.6"/>' % (x, x + w, x0 + bwid, x0, col, col))
        f.rect(x, 66, w, 70, fill=col, stroke=col, sw=3.5, extra='fill-opacity="0.10"')
        for i in range(n): f.rect(x0 + i * 14, 196, 12, 60, fill=mix(col, 0.62), stroke=col, sw=1.6)
        for rr in (1, 2, 3): f.line(x0, 196 + rr * 15, x0 + bwid, 196 + rr * 15, "#ffffff", 1.6)
        f.text(cx, 284, "window %d" % n, 20, True, "middle", INK, maxw=112)
        f.line(cx, 292, cx, 322, col, 3); f.line(cx, 322, 668, 322, col, 3)
    f.circ(690, 322, 22, fill="#ffffff", stroke=hue, sw=3); f.text(690, 329, "avg", 20, False, "middle", INK)
    arrow(f, [(712, 322), (776, 322)], hue, 3, 11)
    f.circ(800, 322, 22, fill="#ffffff", stroke=hue, sw=3); f.text(800, 332, "+", 26, True, "middle", INK)
    f.path("M570 101 H800 V280", stroke=hue, sw=3, dash="9 6"); arrow(f, [(800, 282), (800, 298)], hue, 3, 12)
    f.text(640, 88, "residual", 20, False, "start", INK, italic=True, maxw=140)
    arrow(f, [(824, 322), (873, 322)], hue, 3, 11)
    f.rect(875, 124, 230, 220, fill=CREAM, stroke=hue, sw=3, rx=14)
    f.text(891, 154, "Score head", 22, True, "start", INK, maxw=200)
    for k, s in enumerate(["Linear 1,280 → 64", "GELU, dropout 0.3", "Linear 64 → 1", "Sigmoid"]):
        y = 170 + k * 42
        f.rect(891, y, 198, 34, fill="#ffffff", stroke=hue, sw=2, rx=7); f.text(990, y + 25, s, 20, False, "middle", INK, maxw=190)
    arrow(f, [(1106, 234), (1138, 234)], hue, 3, 11)
    score_strip(f, 1142, 130, 40, hue)
    f.text(1142, 326, "Score, L × 1", 22, True, "start", INK, maxw=170)
    f.text(1142, 352, "hatched: unknown", 20, False, "start", GREY, maxw=172)
    f.end(); f.end()


def sec_pock(f):
    hue, tint = HUE["pock"]
    sec(f, "pock", "Ranking pockets", 1486, 212)
    P = [(18, 52), (34, 34), (30, 62), (52, 26), (66, 56), (80, 36), (96, 60), (108, 30), (122, 50), (130, 66), (76, 68), (46, 46)]
    steps = ["60 highest-scoring residues", "Mean-shift, σ = 4 Å, τ = 0.3", "Drop the ATP match, rank"]
    for k, label in enumerate(steps):
        cx = 220 + k * 440; bx = cx - 95
        f.rect(bx, 56, 190, 100, fill="#ffffff", stroke=hue, sw=2.5, rx=10)
        f.defs.append('<clipPath id="pk%d"><rect x="0" y="0" width="190" height="100" rx="10"/></clipPath>' % k)
        f.group("step%d" % (k + 1), bx, 56)
        f.add('<g clip-path="url(#pk%d)"><g transform="translate(10.3 -7.2) scale(1.1)">' % k)
        if k == 0:
            f.path("M" + "L".join("%s %s" % p for p in P), stroke="#bdbdbd", sw=2)
            for p in P: f.circ(p[0], p[1], 5.5, fill=hue)
        elif k == 1:
            for cx2, cy in ((38, 46), (100, 42), (118, 62)):
                f.add('<circle cx="%s" cy="%s" r="22" fill="%s" fill-opacity="0.12" stroke="%s" stroke-width="2" stroke-dasharray="5 4"/>' % (cx2, cy, hue, hue)); f.circ(cx2, cy, 4, fill=INK)
            for p in P: f.circ(p[0], p[1], 3.5, fill=hue)
        else:
            f.add('<ellipse cx="36" cy="46" rx="24" ry="24" fill="#eeeeee" stroke="#777" stroke-width="2.5" stroke-dasharray="6 4"/>')
            f.line(22, 32, 50, 60, "#777", 3); f.line(50, 32, 22, 60, "#777", 3)
            for (cx2, cy, rx, ry, n) in ((98, 40, 22, 20, 1), (116, 62, 20, 12, 2)):
                f.add('<ellipse cx="%s" cy="%s" rx="%s" ry="%s" fill="%s" fill-opacity="0.18" stroke="%s" stroke-width="2.5"/>' % (cx2, cy, rx, ry, hue, hue))
                f.circ(cx2, cy, 11, fill="#ffffff", stroke=hue, sw=2.5); f.text(cx2, cy + 7, str(n), 20, True, "middle", INK)
        f.add("</g></g>"); f.end()
        f.text(cx, 192, label, 20, False, "middle", INK, maxw=420)
        f.circ(bx, 56, 15, fill=hue); f.text(bx, 63, str(k + 1), 20, True, "middle", "#ffffff")
        if k < 2: arrow(f, [(cx + 110, 106), (cx + 330, 106)], hue, 3.5, 14)
    f.end()


def build():
    f = Fig(); hatch_def(f)
    sizes_seq, ncl, nprot = split_sizes(SPLIT["seq"])
    f.add('<rect width="%d" height="%d" fill="#ffffff"/>' % (W, H))
    sec_data(f, sizes_seq); sec_features(f); sec_net(f); sec_pock(f)
    # arrows last, in global coordinates, ending on the top edge of the next section
    arrow(f, [(SX + 660, 502), (SX + 660, 556)], HUE["data"][0], 4, 16)
    c = HUE["feat"][0]
    f.path("M%s 775 V1008 H%s" % (SX + 1172, SX + 500), stroke=c, sw=3.2)
    arrow(f, [(SX + 500, 1006), (SX + 500, 1034)], c, 3.2, 13)
    f.text(SX + 530, 1000, "per-residue features", 20, False, "start", INK, maxw=240)
    arrow(f, [(SX + 800, 1430), (SX + 800, 1484)], HUE["net"][0], 3.2, 13)
    return f, sizes_seq


def svg_text(f):
    return ('<svg xmlns="http://www.w3.org/2000/svg" width="180mm" height="%.2fmm" viewBox="0 0 %d %d" font-family="%s"><defs>%s</defs>' % (
        180 * H / W, W, H, F.FONT, "".join(f.defs))) + "".join(f.o) + "</svg>"


def check():
    f, sizes = build(); txt = svg_text(f)
    ET.fromstring(txt)
    assert not f.warn, f.warn
    assert min(f.sizes) >= F.MINFONT
    seq, ncl, n = split_sizes(SPLIT["seq"]); dom, ncl2, n2 = split_sizes(SPLIT["dom"])
    assert seq == [(8, 7, 29), (4, 8, 32), (9, 7, 28), (13, 6, 25), (10, 7, 27)], seq            # Table 2A
    assert dom == [(5, 8, 31), (8, 7, 29), (10, 7, 27), (9, 7, 28), (12, 6, 26)], dom            # Table 2B
    assert ncl == ncl2 == 35 and n == n2 == 44 and all(sum(s) == 44 for s in seq + dom)
    assert [w[1] for w in WIN] == [4, 8, 16] and [w[2] for w in WIN] == [16, 32, 64]
    m = MANU.read_text(encoding="utf-8")
    missing = [s for s in MANU_NUMBERS if s not in m]
    assert not missing, missing
    assert "The 835 entries of the chains that carry a Type 3 or Allosteric ligand" in m and "403 of these entries hold a drug-like ligand" in m
    assert "Dropout with probability 0.3" in m
    assert 1486 + 212 + 38 <= H + 1
    return f, txt, seq


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true"); ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    f, txt, seq = check()
    if a.selftest:
        print("selftest OK: valid SVG, %d text items, smallest font %d px (= %.1f pt at 180 mm), no label leaves its box; fold sizes equal Table 2A and 2B; %d manuscript numbers found"
              % (len(f.sizes), min(f.sizes), min(f.sizes) * 180 / W / 25.4 * 72, len(MANU_NUMBERS))); return
    OUT.mkdir(exist_ok=True)
    stem = OUT / "f02_framework_v3"
    paths = [stem.with_suffix(e) for e in (".svg", ".pdf", ".png")] + [OUT / "f02_framework_v3_provenance.json"]
    if not a.force and any(p.exists() for p in paths):
        sys.exit("refusing to overwrite: " + ", ".join(p.name for p in paths if p.exists()))
    paths[0].write_text(txt, encoding="utf-8")
    import f03_aurka_structure3d as T
    T.render(paths[0], paths[2], paths[1], 180 * H / W * 10)
    sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
    prov = dict(figure="Framework and data (schematic), version 3, Ou-lab workflow style", script=pathlib.Path(__file__).name, renderer="headless Microsoft Edge",
                inputs={"manuscript.md (read only; numbers checked)": dict(path=str(MANU.relative_to(ROOT)), sha256=sha(MANU)),
                        "split_sequence": dict(path=str(SPLIT["seq"].relative_to(ROOT)), sha256=sha(SPLIT["seq"])),
                        "split_domain": dict(path=str(SPLIT["dom"].relative_to(ROOT)), sha256=sha(SPLIT["dom"]))},
                numbers_checked_in_manuscript=MANU_NUMBERS, fold_sizes_test_validation_train=seq,
                style_reference="layout read from the workflow figures of CFTR_TL, CaBind_MCNN, DeepEpiIL13, MCNN_MC, NA_mCNN (viewed only; nothing copied)",
                notes=["schematic: matrices, residue states and pocket drawings are illustrations, not data", "window boxes drawn 16:32:64 for lengths 4, 8, 16", "no result numbers are drawn", "no evaluation section"])
    paths[3].write_text(json.dumps(prov, indent=1, ensure_ascii=False), encoding="utf-8"); print("written:", ", ".join(p.name for p in paths))


if __name__ == "__main__":
    main()
