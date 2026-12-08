"""Figure 2, version 4 (Loc, 2026-12-08): version 3 plus a block that shows how the four inputs become L x 1,280 (Equation 8).
In v3 the four feature matrices met in one line labelled "ESM-2 + S (gated) + G + Q -> L x 1,280", which reads as concatenation (2,057
numbers).  Here each group leaves the feature section on its own line (S splits into s and zeta), passes its own layers (LayerNorm, Linear
V, LayerNorm, Linear U, gate; Linear W_G; Linear W_Q), and every term, 1,280 numbers per residue, is ADDED to a = LayerNorm(x) on one trunk
of plus nodes; the gate box gives the two gates (one number each per residue).  The rows run right to left (snake: features end on the
right, the scanning starts on the left).  Data collection, the scanning block and Ranking pockets are drawn by v3 (imported, unchanged).
Every number is a definition from the manuscript; --selftest checks them against manuscript.md (read only), the layer shapes against
pocket_ranking/tools/e0_train_typeIV_h6.py (MCNN, read only; with G = 5 the shapes add up to the 250,307 parameters), the fold sizes, and
that no label leaves its box.  Matrices, residue states and pocket drawings are illustrations, not data.
Output (new files, never overwritten without --force): figures_out/f02_framework_v4.{svg,pdf,png} and f02_framework_v4_provenance.json.
  python -X utf8 figures_code/f02_framework_v4.py --selftest
  python -X utf8 figures_code/f02_framework_v4.py
"""
import argparse, hashlib, json, pathlib, re, sys
import xml.etree.ElementTree as ET
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import f02_framework as F  # noqa: E402
import f02_framework_v3 as V3  # noqa: E402
from f02_framework import Fig, arrow, hatch_def, split_sizes, HUE, CREAM, INK, GREY, SPLIT, MANU, OUT, ROOT  # noqa: E402
from f02_framework_v3 import sec, cmat, chips, frozen_box, cellgrid, structure_icon, score_strip, mix, WIN, SX  # noqa: E402

W = 1400
NET_Y, NET_H, GAP = 1036, 690, 58
POCK_Y = NET_Y + NET_H + GAP                  # v3 had 1486
H = POCK_Y + 212 + 42
CODE = ROOT / "pocket_ranking" / "tools" / "e0_train_typeIV_h6.py"
# cables, global x: the group whose matrix is lowest turns first, so the four lines never cross (rows in the network run q, gamma, zeta, s, a)
CX = {"Q": 1200, "G": 1230, "S": 1260, "E": 1290}
FEAT_CY = {"E": 78, "S": 176, "G": 266, "Q": 356}                 # rows of the feature matrices, feature-section coordinates
ROW = {"q": 72, "g": 118, "z": 164, "s": 284, "a": 340}           # rows of the combining block, network-section coordinates
DROP = {"s": 455, "z": 410, "g": 365, "q": 320}                   # x of the plus node where each term joins the trunk
BOX1, BOX2, BOX3, GBOX = (970, 1090), (825, 945), (615, 735), (488, 542)   # Linear V / W or LayerNorm(x); LayerNorm; Linear U; x gate
MANU_NUMBERS = V3.MANU_NUMBERS + ["32 numbers each", "1,280 × 32", "64 numbers", "(five numbers)", "the four numbers", "4 numbers pe"]
MANU_PHRASES = ["LayerNorm(", "sigmoid of a linear map of the concatenation of", "without a gate", "(8)", "depthwise",
                "A protein for which Boltz-2 gives no features receives a flag that sets the Boltz-2 terms of the network to zero"]
CODE_SHAPES = ["nn.Linear(384, 32)", "nn.LayerNorm(32)", "nn.Linear(32, d)", "nn.Linear(d + 64, 2)", "torch.sigmoid(self.gate(torch.cat([h, st, zt], -1)))",
               "h = h + on * (g[..., :1] * self.U1(st) + g[..., 1:] * self.U2(zt))", "nn.Linear(d_g, d)", "nn.Linear(4, d)", "nn.Linear(d, 64)", "groups=d"]


def mk(s):
    """'W_G' -> W with subscript G (tspan with dy, so it renders the same in Edge and in editors)."""
    out, down = [], False
    for tok in re.split(r"(_.)", s):
        if not tok: continue
        if tok[0] == "_":
            out.append('<tspan dy="%d" font-size="16">%s</tspan>' % (0 if down else 5, tok[1])); down = True
        elif down:
            out.append('<tspan dy="-5">%s</tspan>' % tok); down = False
        else:
            out.append(tok)
    return "".join(out)


def opbox(f, x01, y, label, hue, fill="#ffffff"):
    x0, x1 = x01
    f.rect(x0, y - 17, x1 - x0, 34, fill=fill, stroke=hue, sw=2.5, rx=8)
    f.text((x0 + x1) / 2, y + (4 if "_" in label else 7), mk(label), 20, False, "middle", INK, maxw=x1 - x0 - 8)   # a subscript needs room above the border


def wl(f, x, y, s, room):
    """Size label on a wire, above it."""
    f.text(x, y - 9, mk(s), 20, False, "middle", INK, maxw=room)


def plus_node(f, x, y, hue, r=13):
    f.circ(x, y, r, fill="#ffffff", stroke=hue, sw=2.5)
    f.line(x - 7, y, x + 7, y, INK, 2.5); f.line(x, y - 7, x, y + 7, INK, 2.5)


def sec_features(f):
    """v3 feature section without the bracket that joined the four matrices into one line (the cables are drawn in build)."""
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
    rows = [("ESM-2", FEAT_CY["E"], [6], "L × 1,280"), ("S", FEAT_CY["S"], [6], "L × (384 + 384)"), ("G", FEAT_CY["G"], [2], "L × 5"), ("Q", FEAT_CY["Q"], [2], "L × 4")]
    for k, (name, cy, bands, dim) in enumerate(rows):
        tot = sum(bands) * 14; y = cy - tot / 2
        for n in bands:
            cmat(f, 720, y, n, hue, 1.3 * k + 0.4 * n); y += n * 14
        for j, ch_ in enumerate("MESNYT" if k == 0 else ""):
            f.text(720 + j * 28 + 14, cy - tot / 2 - 6, ch_, 20, True, "middle", INK)
        f.text(720 + 168 + 14, cy + 7, name + ": " + dim, 20, True, "start", INK, maxw=206)
        arrow(f, [(628 if k == 0 else 648, cy), (716, cy)], hue, 3, 11)
    f.end()


def sec_net(f):
    hue, tint = HUE["net"]
    sec(f, "net", "Multi-window scanning", NET_Y, NET_H)
    # combining block (Equation 8): rows run right to left, each term joins the trunk a at its own plus node
    f.group("combine", 0, 0)
    f.text(40, 70, "Element-wise sum,", 22, True, "start", INK, maxw=262)
    f.text(40, 98, "not concatenation", 22, True, "start", INK, maxw=262)
    f.text(40, 142, mk("h = a + g_1U_1s̃ + g_2U_2z̃"), 20, False, "start", INK, maxw=262)
    f.text(60, 170, mk("+ W_Gγ + W_Qq"), 20, False, "start", INK, maxw=242)
    f.text(40, 198, "(Equation 8)", 20, False, "start", GREY, maxw=262)
    f.text(40, 246, "No Boltz-2 features:", 20, False, "start", INK, maxw=262)
    f.text(40, 272, "Boltz-2 terms = 0", 20, False, "start", INK, maxw=262)
    for r, (box, size) in (("q", ("Linear W_Q", "q, 4")), ("g", ("Linear W_G", "γ, 5"))):
        y = ROW[r]; turn = CX["Q" if r == "q" else "G"] - SX
        wl(f, (turn + BOX1[1]) / 2, y, size, turn - BOX1[1] - 6)
        opbox(f, BOX1, y, box, hue)
        wl(f, 925, y, "1,280", 100)
        arrow(f, [(BOX1[0], y), (DROP[r], y), (DROP[r], ROW["a"] - 13)], hue, 3, 11)
    for r, k, inp, mid in (("z", "2", "ζ, 384", "z̃, 32"), ("s", "1", "s, 384", "s̃, 32")):
        y = ROW[r]; turn = CX["S"] - SX
        wl(f, (turn + BOX1[1]) / 2, y, inp, turn - BOX1[1] - 6)
        opbox(f, BOX1, y, "Linear V_" + k, hue)
        arrow(f, [(BOX1[0], y), (BOX2[1], y)], hue, 3, 10)
        opbox(f, BOX2, y, "LayerNorm", hue)
        arrow(f, [(BOX2[0], y), (BOX3[1], y)], hue, 3, 11)
        wl(f, (BOX2[0] + BOX3[1]) / 2, y, mid, BOX2[0] - BOX3[1] - 6)
        opbox(f, BOX3, y, "Linear U_" + k, hue)
        arrow(f, [(BOX3[0], y), (GBOX[1], y)], hue, 3, 11)
        wl(f, (BOX3[0] + GBOX[1]) / 2, y, "1,280", BOX3[0] - GBOX[1] - 6)
        f.rect(GBOX[0], y - 15, GBOX[1] - GBOX[0], 30, fill=CREAM, stroke=hue, sw=2.5, rx=8)
        f.text((GBOX[0] + GBOX[1]) / 2, y + 4, mk("× g_" + k), 20, False, "middle", INK, maxw=GBOX[1] - GBOX[0] - 4)
        arrow(f, [(GBOX[0], y), (DROP[r], y), (DROP[r], ROW["a"] - 13)], hue, 3, 11)
    # gate: between the two S rows, feeding the two "x g" boxes
    gx0, gx1, gy0, gy1 = 440, 830, 196, 250
    f.rect(gx0, gy0, gx1 - gx0, gy1 - gy0, fill=CREAM, stroke=hue, sw=2.5, rx=10)
    f.text((gx0 + gx1) / 2, gy0 + 23, mk("g_1, g_2 = sigmoid(Linear[a, s̃, z̃])"), 20, False, "middle", INK, maxw=gx1 - gx0 - 10)
    f.text((gx0 + gx1) / 2, gy0 + 47, "one number each per residue", 20, False, "middle", INK, maxw=gx1 - gx0 - 10)
    gc = (GBOX[0] + GBOX[1]) / 2
    arrow(f, [(gc, gy0), (gc, ROW["z"] + 16)], hue, 2.5, 9)
    arrow(f, [(gc, gy1), (gc, ROW["s"] - 16)], hue, 2.5, 9)
    # trunk: x -> LayerNorm -> a, then the four plus nodes, then h goes down into the scanned matrix
    y = ROW["a"]; turn = CX["E"] - SX
    wl(f, (turn + BOX1[1]) / 2, y, "x, 1,280", turn - BOX1[1] - 6)
    opbox(f, BOX1, y, "LayerNorm", hue)
    arrow(f, [(BOX1[0], y), (DROP["s"] + 13, y)], hue, 3, 11)
    wl(f, 720, y, "a, 1,280", 140)
    xs = [DROP[r] for r in ("s", "z", "g", "q")]
    for x0, x1 in zip(xs, xs[1:]): f.line(x0 - 13, y, x1 + 13, y, hue, 3)
    for x in xs: plus_node(f, x, y, hue)
    arrow(f, [(DROP["q"] - 13, y), (270, y), (270, 382)], hue, 3, 12)
    f.text(258, 372, "h: L × 1,280", 20, True, "end", INK, maxw=200)
    f.end()
    # scanning block of v3, moved down, with the parameter pill beside the head and the names m, z of Equations 6 and 7
    f.group("net_body", 0, 318)
    f.rect(860, 66, 290, 36, fill=CREAM, stroke=hue, sw=2.5, rx=18); f.text(1005, 91, "250,307 parameters", 20, False, "middle", INK, maxw=280)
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
    f.text(588, 226, "depthwise conv,", 20, False, "start", INK, maxw=200)
    f.text(588, 252, "then GELU", 20, False, "start", INK, maxw=200)
    f.circ(690, 322, 22, fill="#ffffff", stroke=hue, sw=3); f.text(690, 329, "avg", 20, False, "middle", INK)
    arrow(f, [(712, 322), (776, 322)], hue, 3, 11); f.text(744, 312, "m", 20, False, "middle", INK, italic=True)
    f.circ(800, 322, 22, fill="#ffffff", stroke=hue, sw=3); f.text(800, 332, "+", 26, True, "middle", INK)
    f.path("M570 101 H800 V280", stroke=hue, sw=3, dash="9 6"); arrow(f, [(800, 282), (800, 298)], hue, 3, 12)
    f.text(640, 88, "residual", 20, False, "start", INK, italic=True, maxw=140)
    arrow(f, [(824, 322), (873, 322)], hue, 3, 11); f.text(848, 312, "z", 20, False, "middle", INK, italic=True)
    f.rect(875, 124, 230, 220, fill=CREAM, stroke=hue, sw=3, rx=14)
    f.text(891, 154, "Score head", 22, True, "start", INK, maxw=200)
    for k, s in enumerate(["Linear 1,280 → 64", "GELU, dropout 0.3", "Linear 64 → 1", "Sigmoid"]):
        yy = 170 + k * 42
        f.rect(891, yy, 198, 34, fill="#ffffff", stroke=hue, sw=2, rx=7); f.text(990, yy + 25, s, 20, False, "middle", INK, maxw=190)
    arrow(f, [(1106, 234), (1138, 234)], hue, 3, 11)
    score_strip(f, 1142, 130, 40, hue)
    f.text(1142, 326, "Score, L × 1", 22, True, "start", INK, maxw=170)
    f.text(1142, 352, "hatched: unknown", 20, False, "start", GREY, maxw=172)
    f.end(); f.end()


def build():
    f = Fig(); hatch_def(f)
    sizes_seq, ncl, nprot = split_sizes(SPLIT["seq"])
    f.add('<rect width="%d" height="%d" fill="#ffffff"/>' % (W, H))
    V3.sec_data(f, sizes_seq); sec_features(f); sec_net(f)
    f.add('<g id="pock_shift" transform="translate(0 %d)">' % (POCK_Y - 1486)); V3.sec_pock(f); f.add("</g>")
    # arrows last, in global coordinates
    arrow(f, [(SX + 660, 502), (SX + 660, 556)], HUE["data"][0], 4, 16)
    c = HUE["feat"][0]; fy = 558; x_in = SX + BOX1[1]; x_out = SX + 1110
    for g, rows in (("Q", ["q"]), ("G", ["g"]), ("S", ["z", "s"]), ("E", ["a"])):
        arrow(f, [(x_out, fy + FEAT_CY[g]), (CX[g], fy + FEAT_CY[g]), (CX[g], NET_Y + ROW[rows[0]]), (x_in, NET_Y + ROW[rows[0]])], c, 3.2, 12)
        if len(rows) == 2:
            f.circ(CX[g], NET_Y + ROW[rows[0]], 5.5, fill=c)
            arrow(f, [(CX[g], NET_Y + ROW[rows[0]]), (CX[g], NET_Y + ROW[rows[1]]), (x_in, NET_Y + ROW[rows[1]])], c, 3.2, 12)
    f.text(CX["Q"] - 15, NET_Y - 22, "per-residue features", 20, False, "end", INK, maxw=240)
    arrow(f, [(SX + 800, NET_Y + NET_H + 2), (SX + 800, POCK_Y - 2)], HUE["net"][0], 3.2, 13)
    return f, sizes_seq


def svg_text(f):
    return ('<svg xmlns="http://www.w3.org/2000/svg" width="180mm" height="%.2fmm" viewBox="0 0 %d %d" font-family="%s"><defs>%s</defs>' % (
        180 * H / W, W, H, F.FONT, "".join(f.defs))) + "".join(f.o) + "</svg>"


def n_params(d=1280, d_s=384, d_t=32, d_g=5, d_q=4, windows=(4, 8, 16), d_h=64):
    """Parameter count of DeepCoF-MCNN from the layer shapes drawn in the figure (same layers as MCNN in e0_train_typeIV_h6.py)."""
    lin = lambda i, o: i * o + o
    return (2 * d + 2 * (lin(d_s, d_t) + 2 * d_t + lin(d_t, d)) + lin(d + 2 * d_t, 2) + lin(d_g, d) + lin(d_q, d)
            + sum(k * d + d for k in windows) + lin(d, d_h) + lin(d_h, 1))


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
    missing = [s for s in MANU_NUMBERS + MANU_PHRASES if s not in m]
    assert not missing, missing
    assert "The 835 entries of the chains that carry a Type 3 or Allosteric ligand" in m and "403 of these entries hold a drug-like ligand" in m
    assert "Dropout with probability 0.3" in m
    code = CODE.read_text(encoding="utf-8")
    assert not [s for s in CODE_SHAPES if s not in code], [s for s in CODE_SHAPES if s not in code]
    assert n_params() == 250307, n_params()                     # G = 5 numbers, s~ and z~ = 32, gate 2 outputs, head 64
    # cables: lowest feature row turns first, so the lines never cross; terms join the trunk from right to left in Equation 8 order
    assert sorted(CX, key=CX.get) == ["Q", "G", "S", "E"] and ROW["q"] < ROW["g"] < ROW["z"] < ROW["s"] < ROW["a"]
    assert DROP["s"] > DROP["z"] > DROP["g"] > DROP["q"] > 270 + 13 and 440 > DROP["z"] + 13
    assert POCK_Y + 212 + 38 <= H + 1
    return f, txt, seq


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true"); ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    f, txt, seq = check()
    if a.selftest:
        print("selftest OK: valid SVG %dx%d, %d text items, smallest font %d px (= %.1f pt at 180 mm; subscripts 16 px), no label leaves its box; fold sizes equal Table 2A and 2B; "
              "%d manuscript numbers and %d phrases found; %d layer shapes found in the code; parameters from the drawn shapes = %d"
              % (W, H, len(f.sizes), min(f.sizes), min(f.sizes) * 180 / W / 25.4 * 72, len(MANU_NUMBERS), len(MANU_PHRASES), len(CODE_SHAPES), n_params())); return
    OUT.mkdir(exist_ok=True)
    stem = OUT / "f02_framework_v4"
    paths = [stem.with_suffix(e) for e in (".svg", ".pdf", ".png")] + [OUT / "f02_framework_v4_provenance.json"]
    if not a.force and any(p.exists() for p in paths):
        sys.exit("refusing to overwrite: " + ", ".join(p.name for p in paths if p.exists()))
    paths[0].write_text(txt, encoding="utf-8")
    import f03_aurka_structure3d as T
    T.render(paths[0], paths[2], paths[1], 180 * H / W * 10)
    sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
    prov = dict(figure="Framework and data (schematic), version 4: v3 plus the combining block of Equation 8", script=pathlib.Path(__file__).name, renderer="headless Microsoft Edge",
                inputs={"manuscript.md (read only; numbers checked)": dict(path=str(MANU.relative_to(ROOT)), sha256=sha(MANU)),
                        "e0_train_typeIV_h6.py (read only; layer shapes checked)": dict(path=str(CODE.relative_to(ROOT)), sha256=sha(CODE)),
                        "split_sequence": dict(path=str(SPLIT["seq"].relative_to(ROOT)), sha256=sha(SPLIT["seq"])),
                        "split_domain": dict(path=str(SPLIT["dom"].relative_to(ROOT)), sha256=sha(SPLIT["dom"]))},
                numbers_checked_in_manuscript=MANU_NUMBERS, phrases_checked_in_manuscript=MANU_PHRASES, layer_shapes_checked_in_code=CODE_SHAPES,
                parameters_from_drawn_shapes=n_params(), fold_sizes_test_validation_train=seq,
                style_reference="layout of v3 (Ou-lab workflow style); combining block added",
                notes=["schematic: matrices, residue states and pocket drawings are illustrations, not data", "window boxes drawn 16:32:64 for lengths 4, 8, 16",
                       "combining block: sizes are numbers per residue; the five terms of Equation 8 are added, not concatenated", "no result numbers are drawn", "no evaluation section"])
    paths[3].write_text(json.dumps(prov, indent=1, ensure_ascii=False), encoding="utf-8"); print("written:", ", ".join(p.name for p in paths))


if __name__ == "__main__":
    main()
