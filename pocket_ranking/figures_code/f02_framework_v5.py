"""Figure 2, version 5 (Loc, 2026-12-09): version 4 with a smaller combining block (Equation 8).
Changes against v4, in the combining block only: the two S branches (s and zeta) share one row of stacked boxes (two copies of each layer);
each box names its map and its sizes ("Linear 4 -> 1,280", as in the score head), so most size labels on the wires go; the gate box keeps
one line; three plus nodes instead of four (the S node adds the two gated terms).  The block is 92 px lower.  Data collection, Feature
extraction (the S cable no longer splits), the scanning block and Ranking pockets are those of v4/v3, unchanged.
Every number is a definition from the manuscript; --selftest runs the checks of v4 (manuscript.md and the MCNN code, both read only;
250,307 parameters from the drawn shapes) on this layout.
Output (new files, never overwritten without --force): figures_out/f02_framework_v5.{svg,pdf,png} and f02_framework_v5_provenance.json.
  python -X utf8 figures_code/f02_framework_v5.py --selftest
  python -X utf8 figures_code/f02_framework_v5.py
"""
import argparse, hashlib, json, pathlib, sys
import xml.etree.ElementTree as ET
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import f02_framework as F  # noqa: E402
import f02_framework_v3 as V3  # noqa: E402
import f02_framework_v4 as V4  # noqa: E402
from f02_framework import Fig, arrow, hatch_def, split_sizes, HUE, CREAM, INK, GREY, SPLIT, MANU, OUT, ROOT  # noqa: E402
from f02_framework_v3 import sec, cmat, score_strip, mix, WIN, SX  # noqa: E402
from f02_framework_v4 import mk, wl, plus_node, sec_features, n_params, CODE, CX, FEAT_CY, MANU_NUMBERS, MANU_PHRASES, CODE_SHAPES  # noqa: E402

W = 1400
BODY = 226                                     # v4: 318; y of the scanning block inside the section
NET_Y, NET_H, GAP = 1036, BODY + 372, 58
POCK_Y = NET_Y + NET_H + GAP
H = POCK_Y + 212 + 42
ROW = {"q": 62, "g": 106, "s": 154, "a": 248}              # rows of the combining block (S: s and zeta together)
DROP = {"s": 410, "g": 370, "q": 330}                       # x of the plus node where each term joins the trunk
HX = 290                                                    # x where h goes down into the scanned matrix
R = 1110                                                    # right edge of the first box of every row
BOXV, BOXN, BOXU, BOXG = (944, R), (806, 922), (548, 736), (428, 524)   # Linear 384->32; LayerNorm; Linear 32->1,280; x gate (S row)
GATE = (440, 830, 190, 220)


def opbox(f, x01, y, label, hue, fill="#ffffff", stack=False):
    """Operation box; stack=True draws a second box behind it (two copies of the layer, one for s and one for zeta)."""
    x0, x1 = x01
    if stack: f.rect(x0 + 6, y - 23, x1 - x0, 34, fill=fill, stroke=hue, sw=2, rx=8)
    f.rect(x0, y - 17, x1 - x0, 34, fill=fill, stroke=hue, sw=2.5, rx=8)
    f.text((x0 + x1) / 2, y + (4 if "_" in label else 7), mk(label), 20, False, "middle", INK, maxw=x1 - x0 - 8)


def sec_net(f):
    hue, tint = HUE["net"]
    sec(f, "net", "Multi-window scanning", NET_Y, NET_H)
    f.group("combine", 0, 0)
    f.text(40, 66, "Element-wise sum,", 22, True, "start", INK, maxw=262)
    f.text(40, 92, "not concatenation", 22, True, "start", INK, maxw=262)
    f.text(40, 130, mk("h = a + g_1U_1s̃ + g_2U_2z̃"), 20, False, "start", INK, maxw=262)
    f.text(60, 156, mk("+ W_Gγ + W_Qq"), 20, False, "start", INK, maxw=242)
    f.text(40, 182, "(Equation 8)", 20, False, "start", GREY, maxw=262)
    f.text(40, 222, "No Boltz-2 features:", 20, False, "start", INK, maxw=262)
    f.text(40, 248, "Boltz-2 terms = 0", 20, False, "start", INK, maxw=HX - 50)
    # q and gamma: one linear map each, straight to their plus node
    for r, sym, label, turn in (("q", "q", "Linear 4 → 1,280", CX["Q"]), ("g", "γ", "Linear 5 → 1,280", CX["G"])):
        y = ROW[r]
        wl(f, (turn - SX + R) / 2, y, sym, turn - SX - R - 6)
        opbox(f, (R - 180, R), y, label, hue)
        arrow(f, [(R - 180, y), (DROP[r], y), (DROP[r], ROW["a"] - 13)], hue, 3, 11)
    # S: s and zeta through two copies of the same layers, each times its own gate
    y = ROW["s"]
    wl(f, (CX["S"] - SX + R) / 2, y, "s, ζ", CX["S"] - SX - R - 6)
    opbox(f, BOXV, y, "Linear 384 → 32", hue, stack=True)
    arrow(f, [(BOXV[0], y), (BOXN[1], y)], hue, 3, 10)
    opbox(f, BOXN, y, "LayerNorm", hue, stack=True)
    arrow(f, [(BOXN[0], y), (BOXU[1], y)], hue, 3, 11)
    wl(f, (BOXN[0] + BOXU[1]) / 2, y, "s̃, z̃", BOXN[0] - BOXU[1] - 6)
    opbox(f, BOXU, y, "Linear 32 → 1,280", hue, stack=True)
    arrow(f, [(BOXU[0], y), (BOXG[1], y)], hue, 3, 10)
    opbox(f, BOXG, y, "× g_1, g_2", hue, fill=CREAM, stack=True)
    arrow(f, [(BOXG[0], y), (DROP["s"], y), (DROP["s"], ROW["a"] - 13)], hue, 3, 11)
    gx0, gx1, gy0, gy1 = GATE
    f.rect(gx0, gy0, gx1 - gx0, gy1 - gy0, fill=CREAM, stroke=hue, sw=2.5, rx=10)
    f.text((gx0 + gx1) / 2, gy0 + 22, mk("g_1, g_2 = sigmoid(Linear[a, s̃, z̃])"), 20, False, "middle", INK, maxw=gx1 - gx0 - 10)
    gc = (BOXG[0] + BOXG[1]) / 2
    arrow(f, [(gc, gy0), (gc, ROW["s"] + 18)], hue, 2.5, 9)
    # trunk: x -> LayerNorm -> a, three plus nodes, then h goes down into the scanned matrix
    y = ROW["a"]
    wl(f, (CX["E"] - SX + R) / 2, y, "x", CX["E"] - SX - R - 6)
    opbox(f, (R - 130, R), y, "LayerNorm", hue)
    arrow(f, [(R - 130, y), (DROP["s"] + 13, y)], hue, 3, 11)
    wl(f, 900, y, "a, 1,280", 120)
    xs = [DROP[r] for r in ("s", "g", "q")]
    for x0, x1 in zip(xs, xs[1:]): f.line(x0 - 13, y, x1 + 13, y, hue, 3)
    for x in xs: plus_node(f, x, y, hue)
    arrow(f, [(DROP["q"] - 13, y), (HX, y), (HX, BODY + 64)], hue, 3, 12)
    f.text(HX - 12, BODY + 54, "h: L × 1,280", 20, True, "end", INK, maxw=200)
    f.end()
    # scanning block of v4, unchanged, moved up
    f.group("net_body", 0, BODY)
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
    arrow(f, [(SX + 660, 502), (SX + 660, 556)], HUE["data"][0], 4, 16)
    c = HUE["feat"][0]; fy = 558; x_in = SX + R; x_out = SX + 1110
    for g, r in (("Q", "q"), ("G", "g"), ("S", "s"), ("E", "a")):
        arrow(f, [(x_out, fy + FEAT_CY[g]), (CX[g], fy + FEAT_CY[g]), (CX[g], NET_Y + ROW[r]), (x_in, NET_Y + ROW[r])], c, 3.2, 12)
    f.text(CX["Q"] - 15, NET_Y - 22, "per-residue features", 20, False, "end", INK, maxw=240)
    arrow(f, [(SX + 800, NET_Y + NET_H + 2), (SX + 800, POCK_Y - 2)], HUE["net"][0], 3.2, 13)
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
    missing = [s for s in MANU_NUMBERS + MANU_PHRASES if s not in m]
    assert not missing, missing
    assert "The 835 entries of the chains that carry a Type 3 or Allosteric ligand" in m and "403 of these entries hold a drug-like ligand" in m
    assert "Dropout with probability 0.3" in m
    code = CODE.read_text(encoding="utf-8")
    assert not [s for s in CODE_SHAPES if s not in code], [s for s in CODE_SHAPES if s not in code]
    assert n_params() == 250307, n_params()
    # cables never cross; boxes of a row do not touch; terms join the trunk right to left; the gate box clears the drops and the trunk
    assert sorted(CX, key=CX.get) == ["Q", "G", "S", "E"] and ROW["q"] < ROW["g"] < ROW["s"] < ROW["a"]
    assert all(b - a >= 44 for a, b in zip(list(ROW.values()), list(ROW.values())[1:]))
    assert BOXV[0] > BOXN[1] + 20 and BOXN[0] > BOXU[1] + 60 and BOXU[0] > BOXG[1] + 20 and BOXG[0] > DROP["s"] + 13
    assert DROP["s"] > DROP["g"] > DROP["q"] > HX + 13 and GATE[0] > DROP["s"] + 13 and GATE[0] < (BOXG[0] + BOXG[1]) / 2 < GATE[1]
    assert ROW["s"] + 17 < GATE[2] and GATE[3] < ROW["a"] - 13 - 8 and R < CX["Q"] - SX - 30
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
    stem = OUT / "f02_framework_v5"
    paths = [stem.with_suffix(e) for e in (".svg", ".pdf", ".png")] + [OUT / "f02_framework_v5_provenance.json"]
    if not a.force and any(p.exists() for p in paths):
        sys.exit("refusing to overwrite: " + ", ".join(p.name for p in paths if p.exists()))
    paths[0].write_text(txt, encoding="utf-8")
    import f03_aurka_structure3d as T
    T.render(paths[0], paths[2], paths[1], 180 * H / W * 10)
    sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
    prov = dict(figure="Framework and data (schematic), version 5: v4 with a smaller combining block (Equation 8)", script=pathlib.Path(__file__).name, renderer="headless Microsoft Edge",
                inputs={"manuscript.md (read only; numbers checked)": dict(path=str(MANU.relative_to(ROOT)), sha256=sha(MANU)),
                        "e0_train_typeIV_h6.py (read only; layer shapes checked)": dict(path=str(CODE.relative_to(ROOT)), sha256=sha(CODE)),
                        "split_sequence": dict(path=str(SPLIT["seq"].relative_to(ROOT)), sha256=sha(SPLIT["seq"])),
                        "split_domain": dict(path=str(SPLIT["dom"].relative_to(ROOT)), sha256=sha(SPLIT["dom"]))},
                numbers_checked_in_manuscript=MANU_NUMBERS, phrases_checked_in_manuscript=MANU_PHRASES, layer_shapes_checked_in_code=CODE_SHAPES,
                parameters_from_drawn_shapes=n_params(), fold_sizes_test_validation_train=seq,
                style_reference="layout of v4; combining block made smaller (S branches stacked, sizes inside the boxes, one-line gate)",
                notes=["schematic: matrices, residue states and pocket drawings are illustrations, not data", "window boxes drawn 16:32:64 for lengths 4, 8, 16",
                       "combining block: sizes are numbers per residue; the five terms of Equation 8 are added, not concatenated; stacked boxes are two copies of a layer (s and zeta)",
                       "no result numbers are drawn", "no evaluation section"])
    paths[3].write_text(json.dumps(prov, indent=1, ensure_ascii=False), encoding="utf-8"); print("written:", ", ".join(p.name for p in paths))


if __name__ == "__main__":
    main()
