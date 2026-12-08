"""Figure 2, version 6 (Loc, 2026-12-09): version 5 drawn at overview level.
Loc: "rut gon nua, khong can de y cai tieu tiet dung linear nao, ca o phan score head -> icon de cham diem thoi"; "thu gon tong quat thoi".
Combining block: each feature group has one box (ESM-2: LayerNorm; S: to 1,280, gated; G, Q: to 1,280) and the four lines meet in one
sum node, then h goes into the scanned matrix; which linear maps are used (sizes 32, U, V, W) is left to Section 2.5.  Score head: one
icon (a sigmoid curve) instead of its four layers.  Data collection, Feature extraction, the scanning windows and Ranking pockets are
those of v5/v4/v3, unchanged.  Every number is a definition from the manuscript; --selftest checks them against manuscript.md (read
only).  No parameter count is drawn (Loc, 2026-12-09: "xoa cai so parametter di").
Output (new files, never overwritten without --force): figures_out/f02_framework_v6.{svg,pdf,png} and f02_framework_v6_provenance.json.
  python -X utf8 figures_code/f02_framework_v6.py --selftest
  python -X utf8 figures_code/f02_framework_v6.py
"""
import argparse, hashlib, json, math, pathlib, sys
import xml.etree.ElementTree as ET
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import f02_framework as F  # noqa: E402
import f02_framework_v3 as V3  # noqa: E402
from f02_framework import Fig, arrow, hatch_def, split_sizes, HUE, CREAM, INK, GREY, SPLIT, MANU, OUT, ROOT  # noqa: E402
from f02_framework_v3 import sec, cmat, mix, WIN, SX  # noqa: E402
from f02_framework_v4 import sec_features, CX, FEAT_CY  # noqa: E402
from f02_framework_v5 import opbox  # noqa: E402

W = 1400
BODY = 148                                     # v5: 226, v4: 318; y of the scanning block inside the section
NET_Y, NET_H, GAP = 1036, BODY + 372, 58
POCK_Y = NET_Y + NET_H + GAP
H = POCK_Y + 212 + 42
ROW = {"q": 58, "g": 100, "s": 142, "a": 184}             # one row per feature group (Q, G, S, ESM-2)
R, BW = 1110, 170                                         # right edge and width of the box of every row
SUM, SR, XB = (820, 121), 30, 876                          # sum node centre and radius; x where the lines bend towards it
HX = 300                                                   # x where h goes down into the scanned matrix
BOX = {"q": "to 1,280", "g": "to 1,280", "s": "to 1,280, gated", "a": "LayerNorm"}
WIRE = {"q": ("Q", "Q"), "g": ("G", "G"), "s": ("S", "S"), "a": ("E", "ESM-2")}
MANU_NUMBERS = [s for s in V3.MANU_NUMBERS if s != "250,307"] + ["(five numbers)", "the four numbers"]
MANU_PHRASES = ["LayerNorm(", "S enters through two gated terms", "without a gate", "(8)", "depthwise",
                "A protein for which Boltz-2 gives no features receives a flag that sets the Boltz-2 terms of the network to zero"]


def sec_net(f):
    hue, tint = HUE["net"]
    sec(f, "net", "Multi-window scanning", NET_Y, NET_H)
    f.group("combine", 0, 0)
    f.text(40, 66, "Element-wise sum,", 22, True, "start", INK, maxw=262)
    f.text(40, 92, "not concatenation", 22, True, "start", INK, maxw=262)
    f.text(40, 120, "(Equation 8)", 20, False, "start", GREY, maxw=HX - 50)
    f.text(40, 160, "No Boltz-2 features:", 20, False, "start", INK, maxw=HX - 50)
    f.text(40, 186, "Boltz-2 terms = 0", 20, False, "start", INK, maxw=HX - 50)
    cx, cy = SUM
    for r in ("q", "g", "s", "a"):
        y = ROW[r]; key, name = WIRE[r]; turn = CX[key] - SX
        f.text((turn + R) / 2, y - 9, name, 20, False, "middle", INK, maxw=turn - R - 6)
        opbox(f, (R - BW, R), y, BOX[r], hue, fill=CREAM if r == "s" else "#ffffff")
        dx, dy = cx - XB, cy - y; d = math.hypot(dx, dy)
        arrow(f, [(R - BW, y), (XB, y), (cx - dx / d * (SR + 2), cy - dy / d * (SR + 2))], hue, 3, 10)
    f.circ(cx, cy, SR, fill="#ffffff", stroke=hue, sw=3)
    f.line(cx - 14, cy, cx + 14, cy, INK, 3.5); f.line(cx, cy - 14, cx, cy + 14, INK, 3.5)
    arrow(f, [(cx - SR, cy), (HX, cy), (HX, BODY + 64)], hue, 3, 12)
    f.text((HX + cx - SR) / 2, cy - 10, "h: L × 1,280", 20, True, "middle", INK, maxw=cx - SR - HX - 20)
    f.end()
    # scanning block of v5, unchanged except the score head (one icon)
    f.group("net_body", 0, BODY)
    cw = 16.5
    cmat(f, 40, 66, 5, hue, 1.1, cols=32, cw=cw, ch=14)
    for (col, n, wd), c0 in zip(WIN, (1, 7, 16)):
        x, w = 40 + c0 * cw, n * cw; xc = x + w / 2; bwid = n * 14 - 2; x0 = xc - bwid / 2
        f.add('<polygon points="%s,136 %s,136 %s,196 %s,196" fill="%s" fill-opacity="0.16" stroke="%s" stroke-width="1.8" stroke-opacity="0.6"/>' % (x, x + w, x0 + bwid, x0, col, col))
        f.rect(x, 66, w, 70, fill=col, stroke=col, sw=3.5, extra='fill-opacity="0.10"')
        for i in range(n): f.rect(x0 + i * 14, 196, 12, 60, fill=mix(col, 0.62), stroke=col, sw=1.6)
        for rr in (1, 2, 3): f.line(x0, 196 + rr * 15, x0 + bwid, 196 + rr * 15, "#ffffff", 1.6)
        f.text(xc, 284, "window %d" % n, 20, True, "middle", INK, maxw=112)
        f.line(xc, 292, xc, 322, col, 3); f.line(xc, 322, 668, 322, col, 3)
    f.text(588, 226, "depthwise conv,", 20, False, "start", INK, maxw=200)
    f.text(588, 252, "then GELU", 20, False, "start", INK, maxw=200)
    f.circ(690, 322, 22, fill="#ffffff", stroke=hue, sw=3); f.text(690, 329, "avg", 20, False, "middle", INK)
    arrow(f, [(712, 322), (776, 322)], hue, 3, 11); f.text(744, 312, "m", 20, False, "middle", INK, italic=True)
    f.circ(800, 322, 22, fill="#ffffff", stroke=hue, sw=3); f.text(800, 332, "+", 26, True, "middle", INK)
    f.path("M570 101 H800 V280", stroke=hue, sw=3, dash="9 6"); arrow(f, [(800, 282), (800, 298)], hue, 3, 12)
    f.text(640, 88, "residual", 20, False, "start", INK, italic=True, maxw=140)
    arrow(f, [(824, 322), (873, 322)], hue, 3, 11); f.text(848, 312, "z", 20, False, "middle", INK, italic=True)
    # score head: one icon, a sigmoid curve from 0 to 1
    hx0, hx1, hy0, hy1 = 875, 1065, 150, 344
    f.rect(hx0, hy0, hx1 - hx0, hy1 - hy0, fill=CREAM, stroke=hue, sw=3, rx=14)
    f.text((hx0 + hx1) / 2, hy0 + 32, "Score head", 22, True, "middle", INK, maxw=hx1 - hx0 - 16)
    ax0, ax1, ay0, ay1 = hx0 + 30, hx1 - 24, hy0 + 62, hy1 - 26
    f.path("M%s %s V%s H%s" % (ax0, ay0, ay1, ax1), stroke=GREY, sw=2.5)
    f.path("M%s %s H%s" % (ax0, ay0 + 8, ax1), stroke=GREY, sw=1.5, dash="5 5")
    lo, hi, n = ay1 - 8, ay0 + 8, 40
    pts = [(ax0 + 6 + (ax1 - ax0 - 12) * k / n, lo + (hi - lo) / (1 + math.exp(-10 * (k / n - 0.5)))) for k in range(n + 1)]
    f.path("M" + " L".join("%.1f %.1f" % q for q in pts), stroke=hue, sw=4.5)
    # score strip of v3 without the hatched (unknown) cell; top level with the head, its label ends at the head's bottom
    sx, sy0, sy1 = 1160, hy0, hy1 - 32
    shade = [0.15, 0.2, 0.3, 0.2, 0.55, 0.85, 0.7, 0.3, 0.15, 0.25, 0.45, 0.2]
    f.defs.append('<linearGradient id="scoreg" x1="0" y1="0" x2="0" y2="1">%s</linearGradient>' % "".join(
        '<stop offset="%.3f" stop-color="%s"/>' % ((k + 0.5) / 12, mix(hue, 1 - (0.12 + 0.8 * v))) for k, v in enumerate(shade)))
    f.rect(sx, sy0, 40, sy1 - sy0, fill="url(#scoreg)", stroke=hue, sw=2, rx=3)
    arrow(f, [(hx1 + 1, (sy0 + sy1) / 2), (sx - 4, (sy0 + sy1) / 2)], hue, 3, 11)
    f.text(sx + 20, hy1 - 6, "Score, L × 1", 22, True, "middle", INK, maxw=180)
    f.end(); f.end()


def build():
    f = Fig(); hatch_def(f)
    sizes_seq, ncl, nprot = split_sizes(SPLIT["seq"])
    f.add('<rect width="%d" height="%d" fill="#ffffff"/>' % (W, H))
    V3.sec_data(f, sizes_seq); sec_features(f); sec_net(f)
    f.add('<g id="pock_shift" transform="translate(0 %d)">' % (POCK_Y - 1486)); V3.sec_pock(f); f.add("</g>")
    arrow(f, [(SX + 660, 502), (SX + 660, 556)], HUE["data"][0], 4, 16)
    c = HUE["feat"][0]; fy = 558; x_in = SX + R; x_out = SX + 1110
    for r, (g, name) in WIRE.items():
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
    # cables never cross; rows do not touch; the four lines reach the sum node in row order, their heads apart; h clears the left text
    ys = [ROW[r] for r in ("q", "g", "s", "a")]
    assert sorted(CX, key=CX.get) == ["Q", "G", "S", "E"] and ys == sorted(ys) and min(b - a for a, b in zip(ys, ys[1:])) >= 40
    ang = [math.atan2(SUM[1] - y, SUM[0] - XB) for y in ys]
    assert min(abs(a - b) for a, b in zip(ang, ang[1:])) * (SR + 2) >= 14, ang
    assert SUM[0] - SR > HX + 40 and XB > SUM[0] + SR + 20 and R - BW > XB + 60 and R < CX["Q"] - SX - 30
    assert BODY + 66 >= ROW["a"] + 16 + 12 and BODY + 66 >= 186 + 10 and POCK_Y + 212 + 38 <= H + 1
    return f, txt, seq


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true"); ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    f, txt, seq = check()
    if a.selftest:
        print("selftest OK: valid SVG %dx%d, %d text items, smallest font %d px (= %.1f pt at 180 mm), no label leaves its box; fold sizes equal Table 2A and 2B; "
              "%d manuscript numbers and %d phrases found; no parameter count drawn"
              % (W, H, len(f.sizes), min(f.sizes), min(f.sizes) * 180 / W / 25.4 * 72, len(MANU_NUMBERS), len(MANU_PHRASES))); return
    OUT.mkdir(exist_ok=True)
    stem = OUT / "f02_framework_v6"
    paths = [stem.with_suffix(e) for e in (".svg", ".pdf", ".png")] + [OUT / "f02_framework_v6_provenance.json"]
    if not a.force and any(p.exists() for p in paths):
        sys.exit("refusing to overwrite: " + ", ".join(p.name for p in paths if p.exists()))
    paths[0].write_text(txt, encoding="utf-8")
    import f03_aurka_structure3d as T
    T.render(paths[0], paths[2], paths[1], 180 * H / W * 10)
    sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
    prov = dict(figure="Framework and data (schematic), version 6: overview-level combining block and score head", script=pathlib.Path(__file__).name, renderer="headless Microsoft Edge",
                inputs={"manuscript.md (read only; numbers checked)": dict(path=str(MANU.relative_to(ROOT)), sha256=sha(MANU)),
                        "split_sequence": dict(path=str(SPLIT["seq"].relative_to(ROOT)), sha256=sha(SPLIT["seq"])),
                        "split_domain": dict(path=str(SPLIT["dom"].relative_to(ROOT)), sha256=sha(SPLIT["dom"]))},
                numbers_checked_in_manuscript=MANU_NUMBERS, phrases_checked_in_manuscript=MANU_PHRASES,
                fold_sizes_test_validation_train=seq,
                style_reference="layout of v5; combining block and score head at overview level (Loc, 2026-12-09)",
                notes=["schematic: matrices, residue states and pocket drawings are illustrations, not data", "window boxes drawn 16:32:64 for lengths 4, 8, 16",
                       "combining block: each group is brought to 1,280 numbers per residue and the four are added (Equation 8); the maps themselves are in Section 2.5",
                       "score head drawn as a sigmoid icon; its layers are in Equation 2", "no result numbers and no parameter count are drawn", "no evaluation section"])
    paths[3].write_text(json.dumps(prov, indent=1, ensure_ascii=False), encoding="utf-8"); print("written:", ", ".join(p.name for p in paths))


if __name__ == "__main__":
    main()
