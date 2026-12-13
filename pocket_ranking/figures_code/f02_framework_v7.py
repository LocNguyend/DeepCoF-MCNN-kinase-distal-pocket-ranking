"""Figure 2, version 7 (Loc, 2026-12-09): version 6 plus a band that says what each Boltz-2 group holds.
Loc: "Figure 2 ... cần thêm giải thích đoạn S, G, Q cho mỗi con số và tên feature không biết nó lấy những thông tin gì -> thêm icon hoặc giải thích".
The band sits between Feature extraction and Multi-window scanning, with one card per group (S, G, Q): its size, what each number is, and an icon.
S: 384 numbers of the single representation s and 384 of the summary of the pair representation z (mean of row i, mean of column i, diagonal entry).
G: five numbers read from the predicted apo structure (confidence, neighbours within 10 A, solvent accessibility, distance to the ATP pocket, position in the chain).
Q: four numbers, the contact frequency of probe fragments (within 4.0 A, share of three samples; alone and with ADP; mean and maximum over three fragments).
Everything else is version 6 (imported; its sizes are moved down by the height of the band).  Every definition is checked against manuscript.md (read only).
Icons are schematic and carry no data.  The figure is taller than v6 (about 290 mm at 180 mm width); a journal page may need the band as a separate panel.
Output (new files): figures_out/f02_framework_v7.{svg,pdf,png} and f02_framework_v7_provenance.json.
  python -X utf8 figures_code/f02_framework_v7.py --selftest
  python -X utf8 figures_code/f02_framework_v7.py
"""
import argparse, hashlib, json, math, pathlib, sys
import xml.etree.ElementTree as ET
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import f02_framework as F  # noqa: E402
import f02_framework_v3 as V3  # noqa: E402
import f02_framework_v6 as V6  # noqa: E402
from f02_framework import Fig, arrow, hatch_def, split_sizes, HUE, CREAM, INK, GREY, SPLIT, MANU, OUT, ROOT  # noqa: E402
from f02_framework_v3 import sec, mix, SX  # noqa: E402
from f02_framework_v4 import sec_features, CX, FEAT_CY  # noqa: E402

W = 1400
BAND_Y, BAND_H = 1036, 340
GAP = 58
DY = BAND_H + GAP                                     # everything of v6 from the scanning section on moves down by this
NET_Y = V6.NET_Y + DY; POCK_Y = V6.POCK_Y + DY; H = V6.H + DY
CARD_W, CARD_H, CARD_GAP, CARD_Y = 356, 262, 16, 52
CARDS = (
    ("S", "Boltz-2 states", "L × (384 + 384)", ["384: single state of residue", "384: summary of its pairs:", "  row mean, column mean,", "  and diagonal"]),
    ("G", "Apo structure", "L × 5", ["confidence in the residue", "neighbours within 10 Å", "solvent exposure", "distance to the ATP pocket", "position in the chain"]),
    ("Q", "Probe contacts", "L × 4", ["contact ≤ 4 Å to a fragment", "share of 3 Boltz-2 samples", "alone and with ADP", "mean and max of 3 fragments"]),
)
MANU_NUMBERS = ["384 numbers per residue", "(five numbers)", "the four numbers", "within 10 Å of its own C-beta", "divided by 40", "divided by 50", "within 4.0 Å of a heavy atom of the fragment",
                "two conditions times two summaries", "the mean of <i>z</i> over row <i>i</i>, the mean over column <i>i</i> and the diagonal entry", "384 numbers in all"]
MANU_PHRASES = ["the confidence that Boltz-2 gives to the residue", "relative solvent accessibility", "the distance of its C-beta to the centre of the anchors of the ATP pocket",
                "its position in the chain divided by the length of the chain", "by their mean and their maximum", "with the fragment alone and with ADP added as a second ligand"]


def icon_s(f, x, y, hue):
    for k in range(6): f.rect(x, y + k * 11, 14, 10, fill=mix(hue, 0.35 + 0.1 * (k % 3)), stroke=hue, sw=1.6, rx=2)
    f.line(x + 24, y + 33, x + 38, y + 33, INK, 3); f.line(x + 31, y + 26, x + 31, y + 40, INK, 3)
    for i in range(5):
        for j in range(5):
            on = i == 2 or j == 2
            f.rect(x + 48 + j * 12, y + 3 + i * 12, 11, 11, fill=hue if on else mix(hue, 0.25), stroke="#ffffff", sw=1, rx=1.5)


def icon_g(f, x, y, hue):
    pts = [(x + 4, y + 52), (x + 20, y + 30), (x + 38, y + 40), (x + 55, y + 22), (x + 74, y + 30), (x + 92, y + 10)]
    f.path("M" + "L".join("%s %s" % p for p in pts), stroke=GREY, sw=3)
    for k, p in enumerate(pts): f.circ(p[0], p[1], 5 if k != 3 else 8, fill=hue if k == 3 else mix(hue, 0.4), stroke=hue, sw=2)
    f.circ(pts[3][0], pts[3][1], 22, stroke=hue, sw=2.5, dash="5 4")
    f.add('<polygon points="%s,%s %s,%s %s,%s %s,%s" fill="%s"/>' % (x + 96, y + 56, x + 104, y + 48, x + 112, y + 56, x + 104, y + 64, INK))
    f.line(pts[3][0] + 9, pts[3][1] + 4, x + 94, y + 54, INK, 2, dash="4 4")


def icon_q(f, x, y, hue):
    cx, cy, r = x + 18, y + 30, 16
    f.add('<polygon points="%s" fill="%s" stroke="%s" stroke-width="3"/>' % (" ".join("%.1f,%.1f" % (cx + r * math.cos(math.pi / 3 * k), cy + r * math.sin(math.pi / 3 * k)) for k in range(6)), CREAM, INK))
    pts = [(x + 56, y + 6), (x + 62, y + 30), (x + 56, y + 54), (x + 84, y + 14), (x + 90, y + 46), (x + 106, y + 30)]
    f.path("M" + "L".join("%s %s" % p for p in [pts[0], pts[1], pts[2]]), stroke=GREY, sw=3)
    f.path("M" + "L".join("%s %s" % p for p in [pts[3], pts[5], pts[4]]), stroke=GREY, sw=3)
    for k, p in enumerate(pts): f.circ(p[0], p[1], 5, fill=hue if k in (0, 1, 2) else mix(hue, 0.4), stroke=hue, sw=2)
    for p in pts[:3]: f.line(cx + r, cy, p[0] - 6, p[1], INK, 2, dash="4 4")


def band(f):
    hue, tint = HUE["feat"]
    sec(f, "feat", "What the Boltz-2 groups hold", BAND_Y, BAND_H)
    for k, (letter, title, size, lines) in enumerate(CARDS):
        x = 24 + k * (CARD_W + CARD_GAP); y = CARD_Y
        f.rect(x, y, CARD_W, CARD_H, fill=tint, stroke=hue, sw=3, rx=16)
        f.circ(x + 34, y + 40, 24, fill=hue); f.text(x + 34, y + 49, letter, 28, True, "middle", "#ffffff")
        f.text(x + 70, y + 36, title, 20, True, "start", INK, maxw=160)
        f.text(x + 70, y + 66, size, 20, False, "start", INK, maxw=160)
        (icon_s, icon_g, icon_q)[k](f, x + CARD_W - 122, y + 14, hue)
        f.line(x + 16, y + 92, x + CARD_W - 16, y + 92, hue, 2)
        for i, s in enumerate(lines):
            sub = s.startswith("  ")
            if not sub: f.rect(x + 20, y + 122 + i * 30 - 10, 9, 9, fill=hue, rx=2)
            f.text(x + (50 if sub else 38), y + 122 + i * 30, s.strip(), 20, False, "start", GREY if sub else INK, maxw=CARD_W - 52)
    f.end()


def build():
    f = Fig(); hatch_def(f)
    for k in ("NET_Y", "POCK_Y", "H"): setattr(V6, k, globals()[k])      # v6 reads these names when it draws
    sizes_seq, ncl, nprot = split_sizes(SPLIT["seq"])
    f.add('<rect width="%d" height="%d" fill="#ffffff"/>' % (W, H))
    V3.sec_data(f, sizes_seq); sec_features(f); band(f); V6.sec_net(f)
    f.add('<g id="pock_shift" transform="translate(0 %d)">' % (POCK_Y - 1486)); V3.sec_pock(f); f.add("</g>")
    arrow(f, [(SX + 660, 502), (SX + 660, 556)], HUE["data"][0], 4, 16)
    c = HUE["feat"][0]; fy = 558; x_in = SX + V6.R; x_out = SX + 1110
    for r, (g, name) in V6.WIRE.items():
        arrow(f, [(x_out, fy + FEAT_CY[g]), (CX[g], fy + FEAT_CY[g]), (CX[g], NET_Y + V6.ROW[r]), (x_in, NET_Y + V6.ROW[r])], c, 3.2, 12)
    f.text(CX["Q"] - 15, NET_Y - 22, "per-residue features", 20, False, "end", INK, maxw=240)
    arrow(f, [(SX + 800, NET_Y + V6.NET_H + 2), (SX + 800, POCK_Y - 2)], HUE["net"][0], 3.2, 13)
    return f, sizes_seq


def svg_text(f):
    return ('<svg xmlns="http://www.w3.org/2000/svg" width="180mm" height="%.2fmm" viewBox="0 0 %d %d" font-family="%s"><defs>%s</defs>' % (
        180 * H / W, W, H, F.FONT, "".join(f.defs))) + "".join(f.o) + "</svg>"


def check():
    f, seq = build(); txt = svg_text(f)
    ET.fromstring(txt)
    assert not f.warn, f.warn
    assert min(f.sizes) >= F.MINFONT
    m = MANU.read_text(encoding="utf-8")
    missing = [s for s in MANU_NUMBERS + MANU_PHRASES if s not in m]
    assert not missing, missing
    assert [len(c[3]) for c in CARDS] == [4, 5, 4] and sum(1 for c in CARDS[1][3]) == 5      # G: five numbers; Q: 2 conditions x 2 summaries as two lines
    assert BAND_Y > 558 + 420 + 30 and NET_Y == 1036 + DY and 3 * CARD_W + 2 * CARD_GAP + 24 < 1200 - 40
    assert CARD_Y + CARD_H + 20 <= BAND_H
    return f, txt, seq


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true"); ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    f, txt, seq = check()
    if a.selftest:
        print("selftest OK: valid SVG %dx%d (%.0f mm at 180 mm wide), %d text items, smallest font %d px (= %.1f pt at 180 mm), no label leaves its box; %d numbers and %d phrases of the group definitions found in manuscript.md"
              % (W, H, 180 * H / W, len(f.sizes), min(f.sizes), min(f.sizes) * 180 / W / 25.4 * 72, len(MANU_NUMBERS), len(MANU_PHRASES))); return
    OUT.mkdir(exist_ok=True)
    stem = OUT / "f02_framework_v7"
    paths = [stem.with_suffix(e) for e in (".svg", ".pdf", ".png")] + [OUT / "f02_framework_v7_provenance.json"]
    if not a.force and any(p.exists() for p in paths):
        sys.exit("refusing to overwrite: " + ", ".join(p.name for p in paths if p.exists()))
    paths[0].write_text(txt, encoding="utf-8")
    import f03_aurka_structure3d as T
    T.render(paths[0], paths[2], paths[1], 180 * H / W * 10)
    sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
    prov = dict(figure="Framework and data (schematic), version 7: v6 plus a band that says what Boltz-2 groups S, G and Q hold", script=pathlib.Path(__file__).name, renderer="headless Microsoft Edge",
                inputs={"manuscript.md (read only; definitions checked)": dict(path=str(MANU.relative_to(ROOT)), sha256=sha(MANU)),
                        "split_sequence": dict(path=str(SPLIT["seq"].relative_to(ROOT)), sha256=sha(SPLIT["seq"])), "split_domain": dict(path=str(SPLIT["dom"].relative_to(ROOT)), sha256=sha(SPLIT["dom"]))},
                numbers_checked_in_manuscript=MANU_NUMBERS, phrases_checked_in_manuscript=MANU_PHRASES, height_mm_at_180_mm_width=round(180 * H / W),
                notes=["icons are schematic and carry no data", "everything outside the band is version 6", "no result numbers and no parameter count are drawn"])
    paths[3].write_text(json.dumps(prov, indent=1, ensure_ascii=False), encoding="utf-8"); print("written:", ", ".join(p.name for p in paths))


if __name__ == "__main__":
    main()
