"""Figure 2, version 8 (Loc, 2026-12-09): the cards of version 7 that say what Boltz-2 groups S, G and Q hold are merged into the Feature extraction
section and replace the three matrix icons of S, G and Q ("hợp 2 cái này vào làm 1 -> đoạn ra ma trận s g q thay này vào"; "thay vì dùng mỗi icon ma trận").
The ESM-2 row keeps its matrix.  Each card: letter badge and size, name, a schematic icon of what the group is (state column plus pair table; chain with a
10 A ring and the distance to the ATP pocket; probe fragment touching the chain) and one line for each number.  The cables to the network leave the cards.
Everything else is version 6 (imported; the cables are moved to the right by 60 px and the sections below move down).  Every definition is checked
against manuscript.md (read only).  Icons are schematic and carry no data.
Output (new files): figures_out/f02_framework_v8.{svg,pdf,png} and f02_framework_v8_provenance.json.
  python -X utf8 figures_code/f02_framework_v8.py --selftest
  python -X utf8 figures_code/f02_framework_v8.py
"""
import argparse, hashlib, json, pathlib, sys
import xml.etree.ElementTree as ET
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import f02_framework as F  # noqa: E402
import f02_framework_v3 as V3  # noqa: E402
import f02_framework_v4 as V4  # noqa: E402
import f02_framework_v6 as V6  # noqa: E402
import f02_framework_v7 as V7  # noqa: E402
from f02_framework import Fig, arrow, hatch_def, split_sizes, HUE, CREAM, INK, GREY, SPLIT, MANU, OUT, ROOT  # noqa: E402
from f02_framework_v3 import sec, cmat, chips, frozen_box, cellgrid, structure_icon, SX  # noqa: E402

W = 1400
FEAT_Y, FEAT_H = 558, 690
DY = FEAT_H - 420                                              # v6 feature section is 420 high
NET_Y = V6.NET_Y + DY; POCK_Y = V6.POCK_Y + DY; H = V6.H + DY
V4.CX.update(Q=1260, G=1285, S=1310, E=1335)                    # cables 60 px to the right to leave room for the cards (in place: v6 reads the same dict)
CARD_X0, CARD_X1, CARD_H, CARD_GAP, CARD_Y0 = 672, 1166, 160, 14, 158
CARD_Y = {"S": CARD_Y0, "G": CARD_Y0 + CARD_H + CARD_GAP, "Q": CARD_Y0 + 2 * (CARD_H + CARD_GAP)}
V4.FEAT_CY.update({g: y + CARD_H / 2 for g, y in CARD_Y.items()})
CARDS = {
    "S": ("Boltz-2 states", "L × (384 + 384)", V7.icon_s, ["384: residue state", "384: pairs summary:", "  row and column means,", "  and the diagonal"]),
    "G": ("Apo structure", "L × 5", V7.icon_g, ["residue confidence", "neighbours within 10 Å", "solvent exposure", "distance to ATP pocket", "position in chain"]),
    "Q": ("Probe contacts", "L × 4", V7.icon_q, ["contact ≤ 4 Å to probe", "share of 3 samples", "alone and with ADP", "mean, max of 3 probes"]),
}


def sec_features():
    hue, tint = HUE["feat"]
    f = V8F
    sec(f, "feat", "Feature extraction", FEAT_Y, FEAT_H)
    chips(f, 25, 166, hue); f.text(25, 232, "Sequence", 20, False, "start", INK)
    mid = CARD_Y0 + (CARD_Y["Q"] + CARD_H - CARD_Y0) / 2
    arrow(f, [(318, 188), (336, 188), (336, 80), (352, 80)], hue, 3.2, 12)
    arrow(f, [(318, 188), (336, 188), (336, mid), (352, mid)], hue, 3.2, 12)
    frozen_box(f, 355, 24, 270, 112, hue, "ESM-2"); cellgrid(f, 508, 46, hue)
    bh = CARD_Y["Q"] + CARD_H - CARD_Y0 + 0
    frozen_box(f, 355, CARD_Y0, 290, bh, hue, "Boltz-2, apo")
    f.defs.append('<clipPath id="clip_struct"><rect x="365" y="%d" width="270" height="%d"/></clipPath>' % (CARD_Y0 + 36, bh - 46))
    f.add('<g clip-path="url(#clip_struct)">'); structure_icon(f, 365, CARD_Y0 + 36, 270, bh - 46); f.add("</g>")
    # ESM-2 row keeps its matrix
    tot = 6 * 14; y = V4.FEAT_CY["E"] - tot / 2
    cmat(f, 720, y, 6, hue, 0.4 * 6); y += tot
    for j, ch_ in enumerate("MESNYT"): f.text(720 + j * 28 + 14, V4.FEAT_CY["E"] - tot / 2 - 6, ch_, 20, True, "middle", INK)
    f.text(720 + 168 + 14, V4.FEAT_CY["E"] + 7, "ESM-2: L × 1,280", 20, True, "start", INK, maxw=206)
    arrow(f, [(628, V4.FEAT_CY["E"]), (716, V4.FEAT_CY["E"])], hue, 3, 11)
    # cards of S, G, Q
    for g, (title, size, icon, lines) in CARDS.items():
        y = CARD_Y[g]; cy = y + CARD_H / 2
        arrow(f, [(648, cy), (668, cy)], hue, 3, 10)
        f.rect(CARD_X0, y, CARD_X1 - CARD_X0, CARD_H, fill=tint, stroke=hue, sw=3, rx=16)
        f.circ(CARD_X0 + 34, y + 34, 22, fill=hue); f.text(CARD_X0 + 34, y + 43, g, 26, True, "middle", "#ffffff")
        f.text(CARD_X0 + 60, y + 41, size, 20, False, "start", INK, maxw=156)
        f.text(CARD_X0 + 14, y + 78, title, 20, True, "start", INK, maxw=200)
        icon(f, CARD_X0 + 14, y + 86, hue)
        f.line(CARD_X0 + 220, y + 16, CARD_X0 + 220, y + CARD_H - 16, hue, 2)
        for i, s in enumerate(lines):
            sub = s.startswith("  "); yy = y + 36 + i * 27
            if not sub: f.rect(CARD_X0 + 234, yy - 10, 9, 9, fill=hue, rx=2)
            f.text(CARD_X0 + (250 if sub else 250), yy, s.strip(), 20, False, "start", GREY if sub else INK, maxw=CARD_X1 - CARD_X0 - 250 - 6)
    f.end()


def build():
    global V8F
    V8F = f = Fig(); hatch_def(f)
    for k in ("NET_Y", "POCK_Y", "H"): setattr(V6, k, globals()[k])
    sizes_seq, ncl, nprot = split_sizes(SPLIT["seq"])
    f.add('<rect width="%d" height="%d" fill="#ffffff"/>' % (W, H))
    V3.sec_data(f, sizes_seq); sec_features(); V6.sec_net(f)
    f.add('<g id="pock_shift" transform="translate(0 %d)">' % (POCK_Y - 1486)); V3.sec_pock(f); f.add("</g>")
    arrow(f, [(SX + 660, 502), (SX + 660, 556)], HUE["data"][0], 4, 16)
    c = HUE["feat"][0]; x_in = SX + V6.R
    for r, (g, name) in V6.WIRE.items():
        x_out = SX + (1075 if g == "E" else 1168); yy = FEAT_Y + V4.FEAT_CY[g]
        arrow(f, [(x_out, yy), (V4.CX[g], yy), (V4.CX[g], NET_Y + V6.ROW[r]), (x_in, NET_Y + V6.ROW[r])], c, 3.2, 12)
    f.text(V4.CX["Q"] - 15, NET_Y - 22, "per-residue features", 20, False, "end", INK, maxw=240)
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
    missing = [s for s in V7.MANU_NUMBERS + V7.MANU_PHRASES if s not in m]
    assert not missing, missing
    assert [len(CARDS[g][3]) for g in "SGQ"] == [4, 5, 4]
    cx, cy = V4.CX, V4.FEAT_CY
    assert sorted(cx, key=cx.get) == ["Q", "G", "S", "E"] and cy["Q"] > cy["G"] > cy["S"] > cy["E"]
    assert CARD_Y["Q"] + CARD_H + 24 <= FEAT_H and CARD_X1 < 1170 and max(cx.values()) < 1360
    return f, txt, seq


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true"); ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    f, txt, seq = check()
    if a.selftest:
        print("selftest OK: valid SVG %dx%d (%.0f mm at 180 mm wide), %d text items, smallest font %d px (= %.1f pt at 180 mm), no label leaves its box; %d numbers and %d phrases of the group definitions found in manuscript.md"
              % (W, H, 180 * H / W, len(f.sizes), min(f.sizes), min(f.sizes) * 180 / W / 25.4 * 72, len(V7.MANU_NUMBERS), len(V7.MANU_PHRASES))); return
    OUT.mkdir(exist_ok=True)
    stem = OUT / "f02_framework_v8"
    paths = [stem.with_suffix(e) for e in (".svg", ".pdf", ".png")] + [OUT / "f02_framework_v8_provenance.json"]
    if not a.force and any(p.exists() for p in paths):
        sys.exit("refusing to overwrite: " + ", ".join(p.name for p in paths if p.exists()))
    paths[0].write_text(txt, encoding="utf-8")
    import f03_aurka_structure3d as T
    T.render(paths[0], paths[2], paths[1], 180 * H / W * 10)
    sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
    prov = dict(figure="Framework and data (schematic), version 8: cards of S, G and Q merged into the Feature extraction section", script=pathlib.Path(__file__).name, renderer="headless Microsoft Edge",
                inputs={"manuscript.md (read only; definitions checked)": dict(path=str(MANU.relative_to(ROOT)), sha256=sha(MANU)),
                        "split_sequence": dict(path=str(SPLIT["seq"].relative_to(ROOT)), sha256=sha(SPLIT["seq"])), "split_domain": dict(path=str(SPLIT["dom"].relative_to(ROOT)), sha256=sha(SPLIT["dom"]))},
                numbers_checked_in_manuscript=V7.MANU_NUMBERS, phrases_checked_in_manuscript=V7.MANU_PHRASES, height_mm_at_180_mm_width=round(180 * H / W),
                notes=["icons are schematic and carry no data", "everything outside the Feature extraction section is version 6", "no result numbers and no parameter count are drawn"])
    paths[3].write_text(json.dumps(prov, indent=1, ensure_ascii=False), encoding="utf-8"); print("written:", ", ".join(p.name for p in paths))


if __name__ == "__main__":
    main()
