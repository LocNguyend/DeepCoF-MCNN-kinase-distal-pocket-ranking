"""Figure 2, version 2 (Loc, 2026-12-08): A source, label and split in one panel; B four frozen-feature boxes (ESM-2, S, G, Q); C the network
(no training notes, no arrow from the split); D from scores to pockets.  The evaluation panel is not drawn (kept in the plan, section 3).
Helpers and style come from f02_framework.py.  Every number is a definition from the manuscript; --selftest checks them against manuscript.md
(read only), the fold sizes against the two split files, and that no label leaves its box.
Output (new files, never overwritten without --force): figures_out/f02_framework_v2.{svg,pdf,png} and f02_framework_v2_provenance.json.
  python -X utf8 figures_code/f02_framework_v2.py --selftest
  python -X utf8 figures_code/f02_framework_v2.py
"""
import argparse, hashlib, json, pathlib, sys
import xml.etree.ElementTree as ET
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import f02_framework as F  # noqa: E402
from f02_framework import Fig, arrow, frame, grid, hatch_def, split_sizes, HUE, CREAM, INK, GREY, C_POS, C_NEG, FOLD_COL, SPLIT, MANU, OUT, ROOT  # noqa: E402

W, H = 1400, 1750
MANU_NUMBERS = ["835", "403", "44", "35", "18,683", "4.0", "0.30", "0.50", "1,280", "384", "250,307", "0.3", "60 highest", "4 Å", "4, 8 and 16", "Kincore"]


def box(f, x, y, w, h, title, sub, hue, tsize=22):
    f.rect(x, y, w, h, fill="#ffffff", stroke=hue, sw=3, rx=12)
    f.text(x + 14, y + 32, title, tsize, True, "start", INK, maxw=w - 28)
    if sub: f.text(x + 14, y + 60, sub, 20, False, "start", INK, maxw=w - 28)


def panel_a(f, sizes):
    hue = HUE["data"][0]
    frame(f, "data", "A", "Data: source, label and split", 30, 60, 1300, 516)
    bw, gap = 280, 50
    srcs = [("Kincore", "ligand types per chain"), ("PDB", "835 entries"), ("Allosteric ligands", "403 entries, drug-like"), ("44 kinases", "human, 35 clusters")]
    for k, (t, s) in enumerate(srcs):
        x = 25 + k * (bw + gap)
        box(f, x, 44, bw, 84, t, s, hue)
    # label sub-panel
    f.rect(25, 160, 615, 336, fill="#ffffff", stroke=hue, sw=3, rx=14)
    f.text(41, 192, "Label per residue", 22, True, "start", INK, maxw=300)
    f.rect(350, 168, 275, 34, fill=CREAM, stroke=hue, sw=2.5, rx=17)
    f.text(487, 192, "18,683 scored residues", 20, False, "middle", INK, maxw=265)
    st = ("nnuuunnnnnnppp" + "nnnnnnppp" + "nnnnnnnuuu" + "uuuuu")[:36]
    for i, c in enumerate(st):
        f.rect(40 + i * 16, 220, 14, 34, fill={"n": C_NEG, "p": C_POS, "u": "url(#unk)"}[c], stroke="#555" if c == "u" else "none", sw=1)
    f.text(332, 280, "kinase sequence, L residues", 20, False, "middle", GREY, maxw=560)
    rows = [("p", "Within 4.0 Å of a drug-like Allosteric ligand"), ("n", "Resolved, no such contact"), ("u", "Kept in the input, not scored")]
    for k, (c, s) in enumerate(rows):
        y = 304 + k * 56
        f.rect(42, y, 36, 36, fill={"n": C_NEG, "p": C_POS, "u": "url(#unk)"}[c], stroke="#555" if c == "u" else "none", sw=1, rx=6)
        f.text(92, y + 26, s, 22, False, "start", INK, maxw=520)
    # split sub-panel
    f.rect(685, 160, 610, 336, fill="#ffffff", stroke=hue, sw=3, rx=14)
    f.text(701, 192, "Five folds, no cluster in two parts", 22, True, "start", INK, maxw=560)
    sc = 10.0
    for k, (te, va, tr) in enumerate(sizes):
        y = 212 + k * 38
        f.text(701, y + 22, "fold %d" % k, 20, False, "start", INK, maxw=70)
        x = 776
        for nm, n in (("test", te), ("validation", va), ("train", tr)):
            f.rect(x, y, n * sc, 30, fill=FOLD_COL[nm], stroke="#ffffff", sw=2)
            f.text(x + n * sc / 2, y + 22, str(n), 20, False, "middle", "#ffffff" if nm != "train" else INK)
            x += n * sc
    for nm, x, lab in (("test", 776, "test"), ("validation", 886, "validation"), ("train", 1040, "training")):
        f.rect(x, 410, 24, 20, fill=FOLD_COL[nm], stroke="#9aa9bd", sw=1)
        f.text(x + 34, 428, lab, 20, False, "start", INK)
    f.text(1176, 428, "proteins", 20, False, "start", GREY)
    f.text(701, 456, "Sequence clusters, identity ≥ 0.30; 3 seeds", 20, False, "start", INK, maxw=585)
    f.text(701, 480, "Check split: catalytic domain, ≥ 0.50", 20, False, "start", INK, maxw=585)
    f.end()


def panel_b(f):
    hue = HUE["feat"][0]
    frame(f, "feat", "B", "Frozen features", 30, 640, 1300, 290)
    bw, gap = 293, 25
    specs = [("ESM-2", "protein language model", 5, 4, "1,280", 1.0), ("Boltz-2: S", "single + pair summary", 5, 4, "384 + 384", 2.0),
             ("Boltz-2: G", "structure geometry", 1, 4, "5", 3.0), ("Boltz-2: Q", "3 probe fragments, ± ADP", 2, 4, "4", 4.0)]
    for k, (t, s, cols, rows, lab, seed) in enumerate(specs):
        x = 25 + k * (bw + gap)
        f.rect(x, 34, bw, 218, fill="#ffffff", stroke=hue, sw=3, rx=14, dash="9 6")
        f.text(x + 16, 66, t, 22, True, "start", INK, maxw=190)
        f.rect(x + bw - 92, 44, 80, 30, fill=CREAM, stroke=hue, sw=2, rx=15)
        f.text(x + bw - 52, 66, "frozen", 20, False, "middle", INK, italic=True, maxw=76)
        f.text(x + 16, 104, s, 20, False, "start", INK, maxw=bw - 30)
        grid(f, x + 24, 130, cols, rows, 24, hue, seed)
        f.text(x + 24 + cols * 24 + 18, 190, lab, 24, True, "start", INK, maxw=150)
    f.end()


def panel_c(f):
    hue = HUE["net"][0]
    frame(f, "net", "C", "DeepCoF-MCNN", 30, 1010, 1300, 370)
    f.rect(900, -25, 250, 50, fill=CREAM, stroke=hue, sw=3, rx=14); f.text(1025, 8, "250,307 parameters", 20, False, "middle", INK, maxw=240)
    f.rect(30, 44, 1240, 58, fill=CREAM, stroke=hue, sw=3, rx=14)
    f.text(650, 82, "ESM-2 + S (gated) + G + Q, L × 1,280", 22, True, "middle", INK, maxw=1200)
    f.rect(30, 150, 620, 200, fill=CREAM, stroke=hue, sw=3, rx=14)
    f.text(46, 176, "Multi-scale convolution block", 22, True, "start", INK, maxw=580)
    f.rect(46, 206, 20, 116, fill=hue, extra='fill-opacity="0.55"', stroke="#ffffff", sw=1)
    for k, wd in enumerate((4, 8, 16)):
        y = 200 + k * 42
        f.rect(130, y, 220, 34, fill="#ffffff", stroke=hue, sw=2.5, rx=8)
        f.text(240, y + 24, "window %d" % wd, 20, False, "middle", INK, maxw=210)
        f.line(66, 264, 130, y + 17, hue, 2); f.line(350, y + 17, 405, 264, hue, 2)
    f.circ(425, 264, 20, fill="#ffffff", stroke=hue, sw=2.5); f.text(425, 271, "avg", 20, False, "middle", INK)
    f.line(445, 264, 505, 264, hue, 2.5)
    f.circ(525, 264, 20, fill="#ffffff", stroke=hue, sw=2.5); f.text(525, 273, "+", 26, True, "middle", INK)
    f.path("M56 206 C 56 184, 525 184, 525 244", stroke=hue, sw=2.5, dash="8 5")
    f.line(545, 264, 600, 264, hue, 2.5)
    f.rect(600, 220, 26, 88, fill=hue, extra='fill-opacity="0.55"', stroke="#ffffff", sw=1)
    f.rect(720, 150, 290, 200, fill=CREAM, stroke=hue, sw=3, rx=14)
    f.text(736, 180, "Score head", 22, True, "start", INK, maxw=240)
    for k, s in enumerate(["Linear 1,280 → 64", "GELU, dropout 0.3", "Linear 64 → 1", "Sigmoid"]):
        y = 196 + k * 38
        f.rect(742, y, 246, 30, fill="#ffffff", stroke=hue, sw=2, rx=7); f.text(865, y + 22, s, 20, False, "middle", INK, maxw=236)
    for k in range(12):
        shade = [0.15, 0.2, 0.3, 0.2, 0.55, 0.85, 0.7, 0.3, 0.15, 0.25, 0.45, 0.2][k]
        if k == 3: f.rect(1060, 160 + k * 14, 40, 14, fill="url(#unk)", stroke="#8a8a8a", sw=1)
        else: f.rect(1060, 160 + k * 14, 40, 14, fill=hue, extra='fill-opacity="%.2f"' % (0.12 + 0.8 * shade), stroke="#ffffff", sw=1)
    f.text(1118, 196, "Score, L × 1", 22, True, "start", INK, maxw=150)
    f.text(1112, 256, "hatched: unknown", 20, False, "start", GREY, maxw=175)
    f.end()


def panel_d(f):
    hue = HUE["pock"][0]
    frame(f, "pock", "D", "From scores to pockets", 30, 1460, 1300, 260)
    P = [(18, 52), (34, 34), (30, 62), (52, 26), (66, 56), (80, 36), (96, 60), (108, 30), (122, 50), (130, 66), (76, 68), (46, 46)]
    steps = [["60 highest-scoring", "residues"], ["Mean-shift in 3D,", "σ = 4 Å, τ = 0.3"], ["≥ 4 residues, 10 best,", "score = top-5 mean"], ["Drop the ATP match,", "rank the rest"]]
    cw = 325
    for k, ls in enumerate(steps):
        x = 25 + k * cw + 10
        f.rect(x + 40, 40, 150, 96, fill="#ffffff", stroke=hue, sw=2.5, rx=10)
        f.group("d_step%d" % (k + 1), x + 40, 40)
        sy = 96 / 80.0
        f.add('<g transform="scale(1 %s)">' % sy)
        if k == 0:
            f.path("M" + "L".join("%s %s" % p for p in P), stroke="#bdbdbd", sw=2)
            for p in P: f.circ(p[0], p[1], 5.5, fill=hue)
        elif k == 1:
            for cx, cy in ((38, 46), (100, 42), (118, 62)):
                f.add('<circle cx="%s" cy="%s" r="24" fill="%s" fill-opacity="0.12" stroke="%s" stroke-width="2" stroke-dasharray="5 4"/>' % (cx, cy, hue, hue)); f.circ(cx, cy, 4, fill=INK)
            for p in P: f.circ(p[0], p[1], 3.5, fill=hue)
        elif k == 2:
            for cx, cy, rx, ry in ((36, 46, 26, 26), (98, 40, 24, 22), (116, 62, 22, 14)):
                f.add('<ellipse cx="%s" cy="%s" rx="%s" ry="%s" fill="%s" fill-opacity="0.18" stroke="%s" stroke-width="2.5"/>' % (cx, cy, rx, ry, hue, hue))
            for p in P: f.circ(p[0], p[1], 3.5, fill=hue)
        else:
            f.add('<ellipse cx="36" cy="46" rx="26" ry="26" fill="#eeeeee" stroke="#777" stroke-width="2.5" stroke-dasharray="6 4"/>')
            f.line(20, 30, 52, 62, "#777", 3); f.line(52, 30, 20, 62, "#777", 3)
            for (cx, cy, rx, ry, n) in ((98, 40, 24, 22, 1), (116, 62, 22, 14, 2)):
                f.add('<ellipse cx="%s" cy="%s" rx="%s" ry="%s" fill="%s" fill-opacity="0.18" stroke="%s" stroke-width="2.5"/>' % (cx, cy, rx, ry, hue, hue))
                f.circ(cx, cy, 12, fill="#ffffff", stroke=hue, sw=2.5); f.text(cx, cy + 7, str(n), 20, True, "middle", INK)
        f.add("</g>"); f.end()
        f.text(x + 115, 174, ls[0], 20, False, "middle", INK, maxw=300); f.text(x + 115, 200, ls[1], 20, False, "middle", INK, maxw=300)
        f.circ(x + 40, 40, 15, fill=hue); f.text(x + 40, 47, str(k + 1), 20, True, "middle", "#ffffff")
        if k < 3: arrow(f, [(x + 205, 88), (x + 355, 88)], hue, 3, 10)
    f.end()


def build():
    f = Fig(); hatch_def(f)
    sizes_seq, ncl, nprot = split_sizes(SPLIT["seq"])
    f.add('<rect width="%d" height="%d" fill="#ffffff"/>' % (W, H))
    panel_a(f, sizes_seq); panel_b(f); panel_c(f); panel_d(f)
    # arrows last; each ends on the top edge of the next header band
    arrow(f, [(340, 578), (340, 611)], HUE["data"][0])
    for x, lab in ((201, "L × 1,280"), (519, "L × 768"), (837, "L × 5"), (1155, "L × 4")):
        arrow(f, [(x, 932), (x, 981)], HUE["feat"][0])
        f.text(x + 14, 962, lab, 20, False, "start", INK, maxw=110)
    arrow(f, [(680, 1382), (680, 1431)], HUE["net"][0])
    # the four source boxes of A: arrows between them (gap 50)
    for k in range(3):
        x = 30 + 25 + k * 330 + 280
        arrow(f, [(x + 4, 146), (x + 46, 146)], HUE["data"][0], 3, 11)
    arrow(f, [(672, 380), (713, 380)], HUE["data"][0], 3, 11)   # label sub-panel -> split sub-panel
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
    m = MANU.read_text(encoding="utf-8")
    missing = [s for s in MANU_NUMBERS if s not in m]
    assert not missing, missing
    assert "The 835 entries of the chains that carry a Type 3 or Allosteric ligand" in m and "403 of these entries hold a drug-like ligand" in m
    assert "Dropout with probability 0.3" in m
    return f, txt, seq


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true"); ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    f, txt, seq = check()
    if a.selftest:
        print("selftest OK: valid SVG, %d text items, smallest font %d px (= %.1f pt at 180 mm), no label leaves its box; fold sizes equal Table 2A and 2B; %d manuscript numbers found"
              % (len(f.sizes), min(f.sizes), min(f.sizes) * 180 / W / 25.4 * 72, len(MANU_NUMBERS))); return
    OUT.mkdir(exist_ok=True)
    stem = OUT / "f02_framework_v2"
    paths = [stem.with_suffix(e) for e in (".svg", ".pdf", ".png")] + [OUT / "f02_framework_v2_provenance.json"]
    if not a.force and any(p.exists() for p in paths):
        sys.exit("refusing to overwrite: " + ", ".join(p.name for p in paths if p.exists()))
    paths[0].write_text(txt, encoding="utf-8")
    import f03_aurka_structure3d as T
    T.render(paths[0], paths[2], paths[1], 180 * H / W * 10)
    sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
    prov = dict(figure="Framework and data (schematic), version 2", script=pathlib.Path(__file__).name, renderer="headless Microsoft Edge",
                inputs={"manuscript.md (read only; numbers checked)": dict(path=str(MANU.relative_to(ROOT)), sha256=sha(MANU)),
                        "split_sequence": dict(path=str(SPLIT["seq"].relative_to(ROOT)), sha256=sha(SPLIT["seq"])),
                        "split_domain": dict(path=str(SPLIT["dom"].relative_to(ROOT)), sha256=sha(SPLIT["dom"]))},
                numbers_checked_in_manuscript=MANU_NUMBERS, fold_sizes_test_validation_train=seq,
                notes=["schematic: matrices, residue states and pocket drawings are illustrations, not data", "no result numbers are drawn", "no evaluation panel"])
    paths[3].write_text(json.dumps(prov, indent=1, ensure_ascii=False), encoding="utf-8"); print("written:", ", ".join(p.name for p in paths))


if __name__ == "__main__":
    main()
