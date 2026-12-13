"""Figure 2, version 14 (2026-12-13): version 13 with a small clustering box (icon left, text right), new class colours (positive purple,
negative grey), no kinase/cluster counts inside the three parts, and a section 30 px shorter.  All numbers are version 12.
Output: figures_out/f02_framework_v14.{svg,pdf,png} and _provenance.json.
  python -X utf8 figures_code/f02_framework_v14.py [--selftest] [--force]
"""
import argparse, hashlib, json, pathlib, sys
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import f02_framework_v12 as V12  # noqa: E402
from f02_framework_v12 import F, V3, HUE, INK, GREY, CREAM, OUT, ROOT, FOLD_COL, TSV, SUM, MS, PARTS, W, sec, arrow, database, number_box, counts  # noqa: E402

DH = 15
H = V12.H + DH - V12.DH
V12.H, V12.DH = H, DH
C_POS, C_NEG = "#5E3C99", "#9A9A9A"
ROWS = {"Positive": (290, C_POS), "Negative": (370, C_NEG)}      # top of the two 66 px rows, shared by totals and parts


def sec_data(f, _sizes=None):
    hue, tint = HUE["data"]
    c = counts()
    sec(f, "data", "Data collection", 40, 460 + DH)
    # row 1: source -> 50 kinases -> 44 -> clustering -> 35; every arrow starts and ends on an object
    database(f, 34, 48, 88, 96)
    f.text(138, 78, "Kincore + PDB", 28, True, "start", INK, maxw=290)
    f.text(138, 108, "drug-like allosteric ligands", 20, False, "start", INK, maxw=300)
    arrow(f, [(428, 75), (460, 75)], hue, 4, 14)
    number_box(f, 460, 110, "50", "kinases", hue, tint)
    arrow(f, [(515, 114), (515, 132)], hue, 4, 12)
    f.rect(390, 132, 250, 54, fill="#ffffff", stroke=hue, sw=2.5, rx=10, dash="7 5")
    f.text(515, 155, "6 kinases > 1,132 aa", 20, True, "middle", INK, maxw=240)
    f.text(515, 178, "external test only", 20, False, "middle", GREY, maxw=240)
    arrow(f, [(570, 75), (612, 75)], hue, 4, 16)
    number_box(f, 612, 110, "44", "kinases", hue, tint)
    arrow(f, [(722, 75), (780, 75)], hue, 4, 16)
    f.rect(780, 36, 292, 78, fill="#ffffff", stroke=hue, sw=2.5, rx=12)
    for cx, cy, r, pts in ((814, 64, 19, ((-7, -3), (6, -6), (1, 8))), (850, 71, 19, ((-6, 3), (7, -2))), (828, 95, 14, ((0, 0),))):
        f.circ(cx, cy, r, fill=tint, stroke=hue, sw=2.5, dash="5 4")
        for dx, dy in pts: f.circ(cx + dx, cy + dy, 5, fill=hue)
    f.text(882, 61, "Smith–Waterman", 20, True, "start", INK, maxw=184)
    f.text(882, 84, "kinase domains", 20, False, "start", INK, maxw=184)
    f.text(882, 107, "identity ≥ 50%", 20, False, "start", INK, maxw=184)
    arrow(f, [(1072, 75), (1154, 75)], hue, 4, 16)
    number_box(f, 1154, 140, "35", "clusters", hue, tint)
    arrow(f, [(1224, 114), (1224, 200)], hue, 4, 16)
    # row 2, left: label per residue
    f.rect(25, 200, 430, 260, fill="#ffffff", stroke=hue, sw=3, rx=14)
    f.text(41, 230, "Label per residue", 22, True, "start", INK, maxw=240)
    st = ("nnuuunnnnnnppp" + "nnnnnnppp" + "nnnnnnnuuu" + "uuuuu")[:34]
    for i, s in enumerate(st):
        f.rect(41 + i * 11.7, 242, 10, 28, fill={"n": C_NEG, "p": C_POS, "u": "url(#unk)"}[s], stroke="#555" if s == "u" else "none", sw=1)
    for y, s, name, what in ((282, "p", "Positive", "within 4.0 Å of a ligand"), (328, "n", "Negative", "no contact"), (374, "u", "Unknown", "not scored")):
        f.rect(42, y, 34, 34, fill={"n": C_NEG, "p": C_POS, "u": "url(#unk)"}[s], stroke="#555" if s == "u" else "none", sw=1, rx=6)
        f.text(88, y + 25, name, 22, True, "start", INK, maxw=104)
        f.text(204, y + 25, what, 20, False, "start", INK, maxw=250)
    f.rect(105, 420, 270, 32, fill=CREAM, stroke=hue, sw=2.5, rx=16)
    f.text(240, 443, "18,683 scored residues", 20, False, "middle", INK, maxw=262)
    # row 2, middle and right: totals, then one frame with the three parts
    f.rect(660, 200, 657, 260, fill="#ffffff", stroke=FOLD_COL["test"], sw=3, rx=16)
    f.text(988, 229, "Split by cluster", 22, True, "middle", INK, maxw=260)
    for name, total in (("Positive", "984"), ("Negative", "17,699")):
        y, col = ROWS[name]
        arrow(f, [(455, y + 33), (485, y + 33)], col, 4, 13)
        f.rect(485, y, 140, 66, fill="#ffffff", stroke=col, sw=4, rx=10)
        f.text(555, y + 28, name, 20, False, "middle", INK, maxw=128)
        f.text(555, y + 54, total, 24, True, "middle", INK, maxw=128)
        arrow(f, [(625, y + 33), (660, y + 33)], col, 4, 13)
    for k, (key, label) in enumerate(PARTS):
        x = 672 + k * 214
        f.rect(x, 240, 205, 208, fill=tint, rx=12)
        f.text(x + 102.5, 271, label, 24, True, "middle", INK, maxw=195)
        for (name, (y, col)), v in zip(ROWS.items(), (c[key]["pos"], c[key]["neg"])):
            f.rect(x + 12, y, 181, 66, fill="#ffffff", stroke=col, sw=4, rx=10)
            f.text(x + 102.5, y + 43, "{:,}".format(v), 26, True, "middle", INK, maxw=170)
    f.end()
    f.add('<g id="below_data" transform="translate(0 %d)">' % DH)


V12.sec_data = sec_data


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true"); ap.add_argument("--force", action="store_true")
    a = ap.parse_args(); f, txt = V12.check()
    assert "Split by cluster" in txt and "23 clusters" not in txt and "31 kinases" not in txt
    if a.selftest:
        print("selftest OK: %dx%d, %d text items, smallest font %d px; counts agree with split table and Table 2" % (W, H, len(f.sizes), min(f.sizes))); return
    OUT.mkdir(exist_ok=True)
    stem = OUT / "f02_framework_v14"
    paths = [stem.with_suffix(e) for e in (".svg", ".pdf", ".png")] + [OUT / "f02_framework_v14_provenance.json"]
    if not a.force and any(p.exists() for p in paths): sys.exit("refusing to overwrite: " + ", ".join(p.name for p in paths if p.exists()))
    paths[0].write_text(txt, encoding="utf-8")
    import f03_aurka_structure3d as T
    T.render(paths[0], paths[2], paths[1], 180 * H / W * 10)
    prov = dict(figure="Framework and data (schematic), version 14: compact clustering box, new class colours", script=pathlib.Path(__file__).name, renderer="headless Microsoft Edge",
                inputs={p.name: dict(path=str(p.relative_to(ROOT)), sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in (TSV, SUM, MS)},
                notes=["no results are drawn", "layout and colour change of version 12 only"])
    paths[3].write_text(json.dumps(prov, indent=1, ensure_ascii=False), encoding="utf-8"); print("written:", ", ".join(p.name for p in paths))


if __name__ == "__main__":
    main()
