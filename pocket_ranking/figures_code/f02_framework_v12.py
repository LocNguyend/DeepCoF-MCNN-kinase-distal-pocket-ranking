"""Figure 2, version 12 (2026-12-13): Data collection redrawn after the two references Loc sent: database icon, a left-to-right flow that says
how the clusters were made (50 kinases, 6 long ones kept out, 44 clustered by Smith-Waterman identity of the catalytic domains) and the split as
grouped boxes (positive / negative residues into training, validation and test).  The label-per-residue box is kept.  Below the section: version 9.
Counts are read from the split table and from Table 2 of the manuscript.
Output: figures_out/f02_framework_v12.{svg,pdf,png} and _provenance.json.
  python -X utf8 figures_code/f02_framework_v12.py [--selftest] [--force]
"""
import argparse, csv, hashlib, json, pathlib, re, sys
import xml.etree.ElementTree as ET
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import f02_framework_v10 as V10  # noqa: E402
from f02_framework_v10 import F, V3, V9, W, HUE, INK, GREY, CREAM, C_POS, C_NEG, OUT, ROOT, FOLD_COL, TSV, SUM, sec, arrow  # noqa: E402

MS = ROOT / "manuscript" / "manuscript_fixed_split.md"
DH = 45                                                    # the data section is this much taller than in version 10
H = V10.H + DH
PARTS = (("train", "Training"), ("validation", "Validation"), ("test", "Test"))


def counts():
    n, pos, clusters, nprot = V10.load()
    rows = list(csv.DictReader(open(TSV, encoding="utf-8"), delimiter="\t"))
    text = MS.read_text(encoding="utf-8")
    out = {}
    for key, name in PARTS:
        m = re.search(r"^\| %s \| (\d+) \| (\d+) \| ([\d,]+) \| ([\d,]+) \|" % name, text, re.M)
        kin, cl, scored, p = (int(x.replace(",", "")) for x in m.groups())
        assert (kin, p) == (n[key], pos[key][1]) and cl == len({r["cluster_id"] for r in rows if r["role"] == key}), name
        out[key] = dict(kinases=kin, clusters=cl, pos=p, neg=scored - p)
    assert sum(v["pos"] for v in out.values()) == 984 and sum(v["neg"] for v in out.values()) == 17699
    assert (clusters, nprot) == (35, 44)
    return out


def database(f, x, y, w, h):
    """Flat three-layer database, the darkest layer on top."""
    e, step = 13, h / 3
    for k, col in ((2, "#cfe3f2"), (1, "#8fc0e4"), (0, "#2b86c5")):
        top = y + k * step
        f.path("M%s %s L%s %s A%s %s 0 0 0 %s %s L%s %s A%s %s 0 0 1 %s %s Z" % (x, top, x, top + step, w / 2, e, x + w, top + step, x + w, top, w / 2, e, x, top), stroke="#ffffff", sw=3, fill=col)
    f.add('<ellipse cx="%s" cy="%s" rx="%s" ry="%s" fill="%s"/>' % (x + w / 2, y, w / 2, e, "#0072B2"))
    for k in range(3): f.circ(x + 22 + k * 15, y + step * 0.75, 5, fill="#ffffff")


def number_box(f, x, w, big, small, hue, tint):
    f.rect(x, 36, w, 78, fill=tint, stroke=hue, sw=3, rx=12)
    f.text(x + w / 2, 72, big, 30, True, "middle", INK, maxw=w - 8)
    f.text(x + w / 2, 101, small, 20, False, "middle", INK, maxw=w - 8)


def sec_data(f, _sizes=None):
    hue, tint = HUE["data"]
    c = counts()
    sec(f, "data", "Data collection", 40, 460 + DH)
    # row 1: source -> 50 kinases -> 44 -> clusters
    database(f, 34, 48, 88, 96)
    f.text(138, 78, "Kincore + PDB", 28, True, "start", INK, maxw=290)
    f.text(138, 108, "drug-like allosteric ligands", 20, False, "start", INK, maxw=300)
    arrow(f, [(440, 75), (482, 75)], hue, 4, 16)
    number_box(f, 488, 140, "50", "kinases", hue, tint)
    arrow(f, [(558, 114), (558, 130)], hue, 4, 12)
    f.rect(428, 132, 260, 54, fill="#ffffff", stroke=hue, sw=2.5, rx=10, dash="7 5")
    f.text(558, 155, "6 kinases > 1,132 aa", 20, True, "middle", INK, maxw=250)
    f.text(558, 178, "external test only", 20, False, "middle", GREY, maxw=250)
    arrow(f, [(628, 75), (676, 75)], hue, 4, 16)
    number_box(f, 682, 140, "44", "kinases", hue, tint)
    arrow(f, [(822, 75), (922, 75)], hue, 4, 16)
    for cx, cy, pts in ((960, 54, ((-9, -3), (7, -8), (2, 9))), (1012, 62, ((-7, 4), (8, -2))), (978, 92, ((0, 0),))):
        f.circ(cx, cy, 24 if len(pts) > 1 else 17, fill=tint, stroke=hue, sw=2.5, dash="5 4")
        for dx, dy in pts: f.circ(cx + dx, cy + dy, 6.5, fill=hue)
    f.text(985, 138, "Smith–Waterman alignment", 20, True, "middle", INK, maxw=290)
    f.text(985, 164, "kinase domains, identity ≥ 50%", 20, False, "middle", INK, maxw=320)
    arrow(f, [(1048, 75), (1146, 75)], hue, 4, 16)
    number_box(f, 1150, 145, "35", "clusters", hue, tint)
    arrow(f, [(1222, 114), (1222, 192), (1142, 192)], hue, 4, 16)
    # row 2, left: label per residue (as in version 10)
    f.rect(25, 195, 560, 290, fill="#ffffff", stroke=hue, sw=3, rx=14)
    f.text(41, 227, "Label per residue", 22, True, "start", INK, maxw=240)
    f.rect(300, 203, 270, 34, fill=CREAM, stroke=hue, sw=2.5, rx=17)
    f.text(435, 227, "18,683 scored residues", 20, False, "middle", INK, maxw=262)
    st = ("nnuuunnnnnnppp" + "nnnnnnppp" + "nnnnnnnuuu" + "uuuuu")[:34]
    for i, s in enumerate(st):
        f.rect(40 + i * 15.6, 253, 13.6, 34, fill={"n": C_NEG, "p": C_POS, "u": "url(#unk)"}[s], stroke="#555" if s == "u" else "none", sw=1)
    f.text(305, 311, "kinase sequence, L residues", 20, False, "middle", GREY, maxw=500)
    for k, (s, name, what) in enumerate((("p", "Positive", "within 4.0 Å of a ligand"), ("n", "Negative", "no contact"), ("u", "Unknown", "not scored"))):
        y = 327 + k * 48
        f.rect(42, y, 36, 36, fill={"n": C_NEG, "p": C_POS, "u": "url(#unk)"}[s], stroke="#555" if s == "u" else "none", sw=1, rx=6)
        f.text(92, y + 26, name, 22, True, "start", INK, maxw=110)
        f.text(214, y + 26, what, 20, False, "start", INK, maxw=360)
    # row 2, right: positive and negative residues into the three parts
    f.text(1042, 200, "split by cluster", 22, True, "middle", INK, maxw=260)
    for y, name, total, col in ((330, "Positive", "984", C_POS), (410, "Negative", "17,699", C_NEG)):
        f.rect(622, y, 135, 62, fill="#ffffff", stroke=col, sw=4, rx=10)
        f.text(689, y + 25, name, 20, False, "middle", INK, maxw=120)
        f.text(689, y + 51, total, 24, True, "middle", INK, maxw=120)
        arrow(f, [(757, y + 31), (793, y + 31)], col, 4, 14)
    arrow(f, [(585, 401), (600, 401), (600, 361), (619, 361)], hue, 3, 11)
    arrow(f, [(585, 401), (600, 401), (600, 441), (619, 441)], hue, 3, 11)
    for k, (key, label) in enumerate(PARTS):
        x = 785 + k * 172
        f.rect(x, 212, 162, 273, fill=tint, stroke=FOLD_COL["test"], sw=3, rx=14)
        f.text(x + 81, 246, label, 24, True, "middle", INK, maxw=150)
        f.text(x + 81, 275, "%d kinases" % c[key]["kinases"], 20, False, "middle", INK, maxw=150)
        f.text(x + 81, 301, "%d clusters" % c[key]["clusters"], 20, False, "middle", GREY, maxw=150)
        for y, v, col in ((330, c[key]["pos"], C_POS), (410, c[key]["neg"], C_NEG)):
            f.rect(x + 12, y, 138, 62, fill="#ffffff", stroke=col, sw=4, rx=10)
            f.text(x + 81, y + 40, "{:,}".format(v), 26, True, "middle", INK, maxw=130)
    f.end()
    f.add('<g id="below_data" transform="translate(0 %d)">' % DH)      # everything drawn after this section moves down


def build():
    old = V3.sec_data
    V3.sec_data = sec_data
    try: f, _ = V9.build()
    finally: V3.sec_data = old
    f.add("</g>")
    f.o = [s.replace('height="%d" fill="#ffffff"/>' % V9.H, 'height="%d" fill="#ffffff"/>' % H, 1) if k < 3 else s for k, s in enumerate(f.o)]
    return f


def svg_text(f):
    return ('<svg xmlns="http://www.w3.org/2000/svg" width="180mm" height="%.2fmm" viewBox="0 0 %d %d" font-family="%s"><defs>%s</defs>' % (
        180 * H / W, W, H, F.FONT, "".join(f.defs))) + "".join(f.o) + "</svg>"


def check():
    f = build(); txt = svg_text(f); ET.fromstring(txt)
    assert not f.warn, f.warn
    assert min(f.sizes) >= F.MINFONT
    assert 'width="%d" height="%d" fill="#ffffff"' % (W, H) in txt          # white page covers the taller canvas
    for bad in ("seeds", "kinases per part", "Fixed split"): assert bad not in txt, bad
    for good in ("Smith–Waterman", "12,138", "2,865", "2,696", "external test only"): assert good in txt, good
    return f, txt


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true"); ap.add_argument("--force", action="store_true")
    a = ap.parse_args(); f, txt = check()
    if a.selftest:
        print("selftest OK: valid SVG %dx%d (%.0f mm at 180 mm wide), %d text items, smallest font %d px; counts agree with split table and Table 2" % (W, H, 180 * H / W, len(f.sizes), min(f.sizes))); return
    OUT.mkdir(exist_ok=True)
    stem = OUT / "f02_framework_v12"
    paths = [stem.with_suffix(e) for e in (".svg", ".pdf", ".png")] + [OUT / "f02_framework_v12_provenance.json"]
    if not a.force and any(p.exists() for p in paths): sys.exit("refusing to overwrite: " + ", ".join(p.name for p in paths if p.exists()))
    paths[0].write_text(txt, encoding="utf-8")
    import f03_aurka_structure3d as T
    T.render(paths[0], paths[2], paths[1], 180 * H / W * 10)
    prov = dict(figure="Framework and data (schematic), version 12: Data collection as a flow with grouped split boxes", script=pathlib.Path(__file__).name, renderer="headless Microsoft Edge",
                inputs={p.name: dict(path=str(p.relative_to(ROOT)), sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in (TSV, SUM, MS)},
                notes=["no results are drawn", "50 = 44 kinases of the study plus 6 long external ones (manuscript Section 2)", "everything below Data collection is version 9"])
    paths[3].write_text(json.dumps(prov, indent=1, ensure_ascii=False), encoding="utf-8"); print("written:", ", ".join(p.name for p in paths))


if __name__ == "__main__":
    main()
