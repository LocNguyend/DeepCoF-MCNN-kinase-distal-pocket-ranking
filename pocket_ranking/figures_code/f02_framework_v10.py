"""Figure 2, version 10 (2026-12-09): version 9 with the Data collection section redrawn for the fixed split.
Request of the retraining session (message of 2026-12-09, commit 8c6ab8b): no more five folds; ONE fixed split by domain cluster, 70/15/15 over 44 proteins
(train 31 kinases / 768 positive residues, validation 6 / 83, test 7 / 133; 35 domain clusters, none cut), plus an external held-out set of six longer
kinases that is scored only and never trained on; training is five seeds (2026-2030) on the same split.  The counts are read from
s1_data/f1_split_70_15_15_2026-12-09.tsv and its _summary.txt (read only), not typed.  The figure shows data and split, no results, and no date marks.
Flow: Kincore -> PDB -> allosteric, drug-like ligands -> 44 kinases, 35 domain clusters -> label per residue -> fixed split (+ external branch).
Everything below the Data collection section is version 9 (imported, unchanged).
Output (new files): figures_out/f02_framework_v10.{svg,pdf,png} and f02_framework_v10_provenance.json.
  python -X utf8 figures_code/f02_framework_v10.py --selftest
  python -X utf8 figures_code/f02_framework_v10.py
"""
import argparse, csv, hashlib, json, pathlib, re, sys
import xml.etree.ElementTree as ET
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import f02_framework as F  # noqa: E402
import f02_framework_v3 as V3  # noqa: E402
import f02_framework_v7 as V7  # noqa: E402
import f02_framework_v9 as V9  # noqa: E402
from f02_framework import arrow, HUE, CREAM, INK, GREY, MANU, OUT, ROOT, C_POS, C_NEG, FOLD_COL  # noqa: E402
from f02_framework_v3 import sec, cyl, folder  # noqa: E402

PR = ROOT / "pocket_ranking"
TSV = PR / "s1_data" / "f1_split_70_15_15_2026-12-09.tsv"
SUM = PR / "s1_data" / "f1_split_70_15_15_2026-12-09_summary.txt"
W, H = V9.W, V9.H


def load():
    rows = list(csv.DictReader(open(TSV, encoding="utf-8"), delimiter="\t"))
    n = {r: sum(1 for x in rows if x["role"] == r) for r in ("train", "validation", "test")}
    clusters = len({x["cluster_id"] for x in rows})
    pos = {}
    for line in SUM.read_text(encoding="utf-8").splitlines():
        m = re.match(r"(test|validation|train): (\d+) kinase.*duong (\d+)", line)
        if m: pos[m.group(1)] = (int(m.group(2)), int(m.group(3)))
    assert all(pos[r][0] == n[r] for r in n), (pos, n)
    return n, pos, clusters, len(rows)


def sec_data(f, _sizes=None):
    hue, tint = HUE["data"]
    n, pos, clusters, nprot = load()
    sec(f, "data", "Data collection", 40, 460)
    srcs = [("Kincore", [], "cyl"), ("PDB", ["835 entries"], "cyl"), ("Allosteric", ["drug-like", "403 entries"], "fold"), ("%d kinases" % nprot, ["%d domain clusters" % clusters], "fold")]
    for k, (t, subs, ic) in enumerate(srcs):
        x = 25 + k * 325
        (cyl if ic == "cyl" else folder)(f, x, 38, 52, 62, hue, tint)
        ys = {0: (80,), 1: (66, 94), 2: (58, 84, 108), 3: (66, 94)}[k]
        f.text(x + 66, ys[0], t, 22, True, "start", INK, maxw=136 if k != 3 else 250)
        for y_, s_ in zip(ys[1:], subs): f.text(x + 66, y_, s_, 20, False, "start", INK, maxw=250)
        if k < 3: arrow(f, [(x + 208, 70), (x + 306, 70)], hue, 4, 16)
    arrow(f, [(1026, 106), (1026, 122), (305, 122), (305, 138)], hue, 4, 16)
    # label per residue (as before)
    f.rect(25, 140, 560, 290, fill="#ffffff", stroke=hue, sw=3, rx=14)
    f.text(41, 172, "Label per residue", 22, True, "start", INK, maxw=240)
    f.rect(300, 148, 270, 34, fill=CREAM, stroke=hue, sw=2.5, rx=17)
    f.text(435, 172, "18,683 scored residues", 20, False, "middle", INK, maxw=262)
    st = ("nnuuunnnnnnppp" + "nnnnnnppp" + "nnnnnnnuuu" + "uuuuu")[:34]
    for i, c in enumerate(st):
        f.rect(40 + i * 15.6, 198, 13.6, 34, fill={"n": F.C_NEG, "p": F.C_POS, "u": "url(#unk)"}[c], stroke="#555" if c == "u" else "none", sw=1)
    f.text(305, 256, "kinase sequence, L residues", 20, False, "middle", GREY, maxw=500)
    for k, (c, nm, s) in enumerate([("p", "Positive", "within 4.0 Å of a ligand"), ("n", "Negative", "no contact"), ("u", "Unknown", "not scored")]):
        y = 272 + k * 48
        f.rect(42, y, 36, 36, fill={"n": C_NEG, "p": C_POS, "u": "url(#unk)"}[c], stroke="#555" if c == "u" else "none", sw=1, rx=6)
        f.text(92, y + 26, nm, 22, True, "start", INK, maxw=110)
        f.text(214, y + 26, s, 20, False, "start", INK, maxw=360)
    arrow(f, [(595, 285), (675, 285)], hue, 4, 16)
    split_box(f, hue, n, pos, nprot)
    f.end()


def split_box(f, hue, n, pos, nprot):
    f.rect(685, 140, 610, 290, fill="#ffffff", stroke=hue, sw=3, rx=14)
    f.text(701, 172, "Fixed split by domain cluster", 22, True, "start", INK, maxw=580)
    x, sc = 701, 578 / nprot
    for nm in ("train", "validation", "test"):
        w = n[nm] * sc
        f.rect(x, 186, w, 30, fill=FOLD_COL[nm], stroke="#ffffff", sw=2)
        f.text(x + w / 2, 208, str(n[nm]), 20, False, "middle", "#ffffff" if nm != "train" else INK)
        x += w
    f.text(701, 242, "kinases per part; 5 seeds (2026–2030), one model each", 20, False, "start", GREY, maxw=578)
    for k, nm in enumerate(("train", "validation", "test")):
        y = 254 + k * 28
        f.rect(701, y, 24, 20, fill=FOLD_COL[nm], stroke="#9aa9bd", sw=1)
        f.text(737, y + 18, {"train": "Training", "validation": "Validation", "test": "Test"}[nm], 20, False, "start", INK, maxw=120)
        f.text(870, y + 18, "%d kinases" % pos[nm][0], 20, False, "start", INK, maxw=130)
        f.text(1000, y + 18, "%d positive" % pos[nm][1], 20, False, "start", INK, maxw=190)
    f.line(701, 346, 1279, 346, hue, 2, dash="8 6")
    f.rect(701, 358, 24, 20, fill="#ffffff", stroke=hue, sw=2.5, dash="5 4")
    f.text(737, 376, "External held-out proteins", 20, True, "start", INK, maxw=300)
    f.text(1060, 376, "6 kinases", 20, False, "start", INK, maxw=190)
    f.text(737, 406, "scored only, never trained on", 20, False, "start", GREY, maxw=500)


V3.sec_data = sec_data                                    # version 9 calls V3.sec_data(f, sizes) when it builds


def check():
    n, pos, clusters, nprot = load()
    assert (n["train"], n["validation"], n["test"], clusters, nprot) == (31, 6, 7, 35, 44), (n, clusters, nprot)
    assert (pos["train"][1], pos["validation"][1], pos["test"][1]) == (768, 83, 133) and sum(v[1] for v in pos.values()) == 984
    f, seq = V9.build(); txt = V9.svg_text(f)
    ET.fromstring(txt)
    assert not f.warn, f.warn
    assert min(f.sizes) >= F.MINFONT
    for bad in ("Five folds", "fold 0", "fold 4"): assert bad not in txt, bad
    for good in ("Fixed split by domain cluster", "External held-out proteins", "768 positive", "133 positive", "6 kinases", "35 domain clusters"): assert good in txt, good
    m = MANU.read_text(encoding="utf-8")
    missing = [s for s in V7.MANU_NUMBERS + V7.MANU_PHRASES if s not in m]
    assert not missing, missing
    return f, txt


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true"); ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    f, txt = check()
    if a.selftest:
        print("selftest OK: valid SVG %dx%d (%.0f mm at 180 mm wide), %d text items, smallest font %d px; split counts 31/6/7 kinases, 768/83/133 positive, 35 clusters, 44 proteins read from the split files; no label leaves its box"
              % (W, H, 180 * H / W, len(f.sizes), min(f.sizes))); return
    OUT.mkdir(exist_ok=True)
    stem = OUT / "f02_framework_v10"
    paths = [stem.with_suffix(e) for e in (".svg", ".pdf", ".png")] + [OUT / "f02_framework_v10_provenance.json"]
    if not a.force and any(p.exists() for p in paths):
        sys.exit("refusing to overwrite: " + ", ".join(p.name for p in paths if p.exists()))
    paths[0].write_text(txt, encoding="utf-8")
    import f03_aurka_structure3d as T
    T.render(paths[0], paths[2], paths[1], 180 * H / W * 10)
    sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
    prov = dict(figure="Framework and data (schematic), version 10: Data collection redrawn for the fixed 70/15/15 split with an external held-out branch", script=pathlib.Path(__file__).name, renderer="headless Microsoft Edge",
                inputs={"split table (read only)": dict(path=str(TSV.relative_to(ROOT)), sha256=sha(TSV)), "split summary (read only)": dict(path=str(SUM.relative_to(ROOT)), sha256=sha(SUM)),
                        "manuscript.md (read only; definitions of S, G, Q checked)": dict(path=str(MANU.relative_to(ROOT)), sha256=sha(MANU))},
                counts_from_files=dict(train_kinases=31, validation_kinases=6, test_kinases=7, positive_train=768, positive_validation=83, positive_test=133, clusters=35, proteins=44),
                counts_from_message_of_retraining_session=dict(external_kinases=6, seeds="2026-2030", source="commit 8c6ab8b, pocket_ranking/28_rules_fixed_split_70_15_15_2026-12-09.md"),
                notes=["no results and no date marks are drawn", "the external set is named external held-out proteins, not independent dataset", "835 and 403 entries are unchanged from version 9 (manuscript counts)", "everything below Data collection is version 9"],
                height_mm_at_180_mm_width=round(180 * H / W))
    paths[3].write_text(json.dumps(prov, indent=1, ensure_ascii=False), encoding="utf-8"); print("written:", ", ".join(p.name for p in paths))


if __name__ == "__main__":
    main()
