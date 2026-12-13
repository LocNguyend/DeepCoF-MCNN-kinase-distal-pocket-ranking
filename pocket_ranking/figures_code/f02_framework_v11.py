"""Figure 2, version 11 (2026-12-13): version 10 with the split box redrawn as a table, so that clusters and kinases are not confused.
Loc: the bar of version 10 sat under "split by domain cluster" but showed kinases (31/6/7) while the figure says 35 clusters.
Counts are read from the split table, its summary and the external label counts.
Output: figures_out/f02_framework_v11.{svg,pdf,png} and _provenance.json.
  python -X utf8 figures_code/f02_framework_v11.py [--selftest] [--force]
"""
import argparse, csv, hashlib, json, pathlib, sys
import xml.etree.ElementTree as ET
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import f02_framework_v10 as V10  # noqa: E402
from f02_framework_v10 import F, V9, W, H, INK, GREY, OUT, ROOT, FOLD_COL, PR, TSV, SUM  # noqa: E402

EXT = PR / "results_fixed" / "f1_external_labels_s1_2026-12-13.tsv"
COLS = (935, 1055, 1190)                                   # centres of: clusters, kinases, positive residues


def counts():
    rows = list(csv.DictReader(open(TSV, encoding="utf-8"), delimiter="\t"))
    n, pos, nclusters, nprot = V10.load()
    out = {r: (len({x["cluster_id"] for x in rows if x["role"] == r}), n[r], pos[r][1]) for r in n}
    assert sum(v[0] for v in out.values()) == nclusters                      # no cluster lies in two parts
    out["total"] = (nclusters, nprot, sum(v[2] for v in out.values()))
    last = EXT.read_text(encoding="utf-8").strip().splitlines()[-1].split("\t")
    genes = len(EXT.read_text(encoding="utf-8").strip().splitlines()) - 2
    out["external"] = (6, genes, int(last[5]))             # six clusters as in Table 2 of the manuscript
    return out


def split_box(f, hue, *_):
    c = counts()
    f.rect(685, 140, 610, 290, fill="#ffffff", stroke=hue, sw=3, rx=14)
    f.text(701, 170, "Fixed split by domain cluster", 22, True, "start", INK, maxw=580)
    f.text(701, 196, "each cluster goes to one part; 5 seeds, same split", 20, False, "start", GREY, maxw=578)
    for x, t in zip(COLS, ("Clusters", "Kinases", "Positive residues")):
        f.text(x, 228, t, 20, True, "middle", INK, maxw=200)
    def row(y, label, key, bold=False, maxw=150):
        f.text(737, y, label, 20, bold, "start", INK, maxw=maxw)
        for x, v in zip(COLS, c[key]): f.text(x, y, "{:,}".format(v), 20, bold, "middle", INK)
    for k, (key, label) in enumerate((("train", "Training"), ("validation", "Validation"), ("test", "Test"))):
        f.rect(701, 240 + k * 28, 24, 20, fill=FOLD_COL[key], stroke="#9aa9bd", sw=1)
        row(258 + k * 28, label, key)
    f.line(701, 326, 1279, 326, "#9aa9bd", 1.5)
    row(350, "Total", "total", True)
    f.line(701, 364, 1279, 364, hue, 2, dash="8 6")
    f.rect(701, 374, 24, 20, fill="#ffffff", stroke=hue, sw=2.5, dash="5 4")
    row(392, "External held-out", "external", maxw=180)
    f.text(737, 419, "six long kinases: scored only, never trained on", 20, False, "start", GREY, maxw=540)


V10.split_box = split_box


def check():
    c = counts()
    assert c == {"train": (23, 31, 768), "validation": (5, 6, 83), "test": (7, 7, 133), "total": (35, 44, 984), "external": (6, 6, 83)}, c
    f, _ = V9.build(); txt = V9.svg_text(f)
    ET.fromstring(txt)
    assert not f.warn, f.warn
    assert min(f.sizes) >= F.MINFONT
    assert "kinases per part" not in txt and "each cluster goes to one part" in txt
    return f, txt


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true"); ap.add_argument("--force", action="store_true")
    a = ap.parse_args(); f, txt = check()
    if a.selftest:
        print("selftest OK: clusters 23+5+7=35, kinases 31+6+7=44, positives 768+83+133=984, external 6 kinases 83 positive; %d text items, smallest font %d px" % (len(f.sizes), min(f.sizes))); return
    OUT.mkdir(exist_ok=True)
    stem = OUT / "f02_framework_v11"
    paths = [stem.with_suffix(e) for e in (".svg", ".pdf", ".png")] + [OUT / "f02_framework_v11_provenance.json"]
    if not a.force and any(p.exists() for p in paths): sys.exit("refusing to overwrite: " + ", ".join(p.name for p in paths if p.exists()))
    paths[0].write_text(txt, encoding="utf-8")
    import f03_aurka_structure3d as T
    T.render(paths[0], paths[2], paths[1], 180 * H / W * 10)
    prov = dict(figure="Framework and data (schematic), version 11: split box as a table", script=pathlib.Path(__file__).name, renderer="headless Microsoft Edge",
                inputs={p.name: dict(path=str(p.relative_to(ROOT)), sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in (TSV, SUM, EXT)},
                notes=["no results and no date marks are drawn", "everything outside the split box is version 10"])
    paths[3].write_text(json.dumps(prov, indent=1, ensure_ascii=False), encoding="utf-8"); print("written:", ", ".join(p.name for p in paths))


if __name__ == "__main__":
    main()
