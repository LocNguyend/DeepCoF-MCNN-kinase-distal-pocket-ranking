"""Figure 3 for the fixed split (2026-12-13): the one-seed 3D figure (f03_aurka_structure3d_one) with the candidates of the fixed split.
A reference pockets; B DeepCoF-MCNN seed 2026 (the reference seed, as before); C P2Rank.  Only the candidate rows change.
Input: results_fixed/f1_aurka_candidates_2026-12-13.tsv.  Output: figures_out/f03_aurka_fixed.{svg,pdf,png} and _provenance.json.
  python -X utf8 figures_code/f03_aurka_fixed.py [--selftest] [--force]
"""
import argparse, csv, json, pathlib, sys
import xml.etree.ElementTree as ET
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import f03_aurka as B  # noqa: E402
import f03_aurka_structure as S  # noqa: E402
import f03_aurka_structure3d_one as T  # noqa: E402

NEW = B.ROOT / "results_fixed" / "f1_aurka_candidates_2026-12-13.tsv"


def load():
    D = B.load()
    D["cand_rows"] = [dict(r, method={"DeepCoF-MCNN": "DC", "P2Rank": "P2"}[r["method"]])
                      for r in csv.DictReader(open(NEW, encoding="utf-8"), delimiter="\t") if r["rank"] != "ATP"]
    return D


def check(D):
    # every Jaccard in the file, matched or not, is recomputed from the residues and the six reference pockets
    for key in (("DC", "2026"), ("P2", "-")):
        for c in S.cand_list(D, *key):
            j = {p: len(c["res"] & (D["pocket_res"][p] - D["unk"])) / len(c["res"] | (D["pocket_res"][p] - D["unk"])) for p in S.PCOL}
            if c["matched"]: assert abs(j[c["matched"]] - c["j"]) < 0.0006, (key, c["rank"], j)
            else: assert max(j.values()) < 0.25, (key, c["rank"], j)
    txt, summary, _, H = T.assemble(D); ET.fromstring(txt)
    assert summary["DC|2026"]["top3"] == ["1: p3 0.40", "2: –", "3: p5 0.25"], summary
    return txt, summary, H


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true"); ap.add_argument("--force", action="store_true"); a = ap.parse_args()
    D = load(); txt, summary, H = check(D)
    print(json.dumps(summary, ensure_ascii=False))
    if a.selftest: print("selftest OK: Jaccard values of the file reproduced from residues and reference pockets"); return
    stem = B.OUT / "f03_aurka_fixed"
    paths = [stem.with_suffix(e) for e in (".svg", ".pdf", ".png")] + [B.OUT / "f03_aurka_fixed_provenance.json"]
    if not a.force and any(p.exists() for p in paths): sys.exit("refusing to overwrite")
    paths[0].write_text(txt, encoding="utf-8"); T.render(paths[0], paths[2], paths[1], H)
    inputs = {k: B.F[k] for k in ("c6", "pockets", "labels")}; inputs["candidates"] = NEW
    paths[3].write_text(json.dumps(dict(figure="Figure 3, AURKA, fixed split", script=pathlib.Path(__file__).name,
                        inputs={k: dict(path=str(v.relative_to(B.ROOT)), sha256=B.sha(v)) for k, v in inputs.items()}, panels=summary), indent=1, ensure_ascii=False), encoding="utf-8")
    print("written:", ", ".join(p.name for p in paths))


if __name__ == "__main__":
    main()
