"""C11: hinh AURKA theo pocket cho manuscript, va bang hang cua pocket 2 theo tung phuong phap.

  python -I -X utf8 pocket_ranking/tools/c11_aurka_paper_figure.py [--selftest]

Vao : results/aurka_pockets_2026-12-01.tsv (cac dong AURKA cua c1_pockets tren server: file diem da cong bo va split sach),
      results/c0_inputs_2026-12-01_res3.tsv (reference pocket, nen khe ATP, residue unknown),
      results/c3_aurka_figure_2026-12-01_v3.svg (hinh day du cua c3/c9/c10; CHI DOC).
Ra  : ../manuscript/figures/figure_aurka_pockets.svg va .png (bo tieu de va ghi chu cua slide; chu thich nam trong bai).
--selftest: Jaccard tinh lai phai trung cot jaccard cua c1_pockets, va moi so in trong hinh phai trung so tinh lai.
"""
import csv, importlib.util, pathlib, re, subprocess, sys
from xml.etree import ElementTree as ET

HERE = pathlib.Path(__file__).resolve().parent
RES = HERE.parent / "results"
FIGDIR = HERE.parent.parent / "manuscript" / "figures"
SRC = RES / "c3_aurka_figure_2026-12-01_v3.svg"
EDGE = pathlib.Path("C:/Program Files (x86)/Microsoft/Edge/Application/msedge.exe")
U, THR = "O14965", 0.25

spec = importlib.util.spec_from_file_location("c3", HERE / "c3_aurka_figure.py")
c3 = importlib.util.module_from_spec(spec); spec.loader.exec_module(c3)          # dung lai unpack va jac


def load():
    refs, atp, unk = {}, None, None
    for r in csv.DictReader(open(RES / "c0_inputs_2026-12-01_res3.tsv", encoding="utf-8"), delimiter="\t"):
        if r["uniprot"] == U:
            if r["kind"] == "ref":
                refs[r["key"].split("_")[1]] = (r["extra"], c3.unpack(r["positions"]))
            elif r["kind"] == "atp":
                atp = c3.unpack(r["positions"])
            else:
                unk = c3.unpack(r["positions"])
    rows = list(csv.DictReader(open(RES / "aurka_pockets_2026-12-01.tsv", encoding="utf-8"), delimiter="\t"))
    return refs, atp, unk, rows


def per_method():
    """-> {(split, method): dict(n, atp_removed, counted_rank, counted_j, best_j, best_rank, best_counted_for, atp_best)}"""
    refs, atp, unk, rows = load()
    out = {}
    for key in dict.fromkeys((r["split"], r["method"]) for r in rows):
        g = [r for r in rows if (r["split"], r["method"]) == key]
        cand = [dict(rank=int(r["rank"]), raw=int(r["rank_raw"]), ref=r["matched_ref"].replace(U + "_", ""),
                     j=r["jaccard"], res={int(x) for x in r["residues"].split(",")}) for r in g if r["rank"] != "ATP"]
        for p in cand:
            if p["ref"]:
                assert abs(c3.jac(p["res"], refs[p["ref"]][1], unk) - float(p["j"])) < 0.0011, (key, p["rank"], p["ref"])
        atp_row = [r for r in g if r["rank"] == "ATP"]
        assert len(atp_row) == 1
        with_p2 = [(c3.jac(p["res"], refs["p2"][1], unk), p) for p in cand]
        best_j, best = max(with_p2, key=lambda t: (t[0], -t[1]["rank"]))
        counted = [p for p in cand if p["ref"] == "p2"]
        out[key] = dict(n=len(cand), atp_removed=bool(atp_row[0]["rank_raw"]),
                        counted_rank=counted[0]["raw"] if counted else None,
                        best_j=best_j, best_rank=best["raw"] if best_j > 0 else None, best_for=best["ref"] if best_j > 0 else "",
                        atp_best=max(c3.jac(p["res"], atp, unk) for p in cand),
                        shares_p2=sum(bool((p["res"] - unk) & (refs["p2"][1] - unk)) for p in cand),
                        shared_best=len((best["res"] - unk) & (refs["p2"][1] - unk)))
    return out, refs


def svg_texts(s):
    return [x.text for x in ET.fromstring(s.encode("utf-8")).iter() if x.tag.endswith("text") and x.text]


def selftest():
    t, refs = per_method()
    assert refs["p2"][0] == refs["p3"][0] == "T1" and len(refs["p2"][1]) == 14 and len(refs["p3"][1]) == 11
    dc = [t[("stored", f"DeepCoF-MCNN [s{s}]")] for s in (2026, 2027, 2028)]
    ep = [t[("stored", f"ESM2+Probe+MCNN [s{s}]")] for s in (2026, 2027, 2028)]
    assert [f"{x['best_j']:.2f}" for x in dc] == ["0.26", "0.20", "0.09"] and [f"{x['best_j']:.2f}" for x in ep] == ["0.33", "0.41", "0.26"]
    assert [x["counted_rank"] for x in dc] == [None] * 3 and [x["counted_rank"] for x in ep] == [1, 1, None]
    assert not any(x["atp_removed"] for x in t.values())
    p2r = t[("stored", "P2Rank (hang goc)")]
    assert (p2r["n"], p2r["shares_p2"], p2r["counted_rank"]) == (9, 0, None)
    texts = svg_texts(SRC.read_text(encoding="utf-8"))
    for key, x in ((("stored", "DeepCoF-MCNN [s2026]"), dc[0]), (("stored", "ESM2+Probe+MCNN [s2026]"), ep[0]), (("stored", "P2Rank (hang goc)"), p2r)):
        assert f"ATP pocket: not found (best Jaccard {x['atp_best']:.2f})" in texts, (key, x["atp_best"])
    assert f"#1 reaches pocket 2: Jaccard {dc[0]['best_j']:.2f}" in texts and f"{dc[0]['shared_best']} of 14 pocket-2 residues are in it" in texts
    assert f"Pocket 2: rank 1 of 1, Jaccard {ep[0]['best_j']:.2f}" in texts and f"{ep[0]['shared_best']} of 14 pocket-2 residues are in it" in texts
    print("selftest ok: Jaccard trung c1_pockets; pocket 2 duoc tinh DC 0/3, ESM2+Probe 2/3; so in trong hinh trung so tinh lai")


def paper_svg():
    """Bo tieu de, phu de, bon dong ghi chu va hai dong chan; keo chu giai len; cat khung."""
    s = SRC.read_text(encoding="utf-8")
    drop_y = {"58.0", "94.0", "814.0", "846.0", "878.0", "910.0", "1010.0", "1040.0"}
    keep, dropped = [], 0
    for line in s.split("\n"):
        m = re.match(r'<text x="40\.0" y="([\d.]+)"', line)
        if m and m[1] in drop_y:
            dropped += 1
            continue
        line = re.sub(r' (y|cy)="(9[3-9]\d\.\d)"', lambda m: f' {m[1]}="{float(m[2]) - 128:.1f}"', line)
        keep.append(line)
    assert dropped == len(drop_y), dropped
    s = "\n".join(keep)
    top, height = 112, 750
    assert 'viewBox="0 0 1840 1076" width="1840" height="1076"' in s
    s = s.replace('viewBox="0 0 1840 1076" width="1840" height="1076"', f'viewBox="0 {top} 1840 {height}" width="1840" height="{height}"')
    ET.fromstring(s.encode("utf-8"))
    return s, 1840, height


def main():
    selftest()
    s, w, h = paper_svg()
    svg, png = FIGDIR / "figure_aurka_pockets.svg", FIGDIR / "figure_aurka_pockets.png"
    svg.write_text(s, encoding="utf-8", newline="\n")
    subprocess.run([str(EDGE), "--headless", "--disable-gpu", "--hide-scrollbars", "--force-device-scale-factor=2",
                    f"--window-size={w},{h}", f"--screenshot={png}", svg.as_uri()], check=True, capture_output=True, timeout=90)
    print("wrote", svg.name, svg.stat().st_size, "bytes;", png.name, png.stat().st_size, "bytes")


if __name__ == "__main__":
    selftest() if "--selftest" in sys.argv else main()
