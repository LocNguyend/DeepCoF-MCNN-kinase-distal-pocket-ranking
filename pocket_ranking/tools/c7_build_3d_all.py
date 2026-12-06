"""C7: HTML 3D cho 43 kinase cua endpoint (mot file, chay offline).

  python -I -X utf8 pocket_ranking/tools/c7_build_3d_all.py [--selftest]

Vao : results/c6_all_kinases_2026-12-01.json (c6_export_all_kinases.py chay tren server)
      results/a1_label_states_2026-12-01_pdbfull_res3.tsv (ten gene, fold)
      results/c1_main_table_2026-12-01.md (bang chinh, de doi chieu)
      tools/c7_3d_template.html, tools/vendor/three_r160_bundle.js
Ra  : results/c7_kinases_3d_2026-12-01.html
Truoc khi ghi (va khi --selftest) tinh lai Top-1/3/5/10, so ung vien va Top-3 tang T3 tu du lieu nhung vao,
phai trung TUNG O voi bang chinh.
"""
import csv, json, pathlib, re, sys

HERE = pathlib.Path(__file__).resolve().parent
RES = HERE.parent / "results"


def table_name(m):
    if m == "P2Rank":
        return "P2Rank (hang goc)"
    if m.startswith("Probe-only"):
        return m + " (max)"
    label, seed = m.rsplit(" ", 1)
    return f"{label} [{seed}]"


def check(data):
    md = (RES / "c1_main_table_2026-12-01.md").read_text(encoding="utf-8")
    main = md.split("## Tang T1")[0]
    t3 = md.split("## Tang T3")[1].split("## Do phu")[0]
    cells = lambda block, name: [c.strip() for c in
                                 re.search(r"^\| " + re.escape(name) + r" \|(.*)\|\s*$", block, re.M).group(1).split("|")]
    assert len(data) == 43, len(data)
    n = 0
    for m in next(iter(data.values()))["m"]:
        row, row3 = cells(main, table_name(m)), cells(t3, table_name(m))
        pk = {u: d["m"][m]["pk"] for u, d in data.items()}
        for i, k in enumerate((1, 3, 5, 10)):
            v = sum(any(p[3] and 0 < p[1] <= k for p in pk[u]) for u in data) / len(data)
            assert f"{v:.3f}" == row[i].split()[0], (m, k, v, row[i])
            n += 1
        v = sum(p[1] > 0 for u in data for p in pk[u]) / len(data)
        assert f"{v:.1f}" == row[4], (m, "ung vien", v, row[4])
        ids = {u: {r[0] for r in d["refs"] if r[1] == "T3"} for u, d in data.items()}
        kin = [u for u in data if ids[u]]
        v = sum(any(p[3] in ids[u] and 0 < p[1] <= 3 for p in pk[u]) for u in kin) / len(kin)
        assert f"{v:.3f}" == row3[1], (m, "T3", v, row3[1])
        n += 2
    assert n == 54, n
    print(f"selftest ok: {n} o tinh lai tu du lieu 43 kinase trung c1_main_table")


def main():
    data = json.loads((RES / "c6_all_kinases_2026-12-01.json").read_text(encoding="utf-8"))
    check(data)
    if "--selftest" in sys.argv:
        return
    lab = {r["uniprot"]: r for r in csv.DictReader(
        open(RES / "a1_label_states_2026-12-01_pdbfull_res3.tsv", encoding="utf-8"), delimiter="\t")}
    for u, d in data.items():
        d["gene"] = lab[u]["gene"]
        d["fold"] = int(lab[u]["fold"]) if lab[u]["fold"] != "" else None
    assert data["O14965"]["gene"] == "AURKA" and data["O14965"]["fold"] == 2
    tpl = (HERE / "c7_3d_template.html").read_text(encoding="utf-8")
    three = (HERE / "vendor" / "three_r160_bundle.js").read_text(encoding="utf-8")
    blob = json.dumps(dict(K=data), separators=(",", ":")).replace("</", "<\\/")
    assert tpl.count("/*__DATA__*/null") == 1 and tpl.count("/*__THREE__*/") == 1 and "</script" not in three
    out = RES / "c7_kinases_3d_2026-12-01.html"
    out.write_text(tpl.replace("/*__THREE__*/", three).replace("/*__DATA__*/null", blob), encoding="utf-8", newline="\n")
    print("wrote", out, out.stat().st_size, "bytes")


if __name__ == "__main__":
    main()
