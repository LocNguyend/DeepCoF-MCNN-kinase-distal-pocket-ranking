"""GENERADO por s1_long6_mk_eval.py desde long6_eval.py; no sua tay."""
"""Cham tap test doc lap (sau protein dai, cua so 560): E1-E4 va P-a, P-c cua pocket_ranking/11_rules_independent_test_long_2026-12-02.md.
CHAY TREN SERVER (CPU), sau s1_long6_scores.py build va sau khi P2Rank da chay tren cac cau truc cua ROOT6:
  cd C:/jupyter/Luck/ATPbinding-botlz/boltz_e0
  python -I -X utf8 pocket_ranking_in/long6_eval.py [--selftest]
Khong dinh nghia lai gi: d7.run_all (variant V0 = 60 hat giong, Jaccard 0,25, split "seq" tuc file diem khong tien to), c1.run_method, make_pockets (single linkage 8 A)
va e2.make_pockets_dp (density peaks 8 A, cach gom chinh cua tap nay, E2); doc ROOT6 = long6_eval/ bang --root cua c1, d7, e2.
Khong kiem dinh, khong khoang bootstrap (E3). Ra: long6_eval/out/long6_report.md va long6_counts.tsv."""
import importlib.util, os, pathlib, statistics, sys

ROOT = "C:/jupyter/Luck/ATPbinding-botlz/boltz_e0"
R6 = ROOT + "/long6_eval_s1"
HERE = pathlib.Path(__file__).resolve().parent
WINDOW = {"P00533": (584, 1143), "Q9UM73": (964, 1523), "P08069": (808, 1367), "O14976": (1, 560), "Q9NSY1": (1, 560), "Q9Y5S2": (1, 560)}
GENE = {"P00533": "EGFR", "Q9UM73": "ALK", "P08069": "IGF1R", "O14976": "GAK", "Q9NSY1": "BMP2K", "Q9Y5S2": "CDC42BPB"}
DECLARED = (6, 9, {"T1": 4, "T2": 2, "T3": 3})       # so kinase, so pocket, tang: da ghi o muc 9a-2 cua file quy tac TRUOC khi co diem
KS = (1, 3, 5, 10)
EDGE = 25                                            # P-c: residue trong 25 vi tri dau cua so o moi dau


def load(name, argv):
    spec = importlib.util.spec_from_file_location(name, HERE / f"{name}.py")
    m = importlib.util.module_from_spec(spec)
    sys.path.insert(0, str(HERE))
    old, sys.argv = sys.argv, argv
    try:
        spec.loader.exec_module(m)
    finally:
        sys.argv = old
    return m


def rate(res, k):
    h = res["hits"][k]
    return sum(h.values()) / len(h)


def pocket_ranks(res):
    """{ma reference pocket: hang cua ung vien khop} cho cac pocket tim thay."""
    return {r["matched_ref"]: int(r["rank"]) for r in res["rows"] if r["rank"] != "ATP" and r["matched_ref"] and r["matched_ref"] != "atp_core"}


def ms(v):
    return f"{statistics.mean(v):.3f}" if len(v) == 1 else f"{statistics.mean(v):.3f} ± {statistics.stdev(v):.3f}"


def summary_table(runs, tier=None):
    """runs = [(method, seed, name, res)] -> dong markdown cua tung mo hinh (gop ba seed) va tung baseline."""
    by = {}
    for method, seed, name, res in runs:
        by.setdefault(name.split(" [")[0], []).append(res)
    lines = []
    for name, rs in by.items():
        if tier is None:
            cells = [ms([rate(r, k) for r in rs]) for k in KS]
            cand = ms([statistics.mean(r["n_cand"]) for r in rs])
        else:
            cells = [ms([sum(r["hits_t"][tier][k].values()) / len(r["hits_t"][tier][k]) for r in rs]) if rs[0]["hits_t"][tier][k] else "không có" for k in KS]
            cand = ""
        lines.append(f"| {name} | " + " | ".join(cells) + (f" | {cand} |" if tier is None else " |"))
    return lines


def edge_table(c1, names_files):
    """P-c: ti le residue top-10 nam trong EDGE vi tri o hai dau cua so, so voi ti le ky vong neu diem khong phu thuoc vi tri."""
    out = []
    for label, fn in names_files:
        sc = c1.read_pred(fn)
        near = tot = 0
        for u, (a, b) in WINDOW.items():
            top = sorted(sc[u], key=lambda p: (-sc[u][p], p))[:10]
            near += sum(1 for p in top if p - a < EDGE or b - p < EDGE)
            tot += len(top)
        out.append(f"| {label} | {near}/{tot} | {near / tot:.3f} |")
    return out, 2 * EDGE / 560


def run_all_constructions():
    d7 = load("d7_declared_checks", ["d7", "--root", R6])
    d11 = load("d11_density_domain", ["d11", "--root", R6])
    out = {}
    for cons in ("dp", "sl"):
        c1 = d7.load_c1()
        if cons == "dp":
            d11.with_dp(c1)
        out[cons] = (c1, [(m, sd, nm, res) for v, m, sp, sd, nm, res in d7.run_all(c1, d7.VARIANTS[:1], d7.SPLITS[:1])])
        res0 = out[cons][1][0][3]
        got = (len(res0["kinases"]), sum(res0["tot_ref"].values()), dict(res0["tot_ref"]))
        assert got == DECLARED, ("mau so khac dieu da ghi truoc", got, DECLARED)
    return out


def report(out):
    L = ["# Tập test độc lập, sáu protein dài, cửa sổ 560, model nhãn đơn (13_rules_long6_single_label_2026-12-04.md)", "",
         "Mẫu số: 6 kinase, 9 reference pocket (T1 4, T2 2, T3 3) như mục 9a-2. Mean ± SD trên ba seed cho hai model; baseline một giá trị. Không kiểm định, không khoảng bootstrap (E3).", ""]
    names = {"dp": "density peaks 8 Å (cách gom chính của tập này)", "sl": "single linkage 8 Å (quy tắc chính của bài)"}
    for cons in ("dp", "sl"):
        c1, runs = out[cons]
        L += [f"## Cách gom: {names[cons]}", "", "| Phương pháp | Top-1 | Top-3 | Top-5 | Top-10 | Ứng viên/kinase |", "|---|---|---|---|---|---|"] + summary_table(runs) + [""]
        for t in ("T1", "T2", "T3"):
            n = runs[0][3]["tot_ref"][t]
            L += [f"### Tầng {t} ({n} pocket)", "", "| Phương pháp | Top-1 | Top-3 | Top-5 | Top-10 |", "|---|---|---|---|---|"] + summary_table(runs, t) + [""]
        L += ["### Từng kinase (1 = có ít nhất một reference pocket khớp trong Top-3, 0 = không)", "", "| Phương pháp | Seed | " + " | ".join(GENE[u] for u in WINDOW) + " |", "|---|---|" + "---|" * 6]
        for method, seed, name, res in runs:
            hit = {u: res["hits"][3].get(u) for u in WINDOW}
            L.append(f"| {name.split(' [')[0]} | {seed} | " + " | ".join("-" if hit[u] is None else str(hit[u]) for u in WINDOW) + " |")
        L += ["", "### Hạng của ứng viên khớp từng reference pocket (— là không khớp)", ""]
        ids = sorted(r["id"] for rs in c1.read_reference()[0].values() for r in rs if r["stratum"] in ("T1", "T2", "T3"))
        L += ["| Phương pháp | Seed | " + " | ".join(ids) + " |", "|---|---|" + "---|" * len(ids)]
        for method, seed, name, res in runs:
            pr = pocket_ranks(res)
            L.append(f"| {name.split(' [')[0]} | {seed} | " + " | ".join(str(pr.get(i, "—")) for i in ids) + " |")
        L += [""]
    c1 = out["dp"][0]
    rows, exp = edge_table(c1, [(f"{lab} {fn.rsplit('-', 1)[-1] if fn.endswith(('7', '8')) else 's2026'}", fn) for lab, files in c1.MODELS.items() for fn in files])
    L += ["## P-c: residue top-10 gần hai đầu cửa sổ", "", f"Residue trong {EDGE} vị trí đầu hoặc cuối cửa sổ; nếu điểm không phụ thuộc vị trí thì tỉ lệ kỳ vọng là {exp:.3f}.", "",
          "| Model, seed | Top-10 gần đầu cửa sổ | Tỉ lệ |", "|---|---|---|"] + rows + [""]
    return "\n".join(L) + "\n"


def tsv(out):
    rows = ["construction\tmethod\tseed\tname\tn_kinase\th1\th3\th5\th10\tcand"]
    for cons in ("dp", "sl"):
        for method, seed, name, res in out[cons][1]:
            rows.append("\t".join(map(str, [cons, method, seed, name, len(res["kinases"])] + [sum(res["hits"][k].values()) for k in KS] + [sum(res["n_cand"])])))
    return "\n".join(rows) + "\n"


def selftest():
    res = dict(hits={1: {"a": 0, "b": 1}, 3: {"a": 1, "b": 1}, 5: {"a": 1, "b": 1}, 10: {"a": 1, "b": 1}},
               hits_t={"T1": {k: {"a": 1, "b": 0} for k in KS}, "T2": {k: {} for k in KS}, "T3": {k: {"b": 1} for k in KS}},
               n_cand=[4, 6], rows=[dict(rank="1", matched_ref="r1"), dict(rank="ATP", matched_ref="atp_core"), dict(rank="3", matched_ref="r2"), dict(rank="2", matched_ref="")])
    assert rate(res, 1) == 0.5 and rate(res, 3) == 1.0
    assert pocket_ranks(res) == {"r1": 1, "r2": 3}
    assert ms([0.5]) == "0.500" and ms([0.5, 1.0, 0.0]) == "0.500 ± 0.500"
    t = summary_table([("Q", "2026", "M [s2026]", res), ("Q", "2027", "M [s2027]", res)])
    assert t == ["| M | 0.500 ± 0.000 | 1.000 ± 0.000 | 1.000 ± 0.000 | 1.000 ± 0.000 | 5.000 ± 0.000 |"], t
    t2 = summary_table([("Q", "2026", "M [s2026]", res)], "T2")
    assert t2 == ["| M | không có | không có | không có | không có |"], t2
    t3 = summary_table([("Q", "2026", "M [s2026]", res)], "T3")
    assert t3 == ["| M | 1.000 | 1.000 | 1.000 | 1.000 |"], t3
    print("selftest ok")


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        selftest()
    else:
        out = run_all_constructions()
        os.makedirs(R6 + "/out", exist_ok=True)
        open(R6 + "/out/long6_report.md", "w", encoding="utf-8", newline="").write(report(out))
        open(R6 + "/out/long6_counts.tsv", "w", encoding="utf-8", newline="").write(tsv(out))
        print(report(out))
