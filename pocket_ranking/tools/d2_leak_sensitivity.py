"""D2: endpoint pocket tach theo NHOM RO RI o muc kinase domain (giai doan D).

CHAY TREN SERVER GPU, canh c1:
  cd C:/jupyter/Luck/ATPbinding-botlz/boltz_e0
  python -I -X utf8 pocket_ranking_in/d2_leak_sensitivity.py [--selftest]

Cau hoi: ket qua cua bang chinh co phu thuoc vao cac kinase ma model da gap ho hang gan trong luc
huan luyen khong? Hai nhom da chot TRUOC khi tinh, tu phu luc D cua pocket_ranking/06_rules_split_2026-12-01.md
(cap cung cum domain nhung khac outer_fold, luat phu >= 150 cot):

  leak50  4 kinase  ABL1, SRC, KIT, FGFR2                 (identity domain >= 0,50 voi mot kinase o fold khac)
  leak40 22 kinase  leak50 + AGC va tyrosine kinase khac  (>= 0,40)

Khong dinh nghia lai gi: import thang c1_pocket_ranking.py va dung lai ham run_method cua no, nen dinh
nghia "hit" giong het bang chinh. Bang "tat ca" o day PHAI trung bang chinh - do la phep tu kiem.

Luu y khi doc: ro ri chi co the thoi phong hai model DA HUAN LUYEN tren nhan nay (ESM2+Probe+MCNN,
DeepCoF-MCNN). P2Rank va probe-only khong hoc tu nhan nay nen khong the bi anh huong; chung o day chi
de thay nhom kinase nao von de hon.
Ra: pocket_ranking_out/d2_leak_<date>.md
"""
import importlib.util, pathlib, sys

ARGV = sys.argv
ROOT = pathlib.Path(ARGV[ARGV.index("--root") + 1] if "--root" in ARGV else "C:/jupyter/Luck/ATPbinding-botlz/boltz_e0")
HERE = pathlib.Path(__file__).resolve().parent

LEAK50 = {"P00519", "P12931", "P10721", "P21802"}
LEAK40 = LEAK50 | {"O14733", "O15530", "O75385", "P04629", "P07332", "P17612", "P31749", "P31751",
                   "P54646", "Q02750", "Q06187", "Q08345", "Q13043", "Q13131", "Q13976", "Q6PHR2",
                   "Q92918", "Q9UK32"}
KS = (1, 3, 5, 10)


def load_c1():
    p = HERE / "c1_pocket_ranking.py"
    spec = importlib.util.spec_from_file_location("c1", p)
    m = importlib.util.module_from_spec(spec)
    sys.argv = ["c1", "--root", str(ROOT)]          # c1 doc --root luc import
    spec.loader.exec_module(m)
    return m


def rate(res, keep):
    """Top-k hit rate tren tap kinase keep; None neu nhom rong."""
    out = []
    for k in KS:
        h = {u: v for u, v in res["hits"][k].items() if u in keep}
        out.append(sum(h.values()) / len(h) if h else float("nan"))
    return out, len({u for u in res["hits"][KS[0]] if u in keep})


def table(results, groups):
    L = ["| Phuong phap | Nhom | n kinase | Top-1 | Top-3 | Top-5 | Top-10 |", "|---|---|---:|---|---|---|---|"]
    for res in results:
        for gname, keep in groups:
            v, n = rate(res, keep)
            L.append(f"| {res['name']} | {gname} | {n} | " + " | ".join(f"{x:.3f}" if x == x else "nan" for x in v) + " |")
    return L


def main():
    c1 = load_c1()
    results = c1.main()
    assert results, "c1.main() phai tra ve danh sach ket qua (sua mot dong: return results)"
    allk = set(results[0]["hits"][1])
    groups = [("tat ca (tu kiem: phai trung bang chinh)", allk),
              ("bo leak50 (4 kinase)", allk - LEAK50),
              ("chi leak50", allk & LEAK50),
              ("co ho hang >= 0,40 o fold khac", allk & LEAK40),
              ("khong co (sach o 0,40)", allk - LEAK40)]
    date = c1.newest("c0_inputs_*.tsv").stem.replace("c0_inputs_", "")
    L = [f"# D2 — endpoint pocket tach theo nhom ro ri o muc kinase domain ({date})", "",
         f"Mau so goc: {len(allk)} kinase. Nhom chot truoc o phu luc D cua 06_rules_split_2026-12-01.md.",
         f"leak50 co mat trong mau so: {sorted(allk & LEAK50)}; leak40: {len(allk & LEAK40)} kinase.", "",
         "Ro ri chi co the thoi phong hai model da huan luyen tren nhan nay. P2Rank va probe-only khong hoc tu nhan nay.", ""]
    L += table(results, groups)
    f = ROOT / "pocket_ranking_out" / f"d2_leak_{date}.md"
    f.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


def selftest():
    assert len(LEAK50) == 4 and len(LEAK40) == 22, (len(LEAK50), len(LEAK40))
    assert LEAK50 < LEAK40
    fake = dict(hits={k: {"A": 1, "B": 0, "P00519": 1} for k in KS})
    v, n = rate(fake, {"A", "B", "P00519"} - LEAK50)
    assert n == 2 and abs(v[0] - 0.5) < 1e-9, (v, n)
    print("selftest ok: nhom leak50 4 kinase, leak40 22 kinase, ham rate loc dung")


if __name__ == "__main__":
    selftest() if "--selftest" in ARGV else main()
