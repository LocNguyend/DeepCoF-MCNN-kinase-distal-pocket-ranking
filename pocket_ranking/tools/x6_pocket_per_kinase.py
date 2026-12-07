"""X6 (2026-12-07): hit theo kinase cho k = 1..10 va so ung vien theo kinase, mean-shift o chinh sigma = 4 A, tau = 0,3, nhan duy nhat S1, split chuoi va split domain.
Quy tac: pocket_ranking/26_rules_review_q1_extra_analyses_2026-12-07.md (muc C). Chi doi KS cua c1 thanh 1..10; khong doi cach gom, khong chay luoi.
  --selftest   (local)   kiem EXPECT (15 dong MS s4 t0.3 cua x3/x4) va ham gop theo kinase tren du lieu tong hop
  run          (server, CPU)  cd C:/jupyter/Luck/ATPbinding-botlz/boltz_e0 ; python -I -X utf8 pocket_ranking_in/x6_pocket_per_kinase.py run
               ghi pocket_ranking_out/x6/x6_per_kinase.tsv; tu kiem: tong hit k = 1, 3, 5, 10 cua moi lan chay phai dung lai EXPECT, neu khong thi dung va khong ghi."""
import importlib.util, pathlib, sys, types

ARGV = sys.argv
HERE = pathlib.Path(__file__).resolve().parent
DATE = "2026-12-07"
NL, TAB = chr(10), chr(9)
_spec = importlib.util.spec_from_file_location("x3_meanshift_pockets", HERE / "x3_meanshift_pockets.py")
x3 = importlib.util.module_from_spec(_spec); sys.path.insert(0, str(HERE)); _spec.loader.exec_module(x3)
MAIN = (4.0, 0.3)
KS10 = tuple(range(1, 11))
TIERS = ("T1", "T2", "T3")
# split method seed cand h1 h3 h5 h10 (x3_s1_main_cells_counts_2026-12-06.tsv va x4_dom_counts_2026-12-07.tsv, dong MS s4 t0.3)
EXPECT = """seq P2 - 429 3 9 11 16
seq c0 - 72 8 10 10 10
seq c1 - 104 8 12 12 12
seq Q 2026 229 5 11 15 16
seq Q 2027 209 4 9 16 16
seq Q 2028 210 3 6 9 10
seq DC 2026 237 7 12 16 17
seq DC 2027 231 7 16 17 17
seq DC 2028 223 9 14 18 18
dom Q 2026 254 8 11 16 17
dom Q 2027 241 7 11 13 14
dom Q 2028 240 7 9 14 17
dom DC 2026 234 6 9 10 10
dom DC 2027 241 6 12 15 16
dom DC 2028 234 5 13 16 17"""
HEAD = ["split", "method", "seed", "kinase", "cluster", "n_cand"] + [f"h{k}" for k in KS10] + [f"{t}_h{k}" for t in TIERS for k in (3, 10)]


def expect():
    out = {}
    for l in EXPECT.splitlines():
        c = l.split()
        out[(c[0], c[1], c[2])] = [int(x) for x in c[3:]]
    return out


def per_kinase_rows(split, method, seed, res):
    """Dong theo kinase cua mot lan chay; hit 0/1, tang khong co reference pocket -> NA."""
    rows = []
    for i, u in enumerate(res["kinases"]):
        r = [split, method, seed, u, res["clu"][u], res["n_cand"][i]] + [res["hits"][k][u] for k in KS10]
        for t in TIERS:
            for k in (3, 10):
                r.append(res["hits_t"][t][k].get(u, "NA"))
        rows.append([str(x) for x in r])
    return rows


def totals(rows):
    """-> [cand, h1, h3, h5, h10] cua cac dong theo kinase cua mot lan chay."""
    ix = {n: i for i, n in enumerate(HEAD)}
    return [sum(int(r[ix["n_cand"]]) for r in rows)] + [sum(int(r[ix[f"h{k}"]]) for r in rows) for k in (1, 3, 5, 10)]


def selftest():
    e = expect()
    assert len(e) == 15 and all(len(v) == 5 for v in e.values())
    assert HEAD[:6] == ["split", "method", "seed", "kinase", "cluster", "n_cand"] and len(HEAD) == 6 + 10 + 6
    fake = dict(kinases=["A", "B"], clu={"A": "c1", "B": "c2"}, n_cand=[3, 2], hits={k: {"A": int(k >= 2), "B": int(k >= 3)} for k in KS10},
                hits_t={t: {k: ({"A": 1} if t == "T1" else {}) for k in KS10} for t in TIERS})
    rows = per_kinase_rows("seq", "DC", 2026, fake)
    assert len(rows) == 2 and len(rows[0]) == len(HEAD) and rows[1][HEAD.index("T1_h3")] == "NA" and rows[0][HEAD.index("T1_h3")] == "1"
    assert totals(rows) == [5, 0, 2, 2, 2]
    print("selftest ok: 15 dong EXPECT, cot theo kinase, NA cho tang khong co reference pocket, tong hit")


def run():
    x1 = x3.load("x1_experimental_structure")
    k12, d7, d11 = x1.server_mods()
    orig = d7.load_c1

    def load_c1_k10():
        c = orig(); c.KS = KS10                                          # run_method doc KS cua c1 luc goi
        return c
    d7.load_c1 = load_c1_k10
    c1 = orig()
    OUT = c1.OUTD / "x6"; OUT.mkdir(parents=True, exist_ok=True)
    d11x = types.SimpleNamespace(with_dp=lambda c: x3.with_ms(c, *MAIN))
    x3.CUR[0] = "MS s4 t0.3"
    rows, e, seen = [], expect(), set()
    for sp in (("seq", "S1-"), ("dom", "S1D-")):
        _, got = x3.runs_split(x1, k12, d7, d11x, True, sp)
        for m, sd, nm, res in got:
            assert len(res["kinases"]) == 43 and sum(res["tot_ref"].values()) == 114 and set(res["hits"]) == set(KS10), (sp, m, sd)
            r = per_kinase_rows(sp[0], m, sd if sd is not None else "-", res)
            key = (sp[0], m, str(sd) if sd is not None else "-")
            assert key in e and totals(r) == e[key], (key, totals(r), e.get(key))
            seen.add(key); rows += r
        print(sp[0], "xong", len(got), flush=True)
    assert seen == set(e), sorted(set(e) - seen)
    (OUT / "x6_per_kinase.tsv").write_text(NL.join([TAB.join(HEAD)] + [TAB.join(r) for r in rows]) + NL, encoding="utf-8", newline=NL)
    print(f"selftest ok: {len(seen)} lan chay dung lai EXPECT; {len(rows)} dong theo kinase ghi vao {OUT / 'x6_per_kinase.tsv'}", flush=True)


if __name__ == "__main__":
    selftest() if "--selftest" in ARGV else run() if "run" in ARGV else print(__doc__)
