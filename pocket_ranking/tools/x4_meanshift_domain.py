"""X4 (2026-12-07): mean-shift tren split domain (nhan duy nhat S1, prefix S1D-), hai model, ba seed. Quy tac: pocket_ranking/22_rules_meanshift_domain_2026-12-07.md.
Chi them split domain vao x3_meanshift_pockets: hai cach gom, density peaks 8 A (dung lai d11, de tu kiem) va mean-shift o chinh sigma = 4 A, tau = 0,3; khong chay luoi.
  --selftest   (numpy, local)   selftest cua x3, sau do 6 dong mong doi khop results_s1/d11_counts.tsv neu co
  run          (server, CPU)    cd C:/jupyter/Luck/ATPbinding-botlz/boltz_e0 ; python -I -X utf8 pocket_ranking_in/x4_meanshift_domain.py run
               can pocket_ranking_in/x3_meanshift_pockets.py va cac file no can; ghi pocket_ranking_out/x4_dom/{x4_counts.tsv,x4_report.md}
               tu kiem: density peaks tren split dom phai dung lai tung dong H0 dom cua d11_counts.tsv (EXPECT, 6 dong)"""
import importlib.util, pathlib, statistics, sys, types

ARGV = sys.argv
HERE = pathlib.Path(__file__).resolve().parent
DATE = "2026-12-07"
_spec = importlib.util.spec_from_file_location("x3_meanshift_pockets", HERE / "x3_meanshift_pockets.py")
x3 = importlib.util.module_from_spec(_spec); sys.path.insert(0, str(HERE)); _spec.loader.exec_module(x3)
KS, TIERS = x3.KS, x3.TIERS
SPLIT = ("dom", "S1D-")
WAYS = [("DP", None), ("MS s4 t0.3", (4.0, 0.3))]
# results_s1/d11_counts.tsv, cac dong H0 split dom: variant method split seed cand h1 h3 h5 h10 t1a t2a t3a t1b t2b t3b cov1 cov3 cov5 cov10 atp atp1 ci3
EXPECT = """H0	Q	dom	2026	194	7	12	14	14	9	3	1	10	4	3	7	14	18	18	3	1	-
H0	Q	dom	2027	175	7	10	11	11	8	1	1	9	1	1	7	11	13	13	5	2	-
H0	Q	dom	2028	189	7	11	12	12	9	1	1	10	1	1	7	12	14	14	3	3	-
H0	DC	dom	2026	165	4	13	15	15	10	1	2	11	2	3	4	14	17	17	4	2	-
H0	DC	dom	2027	190	5	11	13	13	7	2	2	8	2	4	5	11	15	16	1	1	-
H0	DC	dom	2028	163	4	10	12	12	8	1	1	9	1	2	4	10	12	12	6	4	-"""
NL, TAB = chr(10), chr(9)


def expect():
    out = {}
    for l in EXPECT.splitlines():
        c = l.split(TAB)
        out[(c[1], c[3])] = [int(x) for x in c[4:19]]
    return out


def counts(res):
    return ([sum(res["n_cand"])] + [sum(res["hits"][k].values()) for k in KS] + [sum(res["hits_t"][t][k].values()) for k in (3, 10) for t in TIERS] +
            [res["cov"][k] for k in KS])


def selftest():
    x3.selftest()
    e = expect()
    assert len(e) == 6 and all(len(v) == 15 for v in e.values()) and {k[0] for k in e} == {"Q", "DC"}
    f = HERE.parent / "results_s1" / "d11_counts.tsv"
    if f.exists():
        loc = [l.split(TAB) for l in f.read_text(encoding="utf-8").splitlines() if (TAB + "dom" + TAB) in l]
        assert {(c[1], c[3]): [int(x) for x in c[4:19]] for c in loc} == e
    print("selftest ok: x3 y 6 dong mong doi cua density peaks split dom")


def run():
    x1 = x3.load("x1_experimental_structure")
    k12, d7, d11 = x1.server_mods()
    c1 = d7.load_c1()
    OUT = c1.OUTD / "x4_dom"; OUT.mkdir(parents=True, exist_ok=True)
    allruns = []                                                      # (way, method, seed, res)
    for way, par in WAYS:
        x3.CUR[0] = way
        d11x = d11 if par is None else types.SimpleNamespace(with_dp=lambda c, par=par: x3.with_ms(c, *par))
        _, got = x3.runs_split(x1, k12, d7, d11x, True, SPLIT)
        allruns += [(way, m, sd, res) for m, sd, nm, res in got]
        print(way, "xong", len(got), flush=True)
    e = expect(); n = 0
    for way, m, sd, res in allruns:
        if way != "DP":
            continue
        assert e[(m, str(sd))] == counts(res), (m, sd, counts(res), e[(m, str(sd))])
        n += 1
    assert n == 6, n
    print("selftest ok: density peaks split dom dung lai 6 dong H0 dom cua d11_counts.tsv", flush=True)
    head = "way split method seed kinases ref_T1 ref_T2 ref_T3 cand h1 h3 h5 h10 t1_3 t2_3 t3_3 t1_10 t2_10 t3_10 cov1 cov3 cov5 cov10".split()
    rows = [TAB.join(head)]
    for way, m, sd, res in allruns:
        assert len(res["kinases"]) == 43 and sum(res["tot_ref"].values()) == 114
        rows.append(TAB.join(map(str, [way, "dom", m, sd, len(res["kinases"])] + [res["tot_ref"][t] for t in TIERS] + counts(res))))
    (OUT / "x4_counts.tsv").write_text(NL.join(rows) + NL, encoding="utf-8", newline=NL)
    names = (("DC", "DeepCoF-MCNN"), ("Q", "ESM2+Probe+MCNN"))
    sel = lambda way, m: [r for w, mm, sd, r in allruns if w == way and mm == m]
    M = [f"# X4 - mean-shift tren split domain ({DATE})", "", "Sinh boi 'pocket_ranking/tools/x4_meanshift_domain.py run' tren server. Quy tac: '22_rules_meanshift_domain_2026-12-07.md'.",
         "43 kinase, reference H (114 reference pocket), apo Boltz-2, nhan duy nhat S1, split domain (S1D-). Trung binh ± do lech chuan mau qua ba seed. DP = density peaks 8 A; MS s4 t0.3 = mean-shift sigma 4 A, tau 0,3.", ""]
    for k in KS:
        M += [f"## Top-{k}", "", "| Model | DP | MS s4 t0.3 |", "|---|---|---|"]
        for m, label in names:
            M.append(f"| {label} | " + " | ".join(x3.ms([x3.rate(r["hits"][k]) for r in sel(way, m)]) for way, _ in WAYS) + " |")
        M.append("")
    M += ["## Ung vien/kinase", "", "| Model | DP | MS s4 t0.3 |", "|---|---|---|"]
    for m, label in names:
        M.append(f"| {label} | " + " | ".join(f"{statistics.mean(sum(r['n_cand']) / 43 for r in sel(way, m)):.2f}" for way, _ in WAYS) + " |")
    for t, tn in zip(TIERS, (31, 17, 14)):
        M += ["", f"## Tang {t} ({tn} kinase): Top-3 / Top-10", "", "| Model | DP | MS s4 t0.3 |", "|---|---|---|"]
        for m, label in names:
            M.append(f"| {label} | " + " | ".join(" / ".join(x3.ms([x3.rate(r["hits_t"][t][k]) for r in sel(way, m)]) for k in (3, 10)) for way, _ in WAYS) + " |")
    M += ["", "## Do phu reference pocket Top-3 / Top-10 (/114)", "", "| Model | DP | MS s4 t0.3 |", "|---|---|---|"]
    for m, label in names:
        M.append(f"| {label} | " + " | ".join(f"{statistics.mean(r['cov'][3] for r in sel(way, m)):.1f} / {statistics.mean(r['cov'][10] for r in sel(way, m)):.1f}" for way, _ in WAYS) + " |")
    (OUT / "x4_report.md").write_text(NL.join(M) + NL, encoding="utf-8", newline=NL)
    print(NL.join(M))


if __name__ == "__main__":
    selftest() if "--selftest" in ARGV else run() if "run" in ARGV else print(__doc__)
