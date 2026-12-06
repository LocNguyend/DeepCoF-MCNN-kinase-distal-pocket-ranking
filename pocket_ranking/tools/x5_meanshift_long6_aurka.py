"""X5 (2026-12-07): mean-shift (sigma 4 A, tau 0,3) en los sau kinase dai (cua so 560) va en AURKA (apo Boltz-2 y 4J8N). Quy tac: pocket_ranking/24_rules_meanshift_long6_aurka_2026-12-07.md.
Chi thay buoc gom; dung lai s1_long6_eval.py, x1_experimental_structure.py, x3_meanshift_pockets.py.
  --selftest        (local)   selftest cua x3 va cua cac ham phu o day
  run --long6       (server, CPU)  cd C:/jupyter/Luck/ATPbinding-botlz/boltz_e0 ; python -I -X utf8 pocket_ranking_in/x5_meanshift_long6_aurka.py run --long6
                    ghi long6_eval_s1/out/x5_long6_counts.tsv, x5_long6_report.md; tu kiem: dp va sl dung lai tung dong cua long6_counts.tsv
  run --aurka       (server, CPU)  cung thu muc, python -I -X utf8 pocket_ranking_in/x5_meanshift_long6_aurka.py run --aurka
                    ghi pocket_ranking_out/x5_aurka/{x5_counts.tsv,x5_candidates.tsv,x5_report.md}; tu kiem: dp va sl dung lai tung dong cua x1_aurka/x1_counts.tsv (va dong H cua k12_counts.tsv o che do apo, du 43 kinase)"""
import collections, importlib.util, pathlib, statistics, sys, types

ARGV = sys.argv
HERE = pathlib.Path(__file__).resolve().parent
DATE = "2026-12-07"
_spec = importlib.util.spec_from_file_location("x3_meanshift_pockets", HERE / "x3_meanshift_pockets.py")
x3 = importlib.util.module_from_spec(_spec); sys.path.insert(0, str(HERE)); _spec.loader.exec_module(x3)
KS, TIERS, MS_PAR = x3.KS, x3.TIERS, x3.MAIN
NL, TAB = chr(10), chr(9)
AURKA = "O14965"


def digits(runs, u, key=lambda r: r):
    """Bon chu so: so lan trung o Top-1, Top-3, Top-5, Top-10 cua kinase u, cong qua cac lan chay (ba seed cua model, mot lan cua baseline)."""
    return "".join(str(sum(r["hits"][k][u] for r in runs)) for k in KS)


def selftest():
    x3.selftest()
    runs = [dict(hits={k: {AURKA: int(k <= 3)} for k in KS}), dict(hits={k: {AURKA: 1} for k in KS})]
    assert digits(runs, AURKA) == "2211", digits(runs, AURKA)
    print("selftest ok: x3 y digits")


def tsv_rows(path):
    lines = pathlib.Path(path).read_text(encoding="utf-8").splitlines()
    head = lines[0].split(TAB)
    return [dict(zip(head, l.split(TAB))) for l in lines[1:] if l]


# ------------------------------------------------------------------ sau kinase dai
def long6():
    spec = importlib.util.spec_from_file_location("s1_long6_eval", HERE / "s1_long6_eval.py")
    L6 = importlib.util.module_from_spec(spec); sys.path.insert(0, str(HERE)); spec.loader.exec_module(L6)
    d7 = L6.load("d7_declared_checks", ["d7", "--root", L6.R6])
    d11 = L6.load("d11_density_domain", ["d11", "--root", L6.R6])
    out = {}
    for cons in ("dp", "sl", "ms"):
        c1 = d7.load_c1()
        x3.CUR[0] = cons
        if cons == "dp":
            d11.with_dp(c1)
        elif cons == "ms":
            x3.with_ms(c1, *MS_PAR)
        out[cons] = (c1, [(m, sd, nm, res) for v, m, sp, sd, nm, res in d7.run_all(c1, d7.VARIANTS[:1], d7.SPLITS[:1])])
        res0 = out[cons][1][0][3]
        got = (len(res0["kinases"]), sum(res0["tot_ref"].values()), dict(res0["tot_ref"]))
        assert got == L6.DECLARED, (cons, got, L6.DECLARED)
        print(cons, "xong", flush=True)
    old = tsv_rows(L6.R6 + "/out/long6_counts.tsv")
    n = 0
    for cons in ("dp", "sl"):
        for m, sd, nm, res in out[cons][1]:
            w = [r for r in old if r["construction"] == cons and r["method"] == m and r["seed"] == str(sd) and r["name"] == nm]
            assert len(w) == 1, (cons, m, sd, nm)
            w = w[0]
            assert [int(w[f"h{k}"]) for k in KS] == [sum(res["hits"][k].values()) for k in KS] and int(w["cand"]) == sum(res["n_cand"]) and int(w["n_kinase"]) == len(res["kinases"]), (cons, m, sd)
            n += 1
    assert n == len(old), (n, len(old))
    print(f"selftest ok: density peaks y single linkage dung lai {n} dong cua long6_counts.tsv", flush=True)
    rows = ["construction\tmethod\tseed\tname\tn_kinase\th1\th3\th5\th10\tcand\tt1_3\tt2_3\tt3_3\tt1_10\tt2_10\tt3_10"]
    for cons in ("dp", "sl", "ms"):
        for m, sd, nm, res in out[cons][1]:
            rows.append(TAB.join(map(str, [cons, m, sd, nm, len(res["kinases"])] + [sum(res["hits"][k].values()) for k in KS] + [sum(res["n_cand"])] +
                                    [sum(res["hits_t"][t][k].values()) for k in (3, 10) for t in TIERS])))
    c1, runs = out["ms"]
    M = [f"# X5 - sau kinase dai, gom bang mean-shift sigma 4 A tau 0,3 ({DATE})", "", "Sinh boi 'pocket_ranking/tools/x5_meanshift_long6_aurka.py run --long6' tren server. Quy tac: '24_rules_meanshift_long6_aurka_2026-12-07.md'.",
         "6 kinase, 9 reference pocket (T1 4, T2 2, T3 3). Mean ± SD tren ba seed cho hai model; baseline mot gia tri. Khong kiem dinh, khong khoang bootstrap.", "",
         "## Mean-shift", "", "| Phuong phap | Top-1 | Top-3 | Top-5 | Top-10 | Ung vien/kinase |", "|---|---|---|---|---|---|"] + L6.summary_table(runs) + [""]
    for t in TIERS:
        n_t = runs[0][3]["tot_ref"][t]
        M += [f"### Tang {t} ({n_t} pocket)", "", "| Phuong phap | Top-1 | Top-3 | Top-5 | Top-10 |", "|---|---|---|---|---|"] + L6.summary_table(runs, t) + [""]
    M += ["### Tung kinase (1 = co it nhat mot reference pocket khop trong Top-3, 0 = khong)", "", "| Phuong phap | Seed | " + " | ".join(L6.GENE[u] for u in L6.WINDOW) + " |", "|---|---|" + "---|" * 6]
    for method, seed, name, res in runs:
        hit = {u: res["hits"][3].get(u) for u in L6.WINDOW}
        M.append(f"| {name.split(' [')[0]} | {seed} | " + " | ".join("-" if hit[u] is None else str(hit[u]) for u in L6.WINDOW) + " |")
    M += ["", "### Hang cua ung vien khop tung reference pocket (— la khong khop)", ""]
    ids = sorted(r["id"] for rs in c1.read_reference()[0].values() for r in rs if r["stratum"] in TIERS)
    M += ["| Phuong phap | Seed | " + " | ".join(ids) + " |", "|---|---|" + "---|" * len(ids)]
    for method, seed, name, res in runs:
        pr = L6.pocket_ranks(res)
        M.append(f"| {name.split(' [')[0]} | {seed} | " + " | ".join(str(pr.get(i, "—")) for i in ids) + " |")
    pathlib.Path(L6.R6 + "/out/x5_long6_counts.tsv").write_text(NL.join(rows) + NL, encoding="utf-8", newline=NL)
    pathlib.Path(L6.R6 + "/out/x5_long6_report.md").write_text(NL.join(M) + NL, encoding="utf-8", newline=NL)
    print(NL.join(M))


# ------------------------------------------------------------------ AURKA
def runs_s1(x1, k12, d7, d11, dp, mode, coords, keep):
    """Giong x1.runs_x cho predset S1 (experiments/pred_single), nhung giu ca baseline (predset pub da xoa)."""
    c1 = d7.load_c1()
    if dp:
        d11.with_dp(c1)
    c1.PRED = c1.ROOT / "experiments" / "pred_single"
    H = c1.IN / "k12" / f"k12_c0_inputs_H_{k12.DATE}.tsv"
    c1.newest = (lambda n0: lambda pat: H if pat.startswith("c0_inputs") else n0(pat))(c1.newest)
    c1.make_pockets = x1.with_coords(c1.make_pockets, None)
    if mode != "apo_all":
        rr = c1.read_reference
        def restricted():
            refs, atp, unk, clu, length = rr()
            return tuple({u: v for u, v in d.items() if u in keep} for d in (refs, atp, unk, clu, length))
        c1.read_reference = restricted
    if mode == "exp_E":
        c1.read_apo = lambda u: coords[u]
        c1.read_p2rank = x1.read_p2(c1, c1.ROOT / "external" / "p2rank_out_exp", "pdb")
    return c1, [(method, seed, nm, res) for v, method, sp, seed, nm, res in d7.run_all(c1, d7.VARIANTS[:1], (("seq", "S1-"),))]


def aurka():
    x1 = x3.load("x1_experimental_structure")
    assert x1.TAG == "_aurka", x1.TAG
    k12, d7, d11 = x1.server_mods()
    c1 = d7.load_c1()
    IN, OUT = c1.IN / "x1", c1.OUTD / "x5_aurka"
    OUT.mkdir(parents=True, exist_ok=True)
    sel, coords = x1.read_exp(IN)
    keep = {u for u, r in sel.items() if r["entry"]}
    assert keep == {AURKA}, keep
    ways = (("SL", None), ("DP", d11), ("MS", types.SimpleNamespace(with_dp=lambda c: x3.with_ms(c, *MS_PAR))))
    allruns = []                                                       # (mode, predset, way, method, seed, name, res)
    for mode in ("apo_all", "apo_E", "exp_E"):
        for way, d11x in ways:
            x3.CUR[0] = way
            _, got = runs_s1(x1, k12, d7, d11x or d11, d11x is not None, mode, coords, keep)
            allruns += [(mode, "S1" if m in ("Q", "DC") else "pub", way, m, sd, nm, res) for m, sd, nm, res in got]   # baseline khong phu thuoc bo diem: khoa cu cua no la predset pub (pub da xoa, file 20)
            print(mode, way, "xong", flush=True)
    want = {tuple(r[k] for k in ("predset", "way", "method", "seed")): r for r in x1.tsv(c1.OUTD / "k12" / "k12_counts.tsv") if r["scen"] == "H"}
    n = 0
    for mode, ps, way, m, sd, nm, res in allruns:
        if mode != "apo_all" or way == "MS":
            continue
        w = want[(ps, way, m, sd)]
        assert [int(w[f"h{k}"]) for k in KS] == [sum(res["hits"][k].values()) for k in KS] and int(w["cand"]) == sum(res["n_cand"]) and int(w["kinases"]) == len(res["kinases"]), (ps, way, m, sd)
        n += 1
    old = x1.tsv(c1.OUTD / "x1_aurka" / "x1_counts.tsv")
    n2 = 0
    for mode, ps, way, m, sd, nm, res in allruns:
        if way == "MS":
            continue
        w = [r for r in old if (r["mode"], r["predset"], r["way"], r["method"], r["seed"]) == (mode, ps, way, m, str(sd))]
        assert len(w) == 1, (mode, ps, way, m, sd)
        assert [int(w[0][f"h{k}"]) for k in KS] == [sum(res["hits"][k].values()) for k in KS] and int(w[0]["cand"]) == sum(res["n_cand"]), (mode, ps, way, m, sd)
        n2 += 1
    exp = sum(1 for r in old if not (r["predset"] == "pub" and r["method"] in ("Q", "DC")))     # las filas de los modelos del predset pub ya no existen (file 20)
    assert n2 == exp, (n2, exp)
    print(f"selftest ok: apo 43 kinase dung lai {n} dong H de k12_counts.tsv; SL y DP dung lai {n2} dong cua x1_aurka/x1_counts.tsv", flush=True)

    head = "mode predset way method seed kinases ref_T1 ref_T2 ref_T3 cand h1 h3 h5 h10".split()
    rows = [TAB.join(head)]
    cand = [TAB.join("mode predset way method seed rank n_res score matched_ref jaccard residues".split())]
    for mode, ps, way, m, sd, nm, res in allruns:
        rows.append(TAB.join(map(str, [mode, ps, way, m, sd, len(res["kinases"])] + [res["tot_ref"][t] for t in TIERS] + [sum(res["n_cand"])] + [sum(res["hits"][k].values()) for k in KS])))
        if mode != "apo_all":
            for r in res["rows"]:
                if r["uniprot"] == AURKA:
                    cand.append(TAB.join(map(str, [mode, ps, way, m, sd, r["rank"], r["n_res"], r["score"], r["matched_ref"], r["jaccard"], r["residues"]])))
    (OUT / "x5_counts.tsv").write_text(NL.join(rows) + NL, encoding="utf-8", newline=NL)
    (OUT / "x5_candidates.tsv").write_text(NL.join(cand) + NL, encoding="utf-8", newline=NL)
    cols = (("P2Rank", "pub", "P2"), ("Probe-only c0", "pub", "c0"), ("Probe-only c1", "pub", "c1"), ("ESM2+Probe+MCNN (S1)", "S1", "Q"), ("DeepCoF-MCNN (S1)", "S1", "DC"))
    M = [f"# X5 - AURKA con mean-shift ({DATE})", "", "Sinh boi 'pocket_ranking/tools/x5_meanshift_long6_aurka.py run --aurka' tren server. Quy tac: '24_rules_meanshift_long6_aurka_2026-12-07.md'.",
         "Bon chu so = so lan trung o Top-1, Top-3, Top-5, Top-10 (model: cong ba seed; baseline: 0/1), dang 'apo Boltz-2 → thuc nghiem 4J8N'.", "",
         "| Cach gom | " + " | ".join(c[0] for c in cols) + " |", "|---|" + "---|" * len(cols)]
    for way, label in (("SL", "single linkage"), ("DP", "density peaks"), ("MS", "mean-shift")):
        cells = []
        for _, ps, m in cols:
            pair = [digits([r for mode0, ps0, w, mm, sd, nm, r in allruns if mode0 == mode and ps0 == ps and w == way and mm == m], AURKA) for mode in ("apo_E", "exp_E")]
            cells.append(f"{pair[0]} → {pair[1]}")
        M.append(f"| {label} | " + " | ".join(cells) + " |")
    M += ["", "## Ung vien/kinase (AURKA) va Top-k tung seed, mean-shift, apo Boltz-2", "", "| Phuong phap | Seed | Ung vien | Top-1 | Top-3 | Top-5 | Top-10 |", "|---|---|---:|---|---|---|---|"]
    for mode, ps, way, m, sd, nm, res in allruns:
        if mode == "apo_E" and way == "MS" and ((ps == "pub" and m not in ("Q", "DC")) or (ps == "S1" and m in ("Q", "DC"))):
            M.append(f"| {nm.split(' [')[0]} | {sd} | {sum(res['n_cand'])} | " + " | ".join(str(res["hits"][k][AURKA]) for k in KS) + " |")
    (OUT / "x5_report.md").write_text(NL.join(M) + NL, encoding="utf-8", newline=NL)
    print(NL.join(M))


if __name__ == "__main__":
    if "--selftest" in ARGV:
        selftest()
    elif "run" in ARGV and "--long6" in ARGV:
        long6()
    elif "run" in ARGV and "--aurka" in ARGV:
        aurka()
    else:
        print(__doc__)
