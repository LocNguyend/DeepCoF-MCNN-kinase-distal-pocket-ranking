"""F1: xep hang pocket tren SAU KINASE DAI (external held-out proteins) bang model cua split co dinh 70/15/15, mean-shift sigma 4 A, tau 0,3, va bao cao gop 13 kinase (7 test + 6 external).
Quy tac: pocket_ranking/28_rules_fixed_split_70_15_15_2026-12-09.md, Phu luc E. P2Rank va probe-only chay cung pocket tham chieu, cung Jaccard, cung cach tinh Top-k voi hai model.
Khong dinh nghia lai gi: c1/d7/x3 nap nguyen (nhu x5_meanshift_long6_aurka.py); chi doi thu muc diem (F1-..._extra.tsv cua pred_fixed_ext, doi cua so 560 -> vi tri UniProt bang s1_long6_scores) va 5 seed.

CHAY TREN SERVER, CPU, sau f1_train_fixed_split.py all --extra-dir long6_case va f1_pocket_fixed_split.py run:
  cd C:/jupyter/Luck/ATPbinding-botlz/boltz_e0
  python -I -X utf8 pocket_ranking_in/f1_pocket_external.py --selftest
  python -I -X utf8 pocket_ranking_in/f1_pocket_external.py check --root C:/jupyter/Luck/ATPbinding-botlz/boltz_e0/long6_eval_s1     (P2Rank, c0, c1 phai dung lai dong ms cua x5_long6_counts.tsv)
  python -I -X utf8 pocket_ranking_in/f1_pocket_external.py run --root C:/jupyter/Luck/ATPbinding-botlz/boltz_e0/long6_eval_s1 [--seeds 5]
Ra: long6_eval_s1/pocket_ranking_out/f1/f1_pocket_external.tsv (theo kinase), f1_pocket_external_report.md (external 6, gop 13)."""
import collections, csv, importlib.util, pathlib, statistics, sys

ARGV = sys.argv
HERE = pathlib.Path(__file__).resolve().parent
ROOTARG = ["--root", ARGV[ARGV.index("--root") + 1]] if "--root" in ARGV else []
SIGMA, TAU, KS = 4.0, 0.3, (1, 3, 5, 10)
SIX = ("P00533", "Q9UM73", "P08069", "O14976", "Q9NSY1", "Q9Y5S2")
TEST_TSV = HERE.parent / "pocket_ranking_out" / "f1" / f"f1_pocket_test{'_more' if '--more' in sys.argv else ''}.tsv"
MORE = (("ESM2+MLP", "mlp"), ("ESM2+MCNN", ""), ("ESM2+Pairformer+MCNN", "S"), ("ESM2+Geometry+MCNN", "G"), ("ESM2+S+Q+MCNN", "SQ"))   # --more: bon model con lai cua Table 3 va M9 (28_rules Phu luc G)
MODELS = (("DeepCoF-MCNN", "SGQ"), ("ESM2+Probe+MCNN", "Q")) + (MORE if "--more" in sys.argv else ())
SUF = "_more" if "--more" in sys.argv else ""



def load(name, argv=None):
    spec = importlib.util.spec_from_file_location(name, HERE / f"{name}.py")
    m = importlib.util.module_from_spec(spec); sys.path.insert(0, str(HERE))
    old, sys.argv = sys.argv, argv or [name]
    try:
        spec.loader.exec_module(m)
    finally:
        sys.argv = old
    return m


def arm(g, sd):
    return ("F1-ESM2-MLP-p0.3" if g == "mlp" else "F1-ESM2-MCNN" + ("+" + g if g else "") + "-p0.3") + (f"-s{sd}" if sd != 2026 else "")


def build_scores(R6S, exp, seeds):
    """pred_fixed_ext/<arm>_extra.tsv (cua so 560) -> R6S/experiments/pred/<arm>.tsv (vi tri UniProt). Dung lai read_extra va to_uniprot cua s1_long6_scores."""
    L = load("s1_long6_scores", ["x"])
    out = pathlib.Path(R6S) / "experiments" / "pred"; out.mkdir(parents=True, exist_ok=True)
    for _, g in MODELS:
        for sd in seeds:
            rows = L.to_uniprot(L.read_extra(f"{exp}/pred_fixed_ext/{arm(g, sd)}_extra.tsv"))
            with open(out / f"{arm(g, sd)}.tsv", "w", encoding="utf-8", newline="") as o:
                w = csv.writer(o, delimiter="\t", lineterminator="\n"); w.writerow(["uniprot", "position", "score"]); w.writerows(rows)


def tsv_rows(path):
    return list(csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"))


def pooled(rows_by_set, boot_diff, wilson):
    """rows_by_set: danh sach cac dong {method, seed, kinase, hit1, hit3, hit5, hit10} cua test va external. -> dong markdown Top-k gop, Wilson, hieu so voi DeepCoF-MCNN."""
    kin = sorted({r["kinase"] for r in rows_by_set}); n = len(kin)
    by = collections.defaultdict(lambda: collections.defaultdict(dict))   # method -> seed -> kinase -> hits
    for r in rows_by_set: by[r["method"]][r["seed"]][r["kinase"]] = {k: int(r[f"hit{k}"]) for k in KS}
    for m in by:
        for s in by[m]: assert sorted(by[m][s]) == kin, (m, s, "thieu kinase")
    out = [f"| Phuong phap | " + " | ".join(f"Top-{k}" for k in KS) + " | Wilson Top-3 |", "|---|" + "---|" * (len(KS) + 1)]
    mean = lambda m, k: statistics.mean(sum(v[k] for v in by[m][s].values()) for s in by[m])
    for m in by:
        lo, hi = wilson(round(mean(m, 3)), n)
        out.append(f"| {m} | " + " | ".join(f"{mean(m, k):.1f}/{n}" for k in KS) + f" | {lo:.2f}-{hi:.2f} |")
    dc = [{u: v[3] for u, v in by["DeepCoF-MCNN"][s].items()} for s in sorted(by["DeepCoF-MCNN"])]
    diff = ["| So voi | hieu Top-3 | 95% |", "|---|---|---|"]
    for m in by:
        if m == "DeepCoF-MCNN": continue
        o, lo, hi = boot_diff(dc, [{u: v[3] for u, v in by[m][s].items()} for s in sorted(by[m])], kin)
        diff.append(f"| DeepCoF-MCNN - {m} | {o:+.3f} | {lo:+.3f} den {hi:+.3f} |")
    return n, out, diff


def selftest():
    P = load("f1_pocket_fixed_split", ["f1"])
    mk = lambda m, s, u, h: dict(method=m, seed=s, kinase=u, hit1=h, hit3=h, hit5=h, hit10=h)
    rows = [mk("DeepCoF-MCNN", s, u, int(u in "ab")) for s in ("2026", "2027") for u in "abcd"] + [mk("P2Rank", "-", u, int(u == "a")) for u in "abcd"]
    n, t, d = pooled(rows, P.boot_diff, P.wilson); assert n == 4 and "2.0/4" in t[2] and "+0.250" in d[2], (t, d)
    L = load("s1_long6_scores", ["x"])
    ex = {L.ID[a]: {p: 0.5 for p in range(1, 561)} for a in L.WINDOWS}
    rows = L.to_uniprot(ex); assert len(rows) == 6 * 560 and rows[0][:2] == ("P00533", 584) and rows[559][:2] == ("P00533", 1143)
    assert {r[0] for r in rows} == set(SIX) and [r[1] for r in rows if r[0] == "O14976"][:2] == [1, 2]
    print("selftest ok (thuan)")


def prep(c1, x3):
    x3.with_ms(c1, SIGMA, TAU); x3.CUR[0] = "F1X"
    return c1


def methods(c1, d7, n_seeds):
    refs, atp, unk, clu, length = c1.read_reference(); prot = sorted(refs)
    assert tuple(prot) == tuple(sorted(SIX)), prot
    assert (len(prot), sum(1 for u in prot for r in refs[u] if r["stratum"] in ("T1", "T2", "T3"))) == (6, 9)
    _, nseed, thr, agg = d7.VARIANTS[0]
    coords = {u: c1.read_apo(u) for u in prot}; meth = collections.OrderedDict()
    meth["P2Rank"] = [c1.run_method("P2Rank", {u: [dict(p) for p in c1.read_p2rank(u)] for u in prot}, refs, atp, unk, clu, thr=thr)]
    for cond in ("0", "1"):
        sc = {u: c1.read_q(u, cond, agg)[0] for u in prot}
        meth[f"Probe-only c{cond}"] = [c1.run_method(f"c{cond}", {u: c1.make_pockets(sc[u], coords[u], nseed) for u in prot}, refs, atp, unk, clu, thr=thr)]
    for label, g in MODELS:
        meth[label] = []
        for sd in [2026 + i for i in range(n_seeds)]:
            sc = c1.read_pred(arm(g, sd))
            meth[label].append(c1.run_method(label, {u: c1.make_pockets(sc[u], coords[u], nseed) for u in prot}, refs, atp, unk, clu, thr=thr))
    return meth, refs, prot


def check(c1, d7, x3):
    """P2Rank, c0, c1 (khong phu thuoc huan luyen) phai dung lai dong ms cua x5_long6_counts.tsv (da cong bo, 2026-12-07)."""
    prep(c1, x3); meth, refs, prot = methods(c1, d7, 0)
    old = {(r["method"], r["name"].split(" (")[0]): r for r in tsv_rows(pathlib.Path(c1.ROOT) / "out" / "x5_long6_counts.tsv") if r["construction"] == "ms"}
    for key, name in (("P2", "P2Rank"), ("c0", "Probe-only c0"), ("c1", "Probe-only c1")):
        w = next(r for (m, n), r in old.items() if m == key); res = meth[name][0]
        assert [int(w[f"h{k}"]) for k in KS] == [sum(res["hits"][k].values()) for k in KS] and int(w["cand"]) == sum(res["n_cand"]), (name, w)
    print("check ok: P2Rank, probe-only c0 va c1 dung lai dong ms cua x5_long6_counts.tsv (6 kinase, 9 pocket)", flush=True)


def run(c1, d7, x3, n_seeds):
    P = load("f1_pocket_fixed_split", ["f1"])
    exp = pathlib.Path(__file__).resolve().parent.parent / "experiments"
    build_scores(c1.ROOT, exp, [2026 + i for i in range(n_seeds)])
    prep(c1, x3); meth, refs, prot = methods(c1, d7, n_seeds)
    seeds = [2026 + i for i in range(n_seeds)]; n = len(prot); tiers = ("T1", "T2", "T3")
    out = ["# F1 - xep hang pocket tren sau kinase dai (external held-out proteins) va gop 13 kinase (2026-12-09)", "",
           f"Quy tac: '28_rules_fixed_split_70_15_15_2026-12-09.md' Phu luc E. Mean-shift sigma 4 A, tau 0,3; cua so 560 residue; 9 pocket tham chieu (T1 {sum(1 for u in prot for r in refs[u] if r['stratum'] == 'T1')}, T2 {sum(1 for u in prot for r in refs[u] if r['stratum'] == 'T2')}, T3 {sum(1 for u in prot for r in refs[u] if r['stratum'] == 'T3')}). "
           f"Model: {n_seeds} seed cua cung split (chay lai co extra; diem test cua chay lai da duoc G4 kiem). P2Rank la phuong phap so sanh chinh.", "",
           f"## External, {n} kinase: Top-k (k kinase trung / {n}); model: so kinase trung cua tung seed, roi trung binh", "", "| Phuong phap | " + " | ".join(f"Top-{k}" for k in KS) + " | Ung vien/kinase | Wilson Top-3 |", "|---|" + "---|" * (len(KS) + 2)]
    for name, rs in meth.items():
        cells = []
        for k in KS:
            hs = [sum(r["hits"][k].values()) for r in rs]; cells.append(f"{statistics.mean(hs):.1f}/{n}" + (f" ({', '.join(map(str, hs))})" if len(hs) > 1 else ""))
        lo, hi = P.wilson(round(statistics.mean(sum(r["hits"][3].values()) for r in rs)), n)
        out.append(f"| {name} | " + " | ".join(cells) + f" | {statistics.mean(statistics.mean(r['n_cand']) for r in rs):.1f} | {lo:.2f}-{hi:.2f} |")
    dc = [dict(r["hits"][3]) for r in meth["DeepCoF-MCNN"]]
    out += ["", "## External: hieu Top-3 so voi DeepCoF-MCNN (bootstrap theo kinase, 10.000 lan, seed 2026, seed long trong resample)", "", "| So voi | hieu quan sat | 95% |", "|---|---|---|"]
    for name, rs in meth.items():
        if name == "DeepCoF-MCNN": continue
        o, lo, hi = P.boot_diff(dc, [r["hits"][3] for r in rs], prot); out.append(f"| DeepCoF-MCNN - {name} | {o:+.3f} | {lo:+.3f} den {hi:+.3f} |")
    out += ["", "## External: theo tang (Top-3 / Top-10, so kinase trung / so kinase co tang do)", "", "| Phuong phap | T1 | T2 | T3 |", "|---|---|---|---|"]
    for name, rs in meth.items():
        cells = []
        for t in tiers:
            m = len(rs[0]["hits_t"][t][3]); cells.append(" / ".join(f"{statistics.mean(sum(r['hits_t'][t][k].values()) for r in rs):.1f}/{m}" for k in (3, 10)))
        out.append(f"| {name} | " + " | ".join(cells) + " |")
    out += ["", "## External: theo kinase, so seed co it nhat mot pocket tham chieu trong Top-3 (model: tren n seed; baseline: 0/1)", "", "| Kinase | " + " | ".join(meth) + " | so pocket T1/T2/T3 |", "|---|" + "---|" * len(meth) + "---|"]
    for u in prot:
        out.append(f"| {u} | " + " | ".join(f"{sum(r['hits'][3][u] for r in rs)}/{len(rs)}" for rs in meth.values())
                   + f" | {'/'.join(str(sum(1 for r in refs[u] if r['stratum'] == t)) for t in tiers)} |")
    ext_rows = []
    for name, rs in meth.items():
        for i, r in enumerate(rs):
            for u in prot: ext_rows.append(dict(method=name, seed=str(seeds[i]) if len(rs) > 1 else "-", kinase=u, **{f"hit{k}": r["hits"][k][u] for k in KS}))
    if TEST_TSV.exists():
        test_rows = tsv_rows(TEST_TSV); assert len({r["kinase"] for r in test_rows}) == 7
        t, a, d = pooled(test_rows + ext_rows, P.boot_diff, P.wilson)
        out += ["", f"## Gop {t} kinase (7 test + 6 external; phep gop dat truoc o Phu luc E3): Top-k", ""] + a + ["", "Hieu Top-3 so voi DeepCoF-MCNN (bootstrap theo kinase, 10.000 lan):", ""] + d
    else:
        out += ["", f"(khong co {TEST_TSV}: chua co bao cao gop)"]
    o = pathlib.Path(c1.OUTD) / "f1"; o.mkdir(parents=True, exist_ok=True)
    head = ["method", "seed", "kinase"] + [f"hit{k}" for k in KS]
    (o / f"f1_pocket_external{SUF}.tsv").write_text("\n".join(["\t".join(head)] + ["\t".join(str(r[h]) for h in head) for r in ext_rows]) + "\n", encoding="utf-8", newline="\n")
    (o / f"f1_pocket_external_report{SUF}.md").write_text("\n".join(out) + "\n", encoding="utf-8", newline="\n")
    print("\n".join(out))


if __name__ == "__main__":
    if "--selftest" in ARGV: selftest(); sys.exit(0)
    d7 = load("d7_declared_checks", ["d7"] + ROOTARG); x3 = load("x3_meanshift_pockets", ["x3"] + ROOTARG)
    c1 = d7.load_c1()
    if "check" in ARGV: check(c1, d7, x3)
    elif "run" in ARGV: run(c1, d7, x3, int(ARGV[ARGV.index("--seeds") + 1]) if "--seeds" in ARGV else 5)
    else: print(__doc__)
