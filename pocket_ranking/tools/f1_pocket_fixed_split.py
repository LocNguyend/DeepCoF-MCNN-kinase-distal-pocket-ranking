"""F1: xep hang pocket tren cac kinase TEST cua split co dinh 70/15/15, mean-shift sigma 4 A, tau 0,3 (o chinh cua bai). Quy tac: pocket_ranking/28_rules_fixed_split_70_15_15_2026-12-09.md (muc 4 va 6).
Khong dinh nghia lai gi: c1 (doc tham chieu, apo, P2Rank, probe-only, khop, run_method) va x3 (gom mean-shift) duoc nap nguyen; chi doi (1) thu muc diem = experiments/pred_fixed, ten arm F1-,
(2) mau so = kinase test cua split, (3) ket qua theo kinase, ca AURKA (hang cua pocket 2), khoang Wilson va bootstrap theo kinase.

CHAY TREN SERVER, CPU, canh c1, d7, x3 trong pocket_ranking_in/:
  cd C:/jupyter/Luck/ATPbinding-botlz/boltz_e0
  python -I -X utf8 pocket_ranking_in/f1_pocket_fixed_split.py --selftest   (thuan, khong can du lieu server)
  python -I -X utf8 pocket_ranking_in/f1_pocket_fixed_split.py check       (kiem: tai tao dong x3 'MS s4 t0.3' seq cua S1 tren 43 kinase tu experiments/pred_single)
  python -I -X utf8 pocket_ranking_in/f1_pocket_fixed_split.py run [--seeds 5]
Ra: pocket_ranking_out/f1/f1_pocket_test.tsv (theo kinase), f1_pocket_test_report.md."""
import collections, csv, importlib.util, math, pathlib, random, statistics, sys

ARGV = sys.argv
HERE = pathlib.Path(__file__).resolve().parent
ROOTARG = ["--root", ARGV[ARGV.index("--root") + 1]] if "--root" in ARGV else []
SIGMA, TAU, KS = 4.0, 0.3, (1, 3, 5, 10)
BOOT, BSEED, AURKA = 10000, 2026, "O14965"
MORE = (("ESM2+MLP", "mlp"), ("ESM2+MCNN", ""), ("ESM2+Pairformer+MCNN", "S"), ("ESM2+Geometry+MCNN", "G"), ("ESM2+S+Q+MCNN", "SQ"))   # --more: bon model con lai cua Table 3 va M9 (28_rules Phu luc G)
MODELS = (("DeepCoF-MCNN", "SGQ"), ("ESM2+Probe+MCNN", "Q")) + (MORE if "--more" in sys.argv else ())
SUF = "_more" if "--more" in sys.argv else ""


def armn(g, sd):
    return ("F1-ESM2-MLP-p0.3" if g == "mlp" else "F1-ESM2-MCNN" + ("+" + g if g else "") + "-p0.3") + (f"-s{sd}" if sd != 2026 else "")
# dong cua results_meanshift/x3_s1_main_cells_counts_2026-12-06.tsv, 'MS s4 t0.3', seq, 43 kinase: (cand, h1, h3, h5, h10, cov1, cov3, cov5, cov10)
EXPECT = {("DC", "2026"): (237, 7, 12, 16, 17, 7, 14, 19, 21), ("Q", "2026"): (229, 5, 11, 15, 16, 5, 14, 18, 19), ("P2", "-"): (429, 3, 9, 11, 16, 3, 10, 12, 17)}


def load(name, argv):
    spec = importlib.util.spec_from_file_location(name, HERE / f"{name}.py")
    m = importlib.util.module_from_spec(spec); sys.path.insert(0, str(HERE))
    old, sys.argv = sys.argv, argv
    try:
        spec.loader.exec_module(m)
    finally:
        sys.argv = old
    return m


def wilson(k, n, z=1.96):
    p = k / n; d = 1 + z * z / n; c = p + z * z / (2 * n); a = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (c - a) / d, (c + a) / d


def boot_diff(h_a, h_b, units, n=BOOT, seed=BSEED):
    """h_a: lista cac {u: 0/1} (mot per seed, model); h_b: lista nhu vay (phuong phap kia, co the mot lan chay). Resample kinase co hoan lai; seed long trong resample.
    -> (hieu quan sat, thap, cao) cua trung binh hit rate (a) - (b)."""
    rnd = random.Random(seed)
    f = lambda hs, s: sum(sum(h[u] for u in s) / len(s) for h in hs) / len(hs)
    obs = f(h_a, units) - f(h_b, units)
    v = sorted(f(h_a, s) - f(h_b, s) for s in ([rnd.choice(units) for _ in units] for _ in range(n)))
    return obs, v[int(0.025 * n)], v[min(n - 1, int(0.975 * n))]


def p2_rank(rows, u, ref_id):
    """Hang (trong danh sach ung vien da bo ATP) cua ung vien khop reference ref_id o kinase u; None neu khong ung vien nao khop."""
    r = [x["rank"] for x in rows if x["uniprot"] == u and x["matched_ref"] == ref_id and x["rank"] != "ATP"]
    return int(r[0]) if r else None


def topk_hits(scores, kept, target, ks):
    """So residue cua target (da giao voi kept) nam trong k diem cao nhat cua cac residue duoc giu."""
    order = sorted(kept, key=lambda q: (-scores[q], q))
    t = set(target) & set(kept)
    return {k: sum(1 for q in order[:k] if q in t) for k in ks}, len(t)


def selftest():
    a, b = wilson(2, 7); assert (round(a, 2), round(b, 2)) == (0.08, 0.64) and tuple(round(x, 2) for x in wilson(9, 43)) == (0.11, 0.35)
    o, lo, hi = boot_diff([{"a": 1, "b": 1, "c": 0, "d": 0}], [{"a": 0, "b": 0, "c": 0, "d": 0}], ["a", "b", "c", "d"], n=2000)
    assert abs(o - 0.5) < 1e-9 and lo <= o <= hi and boot_diff([{"a": 1, "b": 1, "c": 0, "d": 0}], [{"a": 0, "b": 0, "c": 0, "d": 0}], ["a", "b", "c", "d"], n=2000) == (o, lo, hi), "bootstrap tat dinh"
    z, lo, hi = boot_diff([{"a": 1, "b": 1}], [{"a": 1, "b": 1}], ["a", "b"], n=500); assert z == lo == hi == 0
    rows = [dict(uniprot="U", rank=1, matched_ref=""), dict(uniprot="U", rank=2, matched_ref="U_p2"), dict(uniprot="U", rank="ATP", matched_ref="atp_core"), dict(uniprot="V", rank=1, matched_ref="U_p2")]
    assert p2_rank(rows, "U", "U_p2") == 2 and p2_rank(rows, "U", "U_p9") is None and p2_rank(rows, "W", "U_p2") is None
    sc = {i: 1.0 / i for i in range(1, 21)}                      # diem giam theo vi tri
    h, n = topk_hits(sc, [q for q in range(1, 21) if q != 2], [1, 2, 3, 15], (3, 10, 20)); assert n == 3 and h == {3: 2, 10: 2, 20: 3}, (h, n)
    print("selftest ok (thuan)")


def prep(c1, x3):
    """Giong d7/x1/x3 cho bo diem S1: tham chieu H (114 pocket), residue khong co toa do bi bo khoi bang xep hang, mean-shift sigma 4, tau 0,3."""
    x3.with_ms(c1, SIGMA, TAU); x3.CUR[0] = "F1"
    kd = sorted((c1.IN / "k12").glob("k12_c0_inputs_H_*.tsv")); assert kd, "khong co k12_c0_inputs_H"
    H = kd[-1]
    c1.newest = (lambda n0: lambda pat: H if pat.startswith("c0_inputs") else n0(pat))(c1.newest)
    mk = c1.make_pockets
    c1.make_pockets = lambda sc, cd, nseed, link=8.0: mk({q: v for q, v in sc.items() if q in cd}, cd, nseed, link)
    return c1


def pockets(c1, prot, coords, scoref, nseed=60):
    return {u: c1.make_pockets(scoref(u), coords[u], nseed) for u in prot}


def check(c1, x3):
    """Kiem: tren 43 kinase, bo diem pred_single (S1-), cach tinh cua file nay phai dung lai cac dong EXPECT cua x3."""
    prep(c1, x3); c1.PRED = c1.ROOT / "experiments" / "pred_single"
    refs, atp, unk, clu, length = c1.read_reference(); prot = sorted(refs); coords = {u: c1.read_apo(u) for u in prot}
    got = {}
    got[("P2", "-")] = c1.run_method("P2", {u: [dict(p) for p in c1.read_p2rank(u)] for u in prot}, refs, atp, unk, clu)
    for m, fn in (("DC", "S1-ESM2-MCNN+SGQ-p0.3"), ("Q", "S1-ESM2-MCNN+Q-p0.3")):
        sc = c1.read_pred(fn); got[(m, "2026")] = c1.run_method(m, pockets(c1, prot, coords, lambda u: sc[u]), refs, atp, unk, clu)
    for key, res in got.items():
        have = (sum(res["n_cand"]),) + tuple(sum(res["hits"][k].values()) for k in KS) + tuple(res["cov"][k] for k in KS)
        assert have == EXPECT[key], (key, have, EXPECT[key])
        assert len(res["kinases"]) == 43 and sum(res["tot_ref"].values()) == 114
    print("check ok: dung lai 3 dong x3 'MS s4 t0.3' seq (P2Rank, ESM2+Probe+MCNN s2026, DeepCoF-MCNN s2026), 43 kinase, 114 pocket", flush=True)


def run(c1, x3, n_seeds):
    prep(c1, x3)
    root = c1.ROOT; c1.PRED = root / "experiments" / "pred_fixed"
    split = {r["uniprot"]: r["role"] for r in csv.DictReader(open(root / "s1_data" / "f1_split_70_15_15_2026-12-09.tsv", encoding="utf-8"), delimiter="\t")}
    refs, atp, unk, clu, length = c1.read_reference()
    assert len(split) == 44 and split[AURKA] == "test"
    kin_all = {u for u in refs if any(r["stratum"] in ("T1", "T2", "T3") for r in refs[u])}
    test = sorted(u for u in split if split[u] == "test" and u in kin_all); ntest = sorted(u for u in split if split[u] == "test")
    assert len(kin_all) == 43 and AURKA in test and len(test) == len(ntest) == 7, (len(kin_all), test, ntest)
    R, A, U, C = ({u: d[u] for u in test} for d in (refs, atp, unk, clu))
    coords = {u: c1.read_apo(u) for u in test}
    meth = collections.OrderedDict()
    meth["P2Rank"] = [c1.run_method("P2Rank", {u: [dict(p) for p in c1.read_p2rank(u)] for u in test}, R, A, U, C)]
    for cond in ("0", "1"):
        sc = {u: c1.read_q(u, cond, "max")[0] for u in test}
        meth[f"Probe-only c{cond}"] = [c1.run_method(f"c{cond}", pockets(c1, test, coords, lambda u: sc[u]), R, A, U, C)]
    seeds = [2026 + i for i in range(n_seeds)]
    for label, g in MODELS:
        meth[label] = []
        for sd in seeds:
            fn = armn(g, sd); sc = c1.read_pred(fn)
            assert set(sc) == set(test), (fn, sorted(sc))
            meth[label].append(c1.run_method(label, pockets(c1, test, coords, lambda u: sc[u]), R, A, U, C))
    # AURKA: pocket 2 y residue
    p2c = [r for r in R[AURKA] if len(r["res"]) == 14 and min(r["res"]) == 166 and max(r["res"]) == 206]  # pocket 2 cua AURKA (par. 2.8: 14 residue, vung 166-206); id trong bang H la O14965_Hr3
    assert len(p2c) == 1, [r["id"] for r in R[AURKA]]
    p2id, p2res = p2c[0]["id"], p2c[0]["res"]
    kept = [q for q in range(1, length[AURKA] + 1) if q not in U[AURKA]]
    out = ["# F1 - xep hang pocket tren kinase test cua split co dinh 70/15/15 (2026-12-09)", "",
           f"Quy tac: '28_rules_fixed_split_70_15_15_2026-12-09.md'. Mean-shift sigma 4 A, tau 0,3; 60 residue, MINPOCK 4, tran 10, trung binh 5 diem cao nhat, Jaccard >= 0,25, bo ung vien ATP. {len(test)} kinase test (mau so), "
           f"pocket tham chieu T1 {sum(1 for u in test for r in R[u] if r['stratum'] == 'T1')} T2 {sum(1 for u in test for r in R[u] if r['stratum'] == 'T2')} T3 {sum(1 for u in test for r in R[u] if r['stratum'] == 'T3')}: "
           + ", ".join(test) + f". Model: {n_seeds} seed tren cung mot split (2026-{2025 + n_seeds}).", ""]
    out += ["## Top-k hit rate (k kinase trung / 7); model: moi o la so kinase trung cua tung seed, roi trung binh", "", "| Phuong phap | " + " | ".join(f"Top-{k}" for k in KS) + " | Ung vien/kinase |", "|---|" + "---|" * len(KS) + "---:|"]
    for name, rs in meth.items():
        cells = []
        for k in KS:
            hs = [sum(r["hits"][k].values()) for r in rs]
            cells.append(f"{statistics.mean(hs):.1f}/7" + (f" ({', '.join(map(str, hs))})" if len(hs) > 1 else ""))
        out.append(f"| {name} | " + " | ".join(cells) + f" | {statistics.mean(statistics.mean(r['n_cand']) for r in rs):.1f} |")
    out += ["", "## Top-3: hit rate va khoang Wilson 95% (tren 7 kinase, tinh tren trung binh cac seed lam tron xuong khi la model)", "", "| Phuong phap | hit rate Top-3 | Wilson 95% |", "|---|---|---|"]
    for name, rs in meth.items():
        m = statistics.mean(sum(r["hits"][3].values()) for r in rs); lo, hi = wilson(round(m), len(test))
        out.append(f"| {name} | {m / len(test):.3f} ({m:.1f}/7) | {lo:.2f}-{hi:.2f} |")
    dc = [{u: v for u, v in r["hits"][3].items()} for r in meth["DeepCoF-MCNN"]]
    out += ["", "## Hieu Top-3 so voi DeepCoF-MCNN (bootstrap theo kinase test, 10.000 lan, seed 2026, seed long trong resample)", "", "| So voi | hieu quan sat | 95% |", "|---|---|---|"]
    for name, rs in meth.items():
        if name == "DeepCoF-MCNN": continue
        o, lo, hi = boot_diff(dc, [r["hits"][3] for r in rs], test)
        out.append(f"| DeepCoF-MCNN - {name} | {o:+.3f} | {lo:+.3f} den {hi:+.3f} |")
    out += ["", "## Theo tang (Top-3 / Top-10, so kinase trung / so kinase co tang do trong test)", "", "| Phuong phap | T1 | T2 | T3 |", "|---|---|---|---|"]
    for name, rs in meth.items():
        cells = []
        for t in ("T1", "T2", "T3"):
            n = len(rs[0]["hits_t"][t][3]); cells.append(" / ".join(f"{statistics.mean(sum(r['hits_t'][t][k].values()) for r in rs):.1f}/{n}" for k in (3, 10)))
        out.append(f"| {name} | " + " | ".join(cells) + " |")
    out += ["", "## Theo kinase: so seed co it nhat mot pocket tham chieu trong Top-3 (model: tren n seed; baseline: 0/1)", "", "| Kinase | " + " | ".join(meth) + " | so pocket tham chieu T1/T2/T3 |", "|---|" + "---|" * len(meth) + "---|"]
    for u in test:
        out.append(f"| {u} | " + " | ".join(f"{sum(r['hits'][3][u] for r in rs)}/{len(rs)}" for rs in meth.values())
                   + f" | {sum(1 for r in R[u] if r['stratum'] == 'T1')}/{sum(1 for r in R[u] if r['stratum'] == 'T2')}/{sum(1 for r in R[u] if r['stratum'] == 'T3')} |")
    # AURKA
    out += ["", f"## AURKA, pocket 2 ('{p2id}', {len(p2res)} residue): hang cua ung vien khop no (trong danh sach da bo ATP)", "", "| Phuong phap | hang theo tung seed | so seed co pocket 2 trong Top-3 |", "|---|---|---|"]
    crit = {}
    for name, rs in meth.items():
        rk = [p2_rank(r["rows"], AURKA, p2id) for r in rs]; n3 = sum(1 for x in rk if x is not None and x <= 3); crit[name] = (n3, len(rs))
        out.append(f"| {name} | {', '.join('-' if x is None else str(x) for x in rk)} | {n3}/{len(rs)} |")
    out += ["", f"Tieu chi S3 (file 28): DeepCoF-MCNN khoi phuc pocket 2 khi pocket 2 co trong Top-3 o it nhat mot nua so seed: **{crit['DeepCoF-MCNN'][0]}/{crit['DeepCoF-MCNN'][1]} seed** "
            f"(nguong >= 3/5 khi 5 seed; Loc dat >= 5/10 truoc khi chon 5 seed, doi theo ty le) -> **{'DAT' if 2 * crit['DeepCoF-MCNN'][0] >= crit['DeepCoF-MCNN'][1] else 'KHONG DAT'}**."]
    out += ["", f"## AURKA, {len(kept)} residue duoc giu: so residue cua pocket 2 trong k diem cao nhat (muc ngau nhien k x {len(set(p2res) & set(kept))}/{len(kept)})", "", "| Mo hinh | seed | k=10 | k=20 | k=30 |", "|---|---|---|---|---|"]
    for label, g in MODELS:
        for sd in seeds:
            sc = c1.read_pred(armn(g, sd))[AURKA]
            h, n = topk_hits(sc, kept, p2res, (10, 20, 30)); out.append(f"| {label} | {sd} | {h[10]} | {h[20]} | {h[30]} |")
    ch = {k: k * len(set(p2res) & set(kept)) / len(kept) for k in (10, 20, 30)}
    out.append(f"| ngau nhien | - | {ch[10]:.2f} | {ch[20]:.2f} | {ch[30]:.2f} |")
    o = c1.OUTD / "f1"; o.mkdir(parents=True, exist_ok=True)
    head = "method seed kinase hit1 hit3 hit5 hit10".split(); rows = ["\t".join(head)]
    for name, rs in meth.items():
        for i, r in enumerate(rs):
            for u in test: rows.append("\t".join(map(str, [name, seeds[i] if len(rs) > 1 else "-", u] + [r["hits"][k][u] for k in KS])))
    (o / f"f1_pocket_test{SUF}.tsv").write_text("\n".join(rows) + "\n", encoding="utf-8", newline="\n")
    (o / f"f1_pocket_test_report{SUF}.md").write_text("\n".join(out) + "\n", encoding="utf-8", newline="\n")
    print("\n".join(out))


if __name__ == "__main__":
    if "--selftest" in ARGV: selftest(); sys.exit(0)
    d7 = load("d7_declared_checks", ["d7"] + ROOTARG); x3 = load("x3_meanshift_pockets", ["x3"] + ROOTARG)
    c1 = d7.load_c1()
    if "check" in ARGV: check(c1, x3)
    elif "run" in ARGV: run(c1, x3, int(ARGV[ARGV.index("--seeds") + 1]) if "--seeds" in ARGV else 5)
    else: print(__doc__)
