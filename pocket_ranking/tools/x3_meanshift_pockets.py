"""X3 (2026-12-06): gom pocket bang mean-shift 3D, cho phep mot residue thuoc nhieu pocket. Quy tac: pocket_ranking/19_rules_meanshift_overlap_pockets_2026-12-06.md.
Chi thay buoc gom cua density peaks (e2_density_peaks.make_pockets_dp); 60 hat giong, MINPOCK 4, tran 10, trung binh 5 diem cao nhat, Jaccard 0,25, ATP, bootstrap: khong doi.
  --selftest   (numpy, local)   du lieu tong hop: hai dinh, residue o giua, gan cung, MINPOCK, tran 10, thu tu dau vao
  run          (server, CPU)    cd C:/jupyter/Luck/ATPbinding-botlz/boltz_e0 ; python -I -X utf8 pocket_ranking_in/x3_meanshift_pockets.py run
               can pocket_ranking_in/{c1,d7,e2,d11,k12_label_scenarios,x1_experimental_structure}.py; ghi pocket_ranking_out/x3_s1/{x3_counts.tsv,x3_report.md} (chi nhan S1; split seq)
               tu kiem: density peaks (apo, 43 kinase) phai dung lai tung dong DP cua pocket_ranking_out/k12/k12_counts.tsv (Z4)"""
import collections, importlib.util, pathlib, statistics, sys, types

import numpy as np

ARGV = sys.argv
HERE = pathlib.Path(__file__).resolve().parent
DATE = "2026-12-06"
KS, TIERS = (1, 3, 5, 10), ("T1", "T2", "T3")
SIGMAS, TAUS, MAIN = (3.0, 4.0, 5.0, 6.0), (None, 0.3), (4.0, 0.3)       # Z3
STATS = collections.defaultdict(lambda: [0, 0, 0, 0])                   # chuoi cach -> [so lan gom, so dinh, so residue dung, so residue o >= 2 ung vien]
CUR = [""]


def centroids(coords, seeds):
    return {q: np.asarray(coords[q], float).mean(axis=0) for q in seeds}


def ms_components(seeds, coords, sc, sigma, tau, tol=0.01, maxit=500):
    """Z3. seeds: residue co toa do. -> (cac tap thanh vien, so dinh). tau None = gan cung (chi argmax)."""
    seeds = sorted((s for s in seeds if s in coords), key=lambda q: (-sc[q], q))
    if not seeds:
        return [], 0
    cen = centroids(coords, seeds)
    P = np.array([cen[q] for q in seeds]); w = np.array([sc[q] for q in seeds], float)
    kern = lambda x: w * np.exp(-((P - x) ** 2).sum(1) / (2 * sigma ** 2))
    modes = []
    for p in P:
        x = p.copy()
        for _ in range(maxit):
            k = kern(x); nx = (k[:, None] * P).sum(0) / k.sum()
            done = np.linalg.norm(nx - x) < tol; x = nx
            if done:
                break
        modes.append(x)
    f = [kern(m).sum() for m in modes]
    order = sorted(range(len(seeds)), key=lambda i: (-round(float(f[i]), 9), min(seeds[j] for j in range(len(seeds)) if np.linalg.norm(modes[j] - modes[i]) < tol * 10)))
    kept = []
    for i in order:
        if all(np.linalg.norm(modes[i] - modes[j]) > sigma for j in kept):
            kept.append(i)
    M = np.array([modes[i] for i in kept])
    d2 = ((P[:, None, :] - M[None, :, :]) ** 2).sum(-1)
    z = -d2 / (2 * sigma ** 2); r = np.exp(z - z.max(axis=1, keepdims=True)); r /= r.sum(axis=1, keepdims=True)
    groups = [set() for _ in kept]
    for a, q in enumerate(seeds):
        groups[int(np.argmax(r[a]))].add(q)
        if tau is not None:
            for k in range(len(kept)):
                if r[a, k] >= tau:
                    groups[k].add(q)
    return groups, len(kept)


def make_pockets_ms(sc, coords, nseed, sigma, tau, minpock=4, cap=10, topsc=5):
    """Nhu c1.make_pockets / e2.make_pockets_dp, voi cum tu mean-shift. -> ([pocket], n_dinh)"""
    seeds = sorted(sc, key=lambda q: (-sc[q], q))[:nseed]
    comps, nmode = ms_components(seeds, coords, sc, sigma, tau)
    out = []
    for comp in comps:
        if len(comp) < minpock:
            continue
        keep = sorted(comp, key=lambda q: (-sc[q], q))[:cap]
        top = sorted((sc[q] for q in keep), reverse=True)[:topsc]
        out.append(dict(res=set(keep), score=sum(top) / len(top)))
    out.sort(key=lambda p: (-p["score"], -len(p["res"]), min(p["res"])))
    for i, p in enumerate(out, 1):
        p["rank"] = i
    cnt = collections.Counter(q for p in out for q in p["res"])
    s = STATS[CUR[0]]
    s[0] += 1; s[1] += nmode; s[2] += len(cnt); s[3] += sum(1 for v in cnt.values() if v >= 2)
    return out, nmode


def with_ms(c1, sigma, tau):
    assert (c1.MINPOCK, c1.CAP, c1.TOPSC) == (4, 10, 5), (c1.MINPOCK, c1.CAP, c1.TOPSC)
    c1.make_pockets = lambda sc, coords, nseed, link=8.0: make_pockets_ms(sc, coords, nseed, sigma, tau)[0]
    return c1


def rate(h):
    return sum(h.values()) / len(h) if h else float("nan")


def ms(v):
    return f"{v[0]:.3f}" if len(v) == 1 else f"{statistics.mean(v):.3f} ± {statistics.stdev(v):.3f}"


# ------------------------------------------------------------------ selftest
def selftest():
    rng = np.random.RandomState(0)
    atoms = lambda c: np.array([c]) + rng.normal(size=(3, 3)) * 0.2
    coords, sc = {}, {}
    for i in range(5):                                               # chum A quanh (0,0,0), chum B quanh (20,0,0)
        coords[i] = atoms([rng.normal() * 0.8, rng.normal() * 0.8, 0.0]); sc[i] = 0.9 - 0.02 * i
        coords[10 + i] = atoms([20 + rng.normal() * 0.8, rng.normal() * 0.8, 0.0]); sc[10 + i] = 0.8 - 0.02 * i
    coords[99] = atoms([10.0, 0.0, 0.0]); sc[99] = 0.1               # residue giua, diem thap nen it keo cac dinh; r_A va r_B deu >= 0,3
    soft, nm = ms_components(list(coords), coords, sc, 4.0, 0.3)
    hard, nm2 = ms_components(list(coords), coords, sc, 4.0, None)
    assert nm == nm2 == 2, (nm, nm2)
    assert sum(1 for g in soft if 99 in g) == 2, soft                 # gan mem: hai pocket
    assert sum(1 for g in hard if 99 in g) == 1                        # gan cung: mot pocket
    allq = set(coords)
    assert set().union(*hard) == allq and sum(len(g) for g in hard) == len(allq)   # gan cung chia roi
    assert {0, 1, 2, 3, 4} <= next(g for g in soft if 0 in g) and {10, 11, 12, 13, 14} <= next(g for g in soft if 10 in g)
    # khong doi khi doi thu tu dau vao
    items = list(coords.items()); rng.shuffle(items)
    soft2, _ = ms_components([q for q, _ in items], dict(items), dict(sc), 4.0, 0.3)
    assert sorted(map(sorted, soft)) == sorted(map(sorted, soft2))
    # make_pockets_ms: MINPOCK, tran 10, trung binh 5 diem cao nhat
    pk, n = make_pockets_ms(sc, coords, 60, 4.0, 0.3)
    assert n == 2 and len(pk) == 2 and pk[0]["rank"] == 1 and pk[0]["score"] >= pk[1]["score"]
    top5 = sorted((sc[q] for q in pk[0]["res"]), reverse=True)[:5]
    assert abs(pk[0]["score"] - sum(top5) / 5) < 1e-12
    small = {i: atoms([100 + i, 0.0, 0.0]) for i in range(3)}         # chum 3 residue bi MINPOCK loai
    cs = dict(coords); cs.update({200 + i: small[i] for i in range(3)}); ss = dict(sc); ss.update({200 + i: 0.95 for i in range(3)})
    pk2, n2 = make_pockets_ms(ss, cs, 60, 4.0, None)
    assert n2 == 3 and len(pk2) == 2 and not any(q >= 200 for p in pk2 for q in p["res"])
    big = {i: atoms([0.5 * i, 0.0, 0.0]) for i in range(1, 21)}       # tran 10
    pk3, _ = make_pockets_ms({i: 1.0 / i for i in big}, big, 60, 6.0, None)
    assert all(len(p["res"]) <= 10 for p in pk3) and pk3[0]["res"] == set(range(1, 11)), pk3[0]["res"]
    # sigma lon gop hai chum thanh mot dinh
    _, n3 = ms_components(list(coords), coords, sc, 15.0, None)
    assert n3 == 1, n3
    print("selftest ok: hai dinh, residue giua (hai pocket khi tau 0,3, mot khi gan cung), gan cung chia roi, doi thu tu dau vao, MINPOCK, tran 10, trung binh 5, sigma lon")


# ------------------------------------------------------------------ run (server)
def load(name):
    spec = importlib.util.spec_from_file_location(name, HERE / f"{name}.py")
    m = importlib.util.module_from_spec(spec); sys.path.insert(0, str(HERE))
    old, sys.argv = sys.argv, [name] + [a for a in ARGV[1:] if a != "run"]
    try:
        spec.loader.exec_module(m)
    finally:
        sys.argv = old
    return m


SPLITS = (("seq", "S1-"),)                                              # nhan duy nhat S1, split theo cum chuoi (cach chia chinh; Loc 2026-12-06: chi chay seq)


def runs_split(x1, k12, d7, d11, dp, split):
    """Giong x1.runs_x(apo_all) cho bo diem S1 (experiments/pred_single) nhung chon split; baseline chi lay o split seq (khong phu thuoc diem)."""
    c1 = d7.load_c1()
    if dp:
        d11.with_dp(c1)
    c1.PRED = c1.ROOT / "experiments" / "pred_single"
    H = c1.IN / "k12" / f"k12_c0_inputs_H_{k12.DATE}.tsv"
    c1.newest = (lambda n0: lambda pat: H if pat.startswith("c0_inputs") else n0(pat))(c1.newest)
    c1.make_pockets = x1.with_coords(c1.make_pockets, None)
    out = []
    for v, method, sp, seed, nm, res in d7.run_all(c1, d7.VARIANTS[:1], ((split[0], split[1]),)):
        if split[0] != "seq" and method not in ("Q", "DC"):
            continue
        out.append((method, seed, nm.replace(" [", f" ({split[0]}) [") if method in ("Q", "DC") else nm, res))
    return c1, out


def run():
    x1 = load("x1_experimental_structure")
    k12, d7, d11 = x1.server_mods()
    c1 = d7.load_c1()
    OUT = c1.OUTD / "x3_s1"; OUT.mkdir(parents=True, exist_ok=True)
    ways = [("DP", None)] + [(f"MS s{s:g} {'hard' if t is None else 't' + format(t, 'g')}", (s, t)) for s in SIGMAS for t in TAUS]
    allruns = []                                                       # (way, predset, method, seed, name, res)
    for way, par in ways:
        CUR[0] = way
        d11x = d11 if par is None else types.SimpleNamespace(with_dp=lambda c, par=par: with_ms(c, *par))
        for sp in SPLITS:
            _, got = runs_split(x1, k12, d7, d11x, True, sp)
            allruns += [(way, sp[0], m, sd, nm, res) for m, sd, nm, res in got]
        print(way, "xong", flush=True)
    want = {tuple(r[k] for k in ("predset", "method", "seed")): r for r in x1.tsv(c1.OUTD / "k12" / "k12_counts.tsv") if r["scen"] == "H" and r["way"] == "DP"}
    n = 0
    for way, ps, m, sd, nm, res in allruns:
        if way != "DP":
            continue
        if ps != "seq":                                                # split dom: d11_counts.tsv (results_s1), kiem rieng o phia nguoi chay
            continue
        w = want[("S1" if m in ("Q", "DC") else "pub", m, sd)]       # baseline khong phu thuoc bo diem: dong cua no trong k12_counts.tsv nam o predset pub
        got = [sum(res["hits"][k].values()) for k in KS]
        assert [int(w[f"h{k}"]) for k in KS] == got and int(w["cand"]) == sum(res["n_cand"]) and int(w["kinases"]) == len(res["kinases"]), (ps, m, sd, got)
        n += 1
    assert n == sum(1 for r in allruns if r[0] == "DP"), n
    print(f"selftest ok: density peaks, apo, 43 kinase, dung lai {n} dong DP cua k12_counts.tsv", flush=True)

    head = "way predset method seed kinases ref_T1 ref_T2 ref_T3 cand h1 h3 h5 h10 t1_3 t2_3 t3_3 t1_10 t2_10 t3_10 cov1 cov3 cov5 cov10 ci3".split()
    rows = ["\t".join(head)]
    for way, ps, m, sd, nm, res in allruns:
        lo, hi = c1.boot_ci(res["hits"][3], res["clu"])
        rows.append("\t".join(map(str, [way, ps, m, sd, len(res["kinases"])] + [res["tot_ref"][t] for t in TIERS] + [sum(res["n_cand"])] +
                                 [sum(res["hits"][k].values()) for k in KS] + [sum(res["hits_t"][t][k].values()) for k in (3, 10) for t in TIERS] +
                                 [res["cov"][k] for k in KS] + [f"{lo:.3f}-{hi:.3f}"])))
    (OUT / "x3_counts.tsv").write_text("\n".join(rows) + "\n", encoding="utf-8", newline="\n")

    grp = collections.defaultdict(list)
    for way, ps, m, sd, nm, res in allruns:
        grp[(way, nm.split(" [")[0])].append(res)
    names = list(dict.fromkeys(nm.split(" [")[0] for way, ps, m, sd, nm, res in allruns))
    r0 = grp[("DP", names[0])][0]
    tot = sum(r0["tot_ref"].values())
    M = [f"# X3 — gom pocket bang mean-shift 3D co chong lan ({DATE})", "",
         "Sinh boi 'pocket_ranking/tools/x3_meanshift_pockets.py run' tren server. Quy tac: '19_rules_meanshift_overlap_pockets_2026-12-06.md'.",
         f"43 kinase, reference H ({tot} reference pocket), apo Boltz-2. Model: trung binh ± do lech chuan mau qua ba seed; baseline: mot lan chay. Nhan duy nhat S1 (experiments/pred_single); (seq) = split huan luyen theo cum chuoi (cach chia chinh).",
         "DP = density peaks 8 A (cach chinh theo file 17), dung lai tung dong DP cua k12_counts.tsv. MS s<sigma> hard|t0.3 = mean-shift, sigma (A), gan cung hoac gan mem tau 0,3. O chinh: MS s4 t0.3.", ""]
    for k in (1, 3, 5, 10):
        M += [f"## Top-{k} gop", "", "| Phuong phap | " + " | ".join(w for w, _ in ways) + " |", "|---|" + "---|" * len(ways)]
        for nm in names:
            M.append(f"| {nm} | " + " | ".join(ms([rate(r["hits"][k]) for r in grp[(w, nm)]]) for w, _ in ways) + " |")
        M.append("")
    M += ["## Ung vien/kinase, dinh/kinase, ty le residue thuoc >= 2 ung vien (gop moi nguon diem)", "", "| Cach | Ung vien/kinase (DP: ' ') | Dinh/kinase | Residue o >= 2 ung vien |", "|---|---:|---:|---:|"]
    for w, par in ways:
        cand = statistics.mean(statistics.mean(r["n_cand"]) for nm in names for r in grp[(w, nm)])
        s = STATS[w]
        M.append(f"| {w} | {cand:.2f} | " + (f"{s[1] / s[0]:.2f} | {s[3] / max(s[2], 1):.3f} |" if par else "- | 0 (chia roi) |"))
    for t in TIERS:
        M += ["", f"## Tang {t}: Top-3 / Top-10", "", "| Phuong phap | " + " | ".join(w for w, _ in ways) + " |", "|---|" + "---|" * len(ways)]
        for nm in names:
            cells = []
            for w, _ in ways:
                rs = grp[(w, nm)]
                cells.append(" / ".join(ms([rate(r["hits_t"][t][k]) for r in rs]) if rs[0]["hits_t"][t][k] else "-" for k in (3, 10)))
            M.append(f"| {nm} | " + " | ".join(cells) + " |")
    M += ["", f"## Do phu reference pocket Top-3 / Top-10 (/{tot})", "", "| Phuong phap | " + " | ".join(w for w, _ in ways) + " |", "|---|" + "---|" * len(ways)]
    for nm in names:
        M.append(f"| {nm} | " + " | ".join(f"{statistics.mean(r['cov'][3] for r in grp[(w, nm)]):.1f} / {statistics.mean(r['cov'][10] for r in grp[(w, nm)]):.1f}" for w, _ in ways) + " |")

    # Z6
    main = f"MS s{MAIN[0]:g} t{MAIN[1]:g}"
    M += ["", f"## Tieu chi Z6 (o chinh {main} so voi DP; hai o: model)", "",
          "| O | Top-3 DP | Top-3 MS | chenh | can >= +0,047 | Top-10 DP | Top-10 MS | chenh | can >= -0,023 |", "|---|---|---|---|---|---|---|---|---|"]
    ok_all = True
    for ps in ("seq",):
        for m, label in (("Q", "ESM2+Probe+MCNN"), ("DC", "DeepCoF-MCNN")):
            def v(w, k):
                return statistics.mean(rate(r["hits"][k]) for way, p, mm, sd, nm, r in allruns if way == w and p == ps and mm == m)
            d3, m3, d10, m10 = v("DP", 3), v(main, 3), v("DP", 10), v(main, 10)
            c1ok, c2ok = (m3 - d3) >= 2 / 43 - 1e-9, (m10 - d10) >= -1 / 43 - 1e-9
            ok_all &= c1ok and c2ok
            M.append(f"| {label} ({ps}) | {d3:.3f} | {m3:.3f} | {m3 - d3:+.3f} | {'dat' if c1ok else 'khong'} | {d10:.3f} | {m10:.3f} | {m10 - d10:+.3f} | {'dat' if c2ok else 'khong'} |")
    M += ["", "**Z6 (quy tac 19; quy tac 21: hai cach cung duoc bao cao, Z6 khong con quyet dinh): " + ("thoa ca hai o." if ok_all else "khong thoa.") + "**"]
    (OUT / "x3_report.md").write_text("\n".join(M) + "\n", encoding="utf-8", newline="\n")
    print("\n".join(M))


if __name__ == "__main__":
    selftest() if "--selftest" in ARGV else run() if "run" in ARGV else print(__doc__)
