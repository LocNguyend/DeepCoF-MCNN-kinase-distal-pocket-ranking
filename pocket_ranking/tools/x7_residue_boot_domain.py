"""X7 (2026-12-07): bootstrap theo cum cho bon thang residue (split chuoi, 14 protein ngoai danh sach LBS-pLM, split domain) va cham split domain. Quy tac: pocket_ranking/26_rules_review_q1_extra_analyses_2026-12-07.md (muc A, B, D).
Dung lai SC = s1_score_single_label.py (cells, random_level, labels), EX = s1_external_single_label.py (restrict, accessions, random4) va report_metrics.py; chi them ban numpy cua AP va AUROC cho bootstrap.
  --selftest   (server, CPU)   ban numpy phai khop report_metrics tren diem hoan hao, ngau nhien va diem co hoa; resample goc = so cong bo
  run          (server, CPU)   cd C:/jupyter/Luck/ATPbinding-botlz/boltz_e0 ; python -I -X utf8 tools/x7_residue_boot_domain.py run [--boot 1000]
               ghi pocket_ranking_out/x7/x7_residue.tsv; can experiments/pred_single/ (co S1D-ESM2-MCNN-p0.3*.tsv va S1-ESM2-MCNN+SQ-p0.3*.tsv neu da huan luyen; thieu thi bo arm do va bao)"""
import argparse, importlib.util, os, random, statistics, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))
BOOT, BSEED = 1000, 2026
MEAS = ["macro AUPR by cluster", "macro AUPR by protein", "micro AUPR", "AUROC"]


def mod(name, f):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, f)); m = importlib.util.module_from_spec(spec); sys.modules[name] = m; spec.loader.exec_module(m)
    return m


T, SC, EX = mod("s1t", "s1_train_single_label.py"), mod("s1s", "s1_score_single_label.py"), mod("s1e", "s1_external_single_label.py")


def ap_np(y, s):
    o = np.argsort(-s, kind="stable"); y = y[o]; n1 = y.sum()
    if n1 == 0: return 0.0
    tp = np.cumsum(y); return float((tp / np.arange(1, len(y) + 1) * y).sum() / n1)


def auc_np(y, s):
    n = len(s); o = np.argsort(s, kind="mergesort"); ss = s[o]
    new = np.r_[True, ss[1:] != ss[:-1]]; idx = np.flatnonzero(new); cnt = np.diff(np.r_[idx, n])
    r = np.empty(n); r[o] = np.repeat(idx + (cnt + 1) / 2.0, cnt)
    n1 = y.sum(); n0 = n - n1
    return float((r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def prep(lab, pred):
    """dict protein -> (y, s) tren cac residue duoc giu, theo thu tu residue, nhu SC.flat."""
    length, pos, keep, cluster, fold = lab
    out = {}
    for u in sorted(keep):
        ps = sorted(keep[u]); out[u] = (np.array([1.0 if p in pos[u] else 0.0 for p in ps]), np.array([pred[u][p - 1] for p in ps], float))
    return out


def per_ap(data):
    return {u: ap_np(*v) for u, v in data.items()}


def four(units, data, per, cluster, clusters_drawn=None):
    """units: danh sach protein (co lap). macro theo cum: neu clusters_drawn la danh sach cum (co lap) thi dung, neu khong gom theo cluster cua units."""
    by = {}
    for u in units: by.setdefault(cluster[u], []).append(per[u])
    if clusters_drawn is None: macro_c = sum(sum(v) / len(v) for v in by.values()) / len(by)
    else: macro_c = sum(sum(by[c]) / len(by[c]) for c in clusters_drawn) / len(clusters_drawn)
    y = np.concatenate([data[u][0] for u in units]); s = np.concatenate([data[u][1] for u in units])
    return [macro_c, sum(per[u] for u in units) / len(units), ap_np(y, s), auc_np(y, s)]


def boot(lab, arms, B, seed=BSEED):
    """arms: {nombre: [pred por seed]} -> {nombre: {"orig": [4 medias], "sd": [4], "draws": array B x 4 de la media sobre seeds}}.
    Resample de cum con reemplazo; mismo resample para todos los arms y seeds."""
    length, pos, keep, cluster, fold = lab
    members = {}
    for u in sorted(keep): members.setdefault(cluster[u], []).append(u)
    cl = sorted(members)
    prepped = {a: [prep(lab, p) for p in preds] for a, preds in arms.items()}
    pers = {a: [per_ap(d) for d in ds] for a, ds in prepped.items()}
    res = {}
    for a in arms:
        runs = [four(sorted(keep), d, p, cluster) for d, p in zip(prepped[a], pers[a])]
        res[a] = dict(orig=[statistics.mean(r[i] for r in runs) for i in range(4)], sd=[statistics.stdev(r[i] for r in runs) if len(runs) > 1 else float("nan") for i in range(4)],
                      runs=runs, draws=np.zeros((B, 4)))
    rnd = random.Random(seed)
    for b in range(B):
        drawn = [rnd.choice(cl) for _ in cl]; units = [u for c in drawn for u in members[c]]
        for a in arms:
            vals = [four(units, d, p, cluster, drawn) for d, p in zip(prepped[a], pers[a])]
            res[a]["draws"][b] = [sum(v[i] for v in vals) / len(vals) for i in range(4)]
    return res


def ci(x): return float(np.percentile(x, 2.5)), float(np.percentile(x, 97.5))


def rows_of(split, res, refs):
    out = []
    for a, r in res.items():
        for i, m in enumerate(MEAS):
            lo, hi = ci(r["draws"][:, i]); row = [split, a, m, f"{r['orig'][i]:.4f}", "NA" if r["sd"][i] != r["sd"][i] else f"{r['sd'][i]:.4f}", f"{lo:.4f}", f"{hi:.4f}"]
            for ref in refs:
                if ref in res and ref != a:
                    d = r["draws"][:, i] - res[ref]["draws"][:, i]; dl, dh = ci(d); row += [f"{r['orig'][i] - res[ref]['orig'][i]:.4f}", f"{dl:.4f}", f"{dh:.4f}"]
                else: row += ["NA", "NA", "NA"]
            out.append(row)
    return out


HEAD = ["split", "arm", "measure", "mean", "sd_seeds", "ci_lo", "ci_hi"] + [f"{p}_{x}" for p in ("d_ESM2MCNN", "d_DeepCoF") for x in ("diff", "lo", "hi")]
NAMES = {("mlp", ""): "ESM2+MLP", ("mcnn", ""): "ESM2+MCNN", ("mcnn", "S"): "ESM2+Pairformer+MCNN", ("mcnn", "G"): "ESM2+Geometry+MCNN", ("mcnn", "Q"): "ESM2+Probe+MCNN", ("mcnn", "SGQ"): "DeepCoF-MCNN",
         ("mcnn", "SQ"): "ESM2+S+Q+MCNN"}


def selftest():
    rm = SC.mod("rm", os.path.join(HERE, "report_metrics.py")); lab = SC.labels(T); length, pos, keep, cluster, fold = lab
    rnd = random.Random(7)
    perfect = {u: [1.0 if (i + 1) in pos[u] else 0.0 for i in range(length[u])] for u in length}
    noisy = {u: [x * 0.5 + rnd.random() * 0.6 for x in perfect[u]] for u in length}
    for pred in (perfect, noisy):
        d = prep(lab, pred); per = per_ap(d)
        for u in list(d)[:6]:
            assert abs(per[u] - rm.avg_precision(*SC.flat([u], pos, keep, pred))) < 1e-9, u
        got = four(sorted(keep), d, per, cluster); want = SC.cells(rm, lab, pred)
        assert all(abs(a - b) < 1e-9 for a, b in zip(got, [want[0], want[1], want[2], want[4]])), (got, want)
    tie = {u: [0.5] * length[u] for u in length}; d = prep(lab, tie)
    assert abs(four(sorted(keep), d, per_ap(d), cluster)[3] - SC.cells(rm, lab, tie)[4]) < 1e-9, "AUROC con diem trung"
    r = boot(lab, {"x": [noisy, noisy], "y": [perfect]}, 20)
    assert abs(r["x"]["orig"][0] - SC.cells(rm, lab, noisy)[0]) < 1e-9 and r["y"]["draws"].shape == (20, 4) and np.all(r["y"]["draws"] > 0.99), "perfect score luon 1 o moi resample"
    assert abs(r["y"]["orig"][3] - 1) < 1e-9
    print("selftest ok: AP va AUROC numpy khop report_metrics (ke ca diem trung), resample goc = so cong bo, diem hoan hao = 1 o moi resample")


def pred_of(rm, pd, length, net, g, domain=False, shuf="", perm=False):
    ps = []
    for sd in T.SEEDS:
        f = os.path.join(pd, T.arm_name(net, g, sd, perm, shuf=shuf, domain=domain) + ".tsv")
        if not os.path.exists(f): return None
        ps.append(rm.load_pred(f, length))
    return ps


def run():
    ap = argparse.ArgumentParser(); ap.add_argument("run"); ap.add_argument("--boot", type=int, default=BOOT); a = ap.parse_args()
    rm = SC.mod("rm", os.path.join(HERE, "report_metrics.py")); lab = SC.labels(T); length = lab[0]
    pd, ed = os.path.join(T.EXP, "pred_single"), os.path.join(T.EXP, "pred")
    out_dir = os.path.join(ROOT, "pocket_ranking_out", "x7"); os.makedirs(out_dir, exist_ok=True)
    rows, missing = [], []
    # split chuoi: sau model, hoan vi nhan, xao tron nhom, hai model cong bo, bien the S+Q
    arms = {}
    for (net, g), name in NAMES.items():
        p = pred_of(rm, pd, length, net, g)
        if p is None: missing.append(name); continue
        arms[name] = p
    for s in T.SHUF:
        p = pred_of(rm, pd, length, "mcnn", "SGQ", shuf=s)
        if p is None: missing.append("shuffle " + s); continue
        arms[f"DeepCoF-MCNN, group {s} shuffled" if s != "SGQ" else "DeepCoF-MCNN, three groups shuffled"] = p
    pm = os.path.join(pd, T.arm_name("mcnn", "SGQ", 2026, True) + ".tsv")
    if os.path.exists(pm): arms["DeepCoF-MCNN, labels permuted (seed 2026)"] = [rm.load_pred(pm, length)]
    arms["LBS-pLM"] = [rm.load_pred(os.path.join(ed, "ext_LBS-pLM.tsv"), length)]
    arms["P2Rank"] = [rm.load_pred(os.path.join(ed, "ext_P2Rank.tsv"), length)]
    refs = ("ESM2+MCNN", "DeepCoF-MCNN")
    res = boot(lab, arms, a.boot); rows += rows_of("seq44", res, refs)
    # 14 protein ngoai danh sach LBS-pLM
    lists = {k: EX.accessions(os.path.join(ROOT, "external", "LBS-pLM", "data", v)) for k, v in EX.LISTS.items()}
    union = set().union(*lists.values()); ids = sorted(u for u in length if u not in union)
    sub = EX.restrict(lab, ids)
    sub_arms = {k: [{u: p[u] for u in ids} for p in v] for k, v in arms.items() if k in ("ESM2+MLP", "ESM2+MCNN", "ESM2+Probe+MCNN", "DeepCoF-MCNN", "LBS-pLM", "P2Rank")}
    rows += rows_of(f"seq{len(ids)}", boot(sub, sub_arms, a.boot), refs)
    # split domain
    S1d = T.load(split=T.SPLIT_DOM); lab_d = (S1d[0], S1d[1], S1d[2], {r["uniprot"]: r["cluster_id"] for r in S1d[3]}, {r["uniprot"]: r["outer_fold"] for r in S1d[3]})
    dom = {}
    for (net, g) in (("mcnn", ""), ("mcnn", "Q"), ("mcnn", "SGQ")):
        p = pred_of(rm, pd, length, net, g, domain=True)
        if p is None: missing.append("domain " + NAMES[(net, g)]); continue
        dom[NAMES[(net, g)]] = p
    if dom: rows += rows_of("dom44", boot(lab_d, dom, a.boot), refs)
    rl = {"seq44": SC.random_level(rm, lab), f"seq{len(ids)}": EX.random4(rm, sub), "dom44": SC.random_level(rm, lab_d)}
    for sp, v in rl.items():
        vv = [v[0], v[1], v[2], v[4]] if len(v) == 5 else v
        for m, x in zip(MEAS, vv): rows.append([sp, "random scores (mean of 200 draws)", m, f"{x:.4f}", "NA", "NA", "NA"] + ["NA"] * 6)
    with open(os.path.join(out_dir, "x7_residue.tsv"), "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(["\t".join(HEAD)] + ["\t".join(r) for r in rows]) + "\n")
    print(f"ghi {len(rows)} dong vao x7_residue.tsv; thieu: {missing}", flush=True)


if __name__ == "__main__":
    selftest() if "--selftest" in sys.argv else run() if "run" in sys.argv else print(__doc__)
