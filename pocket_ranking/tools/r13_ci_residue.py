"""R13 (2026-12-23): clustered intervals and the spread over seeds for the residue-level measures of the tables of the paper (revision plan, Statistics and reporting).
Unit of resampling = the kinase (7 test kinases, 6 external kinases), not the residue. In each of B = 10,000 resamples (seed 2026) the kinases are drawn with replacement, the same draws for every model, the micro AUPR, macro AUPR and AUROC are computed on the
drawn kinases for each of the five training seeds and averaged over the seeds, and the 95% interval is the 2.5th and 97.5th percentile of these means. The point estimate is the mean over the five seeds (as in the tables), the spread is the SD over the seeds.
Differences (DeepCoF-MCNN minus ESM2+MCNN and minus each shuffled control, on the test kinases) are taken on the same draws. Nothing is trained. The point estimates are checked against report_metrics.py (1e-9).
Server (CPU), from tools/:  python -I -X utf8 r13_ci_residue.py --root <boltz_e0> --labels <s1_labels_single_2026-12-04.tsv> --split <f1_split_70_15_15_2026-12-09.tsv> --ext-labels <f1_external_residue_labels_2026-12-13.tsv> --out <dir> [--b 10000]
        python -I -X utf8 r13_ci_residue.py --selftest"""
import argparse, csv, os, sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
SEEDS = tuple(range(2026, 2031))
T = "-p0.3"
TEST = (("ESM2+MLP", "F1-ESM2-MLP" + T), ("ESM2+MCNN", "F1-ESM2-MCNN" + T), ("ESM2+S+MCNN", "F1-ESM2-MCNN+S" + T), ("ESM2+G+MCNN", "F1-ESM2-MCNN+G" + T), ("ESM2+Q+MCNN", "F1-ESM2-MCNN+Q" + T),
        ("DeepCoF-MCNN", "F1-ESM2-MCNN+SGQ" + T), ("DeepCoF-MCNN, S shuffled", "F1-ESM2-MCNN+SGQ" + T + "-shufS"), ("DeepCoF-MCNN, G shuffled", "F1-ESM2-MCNN+SGQ" + T + "-shufG"),
        ("DeepCoF-MCNN, Q shuffled", "F1-ESM2-MCNN+SGQ" + T + "-shufQ"), ("DeepCoF-MCNN, S, G and Q shuffled", "F1-ESM2-MCNN+SGQ" + T + "-shufSGQ"), ("LBS-pLM", None))
EXT = (("DeepCoF-MCNN", "F1-ESM2-MCNN+SGQ" + T), ("ESM2+Q+MCNN", "F1-ESM2-MCNN+Q" + T), ("LBS-pLM", None))
DIFFS = (("DeepCoF-MCNN", "ESM2+MCNN"), ("DeepCoF-MCNN", "DeepCoF-MCNN, S shuffled"), ("DeepCoF-MCNN", "DeepCoF-MCNN, G shuffled"), ("DeepCoF-MCNN", "DeepCoF-MCNN, Q shuffled"),
         ("DeepCoF-MCNN", "DeepCoF-MCNN, S, G and Q shuffled"), ("DeepCoF-MCNN", "ESM2+Q+MCNN"))


def sfx(sd): return "" if sd == 2026 else f"-s{sd}"


def ap_auc(y, s):
    """average precision (ties are one threshold) and AUROC (average ranks), as report_metrics.py, for the pooled arrays."""
    from scipy.stats import rankdata
    o = np.argsort(-s, kind="stable"); yo = y[o]; so = s[o]; npos = yo.sum(); tp = np.cumsum(yo)
    last = np.append(np.nonzero(np.diff(so))[0], len(so) - 1); tpg = tp[last]; prec = tpg / (last + 1); rec = tpg / npos
    ap = float((np.diff(rec, prepend=0.0) * prec).sum())
    r = rankdata(s); auc = float((r[y == 1].sum() - npos * (npos + 1) / 2) / (npos * (len(y) - npos)))
    return ap, auc


def measure(Y, S, idx):
    """Y, S: lists per kinase; idx: kinases drawn (with repeats) -> micro AP, macro AP, AUROC."""
    y = np.concatenate([Y[i] for i in idx]); s = np.concatenate([S[i] for i in idx]); ap, auc = ap_auc(y, s)
    return ap, float(np.mean([ap_auc(Y[i], S[i])[0] for i in idx])), auc


def boot(Y, S_by_seed, draws):
    """-> array (B, 3): mean over seeds of (micro, macro, auroc) for each draw. Per-kinase AP is computed once per kinase and seed."""
    n = len(Y); out = np.zeros((len(draws), 3))
    for S in S_by_seed:
        per = np.array([ap_auc(Y[i], S[i])[0] for i in range(n)])
        for b, idx in enumerate(draws):
            y = np.concatenate([Y[i] for i in idx]); s = np.concatenate([S[i] for i in idx]); ap, auc = ap_auc(y, s)
            out[b] += (ap, per[list(idx)].mean(), auc)
    return out / len(S_by_seed)


def selftest():
    rng = np.random.default_rng(1); Y = [(rng.random(40) < 0.2).astype(int) for _ in range(5)]; S = [rng.random(40) + 0.8 * y for y in Y]
    ap, auc = ap_auc(np.concatenate(Y), np.concatenate(S)); assert 0.2 < ap <= 1 and 0.5 < auc <= 1
    perfect = ap_auc(np.array([1, 1, 0, 0]), np.array([4.0, 3, 2, 1])); assert perfect == (1.0, 1.0), perfect
    worst = ap_auc(np.array([0, 0, 1, 1]), np.array([4.0, 3, 2, 1])); assert worst[1] == 0.0
    tied = ap_auc(np.array([1, 0, 1, 0]), np.array([1.0, 1.0, 0.5, 0.5])); assert abs(tied[0] - 0.5) < 1e-12 and abs(tied[1] - 0.5) < 1e-12, tied   # ties: one threshold, average ranks
    draws = [tuple(rng.integers(0, 5, 5)) for _ in range(200)]; o = boot(Y, [S, S], draws); assert o.shape == (200, 3) and np.isfinite(o).all()
    same = boot(Y, [S], [tuple(range(5))]); assert abs(same[0][0] - ap) < 1e-12
    print("selftest ok")


def main():
    ap_ = argparse.ArgumentParser()
    for k in ("root", "labels", "split", "ext-labels", "out"): ap_.add_argument("--" + k)
    ap_.add_argument("--b", type=int, default=10000); ap_.add_argument("--selftest", action="store_true"); a = ap_.parse_args()
    if a.selftest: return selftest()
    import r1_zscore_ensemble as R
    rm = R.load_rm(a.root); length, pos, keep = R.read_labels(a.labels)
    role = {r["uniprot"]: r["role"] for r in csv.DictReader(open(a.split, encoding="utf-8"), delimiter="\t")}
    test = sorted(u for u in role if role[u] == "test"); assert len(test) == 7
    P = {u: sorted(keep[u]) for u in test}; Ytest = [np.array([1 if p in pos[u] else 0 for p in P[u]]) for u in test]
    assert (sum(len(y) for y in Ytest), sum(y.sum() for y in Ytest)) == (2829, 133)
    lab = {}
    for r in csv.DictReader(open(a.ext_labels, encoding="utf-8"), delimiter="\t"): lab.setdefault(r["uniprot"], {})[int(r["position"])] = int(r["label"])
    ext = sorted(lab); assert len(ext) == 6; Pe = {u: sorted(lab[u]) for u in ext}; Yext = [np.array([lab[u][p] for p in Pe[u]]) for u in ext]
    assert (sum(len(y) for y in Yext), sum(y.sum() for y in Yext)) == (2069, 83)

    def read(path, units, pp):
        d = {}
        for r in csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"): d.setdefault(r["uniprot"], {})[int(r["position"])] = float(r["score"])
        return [np.array([d[u][p] for p in pp[u]]) for u in units]
    pd_ = os.path.join(a.root, "experiments", "pred_fixed"); lb = os.path.join(a.root, "experiments", "pred_lbsplm_retrain_lr1e-5"); ep = os.path.join(a.root, "long6_eval_s1", "experiments", "pred")
    rng = np.random.default_rng(2026)
    draws = {7: [tuple(rng.integers(0, 7, 7)) for _ in range(a.b)], 6: [tuple(rng.integers(0, 6, 6)) for _ in range(a.b)]}
    rows, store = [], {}
    for part, arms, units, Y, pp, n in (("test", TEST, test, Ytest, P, 7), ("external", EXT, ext, Yext, Pe, 6)):
        for name, stem in arms:
            Ss = [read(os.path.join(pd_ if part == "test" else ep, stem + sfx(sd) + ".tsv") if stem else os.path.join(lb, f"LBSretrain-{'test' if part == 'test' else 'ext'}-s{sd}.tsv"), units, pp) for sd in SEEDS]
            pts = np.array([measure(Y, S, range(len(units))) for S in Ss])        # (5 seeds, 3)
            for S in Ss[:1]:   # point estimate of seed 2026 against report_metrics.py
                y = np.concatenate(Y); s = np.concatenate(S)
                assert abs(rm.avg_precision(list(y), list(s)) - pts[0][0]) < 1e-9 and abs(rm.auroc(list(y), list(s)) - pts[0][2]) < 1e-9, (name, "disagrees with report_metrics")
            bs = boot(Y, Ss, draws[n]); store[(part, name)] = bs
            for j, m in enumerate(("micro_aupr", "macro_aupr", "auroc")):
                lo, hi = np.percentile(bs[:, j], [2.5, 97.5])
                rows.append((part, name, m, f"{pts[:, j].mean():.4f}", f"{pts[:, j].std(ddof=1):.4f}", f"{lo:.4f}", f"{hi:.4f}"))
            print(part, name, "done", flush=True)
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, "r13_residue_intervals.tsv"), "w", encoding="utf-8", newline="") as o:
        w = csv.writer(o, delimiter="\t", lineterminator="\n"); w.writerow(["part", "model", "measure", "mean_5_seeds", "sd_5_seeds", "ci95_low", "ci95_high"]); w.writerows(rows)
    with open(os.path.join(a.out, "r13_residue_differences.tsv"), "w", encoding="utf-8", newline="") as o:
        w = csv.writer(o, delimiter="\t", lineterminator="\n"); w.writerow(["part", "a", "b", "measure", "difference", "ci95_low", "ci95_high"])
        for part in ("test", "external"):
            names = [n for n, _ in (TEST if part == "test" else EXT)]
            for x, y in DIFFS:
                if x in names and y in names:
                    d = store[(part, x)] - store[(part, y)]; pt = {(r[1], r[2]): float(r[3]) for r in rows if r[0] == part}
                    for j, m in enumerate(("micro_aupr", "macro_aupr", "auroc")):
                        lo, hi = np.percentile(d[:, j], [2.5, 97.5]); w.writerow([part, x, y, m, f"{pt[(x, m)] - pt[(y, m)]:.4f}", f"{lo:.4f}", f"{hi:.4f}"])
    print("written", a.out, "B =", a.b)


if __name__ == "__main__":
    main()
