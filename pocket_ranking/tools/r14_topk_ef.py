"""R14 (2026-12-23): Top-K precision (K = 10 and 20) and enrichment factor at 1% per kinase, with the interval of a bootstrap over kinases (revision plan, Statistics and reporting).
Per kinase: precision@K = share of positive residues among the K highest scores; EF@1% = share of positive residues among the 1% highest scores (at least one residue) divided by the share of positive residues of the kinase.
The value of a model is the mean over the kinases, and then over the five seeds; the 95% interval is the 2.5th and 97.5th percentile of 10,000 resamples of the kinases (same draws as r13_ci_residue.py, seed 2026,
the five seeds averaged within each resample); differences are taken on the same draws. Same models and the same differences as r13. Nothing is trained.
Server (CPU), from tools/:  python -I -X utf8 r14_topk_ef.py --root <boltz_e0> --labels <...> --split <...> --ext-labels <...> --out <dir> [--b 10000]
                            python -I -X utf8 r14_topk_ef.py --selftest"""
import argparse, csv, os, sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r13_ci_residue as C

MEAS = ("p10", "p20", "ef1")


def per_kinase(y, s):
    o = np.argsort(-s, kind="stable"); k1 = max(1, int(round(0.01 * len(y))))
    return (float(y[o[:10]].sum()) / 10, float(y[o[:20]].sum()) / 20, float(y[o[:k1]].mean() / y.mean()))


def selftest():
    y = np.array([1, 0, 1, 0] + [0] * 96); s = np.arange(100, 0, -1.0)           # positives at ranks 1 and 3 of 100
    p10, p20, ef = per_kinase(y, s); assert (p10, p20) == (0.2, 0.1) and abs(ef - 1 / 0.02) < 1e-12, (p10, p20, ef)   # top 1% = 1 residue (a positive), share 1 / 0.02
    print("selftest ok")


def main():
    ap = argparse.ArgumentParser()
    for k in ("root", "labels", "split", "ext-labels", "out"): ap.add_argument("--" + k)
    ap.add_argument("--b", type=int, default=10000); ap.add_argument("--selftest", action="store_true"); a = ap.parse_args()
    if a.selftest: return selftest()
    import r1_zscore_ensemble as R
    length, pos, keep = R.read_labels(a.labels)
    role = {r["uniprot"]: r["role"] for r in csv.DictReader(open(a.split, encoding="utf-8"), delimiter="\t")}
    test = sorted(u for u in role if role[u] == "test"); assert len(test) == 7
    P = {u: sorted(keep[u]) for u in test}; Ytest = [np.array([1 if p in pos[u] else 0 for p in P[u]]) for u in test]
    lab = {}
    for r in csv.DictReader(open(a.ext_labels, encoding="utf-8"), delimiter="\t"): lab.setdefault(r["uniprot"], {})[int(r["position"])] = int(r["label"])
    ext = sorted(lab); assert len(ext) == 6; Pe = {u: sorted(lab[u]) for u in ext}; Yext = [np.array([lab[u][p] for p in Pe[u]]) for u in ext]

    def read(path, units, pp):
        d = {}
        for r in csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"): d.setdefault(r["uniprot"], {})[int(r["position"])] = float(r["score"])
        return [np.array([d[u][p] for p in pp[u]]) for u in units]
    pd_ = os.path.join(a.root, "experiments", "pred_fixed"); lb = os.path.join(a.root, "experiments", "pred_lbsplm_retrain_lr1e-5"); ep = os.path.join(a.root, "long6_eval_s1", "experiments", "pred")
    rng = np.random.default_rng(2026)
    draws = {7: [tuple(rng.integers(0, 7, 7)) for _ in range(a.b)], 6: [tuple(rng.integers(0, 6, 6)) for _ in range(a.b)]}
    rows, store, kin = [], {}, []
    for part, arms, units, Y, pp, n in (("test", C.TEST, test, Ytest, P, 7), ("external", C.EXT, ext, Yext, Pe, 6)):
        for name, stem in arms:
            Ss = [read(os.path.join(pd_ if part == "test" else ep, stem + C.sfx(sd) + ".tsv") if stem else os.path.join(lb, f"LBSretrain-{'test' if part == 'test' else 'ext'}-s{sd}.tsv"), units, pp) for sd in C.SEEDS]
            V = np.array([[per_kinase(Y[i], S[i]) for i in range(n)] for S in Ss])            # (5 seeds, kinases, 3)
            if part == "test" and name == "ESM2+MCNN": pass
            vk = V.mean(0)                                                                    # (kinases, 3): mean over seeds
            for i, u in enumerate(units): kin.append((part, name, u, *[f"{x:.4f}" for x in vk[i]]))
            idx = np.array(draws[n]); bs = vk[idx].mean(1)                                    # (B, 3): mean over drawn kinases, seeds already averaged (linear)
            store[(part, name)] = bs; pts = V.mean(1)                                         # (5 seeds, 3): mean over kinases per seed
            for j, m in enumerate(MEAS):
                lo, hi = np.percentile(bs[:, j], [2.5, 97.5]); rows.append((part, name, m, f"{pts[:, j].mean():.4f}", f"{pts[:, j].std(ddof=1):.4f}", f"{lo:.4f}", f"{hi:.4f}"))
            print(part, name, "done", flush=True)
    os.makedirs(a.out, exist_ok=True)
    def wr(fn, head, body):
        with open(os.path.join(a.out, fn), "w", encoding="utf-8", newline="") as o:
            w = csv.writer(o, delimiter="\t", lineterminator="\n"); w.writerow(head); w.writerows(body)
    wr("r14_topk_ef_intervals.tsv", ["part", "model", "measure", "mean_5_seeds", "sd_5_seeds", "ci95_low", "ci95_high"], rows)
    wr("r14_topk_ef_per_kinase.tsv", ["part", "model", "uniprot", "p10", "p20", "ef1"], kin)
    pt = {(r[0], r[1], r[2]): float(r[3]) for r in rows}; dr = []
    for part, names in (("test", [n for n, _ in C.TEST]), ("external", [n for n, _ in C.EXT])):
        for x, y in C.DIFFS:
            if x in names and y in names:
                d = store[(part, x)] - store[(part, y)]
                for j, m in enumerate(MEAS):
                    lo, hi = np.percentile(d[:, j], [2.5, 97.5]); dr.append((part, x, y, m, f"{pt[(part, x, m)] - pt[(part, y, m)]:.4f}", f"{lo:.4f}", f"{hi:.4f}"))
    wr("r14_topk_ef_differences.tsv", ["part", "a", "b", "measure", "difference", "ci95_low", "ci95_high"], dr)
    print("written", a.out, "B =", a.b)


if __name__ == "__main__":
    main()
