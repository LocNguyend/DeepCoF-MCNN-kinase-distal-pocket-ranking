"""R16 (2026-12-25): clustered intervals for Table 11 (six models, scores as they are and standardised per kinase) and Table 12 (variants with S and G centred and G with three channels) of the paper.
Same method as r13_ci_residue.py: unit resampled = the kinase (7 test kinases), B = 10,000 resamples with np.random.default_rng(2026) (the same 7 draws of 7 kinases as r13), the five seeds are scored and averaged within each resample, 95% percentile interval;
the point estimate is the mean over the five seeds, the spread is the SD over the seeds. "z" = the scores of each kinase are standardised (mean 0, SD 1) before pooling; the macro AUPR does not change.
Nothing is trained. Point estimates are checked against report_metrics.py (1e-9) for seed 2026.
Server (CPU), from tools/: python -I -X utf8 r16_ci_tables11_12.py --root <boltz_e0> --labels <s1_labels_single_2026-12-04.tsv> --split <f1_split_70_15_15_2026-12-09.tsv> --out <dir> [--b 10000]
        python -I -X utf8 r16_ci_tables11_12.py --selftest"""
import argparse, csv, os, sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r13_ci_residue as C

T = "-p0.3"
OLD = (("ESM2+MLP", "F1-ESM2-MLP" + T), ("ESM2+MCNN", "F1-ESM2-MCNN" + T), ("ESM2+S+MCNN", "F1-ESM2-MCNN+S" + T), ("ESM2+G+MCNN", "F1-ESM2-MCNN+G" + T), ("ESM2+Q+MCNN", "F1-ESM2-MCNN+Q" + T), ("DeepCoF-MCNN", "F1-ESM2-MCNN+SGQ" + T))
R1 = (("SGQ_c", "DeepCoF-MCNN, S and G centred"), ("SGQ_g3", "DeepCoF-MCNN, G with three channels"), ("SGQ_c_g3", "DeepCoF-MCNN, S and G centred, G with three channels"), ("S_c", "ESM2+S+MCNN, S centred"),
      ("G_c", "ESM2+G+MCNN, G centred"), ("G_g3", "ESM2+G+MCNN, G with three channels"), ("G_c_g3", "ESM2+G+MCNN, G centred, with three channels"))


def zs(v):
    s = v.std()
    return (v - v.mean()) / s if s > 0 else v - v.mean()


def selftest():
    C.selftest(); v = np.array([1.0, 2.0, 3.0]); z = zs(v); assert abs(z.mean()) < 1e-12 and abs(z.std() - 1) < 1e-12 and (zs(np.ones(3)) == 0).all()
    rng = np.random.default_rng(3); Y = [(rng.random(30) < 0.3).astype(int) for _ in range(4)]; S = [rng.random(30) + y for y in Y]
    a = C.ap_auc(np.concatenate(Y), np.concatenate([zs(s) for s in S]))[0]; b = C.boot(Y, [[zs(s) for s in S]], [(0, 1, 2, 3)])[0][0]; assert abs(a - b) < 1e-12
    print("selftest ok (r16)")


def main():
    ap = argparse.ArgumentParser()
    for k in ("root", "labels", "split", "out"): ap.add_argument("--" + k)
    ap.add_argument("--b", type=int, default=10000); ap.add_argument("--selftest", action="store_true"); a = ap.parse_args()
    if a.selftest: return selftest()
    import r1_zscore_ensemble as R
    rm = R.load_rm(a.root); length, pos, keep = R.read_labels(a.labels)
    role = {r["uniprot"]: r["role"] for r in csv.DictReader(open(a.split, encoding="utf-8"), delimiter="\t")}
    test = sorted(u for u in role if role[u] == "test"); assert len(test) == 7
    P = {u: sorted(keep[u]) for u in test}; Y = [np.array([1 if p in pos[u] else 0 for p in P[u]]) for u in test]
    assert (sum(len(y) for y in Y), sum(y.sum() for y in Y)) == (2829, 133)

    def read(path):
        d = {}
        for r in csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"): d.setdefault(r["uniprot"], {})[int(r["position"])] = float(r["score"])
        return [np.array([d[u][p] for p in P[u]]) for u in test]
    pf = os.path.join(a.root, "experiments", "pred_fixed"); p1 = os.path.join(a.root, "experiments", "pred_fixed_r1")
    arms = [(n, [os.path.join(pf, stem + C.sfx(sd) + ".tsv") for sd in C.SEEDS]) for n, stem in OLD]
    arms += [(n, [os.path.join(p1, f"R1-{arm}" + C.sfx(sd) + ".tsv") for sd in C.SEEDS]) for arm, n in R1]
    rng = np.random.default_rng(2026); draws = [tuple(rng.integers(0, 7, 7)) for _ in range(a.b)]
    rows = []
    for name, files in arms:
        Ss = [read(f) for f in files]
        for mode in ("raw", "per_kinase_z"):
            SS = Ss if mode == "raw" else [[zs(s) for s in S] for S in Ss]
            pts = np.array([C.measure(Y, S, range(7)) for S in SS])
            if mode == "raw":
                y = np.concatenate(Y); s = np.concatenate(SS[0]); assert abs(rm.avg_precision(list(y), list(s)) - pts[0][0]) < 1e-9 and abs(rm.auroc(list(y), list(s)) - pts[0][2]) < 1e-9, (name, "disagrees with report_metrics")
            bs = C.boot(Y, SS, draws)
            for j, m in enumerate(("micro_aupr", "macro_aupr", "auroc")):
                lo, hi = np.percentile(bs[:, j], [2.5, 97.5]); rows.append((name, mode, m, f"{pts[:, j].mean():.4f}", f"{pts[:, j].std(ddof=1):.4f}", f"{lo:.4f}", f"{hi:.4f}"))
        print(name, "done", flush=True)
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, "r16_tables11_12_intervals.tsv"), "w", encoding="utf-8", newline="") as o:
        w = csv.writer(o, delimiter="\t", lineterminator="\n"); w.writerow(["model", "scores", "measure", "mean_5_seeds", "sd_5_seeds", "ci95_low", "ci95_high"]); w.writerows(rows)
    print("written", a.out, "B =", a.b)


if __name__ == "__main__":
    main()
