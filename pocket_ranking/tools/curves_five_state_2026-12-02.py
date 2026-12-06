"""ROC and precision-recall curves of the pooled out-of-fold scores with the FIVE-STATE label (the residues of Table 9), 2026-12-02.
Same construction as tools/curves_typeIV58.py (fixed grids, mean of the three seed curves, one run for each published model); the only change is the label:
residues in the unknown states are left out (R6 of 02_rules_label_2026-12-01.md), 44 proteins, 18,683 residues, 984 positives (Table 8). Nothing is trained; no choice is made after a score is seen:
the grids and the four models are those of Table 9 and of Figures 1 and 2. Check: AUROC and average precision of every run are written, and the means must equal the
Table 9 values within 5e-5 (the script asserts the residue counts, the manuscript is compared afterwards).
Run on the server (CPU, a few seconds):
  python -I -X utf8 pocket_ranking_out/curves_five_state_2026-12-02.py --root <root> --labels pocket_ranking_out/a5_label_compact_2026-12-01.tsv --out pocket_ranking_out/curves_five_state_2026-12-02.json
  python -I -X utf8 curves_five_state_2026-12-02.py --selftest"""
import argparse, json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from sklearn.metrics import average_precision_score, precision_recall_curve, roc_auc_score, roc_curve
import a5_residue_metrics as a5

FPR = [0, 0.001, 0.002, 0.005, 0.01, 0.02, 0.03, 0.05, 0.075, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1]
REC = [0.005, 0.01, 0.02, 0.03, 0.05, 0.075, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
SEEDS = (2026, 2027, 2028)
MODELS = [("DeepCoF-MCNN", "ESM2-MCNN+SGQ-p0.3", 3), ("ESM2+Probe+MCNN", "ESM2-MCNN+Q-p0.3", 3), ("LBS-pLM", "ext_LBS-pLM", 1), ("P2Rank", "ext_P2Rank", 1)]


def curves(y, s):
    y, s = np.asarray(y), np.asarray(s)
    fpr, tpr, _ = roc_curve(y, s); prec, rec, _ = precision_recall_curve(y, s)
    return np.interp(FPR, fpr, tpr), np.array([float(prec[max(np.where(rec >= r)[0])]) for r in REC]), float(roc_auc_score(y, s)), float(average_precision_score(y, s))


def files(root, stem, n):
    d = os.path.join(root, "experiments", "pred")
    return [os.path.join(d, stem + ("" if s == 2026 else f"-s{s}") + ".tsv") for s in SEEDS] if n == 3 else [os.path.join(d, stem + ".tsv")]


def selftest():
    r, p, a, ap = curves([0, 0, 1, 1], [0.1, 0.2, 0.8, 0.9]); assert a == 1.0 and ap == 1.0 and all(v == 1 for v in r) and all(v == 1 for v in p)
    r, p, a, ap = curves([0, 1, 0, 1], [0.1, 0.2, 0.3, 0.4]); assert abs(a - 0.75) < 1e-9
    assert files("R", "x", 3)[1].endswith("x-s2027.tsv") and files("R", "x", 1) == [os.path.join("R", "experiments", "pred", "x.tsv")]
    print("curves five-state selftest ok")


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--root", required=True); ap.add_argument("--labels", required=True); ap.add_argument("--out", required=True); a = ap.parse_args()
    rm = a5.load_rm(a.root)
    length, pos, keep, cluster, fold = a5.read_labels(a.labels)
    units = sorted(keep)
    n_res, n_pos = sum(len(keep[u]) for u in units), sum(len(pos[u]) for u in units)
    assert (len(units), n_res, n_pos) == (44, 18683, 984), (len(units), n_res, n_pos)
    res = {"fpr": FPR, "recall": REC, "label": "five-state", "proteins": len(units), "residues": n_res, "positives": n_pos, "models": {}}
    for name, stem, n in MODELS:
        out = []
        for p in files(a.root, stem, n):
            y, s = a5.flat(rm, units, pos, keep, rm.load_pred(p, length))
            out.append(curves(y, s))
        res["models"][name] = {"roc": [round(float(v), 4) for v in np.mean([o[0] for o in out], axis=0)], "pr": [round(float(v), 4) for v in np.mean([o[1] for o in out], axis=0)],
                               "auroc_runs": [round(o[2], 4) for o in out], "ap_runs": [round(o[3], 4) for o in out]}
        print(name, "AUROC mean %.4f" % np.mean([o[2] for o in out]), "micro AP mean %.4f" % np.mean([o[3] for o in out]))
    open(a.out, "w", encoding="utf-8").write(json.dumps(res, separators=(",", ":")))
    print("written", a.out, os.path.getsize(a.out), "bytes;", len(units), "proteins", n_res, "residues", n_pos, "positives")


if __name__ == "__main__":
    selftest() if "--selftest" in sys.argv else main()
