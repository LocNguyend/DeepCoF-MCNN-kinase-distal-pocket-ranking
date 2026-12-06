"""ROC and precision-recall curves of the pooled out-of-fold scores, for the figures of the manuscript (2026-11-29).
Pooled means that the residues of all proteins of a set are put together, as for the micro AUPR and the AUROC of the tables. Four sets of curves:
  models   the six models of the project (mean over the three training seeds), 58 proteins
  ablation the 19 settings of the multi-scale convolutional block of DeepCoF-MCNN (mean over the three seeds), 58 proteins
  pub58    DeepCoF-MCNN (mean over three seeds), LBS-pLM and P2Rank (one run each), 58 proteins
  pub19    the same three, on the 19 proteins that are in none of the lists of the LBS-pLM repository (tools/ext_lbsplm_clean_subset.py)
A curve is written at fixed false-positive rates (ROC) and fixed recall levels (precision-recall; the precision of the point of the curve with the smallest recall at or above the level);
the curve of a model with three seeds is the mean of the three curves at the same grid points. The AUROC and the average precision of every run are written too, and the means are
printed next to the values of the tables (tools/e1_score_typeIV58.py gives the same numbers). Nothing is trained.
Run on the server: python -I -X utf8 tools/curves_typeIV58.py [--selftest]  -> experiments/results/curves_typeIV58_<date>.json"""
import datetime, importlib.util, json, os, sys
import numpy as np
from sklearn.metrics import average_precision_score, precision_recall_curve, roc_auc_score, roc_curve

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, ".."))


def load(name, file):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, file)); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


e1 = load("e1", "e1_score_typeIV58.py"); sub = load("sub", "ext_lbsplm_clean_subset.py"); rm = e1.rm
PRED = ROOT + "/experiments/pred"
FPR = [0, 0.001, 0.002, 0.005, 0.01, 0.02, 0.03, 0.05, 0.075, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1]
REC = [0.005, 0.01, 0.02, 0.03, 0.05, 0.075, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
SEEDS = (2026, 2027, 2028)
BASE = "ESM2-MCNN+SGQ-p0.3"
SETTINGS = [(w, 1280) for w in ((2, 4, 8), (4, 8, 16), (8, 16, 32), (16, 32, 64))] + [((4, 8), f) for f in (64, 128, 256, 1280)] + [((4, 8, 16), f) for f in (64, 128, 256)] + \
           [(w, f) for w in ((4, 8, 16, 32), (4, 8, 16, 32, 64)) for f in (64, 128, 256, 1280)]
assert len(SETTINGS) == 19
OWN = [("ESM2+MLP", "ESM2-MLP-p0.3"), ("ESM2+MCNN", "ESM2-MCNN-p0.3"), ("ESM2+Pairformer+MCNN", "ESM2-MCNN+S-p0.3"), ("ESM2+Geometry+MCNN", "ESM2-MCNN+G-p0.3"),
       ("ESM2+Probe+MCNN", "ESM2-MCNN+Q-p0.3"), ("DeepCoF-MCNN", BASE)]


def seed_files(stem): return [f"{PRED}/{stem}" + ("" if s == 2026 else f"-s{s}") + ".tsv" for s in SEEDS]


def setting_stem(w, f): return BASE + ("" if w == (4, 8, 16) else "-w" + "_".join(map(str, w))) + ("" if f == 1280 else f"-f{f}")


def curves(y, s):
    y, s = np.asarray(y), np.asarray(s)
    fpr, tpr, _ = roc_curve(y, s); prec, rec, _ = precision_recall_curve(y, s)
    roc = np.interp(FPR, fpr, tpr)
    pr = [float(prec[max(np.where(rec >= r)[0])]) for r in REC]
    return roc, np.array(pr), float(roc_auc_score(y, s)), float(average_precision_score(y, s))


def run(paths, ids, label, length):
    out = [curves(*rm.flat(ids, label, rm.load_pred(p, length))) for p in paths]
    return {"roc": [round(float(v), 4) for v in np.mean([o[0] for o in out], axis=0)], "pr": [round(float(v), 4) for v in np.mean([o[1] for o in out], axis=0)],
            "auroc_runs": [round(o[2], 4) for o in out], "ap_runs": [round(o[3], 4) for o in out]}


def selftest():
    y = [0, 0, 1, 1]; r, p, a, ap = curves(y, [0.1, 0.2, 0.8, 0.9])
    assert a == 1.0 and ap == 1.0 and all(v == 1.0 for v in r) and all(v == 1.0 for v in p)
    assert SETTINGS[1] == ((4, 8, 16), 1280) and setting_stem(*SETTINGS[1]) == BASE and setting_stem((4, 8), 128) == BASE + "-w4_8-f128"
    print("curves selftest ok")


def main():
    length, label, cluster, fold = e1.load()
    ids_all = sorted(label); ids_sub, _, _ = sub.subset_ids(label)
    res = {"fpr": FPR, "recall": REC, "date": datetime.date.today().isoformat(), "models": {}, "ablation": {}, "pub58": {}, "pub19": {}}
    for name, stem in OWN:
        res["models"][name] = run(seed_files(stem), ids_all, label, length)
    for w, f in SETTINGS:
        res["ablation"][f"{','.join(map(str, w))} · {f}"] = run(seed_files(setting_stem(w, f)), ids_all, label, length)
    for key, ids in (("pub58", ids_all), ("pub19", ids_sub)):
        res[key]["DeepCoF-MCNN"] = run(seed_files(BASE), ids, label, length)
        res[key]["LBS-pLM"] = run([PRED + "/ext_LBS-pLM.tsv"], ids, label, length)
        res[key]["P2Rank"] = run([PRED + "/ext_P2Rank.tsv"], ids, label, length)
    out = os.path.join(ROOT, "experiments", "results", f"curves_typeIV58_{res['date']}.json")
    open(out, "w", encoding="utf-8").write(json.dumps(res, separators=(",", ":")))
    for k in ("models", "pub58", "pub19"):
        for n, v in res[k].items():
            print(k, n, "AUROC mean %.4f" % np.mean(v["auroc_runs"]), "AP mean %.4f" % np.mean(v["ap_runs"]))
    print("ablation default AUROC mean %.4f" % np.mean(res["ablation"]["4,8,16 · 1280"]["auroc_runs"]), "written", out, os.path.getsize(out), "bytes")


if __name__ == "__main__":
    selftest() if sys.argv[1:] == ["--selftest"] else main()
