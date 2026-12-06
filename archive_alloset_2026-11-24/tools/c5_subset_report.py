"""C5 report: score residue-level predictions on all 117 proteins and on the AlloSet subset (47 proteins), next to the positive rate.
Predictions: one TSV per model, header `uniprot position score`, position 1-based UniProt, one row for EVERY residue of EVERY protein
(out-of-fold predictions: each protein scored by the model of the fold whose test part holds its cluster).
Labels: positions in pos_pre or pos_post of dataset_v2/c1_protein_labels.tsv (labels merged over all dates).
Run   : python -I -X utf8 c5_subset_report.py NAME=path.tsv [NAME2=path2.tsv ...]      (any number of models, same format)
        python -I -X utf8 c5_subset_report.py --selftest
Output: a markdown table to stdout (micro AUPR, macro AUPR by protein, AUROC; all / AlloSet subset / rest; micro AUPR per outer fold).
Nothing here is a model result: it only scores files that you give it.
shortcut: pure Python metrics (about 90,000 residues per model is fast enough); average precision is the step form (as scikit-learn)."""
import csv, os, sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
DS = os.path.join(HERE, "..", "dataset_v2")


def avg_precision(y, s):
    order = sorted(range(len(y)), key=lambda i: -s[i])
    P = sum(y)
    if P == 0:
        return float("nan")
    tp = fp = 0
    ap = prev_recall = 0.0
    i = 0
    while i < len(order):
        j = i
        while j < len(order) and s[order[j]] == s[order[i]]:  # ties are one threshold
            tp += y[order[j]]; fp += 1 - y[order[j]]; j += 1
        recall = tp / P
        ap += (recall - prev_recall) * tp / (tp + fp)
        prev_recall = recall
        i = j
    return ap


def auroc(y, s):
    n = len(y); P = sum(y); N = n - P
    if P == 0 or N == 0:
        return float("nan")
    order = sorted(range(n), key=lambda i: s[i])
    ranks = [0.0] * n
    i = 0
    while i < n:
        j = i
        while j < n and s[order[j]] == s[order[i]]:
            j += 1
        for k in range(i, j):
            ranks[order[k]] = (i + j + 1) / 2  # average rank, 1-based
        i = j
    return (sum(ranks[i] for i in range(n) if y[i]) - P * (P + 1) / 2) / (P * N)


def scores(units, label, pred):
    """units: list of protein ids; label[u]: set of positive positions; pred[u]: list of scores for positions 1..L."""
    y, s, per = [], [], []
    for u in units:
        yy = [1 if (i + 1) in label[u] else 0 for i in range(len(pred[u]))]
        y += yy; s += pred[u]
        per.append((avg_precision(yy, pred[u]), auroc(yy, pred[u])))
    macro_ap = sum(p[0] for p in per) / len(per)
    return avg_precision(y, s), macro_ap, auroc(y, s), sum(y), len(y)


def load_pred(path, length):
    pred = {u: [None] * L for u, L in length.items()}
    with open(path, encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            u, p = r["uniprot"], int(r["position"])
            if u in pred and 1 <= p <= length[u]:
                pred[u][p - 1] = float(r["score"])
    missing = {u: sum(v is None for v in pred[u]) for u in pred if any(v is None for v in pred[u])}
    if missing:
        raise SystemExit(f"{path}: {sum(missing.values())} residues without a score in {len(missing)} proteins, e.g. {list(missing.items())[:3]}")
    return pred


def report(models, label, length, subset, fold):
    ids = sorted(length)
    sub = [u for u in ids if u in subset]
    rest = [u for u in ids if u not in subset]
    folds = {f: [u for u in ids if fold[u] == f] for f in sorted(set(fold.values()))}
    out = []
    first = next(iter(models.values()))
    for name, units in (("all", ids), ("AlloSet subset", sub), ("rest", rest)):
        n_pos = sum(len(label[u]) for u in units); n_res = sum(length[u] for u in units)
        out.append(f"{name}: {len(units)} proteins, {n_res} residues, {n_pos} positives, positive rate {n_pos / n_res:.4f}")
    out.append("")
    out.append("| model | all micro AUPR | all macro AUPR | all AUROC | subset micro AUPR | subset macro AUPR | subset AUROC | rest micro AUPR | " +
               " | ".join(f"fold {f} micro AUPR" for f in folds) + " |")
    out.append("|" + "---|" * (8 + len(folds)))
    for name, pred in models.items():
        cells = []
        for units in (ids, sub):
            a = scores(units, label, pred); cells += [f"{a[0]:.3f}", f"{a[1]:.3f}", f"{a[2]:.3f}"]
        cells.append(f"{scores(rest, label, pred)[0]:.3f}")
        for f, units in folds.items():
            cells.append(f"{scores(units, label, pred)[0]:.3f}")
        out.append(f"| {name} | " + " | ".join(cells) + " |")
    return "\n".join(out)


def selftest():
    y = [1, 0, 1, 0, 0]
    assert abs(avg_precision(y, [5, 1, 4, 2, 3]) - 1.0) < 1e-12 and abs(auroc(y, [5, 1, 4, 2, 3]) - 1.0) < 1e-12
    assert abs(auroc(y, [1, 5, 2, 4, 3]) - 0.0) < 1e-12
    assert abs(auroc(y, [1] * 5) - 0.5) < 1e-12 and abs(avg_precision(y, [1] * 5) - 0.4) < 1e-12  # ties: AP = positive rate
    label = {"a": {1, 3}, "b": {2}}; length = {"a": 5, "b": 4}
    perfect = {"a": [5, 1, 4, 2, 3], "b": [1, 5, 2, 3]}
    assert abs(scores(["a", "b"], label, perfect)[0] - 1.0) < 1e-12
    print("selftest ok")


if __name__ == "__main__":
    if sys.argv[1:] == ["--selftest"]:
        selftest(); sys.exit(0)
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    c1 = list(csv.DictReader(open(os.path.join(DS, "c1_protein_labels.tsv"), encoding="utf-8"), delimiter="\t"))
    length = {r["uniprot"]: int(r["length"]) for r in c1}
    label = {r["uniprot"]: {int(i) for i in (r["pos_pre"] + "," + r["pos_post"]).split(",") if i} for r in c1}
    subset = {r["uniprot"] for r in csv.DictReader(open(os.path.join(DS, "c5_alloset_subset.tsv"), encoding="utf-8"), delimiter="\t")}
    fold = {r["uniprot"]: r["outer_fold"] for r in csv.DictReader(open(os.path.join(DS, "c4_split_k5.tsv"), encoding="utf-8"), delimiter="\t")}
    models = {}
    for a in sys.argv[1:]:
        name, path = a.split("=", 1)
        models[name] = load_pred(path, length)
    print(report(models, label, length, subset, fold))
