"""Score residue-level predictions on the 117 proteins and print the numbers of each model side by side (no differences, no thresholds).
Predictions: one TSV per model, header `uniprot position score`, position 1-based UniProt, one row for EVERY residue of EVERY protein
(out-of-fold predictions: each protein is scored by the model of the fold whose test part holds its cluster).
Labels: positions in pos_pre or pos_post of dataset_v2/c1_protein_labels.tsv (labels merged over all dates).
Clusters: dataset_v2/c4_clusters_full30.tsv. Folds: dataset_v2/c4_split_k5.tsv.
Run   : python -I -X utf8 report_metrics.py NAME=path.tsv [NAME2=path2.tsv ...]
        python -I -X utf8 report_metrics.py --selftest
Output: markdown table per model: macro AUPR by cluster (mean over proteins in a cluster, then over clusters), macro AUPR by protein,
        micro AUPR (all residues pooled), AUROC (pooled), micro AUPR inside each outer fold, micro AUPR without fold 0.
Nothing here is a model result: it only scores the files you give it.
shortcut: pure Python metrics (about 90,000 residues per model is fast enough); average precision is the step form (as scikit-learn).
Micro pools the predictions of 5 different fold models; their score scales may differ, which is why micro is also given per fold."""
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


def flat(units, label, pred):
    y, s = [], []
    for u in units:
        y += [1 if (i + 1) in label[u] else 0 for i in range(len(pred[u]))]
        s += pred[u]
    return y, s


def metrics(units, label, pred, cluster):
    y, s = flat(units, label, pred)
    per = {u: avg_precision([1 if (i + 1) in label[u] else 0 for i in range(len(pred[u]))], pred[u]) for u in units}
    by_cluster = defaultdict(list)
    for u in units:
        by_cluster[cluster[u]].append(per[u])
    macro_cluster = sum(sum(v) / len(v) for v in by_cluster.values()) / len(by_cluster)
    macro_protein = sum(per.values()) / len(per)
    return macro_cluster, macro_protein, avg_precision(y, s), auroc(y, s)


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


def report(models, label, length, cluster, fold):
    ids = sorted(length)
    folds = sorted(set(fold.values()))
    out = []
    n_pos = sum(len(label[u]) for u in ids); n_res = sum(length[u] for u in ids)
    out.append(f"{len(ids)} proteins in {len(set(cluster.values()))} clusters, {n_res} residues, {n_pos} positives, positive rate {n_pos / n_res:.4f}")
    out.append("")
    out.append("| model | macro AUPR by cluster | macro AUPR by protein | micro AUPR | AUROC | " + " | ".join(f"micro AUPR fold {f}" for f in folds) +
               " | micro AUPR without fold 0 |")
    out.append("|" + "---|" * (6 + len(folds)))
    for name, pred in models.items():
        mc, mp, mi, au = metrics(ids, label, pred, cluster)
        cells = [f"{mc:.3f}", f"{mp:.3f}", f"{mi:.3f}", f"{au:.3f}"]
        for f in folds:
            u = [x for x in ids if fold[x] == f]
            cells.append(f"{avg_precision(*flat(u, label, pred)):.3f}")
        u = [x for x in ids if fold[x] != "0"]
        cells.append(f"{avg_precision(*flat(u, label, pred)):.3f}")
        out.append(f"| {name} | " + " | ".join(cells) + " |")
    return "\n".join(out)


def selftest():
    y = [1, 0, 1, 0, 0]
    assert abs(avg_precision(y, [5, 1, 4, 2, 3]) - 1.0) < 1e-12 and abs(auroc(y, [5, 1, 4, 2, 3]) - 1.0) < 1e-12
    assert abs(auroc(y, [1, 5, 2, 4, 3]) - 0.0) < 1e-12
    assert abs(auroc(y, [1] * 5) - 0.5) < 1e-12 and abs(avg_precision(y, [1] * 5) - 0.4) < 1e-12  # ties: AP = positive rate
    label = {"a": {1, 3}, "b": {2}, "c": {1}}
    perfect = {"a": [5, 1, 4, 2, 3], "b": [1, 5, 2, 3], "c": [9, 1, 1]}
    cluster = {"a": "X", "b": "X", "c": "Y"}
    mc, mp, mi, au = metrics(["a", "b", "c"], label, perfect, cluster)
    assert all(abs(v - 1.0) < 1e-12 for v in (mc, mp, mi, au))
    worst = {"a": [1, 5, 2, 4, 3], "b": [5, 1, 2, 3], "c": [1, 9, 8]}
    mc, mp, mi, au = metrics(["a", "b", "c"], label, worst, cluster)
    # hand-computed AP: a = 0.325, b = 0.25, c = 1/3; cluster X = {a, b} counts once
    assert abs(mp - (0.325 + 0.25 + 1 / 3) / 3) < 1e-9 and abs(mc - ((0.325 + 0.25) / 2 + 1 / 3) / 2) < 1e-9 and mc != mp
    print("selftest ok")


if __name__ == "__main__":
    if sys.argv[1:] == ["--selftest"]:
        selftest(); sys.exit(0)
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    c1 = list(csv.DictReader(open(os.path.join(DS, "c1_protein_labels.tsv"), encoding="utf-8"), delimiter="\t"))
    length = {r["uniprot"]: int(r["length"]) for r in c1}
    label = {r["uniprot"]: {int(i) for i in (r["pos_pre"] + "," + r["pos_post"]).split(",") if i} for r in c1}
    cluster = {r["uniprot"]: r["cluster_id"] for r in csv.DictReader(open(os.path.join(DS, "c4_clusters_full30.tsv"), encoding="utf-8"), delimiter="\t")}
    fold = {r["uniprot"]: r["outer_fold"] for r in csv.DictReader(open(os.path.join(DS, "c4_split_k5.tsv"), encoding="utf-8"), delimiter="\t")}
    models = {}
    for a in sys.argv[1:]:
        name, path = a.split("=", 1)
        models[name] = load_pred(path, length)
    print(report(models, label, length, cluster, fold))
