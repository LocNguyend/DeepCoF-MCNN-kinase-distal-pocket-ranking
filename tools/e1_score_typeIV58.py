"""Test scores of residue-level predictions on the 58 proteins, as declared in manuscript.md (claims C093 to C099): macro AUPR over clusters and over proteins,
micro AUPR, AUROC, micro AUPR inside each fold and without fold 0, next to the level of random scores. The metric functions are those of report_metrics.py.
Predictions are out of fold (e0_train_typeIV.py): every protein is scored by the model of the fold whose test part holds it. No threshold, no interval, no test.
Random level (choice of 2026-11-27, not fixed by the manuscript): mean of each measure over 200 draws of uniform random scores, seed 2026.
Run   : python -I -X utf8 e1_score_typeIV58.py ESM2+MLP=../experiments/pred/ESM2-MLP-p0.3.tsv ESM2+MCNN=../experiments/pred/ESM2-MCNN-p0.3.tsv
        python -I -X utf8 e1_score_typeIV58.py --selftest
Writes experiments/results/e1_scores_typeIV58_<date>.md and prints it. If scikit-learn is installed, every average precision and AUROC is checked against it."""
import csv, datetime, hashlib, importlib.util, os, random, sys

HERE = os.path.dirname(os.path.abspath(__file__))
DS = os.path.join(HERE, "..", "dataset_v2")
spec = importlib.util.spec_from_file_location("rm", os.path.join(HERE, "report_metrics.py"))
rm = importlib.util.module_from_spec(spec); spec.loader.exec_module(rm)
DRAWS, SEED, FOLDS = 200, 2026, "01234"
COLUMNS = ["macro AUPR by cluster", "macro AUPR by protein", "micro AUPR", "AUROC"] + [f"micro AUPR fold {f}" for f in FOLDS] + ["micro AUPR without fold 0"]


def load():
    c1 = list(csv.DictReader(open(os.path.join(DS, "c1_protein_labels_typeIV58.tsv"), encoding="utf-8"), delimiter="\t"))
    length = {r["uniprot"]: int(r["length"]) for r in c1}
    label = {r["uniprot"]: {int(i) for i in r["pos"].split(",") if i} for r in c1}
    split = list(csv.DictReader(open(os.path.join(DS, "c4_split_k5_human58.tsv"), encoding="utf-8"), delimiter="\t"))
    assert sorted(r["uniprot"] for r in split) == sorted(length) and len(length) == 58
    for r in split:  # the fold of a protein is the one fold in which it is test
        assert [f for f in FOLDS if r[f"role_f{f}"] == "test"] == [r["outer_fold"]], r["uniprot"]
    assert all(label[u] and min(label[u]) >= 1 and max(label[u]) <= length[u] for u in length)
    cluster = {r["uniprot"]: r["cluster_id"] for r in split}
    fold = {r["uniprot"]: r["outer_fold"] for r in split}
    return length, label, cluster, fold


def cells(pred, label, cluster, fold):
    ids = sorted(label)
    out = list(rm.metrics(ids, label, pred, cluster))
    for f in FOLDS:
        out.append(rm.avg_precision(*rm.flat([u for u in ids if fold[u] == f], label, pred)))
    out.append(rm.avg_precision(*rm.flat([u for u in ids if fold[u] != "0"], label, pred)))
    return out


def random_level(length, label, cluster, fold, draws=DRAWS):
    rng = random.Random(SEED)
    total = [0.0] * len(COLUMNS)
    for _ in range(draws):
        pred = {u: [rng.random() for _ in range(length[u])] for u in sorted(length)}
        total = [t + v for t, v in zip(total, cells(pred, label, cluster, fold))]
    return [t / draws for t in total]


def check_with_sklearn(pred, label):
    try:
        from sklearn.metrics import average_precision_score, roc_auc_score
    except ImportError:
        return "scikit-learn not installed: not cross-checked"
    ids = sorted(label)
    for group in [[u] for u in ids] + [ids]:
        y, s = rm.flat(group, label, pred)
        assert abs(rm.avg_precision(y, s) - average_precision_score(y, s)) < 1e-9, group[:3]
        assert abs(rm.auroc(y, s) - roc_auc_score(y, s)) < 1e-9, group[:3]
    return f"average precision and AUROC of every protein and of the pool equal scikit-learn ({len(ids)} + 1 groups)"


def selftest():
    rm.selftest()
    length, label, cluster, fold = load()
    perfect = {u: [1.0 if i + 1 in label[u] else 0.0 for i in range(n)] for u, n in length.items()}
    assert all(abs(v - 1) < 1e-12 for v in cells(perfect, label, cluster, fold))
    inverse = {u: [1 - v for v in perfect[u]] for u in perfect}
    assert cells(inverse, label, cluster, fold)[3] == 0.0
    flat = {u: [0.5] * n for u, n in length.items()}  # all tied: AP = positive rate, AUROC = 0.5
    got = cells(flat, label, cluster, fold)
    rate = sum(map(len, label.values())) / sum(length.values())
    assert abs(got[2] - rate) < 1e-12 and abs(got[3] - 0.5) < 1e-12
    rnd = random_level(length, label, cluster, fold, draws=5)
    assert abs(rnd[3] - 0.5) < 0.05 and abs(rnd[2] - rate) < 0.01, rnd
    print(check_with_sklearn(perfect, label))
    print("scoring selftest ok")


def main(args):
    length, label, cluster, fold = load()
    n_res, n_pos = sum(length.values()), sum(map(len, label.values()))
    lines = [f"Test scores, {datetime.date.today().isoformat()}, tools/e1_score_typeIV58.py",
             f"{len(length)} proteins in {len(set(cluster.values()))} clusters, {n_res} residues, {n_pos} positives, positive rate {n_pos / n_res:.4f}", "",
             "| model | " + " | ".join(COLUMNS) + " |", "|" + "---|" * (1 + len(COLUMNS))]
    notes = []
    for a in args:
        name, path = a.split("=", 1)
        pred = rm.load_pred(path, length)
        lines.append(f"| {name} | " + " | ".join(f"{v:.4f}" for v in cells(pred, label, cluster, fold)) + " |")
        notes.append(f"- {name}: {os.path.basename(path)}, sha256 {hashlib.sha256(open(path, 'rb').read()).hexdigest()[:16]}; {check_with_sklearn(pred, label)}")
    lines.append(f"| random scores (mean of {DRAWS} draws) | " + " | ".join(f"{v:.4f}" for v in random_level(length, label, cluster, fold)) + " |")
    text = "\n".join(lines + [""] + notes) + "\n"
    out = os.path.join(HERE, "..", "experiments", "results")
    os.makedirs(out, exist_ok=True)
    open(os.path.join(out, f"e1_scores_typeIV58_{datetime.date.today().isoformat()}{os.environ.get('E1_TAG', '')}.md"), "w", encoding="utf-8").write(text)
    print(text)


if __name__ == "__main__":
    if sys.argv[1:] == ["--selftest"]:
        selftest(); sys.exit(0)
    if not sys.argv[1:]:
        sys.exit(__doc__)
    main(sys.argv[1:])
