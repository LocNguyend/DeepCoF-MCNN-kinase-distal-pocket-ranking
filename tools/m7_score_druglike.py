"""M7 of manuscript/review_q2/review_report.md: the label of this study counts every ligand that Kincore marks Allosteric, additives and
ions included, so 310 of the 1,295 positive residues touch no drug-like ligand and 14 of the 58 proteins have no drug-like ligand at all.
This scores the six models against the stricter label as well, from the stored out-of-fold scores, with no training.

Both labels are scored on the SAME 44 proteins, the ones that have at least one drug-like positive residue, so the two tables differ in
the label only and not in the set of proteins; the full label on all 58 proteins stays in Table 4 of the manuscript.
  full label on the 44 proteins      : column pos of the label table, 1,207 positive residues
  drug-like label on the 44 proteins : column pos_drug of the same table, 985 positive residues
The five measures, the random level (mean of 200 draws, seed 2026) and the cross-check against scikit-learn are those of
tools/e1_score_typeIV58.py, which this script imports; the macro AUPR over clusters is the mean over the 35 clusters of these proteins.

Run: python -I -X utf8 tools/m7_score_druglike.py [--selftest]   -> experiments/results/m7_druglike_<date>.md
"""
import csv, datetime, hashlib, importlib.util, math, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
DS = os.path.join(HERE, "..", "dataset_v2")
OUT = os.path.join(HERE, "..", "experiments", "results")
PRED = os.path.join(HERE, "..", "experiments", "pred")
spec = importlib.util.spec_from_file_location("e1", os.path.join(HERE, "e1_score_typeIV58.py"))
e1 = importlib.util.module_from_spec(spec); sys.path.insert(0, HERE); spec.loader.exec_module(e1)
rm = e1.rm
SEEDS = (2026, 2027, 2028)
MODELS = [("ESM2+MLP", "ESM2-MLP-p0.3"), ("ESM2+MCNN", "ESM2-MCNN-p0.3"), ("ESM2+Pairformer+MCNN", "ESM2-MCNN+S-p0.3"),
          ("ESM2+Geometry+MCNN", "ESM2-MCNN+G-p0.3"), ("ESM2+Probe+MCNN", "ESM2-MCNN+Q-p0.3"), ("DeepCoF-MCNN", "ESM2-MCNN+SGQ-p0.3")]
SHOW = [0, 1, 2, 9, 3]   # indices in e1.COLUMNS: macro cluster, macro protein, micro, micro without fold 0, AUROC
HEAD = ["Macro AUPR over clusters", "Macro AUPR over proteins", "Micro AUPR", "Micro AUPR without fold 0", "AUROC"]
sd = lambda v: math.sqrt(sum((x - sum(v) / len(v)) ** 2 for x in v) / (len(v) - 1))


def load_both():
    """length, cluster, fold and the two labels, on the proteins that have at least one drug-like positive residue."""
    c1 = {r["uniprot"]: r for r in csv.DictReader(open(os.path.join(DS, "c1_protein_labels_typeIV58.tsv"), encoding="utf-8"), delimiter="\t")}
    sp = {r["uniprot"]: r for r in csv.DictReader(open(os.path.join(DS, "c4_split_k5_human58.tsv"), encoding="utf-8"), delimiter="\t")}
    assert len(c1) == 58 and set(c1) == set(sp)
    ids = lambda u, col: {int(i) for i in c1[u][col].split(",") if i}
    keep = sorted(u for u in c1 if ids(u, "pos_drug"))
    length = {u: int(c1[u]["length"]) for u in keep}
    labels = {"full": {u: ids(u, "pos") for u in keep}, "drug-like": {u: ids(u, "pos_drug") for u in keep}}
    for u in keep:
        assert labels["drug-like"][u] <= labels["full"][u], u          # a drug-like contact is a contact
        assert max(labels["full"][u]) <= length[u] >= max(labels["drug-like"][u])
        assert int(c1[u]["n_pos_drug"]) == len(labels["drug-like"][u]), u
    cluster = {u: sp[u]["cluster_id"] for u in keep}
    fold = {u: sp[u]["outer_fold"] for u in keep}
    return length, labels, cluster, fold


def table(name, label, length, cluster, fold, preds):
    n_res, n_pos = sum(length.values()), sum(map(len, label.values()))
    L = [f"**{name} label on these {len(length)} proteins: {n_pos} positive residues of {n_res}, positive rate {n_pos / n_res:.4f}**", "",
         "| Model | " + " | ".join(HEAD) + " |", "|---|" + "---:|" * len(HEAD)]
    for model, _ in MODELS:
        v = [[e1.cells(preds[model][s], label, cluster, fold)[i] for s in SEEDS] for i in SHOW]
        L.append(f"| {model} | " + " | ".join(f"{sum(x) / len(x):.4f} ± {sd(x):.4f}" for x in v) + " |")
    r = e1.random_level(length, label, cluster, fold)
    L.append(f"| random scores (mean of {e1.DRAWS} draws) | " + " | ".join(f"{r[i]:.4f}" for i in SHOW) + " |")
    return "\n".join(L)


def selftest():
    length, labels, cluster, fold = load_both()
    assert len(length) == 44 and sum(map(len, labels["drug-like"].values())) == 985 and sum(map(len, labels["full"].values())) == 1207
    assert len(set(cluster.values())) == 35 and set(fold.values()) == set("01234")
    for name, lab in labels.items():
        perfect = {u: [1.0 if i + 1 in lab[u] else 0.0 for i in range(n)] for u, n in length.items()}
        assert all(abs(v - 1) < 1e-12 for v in e1.cells(perfect, lab, cluster, fold)), name
    # a model that ranks the drug-like residues first is perfect on the strict label and not on the full one
    lab = labels["drug-like"]
    p = {u: [1.0 if i + 1 in lab[u] else 0.0 for i in range(n)] for u, n in length.items()}
    assert e1.cells(p, labels["full"], cluster, fold)[2] < 1.0
    print("m7_score_druglike selftest ok")


def main():
    length, labels, cluster, fold = load_both()
    preds, notes = {}, []
    for model, arm in MODELS:
        preds[model] = {}
        for s in SEEDS:
            path = os.path.join(PRED, arm + ("" if s == SEEDS[0] else f"-s{s}") + ".tsv")
            preds[model][s] = rm.load_pred(path, length)
            notes.append(f"- {model}, seed {s}: {os.path.basename(path)}, sha256 {hashlib.sha256(open(path, 'rb').read()).hexdigest()[:16]}")
    L = [f"The six models scored against the full label and against the drug-like label, {datetime.date.today().isoformat()}, tools/m7_score_druglike.py",
         "Both tables use the same 44 proteins, the ones with at least one drug-like positive residue, in 35 clusters; mean ± standard deviation (n - 1) over the three training seeds.", "",
         table("Full", labels["full"], length, cluster, fold, preds), "",
         table("Drug-like", labels["drug-like"], length, cluster, fold, preds), "",
         e1.check_with_sklearn(preds["DeepCoF-MCNN"][SEEDS[0]], labels["drug-like"]) + " (checked on the main model, seed 2026, drug-like label)", ""]
    text = "\n".join(L + notes) + "\n"
    os.makedirs(OUT, exist_ok=True)
    open(os.path.join(OUT, f"m7_druglike_{datetime.date.today().isoformat()}.md"), "w", encoding="utf-8").write(text)
    print(text)


if __name__ == "__main__":
    selftest() if sys.argv[1:] == ["--selftest"] else main()
