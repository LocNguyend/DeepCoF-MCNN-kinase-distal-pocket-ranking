"""Noise floor of a paired comparison: score the 117 proteins with two INDEPENDENT random rankings, take the difference of the metric,
repeat R times. The spread of that difference is what pure chance gives between two arms with no real signal.
It is not the noise of trained models (their errors are correlated, so their real noise can differ); it is a floor taken from the data.
Run: python -I -X utf8 e_null_spread.py [R]    writes experiments/null_spread.txt"""
import csv, os, random, statistics as st, sys
import importlib.util

HERE = os.path.dirname(os.path.abspath(__file__))
DS = os.path.join(HERE, "..", "dataset_v2")
spec = importlib.util.spec_from_file_location("rep", os.path.join(HERE, "c5_subset_report.py"))
rep = importlib.util.module_from_spec(spec); spec.loader.exec_module(rep)

R = int(sys.argv[1]) if len(sys.argv) > 1 else 100
c1 = list(csv.DictReader(open(os.path.join(DS, "c1_protein_labels.tsv"), encoding="utf-8"), delimiter="\t"))
length = {r["uniprot"]: int(r["length"]) for r in c1}
label = {r["uniprot"]: {int(i) for i in (r["pos_pre"] + "," + r["pos_post"]).split(",") if i} for r in c1}
sub = {r["uniprot"] for r in csv.DictReader(open(os.path.join(DS, "c5_alloset_subset.tsv"), encoding="utf-8"), delimiter="\t")}
fold = {r["uniprot"]: r["outer_fold"] for r in csv.DictReader(open(os.path.join(DS, "c4_split_k5.tsv"), encoding="utf-8"), delimiter="\t")}
ids = sorted(length)
sets = {"all": ids, "AlloSet subset": [u for u in ids if u in sub], "all except fold 0": [u for u in ids if fold[u] != "0"]}
diffs = {(s, m): [] for s in sets for m in ("micro AUPR", "macro AUPR")}
rng = random.Random(2026)
for r in range(R):
    a = {u: [rng.random() for _ in range(length[u])] for u in ids}
    b = {u: [rng.random() for _ in range(length[u])] for u in ids}
    for s, units in sets.items():
        sa, sb = rep.scores(units, label, a), rep.scores(units, label, b)
        diffs[(s, "micro AUPR")].append(sa[0] - sb[0]); diffs[(s, "macro AUPR")].append(sa[1] - sb[1])
lines = [f"Noise floor from {R} pairs of independent random rankings over the 117 proteins (seed 2026); difference arm A minus arm B.",
         "Not the noise of trained models; a floor taken from the data. Values are measurements, not model results.", "",
         "| protein set | metric | mean difference | standard deviation | 2.5% | 97.5% |", "|---|---|---|---|---|---|"]
for (s, m), d in diffs.items():
    d2 = sorted(d)
    lines.append(f"| {s} | {m} | {st.mean(d):+.4f} | {st.stdev(d):.4f} | {d2[int(0.025 * (R - 1))]:+.4f} | {d2[int(0.975 * (R - 1))]:+.4f} |")
out = "\n".join(lines) + "\n"
os.makedirs(os.path.join(HERE, "..", "experiments"), exist_ok=True)
open(os.path.join(HERE, "..", "experiments", "null_spread.txt"), "w", encoding="utf-8").write(out)
print(out)
