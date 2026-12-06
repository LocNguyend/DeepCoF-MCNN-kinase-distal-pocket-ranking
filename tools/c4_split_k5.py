"""C4 split: K = 5 folds by full-rule cluster over the 117 proteins, plus a validation part inside each training part.
Deterministic, no random numbers (ties broken by cluster id). Writes dataset_v2/c4_split_k5.tsv and c4_split_k5_summary.txt.
Run: python -I -X utf8 c4_split_k5.py
Rule 1 (outer folds): clusters sorted by (positives desc, proteins desc, id); each goes to the fold with the fewest positives, then fewest proteins.
Rule 2 (validation for outer fold f): the clusters not in f are packed into 5 bins by the same greedy rule; the bin whose
positive count is closest to 20% of the pool is the validation part; the rest of the pool is train.
shortcut: greedy packing, not an optimum; the cluster of 690 positives stays whole (it is one fold alone), so folds are balanced only in the others."""
import csv, os, subprocess, sys
from collections import defaultdict

K = 5
HERE = os.path.dirname(os.path.abspath(__file__))
DS = os.path.join(HERE, "..", "dataset_v2")
AUDIT = os.path.join(os.path.expanduser("~"), ".claude", "skills", "my-dataset-selection", "scripts", "dataset_audit.py")

c1 = {r["uniprot"]: r for r in csv.DictReader(open(os.path.join(DS, "c1_protein_labels.tsv"), encoding="utf-8"), delimiter="\t")}
cl = list(csv.DictReader(open(os.path.join(DS, "c4_clusters_full30.tsv"), encoding="utf-8"), delimiter="\t"))
clusters = defaultdict(list)
for r in cl:
    clusters[r["cluster_id"]].append(r)
info = {cid: (sum(int(r["positives_all_dates"]) for r in m), len(m)) for cid, m in clusters.items()}


def pack(cids, bins):
    state = [[0, 0, []] for _ in range(bins)]  # positives, proteins, clusters
    for cid in sorted(cids, key=lambda c: (-info[c][0], -info[c][1], c)):
        j = min(range(bins), key=lambda k: (state[k][0], state[k][1], k))
        state[j][0] += info[cid][0]; state[j][1] += info[cid][1]; state[j][2].append(cid)
    return state


outer = pack(list(clusters), K)
fold_of = {cid: j for j, b in enumerate(outer) for cid in b[2]}
roles = {j: {} for j in range(K)}  # roles[f][cluster] = train | validation | test
for f in range(K):
    pool = [c for c in clusters if fold_of[c] != f]
    pool_pos = sum(info[c][0] for c in pool)
    inner = pack(pool, K)
    v = min(range(K), key=lambda k: (abs(inner[k][0] - 0.2 * pool_pos), k))
    for c in clusters:
        roles[f][c] = "test" if fold_of[c] == f else ("validation" if c in inner[v][2] else "train")

with open(os.path.join(DS, "c4_split_k5.tsv"), "w", encoding="utf-8", newline="") as o:
    w = csv.writer(o, delimiter="\t")
    w.writerow(["uniprot", "gene", "cluster_id", "length", "positives_all_dates", "outer_fold"] + [f"role_f{f}" for f in range(K)])
    for r in cl:
        c = r["cluster_id"]
        w.writerow([r["uniprot"], r["gene"], c, r["length"], r["positives_all_dates"], fold_of[c]] + [roles[f][c] for f in range(K)])

lines = ["C4 split K=5 by full-rule cluster (117 proteins, 81 clusters), deterministic; measurements of the data, not of any model.", ""]
tot_pos = sum(int(r["positives_all_dates"]) for r in cl); tot_res = sum(int(r["length"]) for r in cl)
lines.append(f"all: proteins {len(cl)}, residues {tot_res}, positives {tot_pos}, rate {tot_pos / tot_res:.4f}")
lines.append("fold (the part that is scored): clusters, proteins, residues, positives, rate, proteins >1022 residues")
for f in range(K):
    ms = [r for r in cl if fold_of[r["cluster_id"]] == f]
    res = sum(int(r["length"]) for r in ms); pos = sum(int(r["positives_all_dates"]) for r in ms)
    lines.append(f" fold {f}: clusters {len(outer[f][2])}, proteins {len(ms)}, residues {res}, positives {pos}, rate {pos / res:.4f}, long {sum(int(r['length']) > 1022 for r in ms)}")
lines.append("per outer fold f: test / validation / train (proteins, positives)")
problems = 0
for f in range(K):
    parts = {}
    for role in ("test", "validation", "train"):
        ms = [r for r in cl if roles[f][r["cluster_id"]] == role]
        parts[role] = (len(ms), sum(int(r["positives_all_dates"]) for r in ms))
    lines.append(f" f{f}: test {parts['test']}, validation {parts['validation']}, train {parts['train']}")
    tmp = os.path.join(DS, f"_tmp_split_f{f}.tsv")
    with open(tmp, "w", encoding="utf-8", newline="") as t:
        t.write("unit\trole\tcluster\n")
        for r in cl:
            t.write(f"{r['uniprot']}\t{roles[f][r['cluster_id']]}\t{r['cluster_id']}\n")
    out = subprocess.run([sys.executable, "-I", AUDIT, "split", tmp], capture_output=True, text=True)
    os.remove(tmp)
    lines.append(f"   dataset_audit.py split: {out.stdout.strip()} (exit {out.returncode})")
    problems += out.returncode
    if sum(p[0] for p in parts.values()) != len(cl):
        problems += 1
lines.append(f"checks: every protein in exactly one role per outer fold; no cluster spans roles; problems = {problems}")
open(os.path.join(DS, "c4_split_k5_summary.txt"), "w", encoding="utf-8").write("\n".join(lines) + "\n")
print("\n".join(lines))
