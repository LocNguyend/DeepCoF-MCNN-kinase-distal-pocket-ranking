"""C6: AlloSet as a held-out test (independent of training in proteins and in sequence clusters).
test        = the 47 proteins that have a Type3/Allosteric complex in AlloSet (dataset_v2/c5_alloset_subset.tsv)
not used    = proteins that share a full-rule cluster with a test protein but are not in AlloSet (kept out of training AND of the test,
              so that no close relative of a test protein is trained on, and the test stays exactly the AlloSet proteins)
pool        = proteins of clusters that contain no AlloSet protein; split into train / validation by cluster, deterministic:
              the pool clusters are packed into 5 bins by positives (largest first, into the bin with the fewest positives);
              the bin whose positives are closest to 20% of the pool is the validation part, the rest is train.
Labels are the merged labels of all dates. Writes dataset_v2/c6_alloset_holdout.tsv and c6_alloset_holdout_summary.txt.
Run: python -I -X utf8 c6_alloset_holdout.py
shortcut: the kinase-domain relatives of test proteins (identity >= 0.30 over >= 150 positions) are NOT removed from training (the full-rule
cluster rule does not remove them; 109 of 117 proteins have such relatives); the test is independent in proteins and clusters only,
not in the labeller (Kincore) nor in the PDB structures that give the labels."""
import csv, os, subprocess, sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
DS = os.path.join(HERE, "..", "dataset_v2")
AUDIT = os.path.join(os.path.expanduser("~"), ".claude", "skills", "my-dataset-selection", "scripts", "dataset_audit.py")
cl = list(csv.DictReader(open(os.path.join(DS, "c4_clusters_full30.tsv"), encoding="utf-8"), delimiter="\t"))
sub = {r["uniprot"]: r for r in csv.DictReader(open(os.path.join(DS, "c5_alloset_subset.tsv"), encoding="utf-8"), delimiter="\t")}
bycl = defaultdict(list)
for r in cl:
    bycl[r["cluster_id"]].append(r)
hit = {c for c, m in bycl.items() if any(r["uniprot"] in sub for r in m)}
pool = [c for c in bycl if c not in hit]
pos = {c: sum(int(r["positives_all_dates"]) for r in bycl[c]) for c in bycl}
prot = {c: len(bycl[c]) for c in bycl}
bins = [[0, 0, []] for _ in range(5)]
for c in sorted(pool, key=lambda c: (-pos[c], -prot[c], c)):
    j = min(range(5), key=lambda k: (bins[k][0], bins[k][1], k))
    bins[j][0] += pos[c]; bins[j][1] += prot[c]; bins[j][2].append(c)
total_pool_pos = sum(pos[c] for c in pool)
v = min(range(5), key=lambda k: (abs(bins[k][0] - 0.2 * total_pool_pos), k))
val = set(bins[v][2])

def role(r):
    if r["uniprot"] in sub:
        return "test"
    if r["cluster_id"] in hit:
        return "not used"
    return "validation" if r["cluster_id"] in val else "train"

with open(os.path.join(DS, "c6_alloset_holdout.tsv"), "w", encoding="utf-8", newline="") as o:
    w = csv.writer(o, delimiter="\t")
    w.writerow(["uniprot", "gene", "cluster_id", "length", "positives_all_dates", "role", "alloset_entries"])
    for r in cl:
        w.writerow([r["uniprot"], r["gene"], r["cluster_id"], r["length"], r["positives_all_dates"], role(r),
                    sub[r["uniprot"]]["n_entries"] if r["uniprot"] in sub else 0])

lines = ["C6 AlloSet hold-out (117 proteins, 81 full-rule clusters); measurements of the data, not of any model.", ""]
for name in ("train", "validation", "test", "not used"):
    ms = [r for r in cl if role(r) == name]
    res = sum(int(r["length"]) for r in ms); p = sum(int(r["positives_all_dates"]) for r in ms)
    lines.append(f"{name}: clusters {len({r['cluster_id'] for r in ms})}, proteins {len(ms)}, residues {res}, positives {p}, rate {p / res:.4f}, "
                 f"proteins >1022 residues {sum(int(r['length']) > 1022 for r in ms)}")
tmp = os.path.join(DS, "_tmp_holdout.tsv")
with open(tmp, "w", encoding="utf-8", newline="") as t:
    t.write("unit\trole\tcluster\n")
    for r in cl:
        t.write(f"{r['uniprot']}\t{role(r)}\t{r['cluster_id']}\n")
out = subprocess.run([sys.executable, "-I", AUDIT, "split", tmp], capture_output=True, text=True)
os.remove(tmp)
lines.append(f"dataset_audit.py split: {out.stdout.strip()} (exit {out.returncode})")
open(os.path.join(DS, "c6_alloset_holdout_summary.txt"), "w", encoding="utf-8").write("\n".join(lines) + "\n")
print("\n".join(lines))
