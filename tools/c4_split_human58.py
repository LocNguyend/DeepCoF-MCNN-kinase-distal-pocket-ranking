"""C4 for the 58 human proteins (the 68 minus the 10 longest, > 1132 aa, whose Boltz Q run was stopped; decided by the author 2026-11-26) with the Type IV (Kincore Allosteric) label: clusters, five folds and a validation part inside each training part.
Written 2026-11-25 from c4_clusters.py and c4_split_k5.py (both untouched); the author asked for the folds to be made again on the 68 proteins.

  python -I -X utf8 c4_split_human58.py

Clusters: the full-rule hits (identity >= 0.30, coverage >= 0.8 on both sequences) of the server's MMseqs2 all-vs-all of the 117 sequences
(dataset_v2/mmseqs_hits_fullrule_117.tsv, checked by bytes and FNV-1a) are kept only when both proteins are among the 68, and joined by single linkage.
So two proteins are in one cluster only when a chain of hits joins them INSIDE the 68; a link through a non-human protein is not used.
Outer folds: the packing of c4_split_k5.py unchanged (clusters sorted by positives desc, proteins desc, id; each to the fold with the fewest positives, then
fewest proteins; no random numbers).
Validation for outer fold f (changed 2026-11-25 at the author's request, because the rule of c4_split_k5.py left 4 validation proteins in three folds): the
clusters not in f are packed into 5 bins that balance PROTEINS first (clusters sorted by proteins desc, positives desc, id; each to the bin with the fewest
proteins, then the fewest positives); the validation part is the bin with the smallest sum of the relative deviations of its proteins and of its positives
from 20% of the pool (ties: lower bin index); the rest of the pool is train.
Writes dataset_v2/c4_clusters_human58.tsv, c4_split_k5_human58.tsv, c4_split_k5_human58_summary.txt (the 68 files are untouched); runs dataset_audit.py split on each fold.
shortcut: single linkage and greedy packing, not an optimum; a cluster that holds many positives stays whole and then forms a fold alone."""
import csv, os, subprocess, sys
from collections import defaultdict

K = 5
HERE = os.path.dirname(os.path.abspath(__file__))
DS = os.path.join(HERE, "..", "dataset_v2")
AUDIT = os.path.join(os.path.expanduser("~"), ".claude", "skills", "my-dataset-selection", "scripts", "dataset_audit.py")


def fnv(b):
    h = 0x811C9DC5
    for x in b:
        h = ((h ^ x) * 0x01000193) & 0xFFFFFFFF
    return f"{h:x}"


raw = open(os.path.join(DS, "mmseqs_hits_fullrule_117.tsv"), "rb").read()
assert len(raw) == 4550 and fnv(raw) == "c4a67950", "hits file differs from the server copy"
prot = list(csv.DictReader(open(os.path.join(DS, "c1_protein_labels_typeIV.tsv"), encoding="utf-8"), delimiter="\t"))
DROPPED = {"Q9NSY1", "P42684", "P29597", "P00533", "O14976", "P08069", "P08581", "P53355", "Q9UM73", "Q9Y5S2"}
assert {r["uniprot"] for r in prot if int(r["length"]) > 1132} == DROPPED  # the cut is a length cut: every protein kept is <= 1132 aa
prot = [r for r in prot if r["uniprot"] not in DROPPED]
assert len(prot) == 58
ids = [r["uniprot"] for r in prot]
par = {u: u for u in ids}


def find(x):
    while par[x] != x:
        par[x] = par[par[x]]
        x = par[x]
    return x


kept = 0
for line in raw.decode().splitlines():
    q, t, fid, aln, qc, tc = line.split("\t")
    assert float(fid) >= 0.30 and float(qc) >= 0.8 and float(tc) >= 0.8
    if q in par and t in par:
        kept += 1
        par[find(q)] = find(t)

members = defaultdict(list)
for r in prot:
    members[find(r["uniprot"])].append(r)
groups = sorted(members.values(), key=lambda m: (-len(m), m[0]["uniprot"]))
cl = []
for i, m in enumerate(groups, 1):
    for r in m:
        cl.append(dict(uniprot=r["uniprot"], gene=r["gene"], cluster_id=f"H{i:03d}", cluster_size=len(m), length=int(r["length"]), positives=int(r["n_pos"])))
with open(os.path.join(DS, "c4_clusters_human58.tsv"), "w", encoding="utf-8", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["uniprot", "gene", "cluster_id", "cluster_size", "length", "positives"])
    for r in cl:
        w.writerow([r[k] for k in ("uniprot", "gene", "cluster_id", "cluster_size", "length", "positives")])

clusters = defaultdict(list)
for r in cl:
    clusters[r["cluster_id"]].append(r)
info = {cid: (sum(r["positives"] for r in m), len(m)) for cid, m in clusters.items()}


def pack(cids, bins, by_proteins=False):
    """by_proteins=False: the rule of c4_split_k5.py (balance positives, then proteins), used for the outer folds.
    by_proteins=True: balance proteins, then positives, used for the validation bins."""
    a, b = (1, 0) if by_proteins else (0, 1)
    state = [[0, 0, []] for _ in range(bins)]
    for cid in sorted(cids, key=lambda c: (-info[c][a], -info[c][b], c)):
        j = min(range(bins), key=lambda k: (state[k][a], state[k][b], k))
        state[j][0] += info[cid][0]; state[j][1] += info[cid][1]; state[j][2].append(cid)
    return state


outer = pack(list(clusters), K)
fold_of = {cid: j for j, b in enumerate(outer) for cid in b[2]}
roles = {j: {} for j in range(K)}
for f in range(K):
    pool = [c for c in clusters if fold_of[c] != f]
    pool_pos = sum(info[c][0] for c in pool)
    pool_prot = sum(info[c][1] for c in pool)
    inner = pack(pool, K, by_proteins=True)
    v = min(range(K), key=lambda k: (abs(inner[k][0] - 0.2 * pool_pos) / pool_pos + abs(inner[k][1] - 0.2 * pool_prot) / pool_prot, k))
    for c in clusters:
        roles[f][c] = "test" if fold_of[c] == f else ("validation" if c in inner[v][2] else "train")

with open(os.path.join(DS, "c4_split_k5_human58.tsv"), "w", encoding="utf-8", newline="") as o:
    w = csv.writer(o, delimiter="\t")
    w.writerow(["uniprot", "gene", "cluster_id", "length", "positives", "outer_fold"] + [f"role_f{f}" for f in range(K)])
    for r in cl:
        c = r["cluster_id"]
        w.writerow([r["uniprot"], r["gene"], c, r["length"], r["positives"], fold_of[c]] + [roles[f][c] for f in range(K)])

sizes = [len(m) for m in groups]
tot_pos = sum(r["positives"] for r in cl); tot_res = sum(r["length"] for r in cl)
lines = [f"C4 split K=5 by full-rule cluster, human Type IV label ({len(cl)} proteins, {len(groups)} clusters), deterministic; measurements of the data, not of any model.",
         f"hits kept (both proteins among the {len(cl)}): {kept}; clusters {len(groups)}, singletons {sizes.count(1)}, largest {sizes[:6]}",
         f"all: proteins {len(cl)}, residues {tot_res}, positives {tot_pos}, rate {tot_pos / tot_res:.4f}",
         "fold (the part that is scored): clusters, proteins, residues, positives, rate"]
for f in range(K):
    ms = [r for r in cl if fold_of[r["cluster_id"]] == f]
    res = sum(r["length"] for r in ms); pos = sum(r["positives"] for r in ms)
    lines.append(f" fold {f}: clusters {len(outer[f][2])}, proteins {len(ms)}, residues {res}, positives {pos}, rate {pos / res:.4f}")
lines.append("per outer fold f: test / validation / train (proteins, positives)")
problems = 0
for f in range(K):
    parts = {}
    for role in ("test", "validation", "train"):
        ms = [r for r in cl if roles[f][r["cluster_id"]] == role]
        parts[role] = (len(ms), sum(r["positives"] for r in ms))
    lines.append(f" f{f}: test {parts['test']}, validation {parts['validation']}, train {parts['train']}")
    tmp = os.path.join(DS, f"_tmp_split_h58_{f}.tsv")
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
open(os.path.join(DS, "c4_split_k5_human58_summary.txt"), "w", encoding="utf-8").write("\n".join(lines) + "\n")
print("\n".join(lines))
