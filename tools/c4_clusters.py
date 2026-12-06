"""C4: cluster the 117 proteins under the full rule (identity >= 0.30 and coverage >= 0.8 of both chains)
from the full-rule rows copied from the server's MMseqs2 all-vs-all (dataset_v2/mmseqs_hits_fullrule_117.tsv),
write dataset_v2/c4_clusters_full30.tsv, and print cluster sizes and an example K-fold packing.
Run: python -I -X utf8 c4_clusters.py [K]   (K only for the printed example; no fold file is frozen here)
shortcut: single linkage (a chain of relatives joins one cluster), greedy packing is one example, not the final split."""
import csv, hashlib, os, sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
DS = os.path.join(HERE, "..", "dataset_v2")
K = int(sys.argv[1]) if len(sys.argv) > 1 else 5

raw = open(os.path.join(DS, "mmseqs_hits_fullrule_117.tsv"), "rb").read()


def fnv(b):
    h = 0x811C9DC5
    for x in b:
        h = ((h ^ x) * 0x01000193) & 0xFFFFFFFF
    return f"{h:x}"


assert len(raw) == 4550 and fnv(raw) == "c4a67950", "copy differs from the page copy (bytes 4550, FNV c4a67950)"
prot = list(csv.DictReader(open(os.path.join(DS, "c1_protein_labels.tsv"), encoding="utf-8"), delimiter="\t"))
ids = [r["uniprot"] for r in prot]
par = {u: u for u in ids}


def find(x):
    while par[x] != x:
        par[x] = par[par[x]]
        x = par[x]
    return x


for line in raw.decode().splitlines():
    q, t, fid, aln, qc, tc = line.split("\t")
    assert q in par and t in par and float(fid) >= 0.30 and float(qc) >= 0.8 and float(tc) >= 0.8
    par[find(q)] = find(t)

def pos_union(r):
    s = lambda x: {int(i) for i in x.split(",") if i}
    return len(s(r["pos_pre"]) | s(r["pos_post"]))

members = defaultdict(list)
for r in prot:
    members[find(r["uniprot"])].append(r)
clusters = sorted(members.values(), key=lambda m: (-len(m), m[0]["uniprot"]))
with open(os.path.join(DS, "c4_clusters_full30.tsv"), "w", encoding="utf-8", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["uniprot", "gene", "cluster_id", "cluster_size", "length", "positives_all_dates"])
    for i, m in enumerate(clusters, 1):
        for r in m:
            w.writerow([r["uniprot"], r["gene"], f"C{i:03d}", len(m), r["length"], pos_union(r)])

sizes = [len(m) for m in clusters]
print("proteins", len(ids), "clusters", len(clusters), "singletons", sizes.count(1), "largest", sizes[:8])
cpos = [(sum(pos_union(r) for r in m), len(m), m) for m in clusters]
print("positives in the 5 largest-positive clusters", sorted((p for p, _, _ in cpos), reverse=True)[:5], "of", sum(p for p, _, _ in cpos))
folds = [[0, 0, 0] for _ in range(K)]  # positives, proteins, clusters
for p, n, m in sorted(cpos, key=lambda x: (-x[0], -x[1])):
    j = min(range(K), key=lambda k: (folds[k][0], folds[k][1]))
    folds[j][0] += p; folds[j][1] += n; folds[j][2] += 1
print(f"example greedy packing K={K} (positives, proteins, clusters):", [tuple(x) for x in folds])
