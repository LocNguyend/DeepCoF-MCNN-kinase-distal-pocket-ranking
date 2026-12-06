"""Approximate 30%-identity clusters among the proteins of each tier (NOT MMseqs2).

  python -I -X utf8 b5_clusters.py

Reads dataset_v2/b5_tiers_all.json, fetches the UniProt sequences (one public REST call per class), aligns every pair
with a local (Smith-Waterman) alignment, BLOSUM62, LINEAR gap -6, and links two proteins when identity >= 0.30.
Two coverage rules bracket the answer, because the real split used MMseqs2 with parameters not recorded here:
  strict  aligned columns >= 0.8 of BOTH sequences (like the MMseqs2 default -c 0.8, cov-mode 0)
  loose   aligned columns >= 150 (about half a kinase catalytic domain), whatever the full length
Clusters = connected components of the link graph (single linkage). Single linkage merges at least as much as the
greedy clustering of MMseqs2, so each count is a LOWER bound for its rule; the number of proteins is the upper bound.
shortcut: linear gaps and a hand-typed BLOSUM62 (asserted symmetric); upgrade by running MMseqs2 (the server has mmseqs.exe).
"""
import datetime, json, pathlib, sys, time, urllib.parse, urllib.request
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
V2 = HERE.parent / "dataset_v2"
AA = "ARNDCQEGHILKMFPSTWYV"
B62 = """4 -1 -2 -2 0 -1 -1 0 -2 -1 -1 -1 -1 -2 -1 1 0 -3 -2 0
-1 5 0 -2 -3 1 0 -2 0 -3 -2 2 -1 -3 -2 -1 -1 -3 -2 -3
-2 0 6 1 -3 0 0 0 1 -3 -3 0 -2 -3 -2 1 0 -4 -2 -3
-2 -2 1 6 -3 0 2 -1 -1 -3 -4 -1 -3 -3 -1 0 -1 -4 -3 -3
0 -3 -3 -3 9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1
-1 1 0 0 -3 5 2 -2 0 -3 -2 1 0 -3 -1 0 -1 -2 -1 -2
-1 0 0 2 -4 2 5 -2 0 -3 -3 1 -2 -3 -1 0 -1 -3 -2 -2
0 -2 0 -1 -3 -2 -2 6 -2 -4 -4 -2 -3 -3 -2 0 -2 -2 -3 -3
-2 0 1 -1 -3 0 0 -2 8 -3 -3 -1 -2 -1 -2 -1 -2 -2 2 -3
-1 -3 -3 -3 -1 -3 -3 -4 -3 4 2 -3 1 0 -3 -2 -1 -3 -1 3
-1 -2 -3 -4 -1 -2 -3 -4 -3 2 4 -2 2 0 -3 -2 -1 -2 -1 1
-1 2 0 -1 -3 1 1 -2 -1 -3 -2 5 -1 -3 -1 0 -1 -3 -2 -2
-1 -1 -2 -3 -1 0 -2 -3 -2 1 2 -1 5 0 -2 -1 -1 -1 -1 1
-2 -3 -3 -3 -2 -3 -3 -3 -1 0 0 -3 0 6 -4 -2 -2 1 3 -1
-1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4 7 -1 -1 -4 -3 -2
1 -1 1 0 -1 0 0 0 -1 -2 -2 0 -1 -2 -1 4 1 -3 -2 -2
0 -1 0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1 1 5 -2 -2 0
-3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1 1 -4 -3 -2 11 2 -3
-2 -2 -2 -3 -2 -1 -2 -3 2 -1 -1 -2 -1 3 -3 -2 -2 2 7 -1
0 -3 -3 -3 -1 -2 -2 -3 -3 3 1 -2 1 -1 -2 -2 0 -3 -1 4"""
M = np.array([[int(x) for x in ln.split()] for ln in B62.splitlines()], dtype=np.int32)
assert M.shape == (20, 20) and (M == M.T).all(), "BLOSUM62 typo"
LUT = np.full(256, 20, np.uint8)                  # unknown residues -> a 21st row/column of -1
for i, c in enumerate(AA):
    LUT[ord(c)] = i
M21 = np.full((21, 21), -1, np.int32); M21[:20, :20] = M
G = -6


def sw(a, b):
    """(identity, aligned columns incl. gaps) of the best local alignment, linear gap G."""
    ia, ib = LUT[np.frombuffer(a.encode(), np.uint8)], LUT[np.frombuffer(b.encode(), np.uint8)]
    S = M21[ia][:, ib]
    la, lb = len(a), len(b)
    H = np.zeros((la + 1, lb + 1), np.int32)
    idx = np.arange(lb + 1, dtype=np.int32)
    for i in range(1, la + 1):
        T = np.concatenate(([0], np.maximum(0, np.maximum(H[i - 1, :-1] + S[i - 1], H[i - 1, 1:] + G))))
        H[i] = np.maximum(G * idx + np.maximum.accumulate(T - G * idx), 0)
    i, j = np.unravel_index(int(H.argmax()), H.shape)
    cols = match = 0
    while i > 0 and j > 0 and H[i, j] > 0:
        if H[i, j] == H[i - 1, j - 1] + S[i - 1, j - 1]:
            match += a[i - 1] == b[j - 1]; i -= 1; j -= 1
        elif H[i, j] == H[i - 1, j] + G:
            i -= 1
        elif H[i, j] == H[i, j - 1] + G:
            j -= 1
        else:
            break
        cols += 1
    return (match / cols if cols else 0.0), cols


# self-checks: identical sequences align fully; shuffled copy does not reach 30% over 150 columns
_t = "MKKFFDSRREQGSKVLYAHSEDLRGMAVRQTDWLPNCAEHIGY" * 4
assert sw(_t, _t) == (1.0, len(_t))
_r = np.random.default_rng(1); _u = "".join(_r.permutation(list(_t)))
_idn, _cols = sw(_t, _u)
assert not (_idn >= 0.30 and _cols >= 150), (_idn, _cols)


def fetch(accs):
    url = "https://rest.uniprot.org/uniprotkb/accessions?" + urllib.parse.urlencode({"accessions": ",".join(accs), "format": "fasta"})
    txt = urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "literature-scan/1.0"}), timeout=60).read().decode()
    seqs, cur = {}, None
    for ln in txt.splitlines():
        if ln.startswith(">"):
            cur = ln.split("|")[1]; seqs[cur] = ""
        elif cur:
            seqs[cur] += ln.strip()
    return seqs


def components(n, edges):
    par = list(range(n))
    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    for a, b in edges:
        par[f(a)] = f(b)
    return len({f(i) for i in range(n)})


SUF = sys.argv[1] if len(sys.argv) > 1 else "all"   # "all" = human tables, "allnh" = human + non-human
tiers = json.load(open(V2 / f"b5_tiers_{SUF}.json"))
out = [f"approximate 30% clusters inside tiers (not MMseqs2); {datetime.date.today().isoformat()}"]
for k, t in tiers.items():
    accs = sorted({u for tier in t.values() for u, _ in tier})
    seqs = fetch(accs)
    time.sleep(0.5)
    with open(HERE.parent / "sources" / "search_log.tsv", "a", encoding="utf-8") as f:
        f.write(f"{datetime.date.today().isoformat()}\tuniprot\tB5-{k}\tFASTA for {len(accs)} accessions of the tiers\t{len(accs)}\t{len(seqs)}\n")
    assert set(seqs) >= set(accs), sorted(set(accs) - set(seqs))
    pair = {}
    for x in range(len(accs)):
        for y in range(x + 1, len(accs)):
            pair[(accs[x], accs[y])] = sw(seqs[accs[x]], seqs[accs[y]]) + (len(seqs[accs[x]]), len(seqs[accs[y]]))
    def count(members, rule):
        m = sorted(members)
        edges = []
        for x in range(len(m)):
            for y in range(x + 1, len(m)):
                idn, cols, lx, ly = pair[tuple(sorted((m[x], m[y])))]
                ok = idn >= 0.30 and (cols >= 0.8 * lx and cols >= 0.8 * ly if rule == "strict" else cols >= 150)
                if ok:
                    edges.append((x, y))
        return components(len(m), edges)
    out.append(f"\n[{k}] proteins with a chain after the Boltz-2 cutoff, by tier; clusters lower bound under the strict and loose rule")
    for name, members in (("T-pocket proxy", {u for u, _ in t["pocket"]}), ("T-known proxy", {u for u, _ in t["known"]}),
                          ("T-pocket + T-known", {u for u, _ in t["pocket"] + t["known"]}), ("all three tiers", set(accs))):
        out.append(f"  {name:20s} proteins {len(members):3d}   clusters strict {count(members, 'strict'):3d}   clusters loose {count(members, 'loose'):3d}")
txt = "\n".join(out)
(V2 / f"b5_clusters_{SUF}_{datetime.date.today().isoformat()}.txt").write_text(txt + "\n", encoding="utf-8")
print(txt)
