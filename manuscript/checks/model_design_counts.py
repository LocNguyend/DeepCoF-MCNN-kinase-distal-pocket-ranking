"""Counts behind the model description of manuscript.md: parameter counts of the six models and the neighbourhood of the positive residues along the sequence.
No network, no write except the counts file.

  python -I -X utf8 model_design_counts.py

Reads dataset_v2/c1_protein_labels_typeIV58.tsv.
Writes manuscript/checks/model_design_counts_<date>.txt (the one file that the parameter counts and the neighbourhood numbers of the Methods are copied from).
The parameter counts are arithmetic on the layer sizes of 16_model_design_mcnn.md (weights and biases of linear layers, convolutions and layer normalisations); only the
counts are also asserted by the trainer tools/e0_train_typeIV.py --selftest (design B, written 2026-11-26). Written to a _B_ file: model_design_counts_2026-11-26.txt (64-wide design) is kept as history.
Group G has d_G numbers per residue, not fixed yet, so the counts with G are given as a function of d_G.
"""
import csv, datetime, pathlib, statistics
from math import comb

HERE = pathlib.Path(__file__).resolve().parent
V2 = HERE.parents[1] / "dataset_v2"
lin = lambda i, o: i * o + o
ln = lambda d: 2 * d
conv = lambda i, o, k: i * o * k + o

D = 1280                                            # design B (2026-11-26): no projection before the block, everything stays at width 1280
esm2 = lin(1280, 64) + ln(64) + lin(64, 64) + lin(64, 1)   # ESM2+MLP: projection + layer norm + head
assert esm2 == 86337
dw = lambda k: D * k + D                            # depthwise convolution, one filter per channel
block = ln(D) + sum(dw(k) for k in (4, 8, 16))      # layer norm + three depthwise convolutions
head = lin(D, 64) + lin(64, 1)
base = block + head
S = lin(384, 32) * 2 + ln(32) * 2 + lin(32, D) * 2 + lin(D + 64, 2)   # V1, V2, their layer norms, lifts U1, U2, gate on concat(LN(x), s~, z~)
Q = lin(4, D)
G = lambda d: lin(d, D)

L = [f"Counts behind the model description, design B (width 1280), {datetime.date.today().isoformat()}; script manuscript/checks/model_design_counts.py; each count is also asserted by tools/e0_train_typeIV.py --selftest"]
L.append(f"1. ESM2+MLP: linear 1280->64 {lin(1280, 64)}, layer norm {ln(64)}, linear 64->64 {lin(64, 64)}, linear 64->1 {lin(64, 1)}; total {esm2}; dropout 0.1 adds no parameter")
L.append(f"2. ESM2+MCNN: layer norm 1280 {ln(D)}, depthwise convolutions windows 4, 8, 16: {dw(4)}, {dw(8)}, {dw(16)} (sum {sum(dw(k) for k in (4, 8, 16))}); head linear 1280->64 + 64->1 {head}; total {base}")
L.append(f"3. Group S branch {S} (two linear 384->32, two layer norms 32, two lifts 32->1280, gate linear {D + 64}->2); group Q branch {Q} (linear 4->1280); group G branch {G(1) - D} x d_G + {D} (linear d_G->1280)")
L.append(f"4. ESM2+Pairformer+MCNN {base + S}; ESM2+Probe+MCNN {base + Q}; ESM2+Geometry+MCNN {base} + {D} d_G + {D}; DeepCoF-MCNN {base + S + Q} + {D} d_G + {D}")
L.append(f"5. For reference, d_G = 6: ESM2+Geometry+MCNN {base + G(6)}, DeepCoF-MCNN {base + S + Q + G(6)}")

rows = list(csv.DictReader(open(V2 / "c1_protein_labels_typeIV58.tsv", encoding="utf-8"), delimiter="\t"))


def neighbourhood(w):
    tot = hit = 0
    exp = 0.0
    for r in rows:
        n_len = int(r["length"])
        P = sorted(int(i) for i in r["pos"].split(",") if i)
        S_ = set(P)
        n = len(P)
        for p in P:
            tot += 1
            hit += any((p + d) in S_ for d in range(-w, w + 1) if d)
            nb = len([q for q in range(max(1, p - w), min(n_len, p + w) + 1) if q != p])
            if n > 1:
                exp += 1 - comb(n_len - 1 - nb, n - 1) / comb(n_len - 1, n - 1) if n_len - 1 - nb >= n - 1 else 1.0
    return hit / tot, exp / tot, tot


for w in (4, 8, 16):
    a, b, t = neighbourhood(w)
    L.append(f"7. positives with at least one other positive within {w} residues on either side: {a:.1%} of {t}; expected if the positives of each protein were placed at random (same number per protein): {b:.1%}")
runs = []
for r in rows:
    P = sorted(int(i) for i in r["pos"].split(",") if i)
    cur = 1
    for a, b in zip(P, P[1:]):
        if b == a + 1:
            cur += 1
        else:
            runs.append(cur); cur = 1
    runs.append(cur)
L.append(f"8. runs of consecutive positive residues: {len(runs)}, median length {statistics.median(runs):g}, longest {max(runs)}, runs of one residue {sum(1 for x in runs if x == 1) / len(runs):.1%}")
spans = []
for r in rows:
    P = sorted(int(i) for i in r["pos"].split(",") if i)
    start = last = P[0]
    for p in P[1:]:
        if p - last > 4:
            spans.append(last - start + 1); start = p
        last = p
    spans.append(last - start + 1)
spans.sort()
L.append(f"9. positives joined when less than 5 residues apart: {len(spans)} groups, median width {statistics.median(spans):g}, 90th percentile {spans[int(0.9 * len(spans))]}, widest {spans[-1]}")
txt = "\n".join(L)
(HERE / f"model_design_counts_B_{datetime.date.today().isoformat()}.txt").write_text(txt + "\n", encoding="utf-8")
print(txt)
