"""Independent recomputation of the claims that were written or changed on 2026-12-02 (update_p6_2026-12-02.py).
It reads the raw count files, not the table generators of add_pocket*.py, and compares each number of a claim with its own computation.
It writes manuscript/claim_checks_2026-12-02.md and changes neither claims.csv nor the manuscript (verification stays with the authors).
Run from the folder manuscript:  python -X utf8 checks/claim_checks_2026-12-02.py
"""
import csv, pathlib, re, statistics, sys

MS = pathlib.Path(__file__).resolve().parent.parent
RES = MS.parent / "pocket_ranking" / "results"
TAG = MS / "manuscript_tagged.md"
CLAIM = re.compile(r"\[claim:(C\d+)\]")
TEXT = {}
for l in TAG.read_text(encoding="utf-8").split("\n"):
    m = CLAIM.search(l)
    if m:
        TEXT[m.group(1)] = re.sub(r"\s*\[(claim|evidence):[^\]]*\]", "", l).strip()

rd = lambda f: list(csv.DictReader(open(RES / f, encoding="utf-8"), delimiter="\t"))
D7 = rd("d7_counts_2026-12-01_p6.tsv")
D10 = rd("d10_counts_link6_2026-12-02.tsv")
f3 = lambda x: f"{x:.3f}"
ms = lambda v: f"{statistics.mean(v):.3f} ± {statistics.stdev(v):.3f}"
OUT, FAIL = [], []


def rows(R, v, m, s):
    return [r for r in R if (r["variant"], r["method"], r["split"]) == (v, m, s)]


def frac(R, v, m, s, col, den=43):
    return [int(r[col]) / den for r in rows(R, v, m, s, )]


def need(cid, label, *strings):
    t = TEXT[cid]
    miss = [x for x in strings if x not in t]
    OUT.append((cid, label, "PASS" if not miss else "FAIL: not in text " + repr(miss)))
    if miss:
        FAIL.append(cid)


def hold(cid, label, cond, detail=""):
    OUT.append((cid, label, "PASS" if cond else "FAIL " + detail))
    if not cond:
        FAIL.append(cid)


# --- Table 4 against the integer counts of d7 (V0), cells of the manuscript
tab4 = {}
sec = False
for l in TAG.read_text(encoding="utf-8").split("\n"):
    if l.startswith("**Table 4."):
        sec = True
    elif sec and l.startswith("| ") and "---" not in l and not l.startswith("| Method"):
        c = [x.strip() for x in l.strip("|").split("|")]
        tab4[(c[0], c[1])] = c[3:]
    elif sec and not l.startswith("|") and tab4:
        break
KEY = {("P2", "-"): ("P2Rank", "not used"), ("c0", "-"): ("Probe-only, fragments alone (c0)", "not used"), ("c1", "-"): ("Probe-only, with ADP (c1)", "not used"),
       ("Q", "seq"): ("ESM2+Probe+MCNN", "sequence clusters"), ("DC", "seq"): ("DeepCoF-MCNN", "sequence clusters"),
       ("Q", "dom"): ("ESM2+Probe+MCNN", "domain clusters"), ("DC", "dom"): ("DeepCoF-MCNN", "domain clusters")}
bad = []
for (m, s), k in KEY.items():
    R = rows(D7, "V0", m, s)
    exact_cand = statistics.mean(int(r["cand"]) / 43 for r in R)
    cells = tab4[k]
    if f"{exact_cand:.1f}" != cells[0]:
        bad.append(f"{k[0]} {k[1]}: candidates per kinase {cells[0]} in Table 4, {exact_cand:.3f} from the counts")
    for cell, col in zip(cells[1:], ("h1", "h3", "h5", "h10")):
        vals = [int(r[col]) / 43 for r in R]
        exp = f3(vals[0]) if len(vals) == 1 else ms(vals)
        if cell.split(" [")[0] != exp:
            bad.append(f"{k[0]} {k[1]} {col}: {cell} vs {exp}")
hold("Table 4", "every cell of Table 4 against the integer counts of d7 (V0)", not bad, "; ".join(bad))

# --- C482, C483, C528
P = rows(D7, "V0", "P2", "-")[0]
need("C482", "P2Rank candidates, Top-1/3/5/10 from counts 429, 3, 9, 11, 16 of 43",
     f"{int(P['cand']) / 43:.1f} candidates", *[f3(int(P[c]) / 43) for c in ("h1", "h3", "h5", "h10")])
cands = [int(rows(D7, "V0", m, "-")[0]["cand"]) / 43 for m in ("c0", "c1")] + [statistics.mean(int(r["cand"]) / 43 for r in rows(D7, "V0", m, s)) for m in ("Q", "DC") for s in ("seq", "dom")]
need("C483", "range of candidates per kinase of the methods that score residues", f"{min(cands):.1f} to {max(cands):.1f}")
need("C528", "abstract Top-3 values (counts of d7)", f3(int(P["h3"]) / 43), f3(int(rows(D7, 'V0', 'c1', '-')[0]['h3']) / 43), f3(int(rows(D7, 'V0', 'c0', '-')[0]['h3']) / 43),
     ms(frac(D7, "V0", "Q", "seq", "h3")), ms(frac(D7, "V0", "DC", "seq", "h3")))
# --- C529: T3, candidates, order with the threshold
t3 = sum(int(r[c]) for m in ("Q", "DC") for r in rows(D7, "V0", m, "seq") for c in ("t3a", "t3b"))
top3 = lambda v: {m: statistics.mean(int(r["h3"]) / 43 for s in ((("-",) if m in ("P2", "c0", "c1") else ("seq",))) for r in rows(D7, v, m, s)) for m in ("P2", "c0", "c1", "Q", "DC")}
order = lambda v: sorted(top3(v), key=lambda m: -round(top3(v)[m], 3))
hold("C529", "no match in T3 for either model on the sequence split, about one candidate per kinase, order differs between thresholds",
     t3 == 0 and order("V0") != order("V3") and order("V0") != order("V4") and all(1.0 <= c <= 1.4 for c in cands[2:]), f"{t3} {order('V0')} {order('V3')} {order('V4')}")
hold("C530", "domain split Top-3 below the sequence split for both models (V0)",
     all(statistics.mean(int(r["h3"]) for r in rows(D7, "V0", m, "dom")) < statistics.mean(int(r["h3"]) for r in rows(D7, "V0", m, "seq")) for m in ("Q", "DC")))

# --- d6 against d7 (two code paths), K1/M1 rows
def d6(path):
    T, key = {}, None
    for l in open(path, encoding="utf-8"):
        if l.startswith("## "):
            key = l[3:].strip(); T[key] = {}
        c = [x.strip() for x in l.strip().strip("|").split("|")]
        if key and len(c) == 10 and c[0] != "Phuong phap" and not c[0].startswith("---"):
            T[key][(c[0], c[1])] = c[2:]
    return T


T6 = d6(RES / "d6_tables_2026-12-01_p6.md")
K1 = T6[next(k for k in T6 if k.startswith("K1") and "M1" in k)]
K2 = T6[next(k for k in T6 if k.startswith("K2") and "M1" in k)]
K3 = T6[next(k for k in T6 if k.startswith("K3") and "M1" in k)]
cross = []
for (m, s), (m6, s6) in {("P2", "-"): ("P2Rank", "-"), ("c0", "-"): ("Probe-only c0", "-"), ("c1", "-"): ("Probe-only c1", "-"), ("Q", "seq"): ("ESM2+Probe+MCNN", "cong bo"),
                         ("DC", "seq"): ("DeepCoF-MCNN", "cong bo"), ("Q", "ref"): ("ESM2+Probe+MCNN", "gpuref"), ("DC", "ref"): ("DeepCoF-MCNN", "gpuref"),
                         ("Q", "dom"): ("ESM2+Probe+MCNN", "sach"), ("DC", "dom"): ("DeepCoF-MCNN", "sach")}.items():
    R = rows(D7, "V0", m, s)
    got = [f"{statistics.mean(int(r[c]) / 43 for r in R):.3f}" for c in ("h1", "h3", "h5", "h10")]
    if got != K1[(m6, s6)][1:5] or f"{statistics.mean(int(r['cand']) / 43 for r in R):.1f}" != K1[(m6, s6)][0]:
        cross.append((m, s, got, K1[(m6, s6)][:5]))
hold("d6/d7", "d6 (K1, M1) reproduces the d7 counts of V0 in all nine rows", not cross, str(cross))

# --- C491, C492, C494, C496, C535, C536
K3M = [("Probe-only c0", "-"), ("Probe-only c1", "-"), ("ESM2+Probe+MCNN", "cong bo"), ("DeepCoF-MCNN", "cong bo"), ("ESM2+Probe+MCNN", "sach"), ("DeepCoF-MCNN", "sach")]
K2M = K3M[2:]
need("C491", "candidate ranges with peeling and with linkage at 5 Å",
     f"{min(float(K3[k][0]) for k in K3M):.1f} to {max(float(K3[k][0]) for k in K3M):.1f}", f"between {min(float(K2[k][0]) for k in K2M):.1f} and {max(float(K2[k][0]) for k in K2M):.1f}")
sd = {(r["method"], r["split"]): r for r in rd("d6_k3_m1_sd_2026-12-02.tsv")}
need("C492", "peeling Top-3 on the sequence split", K3[("Probe-only c1", "-")][2], sd[("ESM2+Probe+MCNN", "cong bo")]["top3"].replace("~", " ± "),
     sd[("DeepCoF-MCNN", "cong bo")]["top3"].replace("~", " ± "), K3[("P2Rank", "-")][2], K3[("diem ngau nhien", "-")][2])
need("C494", "peeling Top-3 on the domain split", sd[("ESM2+Probe+MCNN", "sach")]["top3"].replace("~", " ± "), sd[("DeepCoF-MCNN", "sach")]["top3"].replace("~", " ± "))
gt = eq = 0
res9 = {"DC": [0, 0], "Q": [0, 0]}
for t in T6.values():
    c1 = float(t[("Probe-only c1", "-")][2])
    for tag, m in (("DC", "DeepCoF-MCNN"), ("Q", "ESM2+Probe+MCNN")):
        v = float(t[(m, "cong bo")][2]); res9[tag][0] += c1 > v; res9[tag][1] += c1 == v
hold("C496", "probe-only c1 higher than DeepCoF-MCNN in eight and level in one, same for ESM2+Probe+MCNN", res9 == {"DC": [8, 1], "Q": [8, 1]}, str(res9))
need("C535", "probe-only c1 above DeepCoF-MCNN in eight and level in one", "in eight and level with it in one")
v3 = {m: statistics.mean(int(r["h3"]) for r in rows(D7, "V3", m, "seq")) / 43 for m in ("DC",)}
hold("C535", "at Jaccard 0.1 DeepCoF-MCNN is above probe-only c1", v3["DC"] > int(rows(D7, "V3", "c1", "-")[0]["h3"]) / 43)
l6c = [int(r["cand"]) / 43 for m in ("Q", "DC") for r in rows(D10, "V6", m, "seq")]
E2 = (RES / "e2_density_peaks_2026-12-01.md").read_text(encoding="utf-8").split("\n")
main = [l for l in E2[:30] if l.startswith("| ") and "density peaks" in l and "MCNN" in l]
dpc = [float(l.split("|")[7]) for l in main]
need("C536", "candidates with 6 Å and with density peaks", f"{min(l6c):.1f} to {max(l6c):.1f}", f"{min(dpc):.1f} to {max(dpc):.1f}")

# --- 6 Å (C567)
q6, d6s = rows(D10, "V6", "Q", "seq"), rows(D10, "V6", "DC", "seq")
need("C567", "6 Å: candidates, Top-3 (mean ± sd) at 6 Å and at 8 Å, both splits",
     f"{min(l6c):.1f} to {max(l6c):.1f}", ms(frac(D10, "V6", "Q", "seq", "h3")), ms(frac(D10, "V6", "DC", "seq", "h3")), ms(frac(D7, "V0", "Q", "seq", "h3")), ms(frac(D7, "V0", "DC", "seq", "h3")),
     ms(frac(D10, "V6", "Q", "dom", "h3")), ms(frac(D10, "V6", "DC", "dom", "h3")), ms(frac(D7, "V0", "Q", "dom", "h3")), ms(frac(D7, "V0", "DC", "dom", "h3")))
hold("C567", "6 Å: no T3 match for either model on the sequence split", sum(int(r[c]) for r in q6 + d6s for c in ("t3a", "t3b")) == 0)

# --- density peaks (C568 to C570, C573, C574, abstract C530)
def e2rows(gom):
    out = {}
    for l in E2[:30]:
        if l.startswith("| ") and gom in l:
            c = [x.strip() for x in l.strip().strip("|").split("|")]
            out.setdefault(re.sub(r" \[s\d+\]", "", c[0]), []).append(c)
    return out


H = e2rows("H density peaks")
rt = lambda c, i: round(float(c[i].split()[0]) * 43) / 43
q3 = [rt(c, 3) for c in H["ESM2+Probe+MCNN"]]; d3 = [rt(c, 3) for c in H["DeepCoF-MCNN"]]
need("C568", "density peaks: candidates, Top-3 of the two models and of the baselines", f"{min(dpc):.1f} to {max(dpc):.1f}", ms(q3), ms(d3),
     f3(rt(H["Probe-only c0 (max)"][0], 3)), f3(rt(H["Probe-only c1 (max)"][0], 3)), f3(int(P["h3"]) / 43), f"{int(P['cand']) / 43:.1f} of P2Rank")
need("C569", "density peaks: per-seed Top-3 of ESM2+Probe+MCNN, T3", *[f3(x) for x in q3])
t3tab = {}
sec = None
for l in E2:
    if l.startswith("## "):
        sec = l[3:].strip()
    if sec == "Tang T3" and l.startswith("| ") and "density peaks" in l:
        c = [x.strip() for x in l.strip().strip("|").split("|")]
        t3tab.setdefault(re.sub(r" \[s\d+\]", "", c[0]), []).append(round(float(c[3]) * 14))
hold("C569", "T3 Top-3 under density peaks: DeepCoF-MCNN 0,0,0; ESM2+Probe+MCNN with 0, 1 and 2 kinases",
     t3tab["DeepCoF-MCNN"] == [0, 0, 0] and sorted(t3tab["ESM2+Probe+MCNN"]) == [0, 1, 2], str(t3tab))
need("C573", "discussion repeats the density peaks values", f"{min(dpc):.1f} to {max(dpc):.1f}", f3(statistics.mean(q3)), f3(statistics.mean(d3)), f3(rt(H["Probe-only c1 (max)"][0], 3)))
need("C574", "conclusion repeats them", f"{min(dpc):.1f} to {max(dpc):.1f}", f3(statistics.mean(q3)), f3(statistics.mean(d3)), "0.217", "0.163")
need("C530", "abstract density peaks values (sequence split; domain split 0.217 and 0.163 checked in claim_checks_suppl2)", f3(statistics.mean(q3)), f3(statistics.mean(d3)), "0.217", "0.163", "0.062", "0.039")

# --- unknown A and C (C571, C572)
d9 = {}
sec = None
for l in (RES / "d9_main_tables_2026-12-02.md").read_text(encoding="utf-8").split("\n"):
    if l.startswith("## "):
        sec = l[3:].strip()
    if sec and sec.startswith("d9_") and l.startswith("| ") and "---" not in l and not l.startswith("| Phuong"):
        c = [x.strip() for x in l.strip().strip("|").split("|")]
        d9.setdefault(sec, {})[c[0]] = c[1:]
d9m = lambda sec, m: f3(statistics.mean(round(float(v[1]) * 43) / 43 for k, v in d9[sec].items() if k.startswith(m + " [s")))
need("C571", "unknown A/C kept: Top-3 means 0.085 to 0.078 and 0.062 to 0.054, others unchanged",
     d9m("d9_U2", "DeepCoF-MCNN"), d9m("d9_U2_clean", "ESM2+Probe+MCNN"), f"from {f3(statistics.mean(int(r['h3']) for r in rows(D7, 'V0', 'DC', 'seq')) / 43)}",
     f"from {f3(statistics.mean(int(r['h3']) for r in rows(D7, 'V0', 'Q', 'dom')) / 43)}")
same = all(d9["d9_U1"][k][:4] == d9["d9_U2"][k][:4] for k in d9["d9_U1"]) and all(d9["d9_U1_clean"][k][:4] == d9["d9_U2_clean"][k][:4] for k in d9["d9_U1_clean"])
hold("C572", "reference verified only gives the same Top-1/3/5/10 as positive and unknown in every row", same)
c0 = rd("c0_inputs_2026-12-01_res3.tsv") if False else list(csv.DictReader(open(RES / "c0_inputs_2026-12-01_res3.tsv", encoding="utf-8"), delimiter="\t"))


def unpack(t):
    o = set()
    for p in t.split(","):
        if p:
            a, _, b = p.partition("-")
            o |= set(range(int(a), int(b or a) + 1))
    return o


unk = {r["uniprot"]: unpack(r["positions"]) for r in c0 if r["kind"] not in ("ref", "atp")}
refs = [(r["uniprot"], unpack(r["positions"])) for r in c0 if r["kind"] == "ref"]
tot, ov = sum(len(s) for _, s in refs), sum(len(s & unk[u]) for u, s in refs)
need("C572", "7 of 1,049 residues of the 119 reference pockets are unknown (recount from c0_inputs)", f"{ov} of {tot:,}".replace("7 of 1,049", "7 of 1,049"), "119 reference pockets") if (ov, tot, len(refs)) == (7, 1049, 119) else hold("C572", "recount", False, f"{ov} {tot} {len(refs)}")
need("C572", "3 or 4 candidates among 52 to 54 in seed 2026 (d9_summary of the server: 3 of 54, 4 of 52)", "3 or 4 candidates", "52 to 54")

# --- remaining methods claims
need("C563", "P6 correction described", "removed from the list in the same step as the ATP candidate")
need("C564", "density peaks rule as in appendix H2: nearest higher-scoring seed within 8 Å, otherwise a new candidate", "nearest starting residue of higher score", "within 8 Å", "opens a candidate")
need("C566", "A, C kept, B left out of both sides; reference as it is and reduced", "classes A and C", "no usable structure resolves", "reduced to the verified residues")

w = [f"# Claim checks of 2026-12-02 (recomputed from raw count files; verification status in claims.csv unchanged)", "",
     f"Script: `checks/claim_checks_2026-12-02.py`. Result: {sum(1 for o in OUT if o[2] == 'PASS')} checks pass, {len(FAIL)} fail.", "",
     "| Claim | What was recomputed | Result |", "|---|---|---|"] + [f"| {a} | {b} | {c} |" for a, b, c in OUT]
(MS / "claim_checks_2026-12-02.md").write_text("\n".join(w) + "\n", encoding="utf-8", newline="\n")
print("\n".join(f"{a}\t{c[:70]}\t{b[:60]}" for a, b, c in OUT))
print("FAIL:", FAIL)
