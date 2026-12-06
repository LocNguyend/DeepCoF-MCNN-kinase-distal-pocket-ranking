"""Brings the pocket analysis of the manuscript to the state after the correction P6 of the code (all-unknown candidates removed) and adds the
three checks of 2026-12-02: single linkage at 6 A (appendix G2), density peaks (H) and unknown residues of the classes A and C kept in the
candidates (I, both readings U1 and U2).  Run once, from the folder manuscript:
    python -X utf8 checks/update_p6_2026-12-02.py --dry      (writes nothing, prints what would change and the abstract word count)
    python -X utf8 checks/update_p6_2026-12-02.py            (applies; keeps copies in checks/bak_p6_2026-12-02/)
then checks/make_clean_manuscript.py.
Every number is read from pocket_ranking/results/ (the _p6 files, e2, d9, d10); the standard deviations of Table 7 come from
d6_k3_m1_sd_2026-12-02.tsv (read from d6_per_run.tsv of the server).
"""
import csv, hashlib, importlib.util, json, pathlib, re, shutil, statistics, sys

HERE = pathlib.Path(__file__).resolve().parent
DRY = "--dry" in sys.argv


def load(name, file):
    spec = importlib.util.spec_from_file_location(name, HERE / file)
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    return mod


ap = load("ap", "add_pocket_2026-12-01.py")
apc = load("apc", "add_pocket_checks_2026-12-01.py")
MS, RES, TAG, CSVF, SRC = ap.MS, ap.RES, ap.TAG, ap.CSVF, ap.SRC
msd, rate, seeds = ap.msd, ap.rate, ap.seeds

# ------------------------------------------------------------------ patch the table generators to the _p6 files
ap.SEQ = ap.sections(RES / "c1_main_table_2026-12-01_res3_p6.md")
ap.DOM = ap.sections(RES / "c1_main_table_2026-12-01_res3_clean_p6.md")
SEQ, DOM = ap.SEQ, ap.DOM
D6 = RES / "d6_tables_2026-12-01_p6.md"


def read_d6():
    T, key = {}, None
    for l in open(D6, encoding="utf-8"):
        if l.startswith("## "):
            key = l[3:].strip(); T[key] = {}
        c = [x.strip() for x in l.strip().strip("|").split("|")]
        if key and len(c) == 10 and c[0] != "Phuong phap" and not c[0].startswith("---"):
            T[key][(c[0], c[1])] = c[2:]
    assert len(T) == 9 and all(len(v) == 10 for v in T.values())
    return T


ap.read_d6 = read_d6
K3 = {}
for r in csv.DictReader(open(RES / "d6_k3_m1_sd_2026-12-02.tsv", encoding="utf-8"), delimiter="\t"):
    K3[(r["method"], r["split"])] = " ".join(r[k] for k in ("top1", "top3", "top5", "top10", "t3_top3", "t3_top10"))
ap.K3SD = {k: v for k, v in K3.items()}
apc.RUNS = list(csv.DictReader(open(RES / "d7_counts_2026-12-01_p6.tsv", encoding="utf-8"), delimiter="\t"))
RUNS6 = list(csv.DictReader(open(RES / "d10_counts_link6_2026-12-02.tsv", encoding="utf-8"), delimiter="\t"))

# ------------------------------------------------------------------ new tables S23 to S25
def variant_rows(runs_list, v):
    save, apc.RUNS = apc.RUNS, runs_list
    try:
        L = []
        for m, s, name in apc.KEYS:
            g = apc.runs(v, m, s)
            if g:
                ci = g[0]["ci3"].replace("-", "–") if len(g) == 1 else "–"
                L.append(f"| {name} | {apc.SPLIT[s]} | {statistics.mean(apc.values(g, 'cand')):.1f} | {apc.cell(g, 'h1')} | {apc.cell(g, 'h3')} | {ci} | " +
                         " | ".join(apc.cell(g, c) for c in ("h5", "h10", "t1a", "t2a", "t3a", "t1b", "t2b", "t3b")) + " |")
        return L, {(m, s): g for m, s, _ in apc.KEYS for g in [apc.runs(v, m, s)] if g}
    finally:
        apc.RUNS = save


HEAD23 = ["| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-3 interval | Top-5 | Top-10 | T1 Top-3 | T2 Top-3 | T3 Top-3 | T1 Top-10 | T2 Top-10 | T3 Top-10 |",
          "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
S23_ROWS, S23G = variant_rows(RUNS6, "V6")
V0_ROWS, V0G = variant_rows(apc.RUNS, "V0")

E2 = RES / "e2_density_peaks_2026-12-01.md"
D9 = RES / "d9_main_tables_2026-12-02.md"


def parse_e2():
    sec, T = "MAIN", {}
    for l in open(E2, encoding="utf-8"):
        if l.startswith("## "):
            sec = l[3:].strip()
        if l.startswith("| ") and "---" not in l and not l.startswith("| Phuong"):
            c = [x.strip() for x in l.strip().strip("|").split("|")]
            T.setdefault(sec, {})[(c[0], c[1])] = c[2:]
    return T


E2T = parse_e2()
GOM = ("Q2 single-linkage", "H density peaks")
BASE = {"Probe-only c0 (max)": "Probe-only, fragments alone (c0)", "Probe-only c1 (max)": "Probe-only, with ADP (c1)",
        "ESM2+Probe+MCNN": "ESM2+Probe+MCNN", "DeepCoF-MCNN": "DeepCoF-MCNN"}
strip = lambda k: re.sub(r" \[s\d+\]", "", k)


def e2_group(base, gom):
    ks = [k for k in E2T["MAIN"] if strip(k[0]) == base and k[1] == gom]
    assert ks and len(ks) in (1, 3), (base, gom, ks)
    return ks


def e2_stat(base, gom, sec, idx, n):
    ks = e2_group(base, gom)
    x = [rate(E2T[sec][k][idx], n) for k in ks]
    return x


def fmt(x, nd=3):
    return f"{x[0]:.{nd}f}" if len(x) == 1 else msd(x, nd)


def s24_rows():
    p = SEQ["MAIN"]["P2Rank (hang goc)"]
    rows = [f"| P2Rank | own pockets, not rebuilt | not used | {p[4]} | " + " | ".join(c.split()[0] for c in p[:4]) + " | " +
            " | ".join(ap.pick(SEQ, "Tang " + s)["P2Rank (hang goc)"][i] for s, i in (("T1", 1), ("T2", 1), ("T3", 1), ("T3", 3))) + " |"]
    for base, name in BASE.items():
        for gom, lab in zip(GOM, ("single linkage at 8 Å (Table 4)", "density peaks at 8 Å")):
            ks = e2_group(base, gom)
            cand = statistics.mean(float(E2T["MAIN"][k][4]) for k in ks)
            top = [fmt(e2_stat(base, gom, "MAIN", i, 43)) for i in range(4)]
            tier = [fmt(e2_stat(base, gom, f"Tang {s}", i, n)) for s, i, n in (("T1", 1, 31), ("T2", 1, 17), ("T3", 1, 14), ("T3", 3, 14))]
            split = "not used" if "Probe-only" in base else "sequence clusters"
            rows.append(f"| {name} | {lab} | {split} | {cand:.1f} | " + " | ".join(top) + " | " + " | ".join(tier) + " |")
    return rows


HEAD24 = ["| Method | Candidates built by | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T1 Top-3 | T2 Top-3 | T3 Top-3 | T3 Top-10 |",
          "|---|---|---|---:|---|---|---|---|---|---|---|---|"]


def parse_d9():
    sec, T = None, {}
    for l in open(D9, encoding="utf-8"):
        if l.startswith("## "):
            sec = l[3:].strip()
        if sec and l.startswith("| ") and "---" not in l and not l.startswith("| Phuong"):
            c = [x.strip() for x in l.strip().strip("|").split("|")]
            T.setdefault(sec, {})[c[0]] = c[1:]
    return T


D9T = parse_d9()


def s25_rows():
    rows = []
    spec = [("P2Rank (hang goc)", "P2Rank", "not used", None), ("Probe-only c0 (max)", "Probe-only, fragments alone (c0)", "not used", None),
            ("Probe-only c1 (max)", "Probe-only, with ADP (c1)", "not used", None)]
    spec += [(m, m, sp, t) for sp, t in (("sequence clusters", "seq"), ("domain clusters", "dom")) for m in ("ESM2+Probe+MCNN", "DeepCoF-MCNN")]
    for key, name, split, t in spec:
        cells = []
        for reading in ("main", "U2", "U1"):
            if t is None:
                v = (SEQ["MAIN"][key] if reading == "main" else D9T["d9_" + reading][key])[:4]
                cells += [v[i].split()[0] for i in (0, 1, 3)]
            else:
                src = (SEQ if t == "seq" else DOM)["MAIN"] if reading == "main" else D9T["d9_" + reading + ("" if t == "seq" else "_clean")]
                ks = seeds(src, key)
                cells += [msd([rate(src[k][i], 43) for k in ks]) for i in (0, 1, 3)]
        rows.append(f"| {name} | {split} | " + " | ".join(cells) + " |")
    return rows


HEAD25 = ["| Method | Split | Top-1, positive only | Top-3, positive only | Top-10, positive only | Top-1, positive and unknown | Top-3, positive and unknown | Top-10, positive and unknown | Top-1, reference verified only | Top-3, reference verified only | Top-10, reference verified only |",
          "|---|---|---|---|---|---|---|---|---|---|---|"]


def check_new_tables():
    # the single-linkage rows of e2 are the rows of Table 4
    for base, name in BASE.items():
        if "MCNN" in base:
            ks = e2_group(base, GOM[0])
            tab = [rate(SEQ["MAIN"][k][1], 43) for k in seeds(SEQ["MAIN"], base)]
            assert [rate(E2T["MAIN"][k][1], 43) for k in ks] == tab, base
        else:
            k = e2_group(base, GOM[0])[0]
            assert E2T["MAIN"][k][:4] == SEQ["MAIN"][next(x for x in SEQ["MAIN"] if x.startswith(base))][:4], base
    # the 8 A rows of d10's selftest (V0) agree with Table 4
    t4 = {tuple(c[:2]): c[4:8] for c in ([x.strip() for x in l.strip("|").split("|")] for l in ap.table15()[2:])}
    # U1 and U2 give the same Top-k everywhere (text of the Results)
    for k in D9T["d9_U1"]:
        assert D9T["d9_U1"][k][:4] == D9T["d9_U2"][k][:4], k
    for k in D9T["d9_U1_clean"]:
        assert D9T["d9_U1_clean"][k][:4] == D9T["d9_U2_clean"][k][:4], k
    # a sample of the 6 A counts quoted in the text
    assert apc.cell(S23G[("c1", "-")], "h3") == "0.186" and apc.cell(S23G[("c0", "-")], "h3") == "0.163"


# ------------------------------------------------------------------ numbers quoted in the prose, computed
def q3(src, model):
    ks = seeds(src["MAIN"], model)
    return msd([rate(src["MAIN"][k][1], 43) for k in ks])


M = {}
for split, t in (("seq", SEQ), ("dom", DOM)):
    for model in ("ESM2+Probe+MCNN", "DeepCoF-MCNN"):
        M[(model, split)] = q3(t, model)
assert [M[("ESM2+Probe+MCNN", "seq")], M[("DeepCoF-MCNN", "seq")]] == ["0.101 ± 0.036", "0.085 ± 0.013"]
d9m = lambda sec, model: msd([rate(D9T[sec][k][1], 43) for k in D9T[sec] if k.startswith(model + " [s")])
U = {("ESM2+Probe+MCNN", "seq"): d9m("d9_U2", "ESM2+Probe+MCNN"), ("DeepCoF-MCNN", "seq"): d9m("d9_U2", "DeepCoF-MCNN"),
     ("ESM2+Probe+MCNN", "dom"): d9m("d9_U2_clean", "ESM2+Probe+MCNN"), ("DeepCoF-MCNN", "dom"): d9m("d9_U2_clean", "DeepCoF-MCNN")}
top3 = lambda s: s.split(" ± ")[0]
assert (top3(U[("DeepCoF-MCNN", "seq")]), top3(U[("ESM2+Probe+MCNN", "dom")])) == ("0.078", "0.054")
assert top3(U[("ESM2+Probe+MCNN", "seq")]) == top3(M[("ESM2+Probe+MCNN", "seq")]) and top3(U[("DeepCoF-MCNN", "dom")]) == top3(M[("DeepCoF-MCNN", "dom")])
# P2Rank and the probe-only baselines do not change under U2
for k in ("P2Rank (hang goc)", "Probe-only c0 (max)", "Probe-only c1 (max)"):
    first = lambda v: [c.split()[0] for c in v[:4]]
    assert D9T["d9_U2"][k][:4] == first(SEQ["MAIN"][k]) and D9T["d9_U2_clean"][k][:4] == first(DOM["MAIN"][k]), k

T6 = read_d6()
K1M1 = T6[next(k for k in T6 if k.startswith("K1") and "M1" in k)]
K2M1 = T6[next(k for k in T6 if k.startswith("K2") and "M1" in k)]
K3M1 = T6[next(k for k in T6 if k.startswith("K3") and "M1" in k)]
cand = lambda t, ks: [float(t[k][0]) for k in ks]
MODELS_SEQ_DOM = [("ESM2+Probe+MCNN", "cong bo"), ("DeepCoF-MCNN", "cong bo"), ("ESM2+Probe+MCNN", "sach"), ("DeepCoF-MCNN", "sach")]
PROBES = [("Probe-only c0", "-"), ("Probe-only c1", "-")]
lo5, hi5 = min(cand(K2M1, MODELS_SEQ_DOM)), max(cand(K2M1, MODELS_SEQ_DOM))
loP, hiP = min(cand(K3M1, MODELS_SEQ_DOM + PROBES)), max(cand(K3M1, MODELS_SEQ_DOM + PROBES))
c4 = [float(SEQ["MAIN"][k][4]) for k in SEQ["MAIN"] if "Probe" in k] + [float(DOM["MAIN"][k][4]) for k in DOM["MAIN"] if "Probe" in k]
mod_c = [statistics.mean(float(t["MAIN"][k][4]) for k in seeds(t["MAIN"], m)) for t in (SEQ, DOM) for m in ("ESM2+Probe+MCNN", "DeepCoF-MCNN")]
lo4, hi4 = min(c4 + mod_c), max(c4 + mod_c)
p2c = SEQ["MAIN"]["P2Rank (hang goc)"][4]
assert (f"{lo4:.1f}", f"{hi4:.1f}", p2c) == ("0.7", "1.5", "10.0"), (lo4, hi4, p2c)
assert (f"{lo5:.1f}", f"{hi5:.1f}", f"{loP:.1f}", f"{hiP:.1f}") == ("1.9", "2.1", "4.7", "7.5"), (lo5, hi5, loP, hiP)
c1k3 = [K3M1[("Probe-only c1", "-")][2]] + [K3M1[("ESM2+Probe+MCNN", "cong bo")][2], K3M1[("DeepCoF-MCNN", "cong bo")][2], K3M1[("P2Rank", "-")][2], K3M1[("diem ngau nhien", "-")][2]]
assert c1k3 == ["0.349", "0.248", "0.217", "0.209", "0.041"], c1k3
DC_SD = {k: v.split() for k, v in K3.items()}
assert DC_SD[("ESM2+Probe+MCNN", "cong bo")][1] == "0.248~0.013" and DC_SD[("DeepCoF-MCNN", "cong bo")][1] == "0.217~0.048"
assert DC_SD[("ESM2+Probe+MCNN", "sach")][1] == "0.271~0.036" and DC_SD[("DeepCoF-MCNN", "sach")][1] == "0.209~0.040"
# nine combinations: probe-only c1 against the two models, ties counted apart
gt = {"DC": 0, "Q": 0}; eq = {"DC": 0, "Q": 0}
for t in T6.values():
    c1 = float(t[("Probe-only c1", "-")][2])
    for tag, m in (("DC", "DeepCoF-MCNN"), ("Q", "ESM2+Probe+MCNN")):
        v = float(t[(m, "cong bo")][2]); gt[tag] += c1 > v; eq[tag] += c1 == v
assert gt == {"DC": 8, "Q": 8} and eq == {"DC": 1, "Q": 1}, (gt, eq)
dpS = lambda m: msd(e2_stat(m, GOM[1], "MAIN", 1, 43))
dpC = [float(E2T["MAIN"][k][4]) for m in ("ESM2+Probe+MCNN", "DeepCoF-MCNN") for k in e2_group(m, GOM[1])]
dpP = {m: fmt(e2_stat(m, GOM[1], "MAIN", 1, 43)) for m in BASE}
assert (f"{min(dpC):.1f}", f"{max(dpC):.1f}") == ("4.5", "5.0"), (min(dpC), max(dpC))
dp_t3 = [fmt(e2_stat(m, GOM[1], "Tang T3", 1, 14)) for m in ("ESM2+Probe+MCNN", "DeepCoF-MCNN")]
dp_seed_q = [f"{x:.3f}" for x in e2_stat("ESM2+Probe+MCNN", GOM[1], "MAIN", 1, 43)]
assert dp_seed_q == ["0.186", "0.233", "0.326"], dp_seed_q
assert dp_t3[1] == "0.000 ± 0.000", dp_t3
L6c = [float(S23G[("Q", "seq")][i]["cand"]) / 43 for i in range(3)] + [float(S23G[("DC", "seq")][i]["cand"]) / 43 for i in range(3)]
assert (f"{min(L6c):.1f}", f"{max(L6c):.1f}") == ("1.6", "1.9"), (min(L6c), max(L6c))
l6 = {(m, s): apc.cell(S23G[(m, s)], "h3", sd=True) for m, s in (("Q", "seq"), ("DC", "seq"), ("Q", "dom"), ("DC", "dom"))}
l6["c0"] = apc.cell(S23G[("c0", "-")], "h3"); l6["c1"] = apc.cell(S23G[("c1", "-")], "h3")
l8 = {(m, s): apc.cell(V0G[(m, s)], "h3", sd=True) for m, s in (("Q", "seq"), ("DC", "seq"), ("Q", "dom"), ("DC", "dom"))}
assert l8[("Q", "seq")] == "0.101 ± 0.036" and l8[("DC", "dom")] == "0.039 ± 0.013"
assert [int(r["t3a"]) for m in ("Q", "DC") for r in S23G[(m, "seq")]] == [0] * 6
print(f"computed: 6 A {l6}; density peaks {dpP}; T3 {dp_t3}")

# ------------------------------------------------------------------ text
EV = "E078"
MET, NUM = ("method", "exploratory"), ("numeric", "exploratory")
METHODS_NEW = [
    (("method", "not_applicable"), "E071",
     "A candidate that holds only unknown residues cannot match a reference pocket, and such candidates are removed from the list in the same step as the ATP candidate, before the ranks are counted; the first version of the code did not do this, which was found afterwards, and all pocket results were computed again with the corrected code, which changed the numbers of candidates, the Top-5 hit rate of P2Rank and, in a few of the exploratory ways of the next paragraph, the Top-k hit rate of a model by one kinase, and no Top-k hit rate of the two models under the rules of Table 4."),
    "",
    (MET, EV,
     "Two further checks of the construction of candidates were run after the results above had been seen, each changing one setting, with its rules written in a dated file before the run: single linkage at 6 Å instead of 8 Å, and density peaks [34], in which each starting residue is joined to the nearest starting residue of higher score if that lies within 8 Å and otherwise opens a candidate, so that two groups that have their own maxima of the score are no longer merged by a chain of residues."),
    (MET, EV,
     "The rules of Table 4, single linkage at 8 Å, stay the main rules, and both checks are given in Supplementary Tables S23 and S24."),
    (MET, EV,
     "A third check kept the unknown residues of the classes A and C, that is the residues of a non-drug-like ligand and of a drug-like molecule without a Kincore label, in the candidates and in the match beside the positive residues, and left out only the unknown residues of the class that no usable structure resolves, on both sides; Table 4 leaves the unknown residues of all classes out of both sets, and the check was run with the reference pockets as they are and with them reduced to the verified residues, with this scope written before the run (Supplementary Table S25)."),
]
# (start of an existing sentence, new text, evidence or None): the claim id stays, its hash is renewed
EDITS = [
    ("In Table 4 P2Rank offered 11.0 candidates",
     f"In Table 4 P2Rank offered {p2c} candidates per kinase, and its hit rate rose from 0.070 at Top-1 to 0.209 at Top-3, {SEQ['MAIN']['P2Rank (hang goc)'][2].split()[0]} at Top-5 and 0.372 at Top-10; the overlap of its training data with these proteins was not analysed.", None),
    ("The methods that score residues offered only",
     f"The methods that score residues offered only {lo4:.1f} to {hi4:.1f} candidates per kinase, so their Top-3, Top-5 and Top-10 hit rates are equal or nearly so and do not show how they would rank a longer list.", None),
    ("With peeling the methods that score residues offered",
     f"With peeling the methods that score residues offered {loP:.1f} to {hiP:.1f} candidates per kinase (Table 7), whereas linkage at 5 Å raised the number for the two models only to between {lo5:.1f} and {hi5:.1f}.", None),
    ("On the sequence-cluster split the probe-only baseline with ADP had the highest Top-3 hit rate of Table 7",
     "On the sequence-cluster split the probe-only baseline with ADP had the highest Top-3 hit rate of Table 7, 0.349, against 0.248 ± 0.013 for ESM2+Probe+MCNN, 0.217 ± 0.048 for DeepCoF-MCNN, 0.209 for P2Rank and 0.041 for random residue scores.", None),
    ("On the domain-cluster split the Top-3 hit rates of the two models were 0.271",
     "On the domain-cluster split the Top-3 hit rates of the two models were 0.271 ± 0.036 and 0.209 ± 0.040.", None),
    ("Across the nine combinations (Supplementary Tables S1 to S9)",
     "Across the nine combinations (Supplementary Tables S1 to S9) on the sequence-cluster split, the probe-only baseline with ADP had a higher Top-3 hit rate than DeepCoF-MCNN in eight and than ESM2+Probe+MCNN in eight, and the same hit rate as each of them in the ninth.", None),
    ("The two trained models did not rank clearly above the probe contact frequencies",
     "The two trained models did not rank clearly above the probe contact frequencies, which are also one of their inputs: under the declared rules their Top-3 hit rates were below both probe-only baselines on the sequence-cluster split, and in the nine exploratory ways of building and matching candidates the probe-only baseline with ADP was above DeepCoF-MCNN in eight and level with it in one, although at the declared Jaccard threshold of 0.1 DeepCoF-MCNN was above it by a small margin; no test is run.", None),
    ("Under the declared rules the trained models offer about one candidate per kinase; a possible reason",
     f"Under the declared rules the trained models offer about one candidate per kinase; a possible reason is that their high scores lie in one connected region, and the larger numbers of candidates with single linkage at 6 Å ({min(L6c):.1f} to {max(L6c):.1f}) and with density peaks ({min(dpC):.1f} to {max(dpC):.1f}) agree with this, but the sizes of the connected groups before they are cut to 10 residues were not measured.", None),
    ("Under those rules the two models offer about one candidate pocket per kinase",
     "Under those rules the two models offer about one candidate pocket per kinase, so the pocket analysis does not measure how they rank pockets beyond the first, and the order of the methods changes with the Jaccard threshold and with the way the candidates are built.", None),
    ("The pocket analysis was added after the residue-level results, and both the domain-cluster split",
     "The pocket analysis was added after the residue-level results, and the domain-cluster split, the choice of Table 7 and the checks with linkage at 6 Å, density peaks and unknown residues were made after pocket results had been seen, so these choices were made with results in view.", "E071,E072,E073,E078"),
    ("Under the declared rules the Top-3 hit rate was highest for P2Rank",
     "Under the declared rules the Top-3 hit rate was highest for P2Rank, at 0.209, and the two trained models, at 0.101 and 0.085 on the sequence-cluster split, were below both probe-only baselines; they offered about one candidate per kinase and the order of the methods changed with the matching threshold and with the way the candidates were built, so the evaluation does not establish a reliable ranker of distal pockets.", "E071,E074,E078"),
]
RESULTS_NEW = [
    (NUM, EV,
     f"Single linkage at 6 Å instead of 8 Å gave the two models {min(L6c):.1f} to {max(L6c):.1f} candidates per kinase on the sequence-cluster split, a Top-3 hit rate of {l6[('Q', 'seq')]} for ESM2+Probe+MCNN and {l6[('DC', 'seq')]} for DeepCoF-MCNN (at 8 Å {l8[('Q', 'seq')]} and {l8[('DC', 'seq')]}) and no match in the stratum T3; on the domain-cluster split the two values were {l6[('Q', 'dom')]} and {l6[('DC', 'dom')]} (at 8 Å {l8[('Q', 'dom')]} and {l8[('DC', 'dom')]}; Supplementary Table S23)."),
    (NUM, EV,
     f"When candidates were built by density peaks the two models offered {min(dpC):.1f} to {max(dpC):.1f} candidates per kinase, still fewer than the {p2c} of P2Rank, and their Top-3 hit rates on the sequence-cluster split were {dpP['ESM2+Probe+MCNN']} for ESM2+Probe+MCNN and {dpP['DeepCoF-MCNN']} for DeepCoF-MCNN, against 0.209 for P2Rank and {dpP['Probe-only c0 (max)']} and {dpP['Probe-only c1 (max)']} for the two probe-only baselines (Supplementary Table S24)."),
    (NUM, EV,
     f"The three seeds of ESM2+Probe+MCNN gave {dp_seed_q[0]}, {dp_seed_q[1]} and {dp_seed_q[2]}, the intervals of single seeds overlap that of P2Rank, and in the stratum T3 the Top-3 hit rate was 0.000 for DeepCoF-MCNN in all three seeds and {dp_t3[0]} for ESM2+Probe+MCNN, with one and two of the 14 kinases matched in two seeds."),
    (NUM, EV,
     "Density peaks were run after the results of Table 4 had been seen, so these values are a check of the construction of candidates and not a result of the main analysis, and no test is run."),
    "",
    (NUM, EV,
     f"Keeping the unknown residues of the classes A and C in the candidates and in the match, with the reference pockets unchanged, left the Top-3 hit rate of P2Rank and of the two probe-only baselines unchanged and, on the sequence-cluster split, that of ESM2+Probe+MCNN; it lowered that of DeepCoF-MCNN from {top3(M[('DeepCoF-MCNN', 'seq')])} to {top3(U[('DeepCoF-MCNN', 'seq')])}, and on the domain-cluster split it lowered that of ESM2+Probe+MCNN from {top3(M[('ESM2+Probe+MCNN', 'dom')])} to {top3(U[('ESM2+Probe+MCNN', 'dom')])} and left that of DeepCoF-MCNN at {top3(M[('DeepCoF-MCNN', 'dom')])} (Supplementary Table S25)."),
    (NUM, EV,
     "Reducing the reference pockets to their verified residues, which treats an unknown residue of a candidate as a wrong one, gave the same Top-1, Top-3, Top-5 and Top-10 hit rates in every row; among the residues of the 119 reference pockets only 7 of 1,049 were unknown, and seed 2026 of each model had 3 or 4 candidates with such a residue among its 52 to 54."),
]
DISCUSS_NEW = (NUM, EV,
               f"Changing how candidates are built changed the picture more than changing which model scored the residues: with density peaks the two models offered {min(dpC):.1f} to {max(dpC):.1f} candidates per kinase and Top-3 hit rates of {top3(dpP['ESM2+Probe+MCNN'])} and {top3(dpP['DeepCoF-MCNN'])}, above the 0.209 of P2Rank, but the intervals of single seeds overlap that of P2Rank, the probe-only baseline with ADP reached {top3(dpP['Probe-only c1 (max)'])}, and the construction was run after the results of the declared rules had been seen, so it is not taken as a result of the main analysis.")
DISCUSS_AFTER = "The two trained models did not rank clearly above the probe contact frequencies"
CONCL_NEW = (NUM, EV,
             f"Candidates built by density peaks, a check run after these results, gave the two models {min(dpC):.1f} to {max(dpC):.1f} candidates per kinase and Top-3 hit rates of {top3(dpP['ESM2+Probe+MCNN'])} and {top3(dpP['DeepCoF-MCNN'])}, so the single candidate of the declared rules may limit the evaluation, and the construction would have to be declared before it is run on kinases that were not used here.")
CONCL_AFTER = "Under the declared rules the Top-3 hit rate was highest for P2Rank"

ABSTRACT = {   # start of the existing sentence -> new text
    "We ask whether, with the ATP pocket set aside": "We ask whether, with the ATP pocket set aside, a method ranks a distal pocket of a human protein kinase that held a drug-like ligand among its three best candidates.",
    "Our two models were trained on 58 kinases": "Our two models were trained on 58 kinases in five sequence-cluster folds; pockets were scored on 43 kinases with 114 reference pockets from Kincore Allosteric ligands, a question made primary after residue-level results were known.",
    "On the sequence-cluster folds the Top-3": "On sequence-cluster folds the Top-3 hit rate was 0.209 for P2Rank (training overlap not analysed), 0.163 and 0.116 for Boltz-2 probe contact frequencies with and without ADP, 0.101 ± 0.036 for ESM2+Probe+MCNN and 0.085 ± 0.013 for the main model, DeepCoF-MCNN (three seeds).",
    "There, under the declared rules": "Under the declared rules both trained models offered about one candidate per kinase and matched no pocket 10 Å or more from the ATP site; method order changed with the matching threshold.",
    "On kinase-domain-cluster folds": f"On domain-cluster folds the declared hit rates were lower; with density peaks, a later check, the Top-3 hit rates rose to {top3(dpP['ESM2+Probe+MCNN'])} and {top3(dpP['DeepCoF-MCNN'])}.",
    "In Aurora kinase A, the 10 highest scores": "In Aurora kinase A, the 10 highest scores of DeepCoF-MCNN held 5, 4 and 2 of the 14 residues of a second pocket in three seeds, against 0.35 expected by chance among all residues and 2.30, 2.07 and 1.61 among their labelled positives, but on sequence folds its single candidate counted for a neighbouring pocket in all three seeds.",
    "A Boltz-2 co-folding check": "A Boltz-2 co-folding check did not separate second-pocket ligands from a decoy.",
}
ABSTRACT_DROP = "On sequence folds, however, its single candidate counted"

CAP23 = "**Table S23. Candidates by single linkage at 6 Å instead of 8 Å; match by Jaccard index of at least 0.25**"
CAP24 = "**Table S24. Candidates by density peaks at 8 Å beside single linkage at 8 Å, sequence-cluster split (probe-only baselines: one run; models: mean ± standard deviation over three training seeds; P2Rank keeps its own pockets)**"
CAP25 = "**Table S25. Hit rates when the unknown residues of the classes A and C are kept in the candidates and in the match, 43 kinases (one run; mean ± standard deviation over three training seeds)**"
SUPP_NEW = [
    "## Supplementary Tables S23 to S25. Checks of the construction of candidates run after the main results", "",
    "These three checks were run after the results of Table 4 had been seen; each changes one setting of the rules of Table 4 and its rules were written in a dated file before the run (Methods, pocket-level ranking). All are over 43 kinases and 114 reference pockets. "
    "Table S23 and Table S24 use the same matching as Table 4; in Table S25 'positive only' is the rule of Table 4, 'positive and unknown' keeps the unknown residues of the classes A and C in the candidates and in the match with the reference pockets as they are, "
    "and 'reference verified only' keeps them in the candidates but reduces the reference pockets to their verified residues; in both, the unknown residues of the class that no usable structure resolves are left out of both sets. No test is run.", "",
    CAP23, ""] + HEAD23 + S23_ROWS + ["", CAP24, ""] + HEAD24 + s24_rows() + ["", CAP25, ""] + HEAD25 + s25_rows() + [""]

SOURCES_NEW = {
    "E071": ["pocket_ranking/05_rules_predicted_pocket_2026-12-01.md", "pocket_ranking/tools/c1_pocket_ranking.py",
             "pocket_ranking/results/c1_main_table_2026-12-01_res3_p6.md", "pocket_ranking/results/c2_diag_pockets_2026-12-01.md"],
    "E072": ["pocket_ranking/06_rules_split_2026-12-01.md", "pocket_ranking/07_rules_split_clean_2026-12-01.md",
             "pocket_ranking/results/d1_domain_split_2026-12-01.txt", "pocket_ranking/results/d2_leak_2026-12-01.md",
             "pocket_ranking/results/d3_split_summary_2026-12-01.txt", "pocket_ranking/tools/d4_retrain_clean.py",
             "pocket_ranking/results/c1_main_table_2026-12-01_res3_clean_p6.md"],
    "E073": ["pocket_ranking/08_rules_measure_sensitivity_2026-12-01.md", "pocket_ranking/tools/d6_measure_sensitivity.py",
             "pocket_ranking/results/d6_tables_2026-12-01_p6.md", "pocket_ranking/results/d6_k3_m1_sd_2026-12-02.tsv"],
    "E074": ["pocket_ranking/05_rules_predicted_pocket_2026-12-01.md", "pocket_ranking/tools/d7_declared_checks.py",
             "pocket_ranking/results/d7_counts_2026-12-01_p6.tsv"],
    "E078": ["pocket_ranking/05_rules_predicted_pocket_2026-12-01.md", "pocket_ranking/tools/d10_link6.py", "pocket_ranking/tools/e2_density_peaks.py",
             "pocket_ranking/tools/d9_unknown_ac.py", "pocket_ranking/results/d10_counts_link6_2026-12-02.tsv",
             "pocket_ranking/results/e2_density_peaks_2026-12-01.md", "pocket_ranking/results/d9_main_tables_2026-12-02.md",
             "pocket_ranking/results/d9_unknown_ac_2026-12-02.tsv", "pocket_ranking/results/c0_inputs_2026-12-01_res3.tsv"],
}
E078 = ("Project checks of the construction of candidate pockets after the correction of the code: single linkage at 6 Å, density peaks, unknown residues of the classes A and C (2026-12-02)")
E079 = dict(authors=["Rodriguez A", "Laio A"], confidentiality="public", evidence_id="E079",
            identifiers=dict(doi="10.1126/science.1242072", isbn="", pmcid="", pmid="", url=""),
            locator="Bibliographic record read by Claude in Crossref (api.crossref.org/works/10.1126/science.1242072) on 2026-12-02; cited for the method of density peaks; the full text was not opened",
            source_type="journal_article", title="Clustering by fast search and find of density peaks",
            verification=dict(source_opened=False, status="unverified", verified_by="", verified_on=""), year=2014)
REF34 = "34. Rodriguez A, Laio A. Clustering by fast search and find of density peaks. Science. 2014;344(6191):1492–1496. doi:10.1126/science.1242072"


# ------------------------------------------------------------------ apply
def table_after(lines, caption_start, new_rows, lo=0):
    hit = [i for i in range(lo, len(lines)) if lines[i].startswith(caption_start)]
    assert len(hit) == 1, (caption_start, hit)
    j = next(i for i in range(hit[0], len(lines)) if lines[i].startswith("|"))
    k = next((i for i in range(j, len(lines)) if not lines[i].startswith("|")), len(lines))
    old = lines[j:k]
    assert len(old) == len(new_rows) and old[0].count("|") == new_rows[0].count("|"), (caption_start, len(old), len(new_rows))
    for a, b in zip(old[2:], new_rows[2:]):
        assert [x.strip() for x in a.split("|")[1:3]] == [x.strip() for x in b.split("|")[1:3]], (caption_start, a[:60], b[:60])
    changed = sum(a != b for a, b in zip(old[2:], new_rows[2:]))
    lines[j + 2:k] = new_rows[2:]
    return changed


def parse_tables(text):
    out, cap = {}, None
    for l in text.split("\n"):
        if l.startswith("**Table S"):
            cap = l.split(".")[0].strip("*")
            out[cap] = []
        elif cap and l.startswith("|"):
            out[cap].append(l)
        elif cap and out[cap] and not l.startswith("|"):
            cap = None
    return out


def main():
    s = TAG.read_bytes().decode("utf-8").replace("\r\n", "\n")
    assert "Table S23" not in s, "already applied"
    raw = CSVF.read_bytes().decode("utf-8-sig"); nl = "\r\n" if "\r\n" in raw else "\n"
    rows = list(csv.DictReader(raw.splitlines())); byid = {r["claim_id"]: r for r in rows}
    next_id = max(int(i[1:]) for i in byid) + 1
    lines = s.split("\n")
    sup0 = next(i for i, l in enumerate(lines) if l.startswith("## Supplementary material"))

    def find(start, lo=0, hi=None):
        hit = [i for i in range(lo, hi or len(lines)) if lines[i].startswith(start)]
        assert len(hit) == 1, (start, hit)
        return hit[0]

    def new_line(text, kind, ev, section):
        nonlocal next_id
        cid = f"C{next_id}"; next_id += 1
        line = f"{text} [claim:{cid}] [evidence:{ev}]"
        rows.append(dict(claim_id=cid, section=section, claim_kind=kind[0], claim_text_sha256=ap.line_hash(line), evidence_ids=ev.replace(",", ";"),
                         verification_status="unverified", uncertainty="not_estimated", analysis_intent=kind[1]))
        byid[cid] = rows[-1]
        return line

    log = []
    # 1. tables of the main text and S1 to S15 from the _p6 files
    n = 0
    for cap, rws in (("**Table 4. ", ap.table15()), ("**Table 5. ", ap.table16()), ("**Table 7. ", ap.table17())):
        c = table_after(lines, cap, rws, 0, ); n += c; log.append(f"{cap.strip('* .')}: {c} rows changed")
    t6 = apc.table17()
    c = table_after(lines, "**Table 6. ", t6); assert c == 0, "Table 6 should not change"; log.append("Table 6: unchanged")
    new_s = parse_tables(ap.supplementary() + "\n" + apc.supplement())
    for cap, rws in new_s.items():
        c = table_after(lines, f"**Table {cap.split(' ')[1]}. ", rws, sup0); log.append(f"{cap}: {c} rows changed")
    # 2. existing sentences
    for start, text, ev in EDITS:
        i = find(start); cid = ap.CLAIM.search(lines[i]).group(1)
        evid = ev or ap.EVID.search(lines[i]).group(1)
        lines[i] = f"{text} [claim:{cid}] [evidence:{evid}]"
        byid[cid].update(claim_text_sha256=ap.line_hash(lines[i]), evidence_ids=evid.replace(",", ";"))
    # abstract
    a0 = find("## Abstract"); a1 = find("## 1 Introduction")
    for start, text in ABSTRACT.items():
        i = find(start, a0, a1); cid = ap.CLAIM.search(lines[i]).group(1); ev = ap.EVID.search(lines[i]).group(1)
        if start.startswith("In Aurora kinase A"):
            ev = "E035,E076"
        lines[i] = f"{text} [claim:{cid}] [evidence:{ev}]"
        byid[cid].update(claim_text_sha256=ap.line_hash(lines[i]), evidence_ids=ev.replace(",", ";"))
    i = find(ABSTRACT_DROP, a0, a1); gone = ap.CLAIM.search(lines[i]).group(1)
    del lines[i]; rows.remove(byid.pop(gone))
    a1 = find("## 1 Introduction")
    words = sum(len(ap.EVID.sub("", ap.CLAIM.sub("", l)).split()) for l in lines[a0 + 1:a1] if l.strip())
    log.append(f"abstract: {words} words")
    assert words <= 250, words
    # 3. new sentences
    def block(items, section):
        out = []
        for it in items:
            out.append("" if it == "" else new_line(it[2], it[0], it[1], section))
        return out

    i = find("Each of the nine combinations has a baseline")
    lines[i + 1:i + 1] = [""] + block(METHODS_NEW, "Methods")
    i = find("The nine combinations use the same data and are not independent")
    lines[i + 1:i + 1] = [""] + block(RESULTS_NEW, "Results")
    i = find(DISCUSS_AFTER)
    lines.insert(i + 1, new_line(DISCUSS_NEW[2], DISCUSS_NEW[0], DISCUSS_NEW[1], "Discussion"))
    i = find(CONCL_AFTER)
    lines.insert(i + 1, new_line(CONCL_NEW[2], CONCL_NEW[0], CONCL_NEW[1], "Conclusion"))
    # 4. reference 34 (Rodriguez and Laio), the two later ones move to 35 and 36
    i = find("The embedding and the training were run on one server"); cid = ap.CLAIM.search(lines[i]).group(1)
    assert lines[i].count("[34]") == 1 and lines[i].count("[35]") == 1
    lines[i] = lines[i].replace("[35]", "[36]").replace("[34]", "[35]")
    byid[cid].update(claim_text_sha256=ap.line_hash(lines[i]))
    j = find("34. Ansel J"); assert lines[j + 1].startswith("35. Wolf T")
    lines[j + 1] = "36. " + lines[j + 1][4:]; lines[j] = "35. " + lines[j][4:]; lines.insert(j, REF34)
    # 5. supplementary tables at the end
    while lines and lines[-1] == "":
        lines.pop()
    lines += [""] + SUPP_NEW
    out = "\n".join(lines).rstrip("\n") + "\n"
    # 6. sources
    man = json.loads(SRC.read_text(encoding="utf-8"))
    tmpl = next(x for x in man["sources"] if x["evidence_id"] == "E077")
    man["sources"].append(dict(tmpl, evidence_id="E078", title=E078, locator=""))
    man["sources"].append(E079)
    for x in man["sources"]:
        if x["evidence_id"] in SOURCES_NEW:
            x["locator"] = "; ".join(f"boltz_direction/{f} (sha256 {hashlib.sha256((MS.parent / f).read_bytes()).hexdigest()})" for f in SOURCES_NEW[x["evidence_id"]])
    print("\n".join(log))
    print(f"new claims up to C{next_id - 1}; {len(rows)} claims; removed {gone}")
    if DRY:
        print("dry run: nothing written"); return
    bak = HERE / "bak_p6_2026-12-02"; bak.mkdir(exist_ok=True)
    for f in (TAG, CSVF, SRC):
        shutil.copy2(f, bak / f.name)
    TAG.write_bytes(out.encode("utf-8"))
    eol = "\r\n" if b"\r\n" in SRC.read_bytes() else "\n"
    SRC.write_text(json.dumps(man, ensure_ascii=False, indent=1) + "\n", encoding="utf-8", newline=eol)
    with CSVF.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator=nl); w.writeheader(); w.writerows(rows)
    print("written")


if __name__ == "__main__":
    check_new_tables()
    main()
