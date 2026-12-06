"""One-off edit of 2026-11-29 (third pass, at the author's request; run once, backups in the scratchpad of the session).
- New Results 3.2 with the table of the 19 settings of the multi-scale block (Table 5; validation AUPR used for the choice, test scores next to it) and its figure.
- A figure with the ROC curve (A) and the precision-recall curve (B) for every comparison table: Figure 1 (Table 4), Figure 2 (Table 5), Figure 3 (Table 6), Figure 4 (Table 7).
- Text under every table that says what its rows, columns and cells are; the four declared comparisons are written (they replace the TODO of 3.1).
- Introduction 1.3 is rewritten as an introduction of Aurora kinase A (function, role in disease), without the words 'test case'.
- Table numbers: the tables of the published models are 6 and 7, those of the AURKA case 8 and 9 (3.4 to 3.7).
Numbers are read from experiments/results (e2_seed_summary, e3_mcnn_selection, e3_valid_and_test, ext_lbsplm_*, curves_typeIV58) and from the tables of the manuscript; every statement of order is asserted.
Run: python -X utf8 checks/restructure3_2026-11-29.py   (from the folder manuscript)"""
import csv, hashlib, io, json, pathlib, re

MS = pathlib.Path(__file__).resolve().parent.parent
RES = MS.parent / "experiments" / "results"
h = lambda t: hashlib.sha256(" ".join(t.split()).encode()).hexdigest()
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
TAG = MS / "manuscript_tagged.md"
L = TAG.read_bytes().decode("utf-8").replace("\r\n", "\n").split("\n")
raw = (MS / "claims.csv").read_bytes().decode("utf-8")
rows = list(csv.DictReader(io.StringIO(raw))); byid = {r["claim_id"]: r for r in rows}
nxt = max(int(c[1:]) for c in byid) + 1


def newid():
    global nxt
    nxt += 1; return f"C{nxt - 1}"


def setrow(cid, section, kind, t, ev, intent="descriptive"):
    r = byid.get(cid)
    if r is None:
        r = {"claim_id": cid}; rows.append(r); byid[cid] = r
    r.update(section=section, claim_kind=kind, claim_text_sha256=h(t), evidence_ids=";".join(ev.split(",")), verification_status="unverified", uncertainty="not_estimated", analysis_intent=intent)


def S(section, t, ev, cid=None, kind=None, intent="descriptive"):
    """a new tagged sentence (or an existing id with new text): returns the line."""
    cid = cid or newid()
    setrow(cid, section, kind or ("numeric" if re.search(r"\d", t) else "factual"), t, ev, intent)
    return f"{t} [claim:{cid}] [evidence:{ev}]"


def find(cid):
    k = [i for i, l in enumerate(L) if f"[claim:{cid}]" in l]; assert len(k) == 1, cid; return k[0]


def body(cid): return re.sub(r" \[claim:C\d+\] \[evidence:[^\]]*\]\s*$", "", L[find(cid)])


def ev_of(cid): return re.search(r"\[evidence:([^\]]*)\]", L[find(cid)]).group(1)


def table(path, head_start="| model |"):
    out, head = {}, None
    for l in path.read_text(encoding="utf-8").splitlines():
        if l.startswith(head_start):
            head = [c.strip() for c in l.strip("|").split("|")]
        elif head and l.startswith("| ") and not l.startswith("|---"):
            c = [x.strip() for x in l.strip("|").split("|")]
            if len(c) == len(head):
                out.setdefault(c[0], dict(zip(head, c)))
    return out


E2 = table(RES / "e2_seed_summary_2026-11-28.md"); EX = table(RES / "ext_lbsplm_scores_2026-11-28.md"); SB = table(RES / "ext_lbsplm_clean_subset_2026-11-29.md")
CV = json.loads((RES / "curves_typeIV58_2026-11-29.json").read_text(encoding="utf-8"))
FPR, REC = CV["fpr"], CV["recall"]
C5 = ["macro AUPR by cluster", "macro AUPR by protein", "micro AUPR", "micro AUPR without fold 0", "AUROC"]
LAB5 = ["macro AUPR over clusters", "macro AUPR over proteins", "micro AUPR", "micro AUPR without fold 0", "AUROC"]
own = ["ESM2+MLP", "ESM2+MCNN", "ESM2+Pairformer+MCNN", "ESM2+Geometry+MCNN", "ESM2+Probe+MCNN", "DeepCoF-MCNN"]
mu = lambda s: float(s.split(" ± ")[0]); sd = lambda s: float(s.split(" ± ")[1])
M = {m: {c: E2[m][c] for c in C5} for m in own}
RAND = {c: float(E2["random scores (mean of 200 draws)"][c].split(" ± ")[0]) for c in C5}
T = "\n".join(L)

# ---------- text edits that only move table numbers (from the last to the first) ----------
for old, new in (("**Table 8. Placement", "**Table 9. Placement"), ("**Table 7. Residues of the second pocket", "**Table 8. Residues of the second pocket")):
    k = [i for i, l in enumerate(L) if l.startswith(old)]; assert len(k) == 1, old; L[k[0]] = new + L[k[0]][len(old):]
for cid, o, n in (("C247", "Table 8 gives", "Table 9 gives"), ("C237", "Table 7 gives", "Table 8 gives"), ("C276", "Table 6 gives", "Table 7 gives"), ("C275", "Table 5 gives", "Table 6 gives")):
    k = find(cid); assert L[k].startswith(o), cid; L[k] = n + L[k][len(o):]
    setrow(cid, "Results", "numeric", body(cid), ev_of(cid))
for old, new in (("**Table 6. Comparison of DeepCoF-MCNN with two published models evaluated by AUPR and AUROC on the 19", "**Table 7. Comparison of DeepCoF-MCNN with two published models evaluated by AUPR and AUROC on the 19"),
                 ("**Table 5. Comparison of DeepCoF-MCNN with two published models evaluated by AUPR and AUROC on the 58", "**Table 6. Comparison of DeepCoF-MCNN with two published models evaluated by AUPR and AUROC on the 58")):
    k = [i for i, l in enumerate(L) if l.startswith(old)]; assert len(k) == 1, old; L[k[0]] = new + L[k[0]][len(old):]
for old, new in (("### 3.6 Co-folding of seven ligands with AURKA", "### 3.7 Co-folding of seven ligands with AURKA"), ("### 3.5 Effect of substitutions in the mutant forms of AURKA", "### 3.6 Effect of substitutions in the mutant forms of AURKA"),
                 ("### 3.4 Scores of the second-pocket residues in wild-type AURKA", "### 3.5 Scores of the second-pocket residues in wild-type AURKA"), ("### 3.3 Reproducibility controls for the AURKA case", "### 3.4 Reproducibility controls for the AURKA case"),
                 ("### 3.2 Comparison with published models", "### 3.3 Comparison with published models")):
    k = [i for i, l in enumerate(L) if l == old]; assert len(k) == 1, old; L[k[0]] = new

# ---------- Introduction 1.3 ----------
a = L.index("### 1.3 Aurora kinase A as a test case"); b = L.index("### 1.4 Aims and study design")
keep = {c: L[find(c)] for c in ("C152", "C153", "C154", "C155", "C156", "C157", "C158", "C159", "C160")}
n1 = S("Introduction", "Aurora A also has functions outside mitosis: it takes part in the elongation of neurites during interphase and in the resorption of the cilium.", "E031")
n2 = S("Introduction", "Many substrates of AURKA are known, and some of them are regulators of mitosis, tumour suppressors or oncogenes.", "E032")
n3 = S("Introduction", "In tumours, amplification and overexpression of AURKA are associated with aneuploidy, supernumerary centrosomes, defective mitotic spindles and resistance to apoptosis.", "E031")
n4 = S("Introduction", "The proteins that interact with AURKA are enriched in classic oncogenic pathways, which is one of the reasons to consider AURKA a target of cancer therapy.", "E032")
L[a:b] = ["### 1.3 Aurora kinase A: function and role in disease", "", keep["C152"], n1, n2, "", keep["C153"], n3, n4, keep["C154"], "", keep["C155"], "", keep["C156"], keep["C157"], keep["C158"], keep["C159"], keep["C160"], ""]

# ---------- Methods: curves ----------
k = find("C192")
L.insert(k + 1, S("Methods", "The figures show the ROC curve and the precision–recall curve of the pooled out-of-fold scores, written at fixed false-positive rates and fixed recall levels, and the curve of a model with three seeds is the mean of its three curves at the same points.", "E045", kind="method", intent="not_applicable"))

# ---------- Table 3 explanation ----------
par = {m: int(re.search(r"^\| " + re.escape(m) + r" \| frozen embedding.*\| ([\d,]+) \|$", T, re.M).group(1).replace(",", "")) for m in own}
k = [i for i, l in enumerate(L) if l.startswith("No control replaces a group by noise or shuffles it, and no model enlarges")][0]
t3 = S("Methods", f"In Table 3 the column of the Boltz-2 groups lists the groups that are switched on in a model, and the number of parameters, which grows from {par['ESM2+MLP']:,} for ESM2+MLP to {par['DeepCoF-MCNN']:,} for DeepCoF-MCNN, is the number of weights that are trained.", "E028,E005", kind="numeric", intent="not_applicable")
L[k:k] = [t3, ""]

# ---------- Results 3.1, 3.2, 3.3 ----------
a = L.index("### 3.1 Comparison of the models on the 58 proteins"); b = L.index("### 3.4 Reproducibility controls for the AURKA case")
old = {c: L[find(c)] for c in ("C257", "C273", "C274", "C258", "C259", "C260", "C261", "C262", "C276", "C277", "C278", "C279", "C280", "C272")}
cap_lines = {k: l for k, l in ((l.split(".")[0], l) for l in L[a:b] if l.startswith("**Table "))}
tbl = {}
cur = None
for l in L[a:b]:
    if l.startswith("**Table "): cur = l.split(".")[0]; tbl[cur] = []
    elif cur and l.startswith("|"): tbl[cur].append(l)
    elif cur and l.strip() and not l.startswith("|"): cur = None
assert set(tbl) == {"**Table 4", "**Table 6", "**Table 7"}, set(tbl)
c275 = L[find("C275")]; c276 = L[find("C276")]


def curves_text(key, names, tag):
    d = CV[key]; dc = d["DeepCoF-MCNN"]
    roc_n = {m: sum(dc["roc"][i] > d[m]["roc"][i] for i in range(1, 19)) for m in names}
    pr_n = {m: sum(dc["pr"][i] > d[m]["pr"][i] for i in range(18)) for m in names}
    both_roc = sum(all(dc["roc"][i] > d[m]["roc"][i] for m in names) for i in range(1, 19))
    both_pr = sum(all(dc["pr"][i] > d[m]["pr"][i] for m in names) for i in range(18))
    return both_roc, both_pr


names = ["LBS-pLM", "P2Rank"]
r58, p58 = curves_text("pub58", names, "58"); r19, p19 = curves_text("pub19", names, "19")
f1 = (f"Figure 1 shows the ROC curve (A) and the precision–recall curve (B) of the pooled out-of-fold scores of the six models, which are the curves behind the AUROC and the micro AUPR of Table 4.")
p_first = {m: CV["models"][m]["pr"][0] for m in own}
assert max(p_first, key=p_first.get) == "ESM2+Probe+MCNN"
i02 = FPR.index(0.2); r_02 = {m: CV["models"][m]["roc"][i02] for m in own}
assert max(r_02, key=r_02.get) == "ESM2+Pairformer+MCNN"
for m in own:
    assert abs(sum(CV["models"][m]["ap_runs"]) / 3 - mu(M[m]["micro AUPR"])) < 6e-5 and abs(sum(CV["models"][m]["auroc_runs"]) / 3 - mu(M[m]["AUROC"])) < 6e-5, m   # the curves are those of the table
f1b = f"At a recall of {REC[0]} the precision was {p_first['ESM2+Probe+MCNN']:.4f} for ESM2+Probe+MCNN, {p_first['DeepCoF-MCNN']:.4f} for DeepCoF-MCNN and {p_first['ESM2+MLP']:.4f} for ESM2+MLP, and at a false-positive rate of 0.2 the true-positive rate was {r_02['ESM2+Pairformer+MCNN']:.4f} for ESM2+Pairformer+MCNN, {r_02['DeepCoF-MCNN']:.4f} for DeepCoF-MCNN and {r_02['ESM2+MLP']:.4f} for ESM2+MLP."
# declared comparisons
dc = {}
txt_decl = []
for cn, m in (("C1", "DeepCoF-MCNN"), ("C2", "ESM2+Pairformer+MCNN"), ("C3", "ESM2+Geometry+MCNN"), ("C4", "ESM2+Probe+MCNN")):
    d = [mu(M[m][c]) - mu(M["ESM2+MCNN"][c]) for c in C5]
    assert all(x > 0 for x in d)
    n = sum(d[i] > max(sd(M[m][c]), sd(M["ESM2+MCNN"][c])) for i, c in enumerate(C5))
    lead = f"In comparison {cn}, {m} was above ESM2+MCNN by " if cn == "C1" else f"In comparison {cn}, {m} was above ESM2+MCNN by "
    tail = f" in the macro AUPR over clusters, the macro AUPR over proteins, the micro AUPR, the micro AUPR without fold 0 and the AUROC, and the difference was larger than the larger standard deviation of the two models in {n} of the five measures." if cn == "C1" else f" in the same five measures, and the difference was larger than the larger standard deviation of the two models in {n} of the five measures."
    txt_decl.append(lead + ", ".join(f"{x:.4f}" for x in d[:-1]) + f" and {d[-1]:.4f}" + tail)
for c in C5:
    assert mu(M["ESM2+MLP"][c]) > RAND[c]
q1 = f"The first question is answered by ESM2+MLP, which was above the random level in all five measures, with a macro AUPR over clusters of {M['ESM2+MLP']['macro AUPR by cluster']} against {RAND['macro AUPR by cluster']:.4f}."
fr = float(re.search(r"^\| 0 \| \d+ \| \d+ \| [\d,]+ \| \d+ \| ([\d.]+) \|", T, re.M).group(1)); f4r = float(re.search(r"^\| 4 \| \d+ \| \d+ \| [\d,]+ \| \d+ \| ([\d.]+) \|", T, re.M).group(1))
n_f0 = re.search(r"^\| 0 \| \d+ \| (\d+) \| [\d,]+ \| (\d+) \|", T, re.M).groups(); tot_pos = re.search(r"^\| All \| \d+ \| \d+ \| [\d,]+ \| ([\d,]+) \|", T, re.M).group(1)
share = int(n_f0[1]) / int(tot_pos.replace(",", ""))
assert abs(share - 0.405) < 0.001
E = [  # explanation under Table 4
    "In Table 4 each row is one model of Table 3, and each cell is the mean ± standard deviation of the score over the three training seeds.",
    "The macro AUPR over clusters is the mean over the 45 clusters of the mean AUPR of the proteins of a cluster, and the macro AUPR over proteins is the mean over the 58 proteins of the AUPR of a protein, so in both a cluster or a protein has the same weight whatever its length.",
    "The micro AUPR and the AUROC pool the 35,188 residues of the 58 proteins, so a residue has the same weight, and the long proteins and the proteins with many positive residues count more.",
    f"The macro and the micro scores differ although the label has one class, because the proteins differ in length and in the share of positive residues, which is {fr} in fold 0 and {f4r} in fold 4 (Table 2).",
    f"The micro AUPR without fold 0 leaves out the {n_f0[0]} proteins of fold 0, which hold {n_f0[1]} of the {tot_pos} positive residues ({share * 100:.1f}%).",
]
cap1 = "**Figure 1. ROC curve (A) and precision–recall curve (B) of the pooled out-of-fold scores of the six models on the 58 proteins (mean of the curves of the three training seeds; dashed line, random level)**"
blk1 = ["### 3.1 Comparison of the models on the 58 proteins", "", old["C257"], old["C273"], old["C274"], S("Results", q1, "E029,E005"), "", cap_lines["**Table 4"], ""] + tbl["**Table 4"] + [""] + \
       [S("Results", t, "E029,E019,E023,E025") for t in E] + ["", "![Figure 1](figures/figure1_models.png)", "", cap1, "", S("Results", f1, "E029,E045"), S("Results", f1b, "E045"), ""] + \
       [S("Results", t, "E029,E028") for t in txt_decl] + [""]

# 3.2 settings of the multi-scale block
sel = (RES / "e3_mcnn_selection_2026-11-28.md").read_text(encoding="utf-8"); vt = (RES / "e3_valid_and_test_2026-11-28.md").read_text(encoding="utf-8")
part = vt.split("DeepCoF-MCNN, MCNN settings")[1].split("The six models at the default MCNN setting")[0]
abl = []
for l in part.splitlines():
    if l.startswith("| ") and "·" in l.split("|")[1]:
        c = [x.strip() for x in l.strip("|").split("|")]
        if not c[1].isdigit():
            continue
        w, f = c[0].split("·"); f = f.strip().split(" ")[0]
        abl.append(dict(w=w.strip(), f=f, par=int(c[1]), val=c[2], tmicro=c[3], tmacro=c[4], tauroc=c[5], default="default" in c[0]))
assert len(abl) == 19 and sum(a["default"] for a in abl) == 1
dflt = next(a for a in abl if a["default"]); assert dflt["w"] == "4,8,16" and dflt["f"] == "1280" and dflt["tmicro"] == M["DeepCoF-MCNN"]["micro AUPR"]   # same run as Table 4
for a_ in abl:
    key = f"{a_['w']} · {a_['f']}"; r = CV["ablation"][key]
    assert abs(sum(r["ap_runs"]) / 3 - mu(a_["tmicro"])) < 6e-5 and abs(sum(r["auroc_runs"]) / 3 - mu(a_["tauroc"])) < 6e-5, key   # the curves are those of the table
v = lambda a_: mu(a_["val"]); tm = lambda a_: mu(a_["tmicro"])
hi_v = max(abl, key=v); hi_t = max(abl, key=tm)
m = re.search(r"default \(windows 4,8,16, filters 1280\): mean ([\d.]+), SD over seeds ([\d.]+); highest mean: windows \(4, 8\) filters 1280, ([\d.]+), gain over default \+([\d.]+)\n(\d+) of 19 settings beat the default by more than its SD", sel)
d_mean, d_sd, h_mean, gain, nbeat = m.groups(); assert nbeat == "0" and hi_v["w"] == "4,8" and hi_v["f"] == "1280" and f"{v(hi_v):.4f}" == h_mean and f"{v(dflt):.4f}" == d_mean
big = [a_ for a_ in abl if a_["f"] == "1280"]; small = [a_ for a_ in abl if a_["f"] != "1280"]
assert min(map(v, big)) > max(map(v, small)) and len(big) == 7 and len(small) == 12
assert hi_t["w"] == "4,8,16,32" and hi_t["f"] == "1280"
fw = lambda w: ", ".join(w.split(","))
rows5 = [f"| {fw(a_['w'])}{' (default)' if a_['default'] else ''} | {int(a_['f']):,} | {a_['par']:,} | {a_['val']} | {a_['tmicro']} | {a_['tmacro']} | {a_['tauroc']} |" for a_ in abl]
cap5 = "**Table 5. Comparison of 19 settings of the multi-scale convolutional block of DeepCoF-MCNN evaluated by validation AUPR, and by test AUPR and AUROC on the 58 proteins (mean ± standard deviation over three training seeds)**"
H5b = ["| Windows | Block width | Parameters | Validation AUPR | Test micro AUPR | Test macro AUPR over clusters | Test AUROC |", "|---|---:|---:|---:|---:|---:|---:|"]
roc_02 = [CV["ablation"][f"{a_['w']} · {a_['f']}"]["roc"][i02] for a_ in abl]; pr_0 = [CV["ablation"][f"{a_['w']} · {a_['f']}"]["pr"][0] for a_ in abl]
E38 = "E038"
t52 = [
    ("Table 5 gives, for 19 settings of the multi-scale block of DeepCoF-MCNN (two to five windows and a block width of 64, 128, 256 or 1,280), the number of parameters, the validation AUPR that was used for the choice and, next to it, the test micro AUPR, the test macro AUPR over clusters and the test AUROC.", E38),
]
ex5 = [
    ("The windows are the numbers of consecutive residues that the parallel convolutions of the block read, and the block width is the width of the block, which is 1,280 for the default setting (windows 4, 8 and 16), the width of the ESM-2 embedding.", E38 + ",E028"),
    ("The validation AUPR is the average precision of the validation proteins of a fold, averaged over the five folds, and the choice of the setting used this measure only, by the rule of the Methods; the test scores were not used for the choice.", E38),
    (f"The default had a validation AUPR of {dflt['val']}, the highest validation AUPR was {hi_v['val']} for the windows 4 and 8 with a width of 1,280, and no setting was higher than the default by more than the standard deviation of the default, so the default was kept.", E38),
    (f"The validation AUPR of the 19 settings ranged from {min(map(v, abl)):.4f} to {max(map(v, abl)):.4f}, and all {len(big)} settings with a width of 1,280 were above all {len(small)} settings with a smaller width.", E38),
    (f"The test micro AUPR ranged from {min(map(tm, abl)):.4f} to {max(map(tm, abl)):.4f}, and the highest value belonged to the windows 4, 8, 16 and 32 with a width of 1,280 ({hi_t['tmicro']}), against {dflt['tmicro']} for the default.", E38),
]
cap2 = "**Figure 2. ROC curve (A) and precision–recall curve (B) of the pooled out-of-fold test scores of the 19 settings of the multi-scale block of DeepCoF-MCNN on the 58 proteins (mean of the curves of the three training seeds; the default and the setting of the highest validation AUPR are marked; dashed line, random level)**"
f2 = f"Figure 2 shows the ROC curve (A) and the precision–recall curve (B) of the pooled test scores of the 19 settings, which are the curves behind the test AUROC and the test micro AUPR of Table 5; at a recall of {REC[0]} the precision of the 19 settings ranged from {min(pr_0):.4f} to {max(pr_0):.4f}, and at a false-positive rate of 0.2 the true-positive rate ranged from {min(roc_02):.4f} to {max(roc_02):.4f}."
blk2 = ["### 3.2 Comparison of the settings of the multi-scale block", "", S("Results", t52[0][0], t52[0][1]), "", cap5, ""] + H5b + rows5 + [""] + [S("Results", t, e) for t, e in ex5] + ["", "![Figure 2](figures/figure2_mcnn_settings.png)", "", cap2, "", S("Results", f2, "E038,E045"), ""]

# 3.3 published models
ex6 = "In Table 6 the row of DeepCoF-MCNN is the row of Table 4, each published model has one run, and the five measures are those of Table 4."
assert "in 16 clusters" in (RES / "ext_lbsplm_clean_subset_2026-11-29.md").read_text(encoding="utf-8")
ex7 = "In Table 7 the measures are computed on the residues of the 19 proteins only, with the same definitions as in Table 4, and the macro AUPR over clusters is the mean over the 16 clusters of these proteins."
f3 = f"Figure 3 shows the curves of the three models on the 58 proteins: the ROC curve of DeepCoF-MCNN was above the curves of both published models at {r58} of the 18 inner false-positive rates of the grid, and its precision–recall curve at {p58} of the 18 recall levels."
f4 = f"Figure 4 shows the curves on the 19 proteins: the ROC curve of DeepCoF-MCNN was above the curves of both published models at {r19} of the 18 inner false-positive rates of the grid, and its precision–recall curve at {p19} of the 18 recall levels."
for key in ("pub58", "pub19"):
    d = CV[key]; assert abs(sum(d["DeepCoF-MCNN"]["auroc_runs"]) / 3 - mu((M["DeepCoF-MCNN"] if key == "pub58" else SB["DeepCoF-MCNN"])["AUROC"])) < 6e-5 and abs(d["LBS-pLM"]["auroc_runs"][0] - float((EX["LBS-pLM (as it is)"] if key == "pub58" else SB["LBS-pLM (published)"])["AUROC"])) < 6e-5
cap3 = "**Figure 3. ROC curve (A) and precision–recall curve (B) of the pooled out-of-fold scores of DeepCoF-MCNN (mean of the curves of three training seeds) and of two published models (one run each) on the 58 proteins (dashed line, random level)**"
cap4 = "**Figure 4. ROC curve (A) and precision–recall curve (B) of the pooled scores of DeepCoF-MCNN (mean of the curves of three training seeds) and of two published models (one run each) on the 19 proteins that are in none of the lists of the LBS-pLM repository (dashed line, random level)**"
# keep the published block of restructure2 and add the explanations under its tables and the figures
pb = [l for l in L[a:b]]
i3 = next(i for i, l in enumerate(pb) if l.startswith("### 3.3 Comparison with published models")); pb = pb[i3:]
out3 = []
i = 0
while i < len(pb):
    l = pb[i]; out3.append(l)
    if l.startswith("| P2Rank (published) |"):
        first = not any(x.startswith("| P2Rank (published) |") for x in pb[:i])
        if first:
            out3 += ["", S("Results", ex6, "E029,E044"), "", "![Figure 3](figures/figure3_published_58.png)", "", cap3, "", S("Results", f3, "E045")]
        else:
            out3 += ["", S("Results", ex7, "E044,E019,E025"), "", "![Figure 4](figures/figure4_published_19.png)", "", cap4, "", S("Results", f4, "E045")]
    i += 1
blk3 = out3

L[a:b] = blk1 + blk2 + blk3
# remove the TODO line if it is still somewhere (it was in the old 3.1 block, now replaced)
assert not any(l.startswith("[[TODO: the text on the four declared") for l in L)

# ---------- explanations under the tables of the AURKA case ----------
k = [i for i, l in enumerate(L) if l.startswith("| 2028 | ")][0]
exh = [
    "In Table 8 each row is one training seed, and the column k gives the number of the 14 residues of the second pocket that are among the k residues with the highest scores of the 403 residues of the wild type of AURKA.",
    "The number expected by chance in a column is 14 × k / 403, and the average precision is the area under the precision–recall curve of the ranking of the 403 residues, with the 14 residues of the second pocket as the positive ones.",
    "A count above the number expected by chance means that the model puts more residues of the second pocket among its highest scores than a ranking at random would, and all five values of k are reported so that none is chosen after the scores are seen.",
]
L[k + 1:k + 1] = [""] + [S("Results", t, "E042,E035") for t in exh]
k = [i for i, l in enumerate(L) if l.startswith("| IBP | negative (decoy) | c1 |")][0]
exp = [
    "In Table 9 each row is one ligand in one condition: c0 is the ligand alone, and c1 is the ligand together with ADP, which Boltz-2 places without any constraint.",
    "The three numbers of a cell are the three samples of Boltz-2: the share of the contact residues of the ligand (heavy atoms within 4.0 Å) that lie in the 14 residues of the second pocket, and the interface confidence of the sample (ipTM).",
    "The column Placed applies the rule of the Methods, a share of at least 0.5 in at least two of the three samples; the rule was declared for the ligand alone, and the rows with ADP are given for reference.",
    "Five of the ligands occupy the second pocket in crystal structures, tozasertib is a ligand of the ATP pocket and ibuprofen is a decoy that is not known to bind AURKA.",
]
L[k + 1:k + 1] = [""] + [S("Results", t, "E042,E040") for t in exp]

# ---------- evidence E045, E031, E032 ----------
man = json.loads((MS / "source_manifest.json").read_text(encoding="utf-8"))
f_curves = RES / "curves_typeIV58_2026-11-29.json"
man["sources"].append({"authors": [], "confidentiality": "public", "evidence_id": "E045", "identifiers": {"doi": "", "isbn": "", "pmcid": "", "pmid": "", "url": ""},
                       "locator": f"boltz_direction/experiments/results/curves_typeIV58_2026-11-29.json (sha256 {sha(f_curves)}); tools/curves_typeIV58.py (server), checks/make_figures.py (figures 1 to 4)", "source_type": "other",
                       "title": "Project ROC and precision-recall curves of the pooled out-of-fold scores of the models, of the 19 settings of the multi-scale block and of the two published models", "verification": {"source_opened": False, "status": "unverified", "verified_by": "", "verified_on": ""}, "year": None})
for s in man["sources"]:
    if s["evidence_id"] in ("E031", "E032") and "2026-11-29" not in s["locator"]:
        s["locator"] += "; abstract read again in Europe PMC on 2026-11-29 for the sentences on non-mitotic functions, substrates, tumour associations and interacting proteins (introduction 1.3)"
(MS / "source_manifest.json").write_text(json.dumps(man, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

TAG.write_bytes("\n".join(L).encode("utf-8"))
w = csv.DictWriter(buf := io.StringIO(newline=""), fieldnames=csv.DictReader(io.StringIO(raw)).fieldnames, lineterminator="\r\n" if "\r\n" in raw else "\n")
w.writeheader(); w.writerows(rows)
(MS / "claims.csv").write_bytes(buf.getvalue().encode("utf-8"))
print("done; claims", len(rows))
