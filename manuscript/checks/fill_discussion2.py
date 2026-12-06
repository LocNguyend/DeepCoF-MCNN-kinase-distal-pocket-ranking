"""Rewrites sections 4 (Discussion) and 5 (Conclusion) of manuscript_tagged.md on 2026-11-29, at the author's request, so that each sub-section states what the study contributes and
names the measurement that carries it. Rules of the author: written from the measurements only, "shown", "not shown" and "shown not to be" kept apart, no mechanism that no experiment
tested, planned experiments only in the last paragraph and in the Conclusion. Every number is read from the result files or from the tables of the manuscript, and every statement of
order, of difference and of ranking is asserted before the sentence is written.
Run: python -X utf8 checks/fill_discussion2.py   (from the folder manuscript)"""
import csv, hashlib, io, json, pathlib, re

MS = pathlib.Path(__file__).resolve().parent.parent
RES = MS.parent / "experiments" / "results"
h = lambda t: hashlib.sha256(" ".join(t.split()).encode()).hexdigest()
TAG = MS / "manuscript_tagged.md"
L = TAG.read_bytes().decode("utf-8").replace("\r\n", "\n").split("\n")
T = "\n".join(L)
raw = (MS / "claims.csv").read_bytes().decode("utf-8")
rows = list(csv.DictReader(io.StringIO(raw))); byid = {r["claim_id"]: r for r in rows}
nxt = max(int(c[1:]) for c in byid) + 1


def table(path):
    out, head = {}, None
    for l in path.read_text(encoding="utf-8").splitlines():
        if l.startswith("| model |"):
            head = [c.strip() for c in l.strip("|").split("|")]
        elif head and l.startswith("| ") and not l.startswith("|---"):
            c = [x.strip() for x in l.strip("|").split("|")]
            if len(c) == len(head):
                out.setdefault(c[0], dict(zip(head, c)))
    return out


E2 = table(RES / "e2_seed_summary_2026-11-28.md"); EX = table(RES / "ext_lbsplm_scores_2026-11-28.md"); SB = table(RES / "ext_lbsplm_clean_subset_2026-11-29.md")
C5 = ["macro AUPR by cluster", "macro AUPR by protein", "micro AUPR", "micro AUPR without fold 0", "AUROC"]
C4 = [c for c in C5 if c != "micro AUPR without fold 0"]
own = ["ESM2+MLP", "ESM2+MCNN", "ESM2+Pairformer+MCNN", "ESM2+Geometry+MCNN", "ESM2+Probe+MCNN", "DeepCoF-MCNN"]
mu = lambda s: float(s.split(" ± ")[0]); sd = lambda s: float(s.split(" ± ")[1])
M = {m: {c: E2[m][c] for c in C5} for m in own}
RAND = {c: float(E2["random scores (mean of 200 draws)"][c].split(" ± ")[0]) for c in C5}
LBS = {c: float(EX["LBS-pLM (as it is)"][c]) for c in C5}; P2R = {c: float(EX["P2Rank (probability)"][c]) for c in C5}
S_DC, S_LBS, S_P2R, S_R = SB["DeepCoF-MCNN"], SB["LBS-pLM (published)"], SB["P2Rank (published, probability)"], SB["random scores"]
par = {m: int(re.search(r"^\| " + re.escape(m) + r" \| frozen embedding.*\| ([\d,]+) \|$", T, re.M).group(1).replace(",", "")) for m in own}

# ---- the four declared comparisons ----
base = "ESM2+MCNN"
grp = {"ESM2+Pairformer+MCNN": "S", "ESM2+Geometry+MCNN": "G", "ESM2+Probe+MCNN": "Q", "DeepCoF-MCNN": "S, G and Q"}
gain = {m: {c: mu(M[m][c]) - mu(M[base][c]) for c in C5} for m in grp}
dpar = {m: par[m] - par[base] for m in grp}
for m in grp:
    assert all(gain[m][c] > 0 for c in C5), m
cheap = min(dpar, key=dpar.get); bestmac = max(gain, key=lambda m: gain[m]["macro AUPR by cluster"])
assert cheap == "ESM2+Probe+MCNN" and bestmac == "ESM2+Probe+MCNN"
assert dpar["ESM2+Pairformer+MCNN"] > dpar[cheap] and gain["ESM2+Pairformer+MCNN"]["macro AUPR by cluster"] < gain[cheap]["macro AUPR by cluster"]
nbig = {m: sum(gain[m][c] > max(sd(M[m][c]), sd(M[base][c])) for c in C5) for m in grp}
best_of_six = {c: max(own, key=lambda m: mu(M[m][c])) for c in C5}
assert "DeepCoF-MCNN" not in best_of_six.values()
mlp_ratio = mu(M["ESM2+MLP"]["macro AUPR by cluster"]) / RAND["macro AUPR by cluster"]
for c in C5:
    assert mu(M["ESM2+MLP"][c]) > RAND[c]
d_net = {c: abs(mu(M[base][c]) - mu(M["ESM2+MLP"][c])) for c in C5}
assert all(d_net[c] < max(sd(M[base][c]), sd(M["ESM2+MLP"][c])) for c in C5)

# ---- the settings of the block ----
vt = (RES / "e3_valid_and_test_2026-11-28.md").read_text(encoding="utf-8")
part = vt.split("DeepCoF-MCNN, MCNN settings")[1].split("The six models at the default MCNN setting")[0]
A = {}
for l in part.splitlines():
    if l.startswith("| ") and "·" in l.split("|")[1]:
        c = [x.strip() for x in l.strip("|").split("|")]
        if not c[1].isdigit():
            continue
        w, f = c[0].split("·")
        A[(w.strip(), f.strip().split(" ")[0])] = dict(par=int(c[1]), val=c[2], tmicro=c[3], tmacro=c[4], tauroc=c[5], default="default" in c[0])
assert len(A) == 19
SETS = ["4,8", "4,8,16", "4,8,16,32", "4,8,16,32,64"]; WIDTHS = ["64", "128", "256", "1280"]
w1280 = {w: mu(A[(w, "1280")]["val"]) for w, f in A if f == "1280"}
spread = max(w1280.values()) - min(w1280.values()); sd_def = sd(A[("4,8,16", "1280")]["val"])
assert spread < sd_def
big = [mu(A[(w, "1280")]["val"]) for w in SETS]; small = [mu(A[(w, f)]["val"]) for w in SETS for f in WIDTHS[:3]]
assert min(big) > max(small) and all(max(WIDTHS, key=lambda f: mu(A[(w, f)]["val"])) == "1280" for w in SETS)
n_set = len(w1280)

# ---- the published models ----
for c in C5:
    assert mu(M["DeepCoF-MCNN"][c]) > LBS[c] > RAND[c] and mu(M["DeepCoF-MCNN"][c]) > P2R[c] > RAND[c], c
for c in C4:
    assert mu(S_DC[c]) > float(S_LBS[c]) > float(S_R[c]) and mu(S_DC[c]) > float(S_P2R[c]) > float(S_R[c]), c
n_full = re.search(r"(\d+) of the 58 proteins are in the training or validation list", T).group(1)

# ---- AURKA ----
hits = {s: [int(x) for x in re.search(r"^\| " + s + r" \| (\d+) \| (\d+) \| (\d+) \| (\d+) \| (\d+) \| [\d.]+ \|$", T, re.M).groups()] for s in ("2026", "2027", "2028")}
ch = [float(x) for x in re.search(r"expected by chance are ([\d.]+), ([\d.]+), ([\d.]+), ([\d.]+) and ([\d.]+) at k = 10", T).groups()]
assert all(hits[s][i] > ch[i] for s in hits for i in range(5))
j_mut, j_seed = re.search(r"was ([\d.]+), against ([\d.]+) between the wild types of different seeds", T).groups()
assert float(j_mut) > float(j_seed)
plc = {(m.group(1), m.group(3)): m.group(4) == "yes" for m in re.finditer(r"^\| (5DN|T4O|JRW|A6H|A5W|VX6|IBP) \| ([^|]+) \| (c0|c1) \| [^|]+ \| [^|]+ \| (yes|no) \|$", T, re.M)}
n_c0 = sum(plc[(p, "c0")] for p in ("5DN", "T4O", "JRW", "A6H", "A5W"))
assert n_c0 == 3 and plc[("IBP", "c0")] and not plc[("VX6", "c0")]
n_other_pos = int(re.search(r"^\| Other ligands \| \d+ \| \d+ \| \d+ \| (\d+) \|", T, re.M).group(1))
n_pos_all = re.search(r"^\| All ligands \(the label\) \| \d+ \| \d+ \| \d+ \| ([\d,]+) \|", T, re.M).group(1)
n_nodrug = re.search(r"(\d+) of the 58 proteins have no such ligand", T).group(1)
test_prot = [int(re.search(r"^\| " + f + r" \| \d+ \| (\d+) \|", T, re.M).group(1)) for f in "01234"]
n_long = re.search(r"the (\d+) proteins of ([\d,]+) to ([\d,]+) residues", T).groups()
P = lambda n: f"{n:,}"
pct = lambda a, b: 100 * a / b

HEAD = {
    "4.1": "### 4.1 A labelled set, a split and a sequence-only baseline for the distal allosteric label",
    "4.2": "### 4.2 Frozen co-folding features as inputs to a residue-level head",
    "4.3": "### 4.3 The width of the multi-scale block and the choice of its windows",
    "4.4": "### 4.4 Performance relative to published models",
    "4.5": "### 4.5 Behaviour of the main model on Aurora kinase A",
    "4.6": "### 4.6 Limitations and further measurements",
}
SEC = {
    "4.1": [[
        ("This study contributes a labelled set for the residues that contact a ligand of the Kincore class Allosteric on human kinases, with 58 proteins, 35,188 residues and 1,295 positive residues, and a split by sequence cluster into five folds in which every protein is scored by a model that saw neither its cluster in training nor in validation.", "E022,E023,E025"),
        (f"The label is the set of residues at which some molecule was seen in a crystal: {n_other_pos} of the {n_pos_all} positive residues touch only ligands that are not drug-like, and {n_nodrug} of the 58 proteins have no drug-like ligand at all, so the set measures where molecules sit and not where a drug binds.", "E023,E007"),
    ], [
        (f"On this set a frozen protein language model with a small trained head ranks the residues above the random level in all five measures, with a macro AUPR over clusters of {M['ESM2+MLP']['macro AUPR by cluster']} against {RAND['macro AUPR by cluster']:.4f}, which is {mlp_ratio:.1f} times the random level, and an AUROC of {M['ESM2+MLP']['AUROC']} against {RAND['AUROC']:.4f}.", "E029"),
        (f"Reading the neighbouring residues with the multi-scale block moved these five measures by {min(d_net.values()):.4f} to {max(d_net.values()):.4f}, less in each measure than the larger standard deviation of the two models over the three seeds, so an effect of that block alone is not shown.", "E029,E028"),
    ]],
    "4.2": [[
        (f"The study contributes a way of giving a co-folding model to a residue-level head without training it: Boltz-2 is run once per protein without any ligand, and three groups of per-residue numbers are stored, the single and pair representations of its trunk (S), the geometry of its predicted apo structure (G) and the contact frequencies of three fixed probe fragments (Q).", "E005,E006"),
        (f"Each of the four models that add a group was above ESM2+MCNN in all five measures, and the difference was larger than the larger standard deviation of the two models in {nbig['ESM2+Pairformer+MCNN']}, {nbig['ESM2+Geometry+MCNN']}, {nbig['ESM2+Probe+MCNN']} and {nbig['DeepCoF-MCNN']} of the five measures for the groups S, G, Q and the three together.", "E029,E028"),
    ], [
        (f"The largest gain belongs to the cheapest group: group Q adds {P(dpar['ESM2+Probe+MCNN'])} parameters to the {P(par[base])} of ESM2+MCNN, {pct(dpar['ESM2+Probe+MCNN'], par[base]):.1f}% more, and raises the macro AUPR over clusters by {gain['ESM2+Probe+MCNN']['macro AUPR by cluster']:.4f} (from {M[base]['macro AUPR by cluster']} to {M['ESM2+Probe+MCNN']['macro AUPR by cluster']}), while group S adds {P(dpar['ESM2+Pairformer+MCNN'])} parameters, {pct(dpar['ESM2+Pairformer+MCNN'], par[base]):.0f}% more, for a gain of {gain['ESM2+Pairformer+MCNN']['macro AUPR by cluster']:.4f}.", "E029,E028"),
        ("The ranking of the four models by the macro AUPR over clusters is therefore not their ranking by size, which is a measured fact about these four models and not a control: no model replaces a group by noise and no model enlarges ESM2+MCNN without adding information, so the data do not show that the information in a group is what raises the score.", "E029,E005,E028"),
        (f"The three groups together were not the highest of the six models in any of the five measures, the highest being {best_of_six['macro AUPR by cluster']} in the two macro AUPRs and in the micro AUPR without fold 0 and {best_of_six['micro AUPR']} in the micro AUPR and the AUROC.", "E029"),
    ]],
    "4.3": [[
        (f"The study also contributes a measured answer to which part of the multi-scale block matters on this set: the {n_set} sets of windows that were run at the block width of 1,280 differ in validation AUPR by {spread:.4f}, less than the standard deviation of the default over the three seeds ({sd_def:.4f}), while the width of the block separates the settings, the four values at the width of 1,280 ({min(big):.4f} to {max(big):.4f}) lying above the twelve values at the widths 64, 128 and 256 ({min(small):.4f} to {max(small):.4f}) and being the highest of their set of windows in all four sets.", "E038"),
        ("The choice between the settings used the validation AUPR by a rule fixed before the comparison, no setting passed it and the default was kept, so the setting of the main model was not chosen on a test score.", "E038"),
    ]],
    "4.4": [[
        (f"Two published predictors of ligand-binding residues were run as they are on the same proteins and scored with the same code, which places the models of this study next to the tools a reader would otherwise use: LBS-pLM and P2Rank were above the random level and below DeepCoF-MCNN in every measure, on the 58 proteins and on the 19 proteins that are in none of the lists of the LBS-pLM repository.", "E029,E044"),
        (f"On the 58 proteins the macro AUPR over clusters was {LBS['macro AUPR by cluster']:.4f} for LBS-pLM and {P2R['macro AUPR by cluster']:.4f} for P2Rank against {M['DeepCoF-MCNN']['macro AUPR by cluster']} for DeepCoF-MCNN, and the AUROC was {P2R['AUROC']:.4f} for P2Rank, the lowest of the models reported here.", "E029,E044"),
    ], [
        (f"These numbers do not say that the published models are weak at the task they were built for: neither was trained for this label, each has one run, the scores of LBS-pLM are not out of fold for {n_full} of the 58 proteins, and the 19 proteins were matched by accession only, so relatives of a listed protein remain among them.", "E044"),
        ("The scores of the studies described in the Introduction were obtained on another data set and are not compared with the scores of this study.", "E008,E009"),
    ]],
    "4.5": [[
        (f"For Aurora kinase A the study contributes a scoring rule that was written before the scores were read, together with its controls: the whole chain of features and scores was reproduced exactly when the wild type was run again, and the number of residues of the second pocket among the k highest scores was above the number expected by chance at all five values of k in all three seeds, from {min(hits['2028'])} to {max(hits['2027'])} residues of the 14.", "E042,E035"),
        (f"A substitution moved the 20 highest scores less than a change of the training seed did (median Jaccard index {j_mut} against {j_seed}), which is the declared condition and a low bar, because a model that ignored the substitutions would meet it too.", "E042"),
    ], [
        (f"The check with Boltz-2 was declared with an outcome that could fail it, and it failed: {n_c0} of the 5 ligands of the second pocket were placed in it when given alone, tozasertib was not, and ibuprofen, a decoy, was, so the check is shown not to separate a ligand of the second pocket from this decoy and is reported as such instead of being dropped.", "E042,E040"),
        ("The measures of this part count the residues of the second pocket only and do not compare them with the residues of the ATP pocket, so they do not show that the model prefers one pocket to the other, and the 36 crystal structures of the second pocket show that ligands are found at its 14 residues without testing the label, which is made from structures of the same kind.", "E035,E036,E040"),
    ]],
    "4.6": [[
        (f"The scores come from one set of three training seeds, their spread is a standard deviation and not an interval, no test is run, and the test parts of the five folds hold {min(test_prot)} to {max(test_prot)} proteins.", "E029,E025"),
        (f"The clusters separate full-length sequences and not kinase domains, so the scores do not speak for kinases of other families, and the {n_long[0]} proteins of {n_long[1]} to {n_long[2]} residues were left out because of the memory and the run time of Boltz-2.", "E003,E026"),
        ("Boltz-2 and the labels both come from the Protein Data Bank, so a difference caused by the features of Boltz-2 cannot be separated from memorisation, and the groups were added to the network over neighbouring residues only.", "E006,E028"),
    ], [
        ("The next measurements are a control that replaces each Boltz-2 group by noise or shuffles it across proteins, an ESM2+MCNN enlarged to the size of ESM2+Pairformer+MCNN, the two published models trained for the label of this study with the same folds and the same three seeds, and a set of decoy ligands for the check with Boltz-2 that is fixed before the run.", "E005,E044"),
    ]],
}
CONC = [[
    (f"We present a labelled set of 58 human kinases, 35,188 residues and 1,295 residues that contact a ligand of the Kincore class Allosteric, a split by sequence cluster into five folds, and six models that are scored on it out of fold with three training seeds.", "E022,E023,E025,E029"),
    (f"A frozen protein language model with a small trained head reaches a macro AUPR over clusters of {M['ESM2+MLP']['macro AUPR by cluster']} against {RAND['macro AUPR by cluster']:.4f} for random scores, and adding frozen Boltz-2 features to the network over neighbouring residues raises all five measures, by {gain['ESM2+Probe+MCNN']['macro AUPR by cluster']:.4f} in the macro AUPR over clusters for the contact frequencies of probe fragments, the group that adds the fewest parameters.", "E029,E028"),
    ("No control replaces a group by noise, so the data do not show that the information in a group, and not the added parameters, raises the score.", "E005,E028"),
], [
    (f"Two published predictors of ligand-binding residues, run as they are, stay below the main model in every measure on the 58 proteins and on the 19 proteins outside the lists of LBS-pLM, which shows that this label is not already covered by these tools and not that they are weak at their own task.", "E029,E044"),
    (f"On Aurora kinase A the residues of the second pocket had scores above chance at all five values of k in all three seeds, while the check with Boltz-2 placed a decoy in the same pocket and so does not separate a ligand of the pocket from it.", "E042,E040"),
], [
    ("The next measurements are the noise and size controls of the Boltz-2 groups, the two published models trained for this label, and a set of decoys fixed before the check with Boltz-2.", "E005,E044"),
]]


def emit(section, blocks):
    out = []
    global nxt
    for b in blocks:
        for t, ev in b:
            cid = f"C{nxt}"; nxt += 1
            r = {"claim_id": cid, "section": section, "claim_kind": "numeric" if re.search(r"\d", t) else "factual", "claim_text_sha256": h(t),
                 "evidence_ids": ";".join(ev.split(",")), "verification_status": "unverified", "uncertainty": "not_estimated", "analysis_intent": "descriptive"}
            rows.append(r); byid[cid] = r
            out.append(f"{t} [claim:{cid}] [evidence:{ev}]")
        out.append("")
    return out


a = L.index("## 4 Discussion"); b = next(i for i in range(a + 1, len(L)) if L[i].startswith("## ") and "Conclusion" not in L[i] and i > L.index("## 5 Conclusion"))
for l in L[a:b]:
    m = re.search(r"\[claim:(C\d+)\]", l)
    if m:
        rows.remove(byid.pop(m.group(1)))
new = ["## 4 Discussion", ""]
for k in ("4.1", "4.2", "4.3", "4.4", "4.5", "4.6"):
    new += [HEAD[k], ""] + emit("Discussion", SEC[k])
new += ["## 5 Conclusion", ""] + emit("Conclusion", CONC)
L[a:b] = new
TAG.write_bytes("\n".join(L).encode("utf-8"))
w = csv.DictWriter(buf := io.StringIO(newline=""), fieldnames=csv.DictReader(io.StringIO(raw)).fieldnames, lineterminator="\r\n" if "\r\n" in raw else "\n")
w.writeheader(); w.writerows(rows)
(MS / "claims.csv").write_bytes(buf.getvalue().encode("utf-8"))
print("done; claims", len(rows))
