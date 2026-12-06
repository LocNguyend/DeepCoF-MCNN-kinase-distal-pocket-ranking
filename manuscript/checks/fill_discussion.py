"""Writes the Discussion (section 4) of manuscript_tagged.md, 2026-11-29, at the author's request (run once; backups in the scratchpad of the session).
Rules of the author (user_style_preferences.md): written as an analyst from the measurements only; 'shown', 'not shown' and 'shown not to be' kept apart; no reason or mechanism that no experiment tested;
the declared comparisons first, then the probes, the published models, the case; planned experiments only in the last paragraph.
Every number is read from the result files or from the tables and sentences already in the manuscript; every order statement is asserted before the sentence is written.
Run: python -X utf8 checks/fill_discussion.py   (from the folder manuscript)"""
import csv, hashlib, io, pathlib, re

MS = pathlib.Path(__file__).resolve().parent.parent
RES = MS.parent / "experiments" / "results"
h = lambda t: hashlib.sha256(" ".join(t.split()).encode()).hexdigest()
TAG = MS / "manuscript_tagged.md"
L = TAG.read_bytes().decode("utf-8").replace("\r\n", "\n").split("\n")
TEXT = "\n".join(L)
raw = (MS / "claims.csv").read_bytes().decode("utf-8")
rows = list(csv.DictReader(io.StringIO(raw))); byid = {r["claim_id"]: r for r in rows}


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
NAME = {"macro AUPR by cluster": "macro AUPR over clusters", "macro AUPR by protein": "macro AUPR over proteins", "micro AUPR": "micro AUPR", "micro AUPR without fold 0": "micro AUPR without fold 0", "AUROC": "AUROC"}
own = ["ESM2+MLP", "ESM2+MCNN", "ESM2+Pairformer+MCNN", "ESM2+Geometry+MCNN", "ESM2+Probe+MCNN", "DeepCoF-MCNN"]
mu = lambda s: float(s.split(" ± ")[0]); sd = lambda s: float(s.split(" ± ")[1])
M = {m: {c: E2[m][c] for c in C5} for m in own}
RAND = {c: float(E2["random scores (mean of 200 draws)"][c].split(" ± ")[0]) for c in C5}
LBS = {c: float(EX["LBS-pLM (as it is)"][c]) for c in C5}; P2R = {c: float(EX["P2Rank (probability)"][c]) for c in C5}
C4 = ["macro AUPR by cluster", "macro AUPR by protein", "micro AUPR", "AUROC"]
S_DC, S_LBS, S_P2R, S_R = SB["DeepCoF-MCNN"], SB["LBS-pLM (published)"], SB["P2Rank (published, probability)"], SB["random scores"]

# ---------- numbers taken from the manuscript text itself ----------
params = {m: int(re.search(r"^\| " + re.escape(m) + r" \| frozen embedding.*\| ([\d,]+) \|$", TEXT, re.M).group(1).replace(",", "")) for m in own}
test_prot = [int(re.search(r"^\| " + f + r" \| \d+ \| (\d+) \|", TEXT, re.M).group(1)) for f in "01234"]
n_other_pos = int(re.search(r"^\| Other ligands \| \d+ \| \d+ \| \d+ \| (\d+) \|", TEXT, re.M).group(1))
n_pos_all = re.search(r"^\| All ligands \(the label\) \| \d+ \| \d+ \| \d+ \| ([\d,]+) \|", TEXT, re.M).group(1)
n_nodrug = re.search(r"(\d+) of the 58 proteins have no such ligand", TEXT).group(1)
n_long = re.search(r"the (\d+) proteins of ([\d,]+) to ([\d,]+) residues", TEXT).groups()
n_full = re.search(r"(\d+) of the 58 proteins are in the training or validation list", TEXT).group(1)
j_mut, j_seed = re.search(r"was ([\d.]+), against ([\d.]+) between the wild types of different seeds", TEXT).groups()
pos203 = re.search(r"substituted residue in the second pocket \(position (\d+)\)", TEXT).group(1)
hits = {}
for s in ("2026", "2027", "2028"):
    m = re.search(r"^\| " + s + r" \| (\d+) \| (\d+) \| (\d+) \| (\d+) \| (\d+) \| ([\d.]+) \|$", TEXT, re.M); hits[s] = [int(x) for x in m.groups()[:5]] + [float(m.group(6))]
ch = re.search(r"expected by chance are ([\d.]+), ([\d.]+), ([\d.]+), ([\d.]+) and ([\d.]+) at k = 10, 15, 20, 30 and 50, and the random level of the average precision is ([\d.]+)\.", TEXT)
chance = [float(x) for x in ch.groups()]
plc = {}
for m in re.finditer(r"^\| (5DN|T4O|JRW|A6H|A5W|VX6|IBP) \| ([^|]+) \| (c0|c1) \| [^|]+ \| [^|]+ \| (yes|no) \|$", TEXT, re.M):
    plc[(m.group(1), m.group(3))] = m.group(4) == "yes"
pos = ["5DN", "T4O", "JRW", "A6H", "A5W"]
n_c0, n_c1 = sum(plc[(p, "c0")] for p in pos), sum(plc[(p, "c1")] for p in pos)

# ---------- assertions behind the order statements ----------
for c in C5:
    assert mu(M["ESM2+MLP"][c]) > RAND[c], c
d_net = {c: abs(mu(M["ESM2+MCNN"][c]) - mu(M["ESM2+MLP"][c])) for c in C5}
assert all(d_net[c] < max(sd(M["ESM2+MCNN"][c]), sd(M["ESM2+MLP"][c])) for c in C5)
withg = [m for m in own if m not in ("ESM2+MLP", "ESM2+MCNN")]
nbig = {}
for m in withg:
    assert all(mu(M[m][c]) > mu(M["ESM2+MCNN"][c]) for c in C5), m
    nbig[m] = sum(mu(M[m][c]) - mu(M["ESM2+MCNN"][c]) > max(sd(M[m][c]), sd(M["ESM2+MCNN"][c])) for c in C5)
best = {c: max(own, key=lambda m: mu(M[m][c])) for c in C5}
assert "DeepCoF-MCNN" not in best.values()
assert best["macro AUPR by cluster"] == best["macro AUPR by protein"] == best["micro AUPR without fold 0"] == "ESM2+Probe+MCNN" and best["micro AUPR"] == best["AUROC"] == "ESM2+Pairformer+MCNN"
for c in C5:
    assert mu(M["DeepCoF-MCNN"][c]) > LBS[c] > RAND[c] and mu(M["DeepCoF-MCNN"][c]) > P2R[c] > RAND[c], c
for c in C4:
    assert mu(S_DC[c]) > float(S_LBS[c]) > float(S_R[c]) and mu(S_DC[c]) > float(S_P2R[c]) > float(S_R[c]), c
ks = (10, 15, 20, 30, 50)
assert all(hits[s][i] > chance[i] for s in hits for i in range(5)) and all(hits[s][5] > chance[5] for s in hits)
assert (n_c0, n_c1) == (3, 5) and plc[("IBP", "c0")] and plc[("IBP", "c1")] and not plc[("VX6", "c0")] and not plc[("VX6", "c1")]
assert min(test_prot) == 7 and max(test_prot) == 15
k10 = [hits[s][0] for s in hits]

dmin, dmax = min(d_net.values()), max(d_net.values())
f4 = lambda x: f"{x:.4f}"
pr = [params[m] for m in withg]
P = lambda n: f"{n:,}"
HEAD = {
    "4.1": "### 4.1 Sequence-only ranking and the network over neighbouring residues",
    "4.2": "### 4.2 Contribution of the frozen Boltz-2 feature groups",
    "4.3": "### 4.3 Performance relative to published models",
    "4.4": "### 4.4 Behaviour of the main model on Aurora kinase A",
    "4.5": "### 4.5 Limitations and further measurements",
}
S = {  # id: (section, kind, text, evidence)
    "4.1": [
        ("C284", f"ESM2+MLP, which scores each residue alone from frozen ESM-2 embeddings, was above the random level in all five measures, with a macro AUPR over clusters of {M['ESM2+MLP']['macro AUPR by cluster']} against {RAND['macro AUPR by cluster']:.4f} and an AUROC of {M['ESM2+MLP']['AUROC']} against {RAND['AUROC']:.4f}.", "E029"),
        ("C285", f"The network over neighbouring residues changed the five measures of ESM2+MLP by {dmin:.4f} to {dmax:.4f}, and in each measure the change was smaller than the larger standard deviation of the two models, so no effect of this network is shown.", "E029,E028"),
    ],
    "4.2": [
        ("C286", f"ESM2+Pairformer+MCNN, ESM2+Geometry+MCNN, ESM2+Probe+MCNN and DeepCoF-MCNN were each above ESM2+MCNN in all five measures, and the difference was larger than the larger standard deviation of the two models in {nbig['ESM2+Pairformer+MCNN']}, {nbig['ESM2+Geometry+MCNN']}, {nbig['ESM2+Probe+MCNN']} and {nbig['DeepCoF-MCNN']} of the five measures, respectively.", "E029,E028"),
        ("C287", f"The highest macro AUPR over clusters, macro AUPR over proteins and micro AUPR without fold 0 belonged to ESM2+Probe+MCNN ({M['ESM2+Probe+MCNN']['macro AUPR by cluster']}, {M['ESM2+Probe+MCNN']['macro AUPR by protein']} and {M['ESM2+Probe+MCNN']['micro AUPR without fold 0']}), and the highest micro AUPR and AUROC to ESM2+Pairformer+MCNN ({M['ESM2+Pairformer+MCNN']['micro AUPR']} and {M['ESM2+Pairformer+MCNN']['AUROC']}); DeepCoF-MCNN, which has the three groups, was the highest of the six models in none of the five measures.", "E029"),
        ("C288", f"The four models with a group have {P(min(pr))} to {P(max(pr))} parameters against {P(params['ESM2+MCNN'])} for ESM2+MCNN, and no control replaces a group by noise or shuffles it, so the data do not show that a difference comes from the information in a group and not from the added parameters.", "E005,E028"),
    ],
    "4.3": [
        ("C289", "LBS-pLM and P2Rank were above the random level and below DeepCoF-MCNN in every measure on the 58 proteins and on the 19 proteins that are in none of the lists of the LBS-pLM repository.", "E029,E044"),
        ("C290", f"The scores of LBS-pLM are not out of fold for {n_full} of the 58 proteins, the 19 proteins were matched by accession only, and neither published model was trained for the label of this study, so the comparison does not show how they would rank the residues of this label when trained for it.", "E044"),
        ("C291", "The scores of the studies described in the Introduction were obtained on another data set and are not compared with the scores of Table 4.", "E008,E009"),
    ],
    "4.4": [
        ("C292", f"In the wild type of AURKA the number of residues of the second pocket among the k highest scores was above the number expected by chance at all five values of k in all three seeds, and the number among the 10 highest scores differed between seeds, from {min(k10)} to {max(k10)}.", "E042"),
        ("C293", "The measures of the case count the residues of the second pocket only and do not compare them with the residues of the ATP pocket, so the case does not show that the model separates the two pockets.", "E035,E042"),
        ("C294", f"A substitution moved the 20 highest scores of the wild type less than a change of the training seed did (median Jaccard index {j_mut} against {j_seed}), and this does not show that the scores are right, because a model that ignored the substitutions would meet the same condition.", "E042"),
        ("C295", f"Only one form has a substituted residue in the second pocket (position {pos203}), so the case does not show an effect of a substitution inside the pocket.", "E042"),
        ("C296", f"In the check with Boltz-2, {n_c0} of the 5 ligands of the second pocket were placed in it when given alone and all {n_c1} together with ADP, tozasertib, a ligand of the ATP pocket, was not placed in it in either condition, and ibuprofen, a decoy, was placed in it in both, so the check is shown not to separate a ligand of the second pocket from this decoy.", "E042,E040"),
        ("C297", "The check is a test of geometric plausibility and not independent evidence, because Boltz-2 also gives the groups S, G and Q of DeepCoF-MCNN, and the 36 crystal structures of the second pocket show that ligands are found at its 14 residues but do not test the label, which is made from structures of the same kind.", "E040,E035,E036"),
        ("C298", "For the third question the data show that DeepCoF-MCNN gave the residues of the second pocket scores above chance in AURKA, and they do not show that a ligand binds there, nor that the model prefers the second pocket to the ATP pocket.", "E042,E035"),
    ],
    "4.5": [
        ("C299", f"The scores come from one set of three training seeds, their spread is a standard deviation and not an interval, no test is run, and the test parts of the five folds hold {min(test_prot)} to {max(test_prot)} proteins.", "E029,E025"),
        ("C300", f"A positive residue means that some molecule sat there in a crystal: {n_other_pos} of the {n_pos_all} positive residues touch only ligands that are not drug-like, and {n_nodrug} of the 58 proteins have no drug-like ligand.", "E023,E007"),
        ("C301", f"The clusters separate full-length sequences and not kinase domains, so the scores do not speak for kinases of other families, and the {n_long[0]} proteins of {n_long[1]} to {n_long[2]} residues were not run.", "E003,E026"),
        ("C302", "Boltz-2 and the labels both come from the Protein Data Bank, so a difference caused by the features of Boltz-2 cannot be separated from memorisation, and the groups were added to the network over neighbouring residues only.", "E006,E028"),
        ("C303", "The next measurements are a control that replaces each Boltz-2 group by noise or shuffles it across proteins, an ESM2+MCNN enlarged to the size of ESM2+Pairformer+MCNN, the two published models trained for the label of this study with the same folds and three seeds, and a set of decoy ligands for the check with Boltz-2 that is fixed before the run.", "E005,E044"),
    ],
}
para = {"4.1": [2], "4.2": [3], "4.3": [3], "4.4": [2, 2, 3], "4.5": [3, 2]}   # sentences per paragraph
out = ["## 4 Discussion", ""]
for sec in ("4.1", "4.2", "4.3", "4.4", "4.5"):
    out += [HEAD[sec], ""]
    items = S[sec]; i = 0
    for n in para[sec]:
        for cid, t, ev in items[i:i + n]:
            out.append(f"{t} [claim:{cid}] [evidence:{ev}]")
        out.append(""); i += n
    assert i == len(items), sec
    for cid, t, ev in items:
        r = byid.get(cid)
        if r is None:
            r = {"claim_id": cid}; rows.append(r); byid[cid] = r
        r.update(section="Discussion", claim_kind="numeric" if re.search(r"\d", t) else "factual", claim_text_sha256=h(t), evidence_ids=";".join(ev.split(",")), verification_status="unverified", uncertainty="not_estimated", analysis_intent="descriptive")
a = L.index("## 4 Discussion"); b = L.index("## 5 Conclusion")
assert L[a + 1:b] == ["", "[[TODO: not drafted.]]", ""]
L[a:b] = out
TAG.write_bytes("\n".join(L).encode("utf-8"))
w = csv.DictWriter(buf := io.StringIO(newline=""), fieldnames=csv.DictReader(io.StringIO(raw)).fieldnames, lineterminator="\r\n" if "\r\n" in raw else "\n")
w.writeheader(); w.writerows(rows)
(MS / "claims.csv").write_bytes(buf.getvalue().encode("utf-8"))
print("done; claims", len(rows))
