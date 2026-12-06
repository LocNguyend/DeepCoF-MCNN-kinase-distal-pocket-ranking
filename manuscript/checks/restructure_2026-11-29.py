"""One-off edit of 2026-11-29 at the author's request (run once; the backups are in the scratchpad of the session).
1. The Abstract is cut to one short paragraph; the claims that left it are removed from claims.csv.
2. Numbered sub-headings in the Introduction, Methods and Results; academic heading names; the sections on the dataset and on the sequence clusters are merged.
3. A Methods subsection on the two published models (LBS-pLM, P2Rank) and a Results subsection with the comparison table of the 58 proteins; every number of this table and
   of its sentences is read from the result files (experiments/results/e2_seed_summary_2026-11-28.md and ext_lbsplm_scores_2026-11-28.md) and the order statements are asserted.
4. The tables of the AURKA case are renumbered (4 -> 5, 5 -> 6); evidence E043 (P2Rank paper, Crossref 2026-11-29) and E044 (the result files of the two published models); reference 15.
Run: python -X utf8 checks/restructure_2026-11-29.py   (from the folder manuscript)"""
import csv, hashlib, io, json, pathlib, re

MS = pathlib.Path(__file__).resolve().parent.parent
RES = MS.parent / "experiments" / "results"
h = lambda t: hashlib.sha256(" ".join(t.split()).encode()).hexdigest()
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()

TAG = MS / "manuscript_tagged.md"
text = TAG.read_bytes().decode("utf-8").replace("\r\n", "\n")
L = text.split("\n")

# ---------- claims.csv ----------
raw = (MS / "claims.csv").read_bytes().decode("utf-8")
rows = list(csv.DictReader(io.StringIO(raw)))
byid = {r["claim_id"]: r for r in rows}


def setrow(cid, section, kind, text_, ev, unc="not_estimated", intent="descriptive"):
    r = byid.get(cid)
    if r is None:
        r = {"claim_id": cid}; rows.append(r); byid[cid] = r
    r.update(section=section, claim_kind=kind, claim_text_sha256=h(text_), evidence_ids=";".join(ev.split(",")), verification_status="unverified",
             uncertainty=r.get("uncertainty", unc) if cid in ("C010",) else unc, analysis_intent=intent)


def dropclaims(ids):
    for c in ids:
        assert c in byid, c
        rows.remove(byid.pop(c))


def tagged(cid, t, ev): return f"{t} [claim:{cid}] [evidence:{ev}]"


def idx(cid):
    k = [i for i, l in enumerate(L) if f"[claim:{cid}]" in l]
    assert len(k) == 1, (cid, k)
    return k[0]


def body(cid): return re.sub(r" \[claim:C\d+\] \[evidence:[^\]]*\]\s*$", "", L[idx(cid)])


# ---------- numbers from the result files ----------
def table(path, key):
    out = {}
    head = None
    for l in path.read_text(encoding="utf-8").splitlines():
        if l.startswith("| model |"):
            head = [c.strip() for c in l.strip("|").split("|")]
        elif head and l.startswith("| ") and not l.startswith("|---"):
            c = [x.strip() for x in l.strip("|").split("|")]
            if len(c) == len(head):
                out.setdefault(c[0], dict(zip(head, c)))
    return out


E2 = table(RES / "e2_seed_summary_2026-11-28.md", "model")
EX = table(RES / "ext_lbsplm_scores_2026-11-28.md", "model")
COLS = ["macro AUPR by cluster", "macro AUPR by protein", "micro AUPR", "micro AUPR without fold 0", "AUROC"]
own = ["ESM2+MLP", "ESM2+MCNN", "ESM2+Pairformer+MCNN", "ESM2+Geometry+MCNN", "ESM2+Probe+MCNN", "DeepCoF-MCNN"]
M = {m: {c: E2[m][c] for c in COLS} for m in own}                       # "0.0861 ± 0.0033"
RAND = {c: E2["random scores (mean of 200 draws)"][c].split(" ± ")[0] for c in COLS}
LBS = {c: EX["LBS-pLM (as it is)"][c] for c in COLS}
P2R = {c: EX["P2Rank (probability)"][c] for c in COLS}
mean = lambda s: float(s.split(" ± ")[0])
sd = lambda s: float(s.split(" ± ")[1])
f = lambda c: {"LBS": float(LBS[c]), "P2R": float(P2R[c]), "R": float(RAND[c]), "MLP": mean(M["ESM2+MLP"][c]), "DC": mean(M["DeepCoF-MCNN"][c])}
for c in COLS:
    v = f(c)
    assert v["P2R"] < v["MLP"] and v["P2R"] > v["R"], c                  # P2Rank below ESM2+MLP and above random in all five measures
    assert v["DC"] > v["LBS"] > v["R"] and v["DC"] > v["P2R"], c         # DeepCoF-MCNN above both published models, both above random
assert f("macro AUPR by cluster")["LBS"] < f("macro AUPR by cluster")["MLP"] and f("macro AUPR by protein")["LBS"] < f("macro AUPR by protein")["MLP"]
assert all(f(c)["LBS"] > f(c)["MLP"] for c in ("micro AUPR", "micro AUPR without fold 0", "AUROC"))   # LBS-pLM above ESM2+MLP in micro AUPR and AUROC only

EXT = (RES / "ext_lbsplm_scores_2026-11-28.md").read_text(encoding="utf-8")
for must in ("P2Rank 2.5.1, profile alphafold", "windows of 1022 residues with a stride of 511", "four of the 58 are longer", "cloned 2026-11-28", "AURKA (O14965) is in none of the files"):
    assert must in EXT, must
n_full = re.search(r"full-train\.txt\): (\d+)", EXT).group(1)
n_unf = re.search(r"unfiltered-LIGYSIS/train\.txt: (\d+) of the 58", EXT).group(1)

# numbers kept from the AURKA sentences that earlier scripts wrote from the case files
c227 = re.search(r"held (\d+), (\d+) and (\d+) of the 14 residues.*?against ([\d.]+) expected by chance", body("C227"))
c229 = re.search(r"was ([\d.]+) in seed 2026, against ([\d.]+) between", body("C229"))
hits, chance, j_mut, j_seed = c227.groups()[:3], c227.group(4), c229.group(1), c229.group(2)
placed0 = [r for r in L if re.match(r"\| (5DN|T4O|JRW|A6H|A5W) \| positive \| c0 \|", r) and r.rstrip().endswith("| yes |")]
assert len(placed0) == 3, placed0

# ---------- 1. Abstract ----------
a = L.index("## Abstract"); i1 = L.index("## 1 Introduction")
A = [
    ("C001", "Abstract", "factual", "We rank the residues of human protein kinases that contact a ligand far from the ATP pocket, which Kincore labels Allosteric.", "E007"),
    ("C002", "Abstract", "numeric", "The data are 58 kinases with 35,188 residues, of which 1,295 (3.7%) are positive, divided by sequence cluster into five folds, so that every protein is scored by a model trained on other clusters.", "E022,E023,E007,E025,E003"),
    ("C004", "Abstract", "method", "The main model, DeepCoF-MCNN, combines frozen ESM-2 embeddings, a multi-scale convolutional network over neighbouring residues and three groups of frozen Boltz-2 features, and it is compared with five simpler models and with two published predictors of ligand-binding residues, LBS-pLM and P2Rank.", "E005,E028,E044"),
    ("C256", "Abstract", "numeric", f"On the 58 proteins the macro AUPR over clusters was {M['DeepCoF-MCNN']['macro AUPR by cluster']} for DeepCoF-MCNN, {M['ESM2+MCNN']['macro AUPR by cluster']} for ESM2+MCNN, {LBS['macro AUPR by cluster']} for LBS-pLM, {P2R['macro AUPR by cluster']} for P2Rank and {RAND['macro AUPR by cluster']} for random scores.", "E029,E044"),
    ("C227", "Abstract", "numeric", f"In Aurora kinase A (AURKA), a kinase with a second ligand pocket of 14 residues, the 10 highest scores of three training seeds held {hits[0]}, {hits[1]} and {hits[2]} of these residues, against {chance} expected by chance.", "E042"),
    ("C229", "Abstract", "numeric", f"For its 16 mutant forms the median Jaccard index between the 20 highest scores of a form and of the wild type was {j_mut}, against {j_seed} between the wild types of different seeds.", "E042"),
    ("C231", "Abstract", "numeric", "In a check with Boltz-2, 3 of the 5 ligands of the second pocket were placed in it when given alone, but so was ibuprofen, a decoy, so the check does not separate the two kinds of ligand.", "E042"),
    ("C009", "Abstract", "factual", "A positive residue means only that some molecule sat there in a crystal.", "E001,E007"),
    ("C010", "Abstract", "factual", "Boltz-2 and our labels both come from the Protein Data Bank, so memorisation cannot be excluded.", "E006"),
    ("C151", "Abstract", "method", "AURKA is one protein, so the case is not an estimate for kinases in general.", "E035"),
]
dropclaims(["C184", "C006", "C146", "C147", "C230", "C007", "C105", "C008", "C133", "C134", "C135", "C136", "C137", "C138", "C139", "C211"])
slot = [l for l in L[a:i1] if l.startswith("**[Slot 3")]
assert len(slot) == 1
for cid, sec, kind, t, ev in A:
    setrow(cid, sec, kind, t, ev, intent="not_applicable" if kind in ("factual", "method") else "descriptive")
newabs = ["## Abstract", ""] + [tagged(c, t, ev) for c, _, _, t, ev in A] + slot + [""]
L[a:i1] = newabs

# ---------- 2. headings ----------
def sub(old, new):
    k = [i for i, l in enumerate(L) if l == old]
    assert len(k) == 1, old
    L[k[0]] = new


def before(first_line_start, heading):
    k = [i for i, l in enumerate(L) if l.startswith(first_line_start)]
    assert len(k) == 1, first_line_start
    L[k[0]:k[0]] = [heading, ""]


before("Kincore assigns each protein kinase chain", "### 1.1 Kinase ligand classes and prediction of their contact residues")
before("Co-folding models show a gap", "### 1.2 Co-folding models and their frozen features")
before("Aurora kinase A (AURKA) is a serine", "### 1.3 Aurora kinase A as a test case")
before("We ask three questions", "### 1.4 Aims and study design")
sub("### Source of the labels", "### 2.1 Data sources and ligand selection")
sub("### Residue labels and merging by protein", "### 2.2 Dataset construction and sequence-cluster cross-validation")
k = L.index("### Sequence clusters and folds"); del L[k]
sub("### Sequence embedding and the sequence-only model", "### 2.3 Protein language model embeddings and the sequence-only baseline")
sub("### Boltz-2 and its combination with ESM-2", "### 2.4 Frozen Boltz-2 features and their combination with ESM-2")
sub("### Boltz-2 feature groups", "### 2.5 Definition of the Boltz-2 feature groups S, G and Q")
sub("### Network over neighbouring residues and models with Boltz-2 features", "### 2.6 Network architecture and model variants")
sub("### Scores and declared comparisons", "### 2.7 Evaluation metrics and declared comparisons")
sub("### AURKA case", "### 2.9 Case study design: Aurora kinase A")
sub("### Software and hardware", "### 2.10 Implementation and computing environment")
sub("### Controls of the AURKA case", "### 3.2 Reproducibility controls for the AURKA case")
sub("### Ranking of the second pocket in the wild type", "### 3.3 Scores of the second-pocket residues in wild-type AURKA")
sub("### Mutant forms of AURKA", "### 3.4 Effect of substitutions in the mutant forms of AURKA")
sub("### Placement of seven ligands by Boltz-2", "### 3.5 Co-folding of seven ligands with AURKA")

# ---------- 3. new claims ----------
# Introduction, last paragraph
EV44 = "E029,E044"
t271 = "We also place the scores of two published predictors of ligand-binding residues, the fine-tuned ESM-2 of the two studies above (LBS-pLM) and P2Rank, next to those of the six models, as an exploratory comparison."
i = idx("C161")
L.insert(i + 1, tagged("C271", t271, "E044,E005")); setrow("C271", "Introduction", "method", t271, "E044,E005", intent="not_applicable")

# Methods 2.8
M8 = [
    ("C264", "Two published predictors of ligand-binding residues were scored on the same 58 proteins and with the same measures as the six models, and they were run as they are, so no model of this subsection is trained, tuned or chosen here.", "E044"),
    ("C265", "LBS-pLM is the ESM-2 model with 650 million parameters that the two studies of the Introduction fine-tuned on ligand-binding residues of the LIGYSIS data set, and we ran the code and the released weights of its repository (cloned on 2026-11-28) with the full UniProt sequence of each protein as input.", "E008,E009,E044"),
    ("C266", "A sequence longer than 1,022 residues was read in windows of 1,022 residues with a stride of 511 residues and the score of a residue is the mean over the windows that cover it, because the repository does not say what to do with a longer chain and four of the 58 proteins are longer.", "E044"),
    ("C267", f"The repository lists the training and validation proteins of its data sets but does not say which file trained the released weights: {n_full} of the 58 proteins are in the training or validation list of the filtered LIGYSIS data set and {n_unf} are in the training list of the unfiltered one, and AURKA is in none of the lists, so the scores of LBS-pLM are not out of fold for these proteins.", "E044"),
    ("C268", "P2Rank is a machine-learning tool that predicts ligand-binding sites from a protein structure; version 2.5.1 with the profile alphafold was run on the apo structures that Boltz-2 predicted for the 58 proteins (the structures of group G, with the confidence of Boltz-2 in the B-factor column), and the score of a residue is the probability column of its residue table.", "E043,E044"),
    ("C269", "P2Rank was trained by its authors on other data, its overlap with the 58 proteins was not analysed, and it reads a predicted structure and not an experimental one.", "E044"),
    ("C270", "Neither model was trained for the label of this study, so the comparison shows how a general predictor of ligand-binding residues ranks the residues of this label and not how well it could rank them when trained for it.", "E044,E005"),
]
k = L.index("### 2.9 Case study design: Aurora kinase A")
blk = ["### 2.8 Published models used for comparison", ""] + [tagged(c, t, ev) for c, t, ev in M8[:4]] + [""] + [tagged(c, t, ev) for c, t, ev in M8[4:]] + [""]
L[k:k] = blk
for c, t, ev in M8:
    setrow(c, "Methods", "method", t, ev, intent="not_applicable")

# Results 3.1
def row(name, v, seeds):
    return f"| {name} | {seeds} | " + " | ".join(v[c] for c in COLS) + " |"


tbl = ["| Model | Runs | Macro AUPR over clusters | Macro AUPR over proteins | Micro AUPR | Micro AUPR without fold 0 | AUROC |", "|---|---:|---:|---:|---:|---:|---:|"]
tbl += [row(m, M[m], "3 seeds") for m in own] + [row("LBS-pLM (published)", LBS, "1"), row("P2Rank (published)", P2R, "1"), row("Random scores", RAND, "200 draws")]
v = lambda c: f(c)
R = [
    ("C257", "Table 4 gives the macro AUPR over clusters, the macro AUPR over proteins, the micro AUPR, the micro AUPR without fold 0 and the AUROC of the six models, of the two published models and of random scores on the 58 proteins.", "E029,E044"),
    ("C258", "The six models were scored out of fold and the two published models were run as they are, with no training here, so the scores of LBS-pLM are not out of fold for the proteins that are in its lists (Methods).", "E029,E044"),
    ("C259", f"The macro AUPR over clusters was {LBS['macro AUPR by cluster']} for LBS-pLM and {P2R['macro AUPR by cluster']} for P2Rank, which is below the {M['ESM2+MLP']['macro AUPR by cluster']} of ESM2+MLP and the {M['DeepCoF-MCNN']['macro AUPR by cluster']} of DeepCoF-MCNN and above the random level of {RAND['macro AUPR by cluster']}.", "E029,E044"),
    ("C260", f"The micro AUPR was {LBS['micro AUPR']} for LBS-pLM and {P2R['micro AUPR']} for P2Rank, against {M['ESM2+MLP']['micro AUPR']} for ESM2+MLP, {M['DeepCoF-MCNN']['micro AUPR']} for DeepCoF-MCNN and {RAND['micro AUPR']} for random scores.", "E029,E044"),
    ("C261", f"The AUROC was {LBS['AUROC']} for LBS-pLM and {P2R['AUROC']} for P2Rank, against {M['ESM2+MLP']['AUROC']} for ESM2+MLP, {M['DeepCoF-MCNN']['AUROC']} for DeepCoF-MCNN and {RAND['AUROC']} for random scores.", "E029,E044"),
    ("C262", "LBS-pLM was above the mean of ESM2+MLP in the two micro AUPRs and in the AUROC and below it in the two macro AUPRs, and DeepCoF-MCNN was above LBS-pLM and P2Rank in all five measures.", "E029,E044"),
    ("C263", "P2Rank was below the mean of ESM2+MLP in all five measures and above random scores in all five.", "E029,E044"),
    ("C272", "These comparisons with the published models are exploratory: no test is run, each published model has one run, and neither was trained for the label of this study.", "E044,E005"),
]
cap = "**Table 4. Comparison of the six models, two published models and random scores evaluated by AUPR and AUROC on the 58 proteins (mean ± standard deviation over three training seeds for the six models; one run for each published model)**"
todo = "[[TODO: the text on the four declared comparisons among the six models and on the choice of the settings of the network is not drafted yet.]]"
k = L.index("[[TODO: the Results of the six models on the 58 proteins and the choice of the settings of the network are not drafted yet; this section holds only the AURKA case.]]")
L[k:k + 1] = ["### 3.1 Comparison of the models on the 58 proteins", "", tagged(*R[0][:1], R[0][1], R[0][2]), "", cap, ""] + tbl + [""] + \
             [tagged(c, t, ev) for c, t, ev in R[1:]] + ["", todo]
for c, t, ev in R:
    setrow(c, "Results", "numeric", t, ev)

# tables of the AURKA case: 4 -> 5, 5 -> 6 (the new table 4 is first mentioned in 3.1)
for cid, old, new in (("C247", "Table 5 gives", "Table 6 gives"), ("C237", "Table 4 gives", "Table 5 gives")):
    i = idx(cid); assert L[i].startswith(old); L[i] = new + L[i][len(old):]
    setrow(cid, "Results", "numeric", body(cid), re.search(r"\[evidence:([^\]]*)\]", L[i]).group(1))
for old, new in (("**Table 5. Placement", "**Table 6. Placement"), ("**Table 4. Residues of the second pocket", "**Table 5. Residues of the second pocket")):
    k = [i for i, l in enumerate(L) if l.startswith(old)]; assert len(k) == 1; L[k[0]] = new + L[k[0]][len(old):]

# ---------- 4. reference 15, manifest ----------
ref15 = "15. Krivák R, Hoksza D. P2Rank: machine learning based tool for rapid and accurate prediction of ligand binding sites from protein structure. Journal of Cheminformatics. 2018. doi:10.1186/s13321-018-0285-8"
last = max(i for i, l in enumerate(L) if re.match(r"^14\. ", l)); assert not any(l.startswith("15. ") for l in L)
L.insert(last + 1, ref15)
man = json.loads((MS / "source_manifest.json").read_text(encoding="utf-8"))
man["sources"] += [
    {"authors": ["Radoslav Krivák", "David Hoksza"], "confidentiality": "public", "evidence_id": "E043", "identifiers": {"doi": "10.1186/s13321-018-0285-8", "isbn": "", "pmcid": "", "pmid": "", "url": ""},
     "locator": "Title, authors, journal and year matched in Crossref on 2026-11-29; abstract and full text not read", "source_type": "journal_article",
     "title": "P2Rank: machine learning based tool for rapid and accurate prediction of ligand binding sites from protein structure", "verification": {"source_opened": False, "status": "unverified", "verified_by": "", "verified_on": ""}, "year": 2018},
    {"authors": [], "confidentiality": "public", "evidence_id": "E044", "identifiers": {"doi": "", "isbn": "", "pmcid": "", "pmid": "", "url": ""},
     "locator": "boltz_direction/experiments/results/: ext_lbsplm_scores_2026-11-28.md (sha256 " + sha(RES / "ext_lbsplm_scores_2026-11-28.md") + "); tools/ext_lbsplm_predict.py, tools/ext_p2rank_to_pred.py, tools/e1_score_typeIV58.py; the training-overlap lists are those printed in that file",
     "source_type": "other", "title": "Project scores of two published predictors, LBS-pLM and P2Rank, run as they are on the 58 proteins", "verification": {"source_opened": False, "status": "unverified", "verified_by": "", "verified_on": ""}, "year": None},
]
(MS / "source_manifest.json").write_text(json.dumps(man, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

# ---------- write ----------
TAG.write_bytes("\n".join(L).encode("utf-8"))
out = io.StringIO(newline=""); w = csv.DictWriter(out, fieldnames=list(csv.DictReader(io.StringIO(raw)).fieldnames), lineterminator="\r\n" if "\r\n" in raw else "\n")
w.writeheader(); w.writerows(rows)
(MS / "claims.csv").write_bytes(out.getvalue().encode("utf-8"))
print("done; claims", len(rows))
