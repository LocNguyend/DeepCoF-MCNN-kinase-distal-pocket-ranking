"""Applies the points of review_q2/review_report.md that need no new model run: the wording points (m1 to m8), the second
operating point of the curves (m9, read from experiments/results/curves_typeIV58_2026-11-29.json), the test nuance of the
block width (M3 part i) and the note that three of the five measures are computed on pooled residues.

The points that need a run on the server (M2 bootstrap, M4 shuffle and size controls, M5 count of labelled residues in the
k highest scores, M6 subset at the level of the cluster, M7 drug-like label) are not applied here.

Run once: python -X utf8 checks/apply_review_q2.py   (from the folder manuscript)
"""
import csv, hashlib, json, pathlib, re, shutil

MS = pathlib.Path(__file__).resolve().parent.parent
TAG, CSVF = MS / "manuscript_tagged.md", MS / "claims.csv"
BAK = MS / "checks" / "bak_apply_review_q2"
BAK.mkdir(exist_ok=True)
for f in (TAG, CSVF):
    shutil.copy2(f, BAK / f.name)

CLAIM = re.compile(r"\[claim:(C[0-9]{3,8})\]")
EVID = re.compile(r"\[evidence:((?:E[0-9]{3,8})(?:,E[0-9]{3,8})*)\]")
CITE = re.compile(r"\[@(E[0-9]{3,8})\]")
hash_line = lambda l: hashlib.sha256(" ".join(CITE.sub("", EVID.sub("", CLAIM.sub("", l))).split()).encode("utf-8")).hexdigest()

# the numbers of the second operating point, read from the stored curves
D = json.loads((MS.parent / "experiments" / "results" / "curves_typeIV58_2026-11-29.json").read_text(encoding="utf-8"))
i10 = D["recall"].index(0.1)
pr = lambda d, m: d[m]["pr"][i10]
m6 = {m: pr(D["models"], m) for m in D["models"]}
w1280 = {k: pr(D["ablation"], k) for k in D["ablation"] if k.endswith("· 1280")}
wid = {k: pr(D["ablation"], k) for k in D["ablation"] if k.startswith("4,8,16 ·")}
DEF = "4,8,16 · 1280"
assert min(w1280, key=w1280.get) == DEF, "the default is no longer the lowest of the seven at a recall of 0.10"
assert m6["ESM2+Probe+MCNN"] > m6["DeepCoF-MCNN"] > m6["ESM2+MLP"]
f4 = lambda x: f"{x:.4f}"

EDITS = [
    # m4: the Abstract gave the condition of the ligand alone without naming it
    ("""In a check with Boltz-2, 3 of the 5 ligands of the second pocket were placed in it, but so was a decoy, ibuprofen. [claim:C231]""",
     """In a check with Boltz-2, 3 of the 5 ligands of the second pocket were placed in it when each was given alone, and all 5 when ADP was added, but so was a decoy, ibuprofen. [claim:C231]"""),
    # m5: one spelling of the type names
    ("""type I½ and type II inactive conformations""", """type I.5 and type II inactive conformations"""),
    # m3: the inclusion rule, read forwards
    ("""The data hold the 58 proteins of at most 1,132 residues among the 68 proteins of the Kincore table of human kinases, because the run time of the Boltz-2 probe runs on a 16 GB GPU rose steeply with the length of the protein and the 10 proteins of 1,161 to 1,711 residues (178 positive residues, 13,569 residues) are not run.""",
     """Of the 68 human proteins of the Kincore table, the 58 of at most 1,132 residues are used, because the run time of the Boltz-2 probe runs on a 16 GB GPU rose steeply with the length of the protein; the 10 proteins of 1,161 to 1,711 residues (13,569 residues, 178 positive residues) are not run."""),
    # m6: what the column of Table 3 means
    ("""| S | real values, two gated terms |""", """| S | the numbers of the group, two gated terms |"""),
    ("""| G | real values, one linear map |""", """| G | the numbers of the group, one linear map |"""),
    ("""| Q | real values, one linear map |""", """| Q | the numbers of the group, one linear map |"""),
    ("""| S, G and Q | real values, two gated terms (S) and one linear map each (G and Q) |""",
     """| S, G and Q | the numbers of the groups, two gated terms (S) and one linear map each (G and Q) |"""),
    # m1: the illustration of the pooled unit used residue numbers of no protein of the study
    ("""The unit of the pooled scores is one residue, so a score is right for one residue and wrong for another in the same protein: a model that gives a positive residue 57 a higher score than a negative residue 58 is right for that pair, and the same model can give a negative residue 120 a higher score than a positive residue 130 and be wrong for that pair. [claim:C097] [evidence:E019]""",
     """The unit of a pooled measure is one residue and not one protein, so every residue of every protein counts once and a model can be right about one residue of a protein and wrong about another. [claim:C097] [evidence:E019]"""),
    # the five measures are not five independent measures
    ("""A pooled score is dominated by the proteins with many residues, which is why the macro scores come first. [claim:C098] [evidence:E019]
""",
     """A pooled score is dominated by the proteins with many residues, which is why the macro scores come first. [claim:C098] [evidence:E019]
Three of the five measures are computed on pooled residues, the micro AUPR, the micro AUPR without fold 0 and the AUROC, the second of them on a subset of the same residues, and two are averages over proteins or clusters, so a model that is above another in all five measures is not above it in five independent measures. [claim:C412] [evidence:E019,E023]
"""),
    # m2: a maximum difference of zero is an identity
    ("""The features of the wild type run again through the whole chain differed from the stored features of AURKA by at most 0 in the ESM-2 embedding, in group G, in group Q and in the two arrays of group S.""",
     """The features of the wild type run again through the whole chain were identical to the stored features of AURKA, with a largest absolute difference of zero in the ESM-2 embedding, in group G, in group Q and in the two arrays of group S."""),
    ("""The scores of the wild type run again differed from the stored scores by at most 0.000000 and the Jaccard index""",
     """The scores of the wild type run again differed from the stored scores by less than the 10<sup>-6</sup> that the report prints, and the Jaccard index"""),
    # m9: a second operating point, away from the left edge of the curve
    ("""and at a false-positive rate of 0.2 the true-positive rate was 0.6533 for ESM2+Pairformer+MCNN, 0.5704 for DeepCoF-MCNN and 0.4293 for ESM2+MLP. [claim:C324] [evidence:E045]
""",
     """and at a false-positive rate of 0.2 the true-positive rate was 0.6533 for ESM2+Pairformer+MCNN, 0.5704 for DeepCoF-MCNN and 0.4293 for ESM2+MLP. [claim:C324] [evidence:E045]
A recall of 0.005 rests on about 6 of the 1,295 positive residues, so the precision is also given at a recall of 0.10, which rests on about 130: there it was """
     + f4(m6["ESM2+Probe+MCNN"]) + """ for ESM2+Probe+MCNN, """ + f4(m6["DeepCoF-MCNN"]) + """ for DeepCoF-MCNN and """
     + f4(m6["ESM2+MLP"]) + """ for ESM2+MLP. [claim:C409] [evidence:E045,E023]
"""),
    ("""at a recall of 0.005 the precision of the seven sets ranged from 0.0867 to 0.3352, and at a false-positive rate of 0.2""",
     """at a recall of 0.005 the precision of the seven sets ranged from 0.0867 to 0.3352, at a recall of 0.10 from """
     + f4(min(w1280.values())) + """ to """ + f4(max(w1280.values())) + """, the lowest of the seven belonging to the default set, and at a false-positive rate of 0.2"""),
    ("""at a recall of 0.005 the precision of the four widths ranged from 0.0937 to 0.1947, and at a false-positive rate of 0.2""",
     """at a recall of 0.005 the precision of the four widths ranged from 0.0937 to 0.1947, at a recall of 0.10 from """
     + f4(min(wid.values())) + """ to """ + f4(max(wid.values())) + """, and at a false-positive rate of 0.2"""),
    # m8: what Table 9 leaves out, and that fold 0 is not absent from the subset
    ("""In Table 9 the measures are computed on the residues of the 19 proteins only, with the same definitions as in Table 4, and the macro AUPR over clusters is the mean over the 16 clusters of these proteins. [claim:C338] [evidence:E044,E019,E025]
""",
     """In Table 9 the measures are computed on the residues of the 19 proteins only, with the same definitions as in Table 4, and the macro AUPR over clusters is the mean over the 16 clusters of these proteins. [claim:C338] [evidence:E044,E019,E025]
The micro AUPR without fold 0 is not given for this subset although 4 of the 19 proteins lie in fold 0 and hold 172 of the 516 positive residues, so Table 9 has four measures where Table 8 has five. [claim:C410] [evidence:E044]
"""),
    # m7: how the rule of Table 11 treats a sample without a contact
    ("""The column Placed applies the rule of the Methods, a share of at least 0.5 in at least two of the three samples; the rule was declared for the ligand alone, and the rows with ADP are given for reference.""",
     """The column Placed applies the rule of the Methods, a share of at least 0.5 in at least two of the three samples, so a sample with no contact residue in the second pocket does not prevent a ligand from being placed when the other two samples pass; the rule was declared for the ligand alone, and the rows with ADP are given for reference."""),
    # M3 part i: the width on the test measures, and the size of the validation part
    ("""lying above the twelve values at the widths 64, 128 and 256 (0.1095 to 0.1202) and being the highest of their set of windows in all four sets. [claim:C381] [evidence:E038]
""",
     """lying above the twelve values at the widths 64, 128 and 256 (0.1095 to 0.1202) and being the highest of their set of windows in all four sets. [claim:C381] [evidence:E038]
The test scores agree with this ordering in one measure and not in the other: at the default set of windows the width of 1,280 has the highest test macro AUPR over clusters of the four widths (0.1176 ± 0.0053 against 0.1013 to 0.1049) and the third test micro AUPR (0.0941 ± 0.0073 against 0.0854 to 0.1022). [claim:C411] [evidence:E038,E029]
The validation part of a fold holds 8 to 10 proteins, so a difference of 0.0070 in validation AUPR between settings is read here as no difference and not as a ranking. [claim:C413] [evidence:E038,E025]
"""),
]
NEW_CLAIMS = {
    "C409": ("Results", "numeric", "E045;E023", "descriptive"),
    "C410": ("Results", "numeric", "E044", "descriptive"),
    "C411": ("Discussion", "numeric", "E038;E029", "exploratory"),
    "C412": ("Methods", "method", "E019;E023", "not_applicable"),
    "C413": ("Discussion", "interpretive", "E038;E025", "not_applicable"),
}

s = TAG.read_bytes().decode("utf-8")
crlf = "\r\n" in s
s = s.replace("\r\n", "\n")
for old, new in EDITS:
    assert s.count(old) == 1, old[:80]
    s = s.replace(old, new, 1)
TAG.write_bytes((s.replace("\n", "\r\n") if crlf else s).encode("utf-8"))

raw = CSVF.read_bytes().decode("utf-8-sig")
nl = "\r\n" if "\r\n" in raw else "\n"
rows = list(csv.DictReader(raw.splitlines()))
fields = list(rows[0].keys())
for cid, (sec, kind, ev, intent) in NEW_CLAIMS.items():
    assert not any(r["claim_id"] == cid for r in rows), cid
    rows.append({"claim_id": cid, "section": sec, "claim_kind": kind, "claim_text_sha256": "",
                 "evidence_ids": ev, "verification_status": "unverified", "uncertainty": "not_estimated",
                 "analysis_intent": intent})
newhash = {}
for l in s.split("\n"):
    ids = CLAIM.findall(l)
    if len(ids) == 1:
        newhash[ids[0]] = hash_line(l)
changed = []
for r in rows:
    h = newhash.get(r["claim_id"])
    if h and h != r["claim_text_sha256"]:
        r["claim_text_sha256"] = h
        changed.append(r["claim_id"])
rows.sort(key=lambda r: int(r["claim_id"][1:]))
with CSVF.open("w", encoding="utf-8", newline=nl) as f:
    w = csv.DictWriter(f, fieldnames=fields, lineterminator=nl)
    w.writeheader()
    w.writerows(rows)
print("edits:", len(EDITS), "| claims:", len(rows), "| hashes written:", changed)
