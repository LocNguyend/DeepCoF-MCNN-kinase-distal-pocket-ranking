"""Writes M7 of review_q2/review_report.md into the manuscript: the label counts every ligand that Kincore marks Allosteric, so the
six models were scored against the drug-like part of the label as well, from the stored out-of-fold scores and with no training
(tools/m7_score_druglike.py). Both labels are scored on the same 44 proteins, the ones that have a drug-like positive residue, so the
two tables differ in the label and not in the set of proteins.

A new last sub-section of the Results, 3.8, holds Table 14; no table is renumbered. The drug-like label is removed from the next
measurements of 4.6 and of the Conclusion, where it is no longer future work.

Source added to source_manifest.json: E069.

Run once: python -X utf8 checks/apply_m7.py   (from the folder manuscript)
"""
import csv, hashlib, json, pathlib, re, shutil

MS = pathlib.Path(__file__).resolve().parent.parent
TAG, CSVF, MAN = MS / "manuscript_tagged.md", MS / "claims.csv", MS / "source_manifest.json"
BAK = MS / "checks" / "bak_apply_m7"
BAK.mkdir(exist_ok=True)
for f in (TAG, CSVF, MAN):
    shutil.copy2(f, BAK / f.name)

CLAIM = re.compile(r"\[claim:(C[0-9]{3,8})\]")
EVID = re.compile(r"\[evidence:((?:E[0-9]{3,8})(?:,E[0-9]{3,8})*)\]")
CITE = re.compile(r"\[@(E[0-9]{3,8})\]")
hash_line = lambda l: hashlib.sha256(" ".join(CITE.sub("", EVID.sub("", CLAIM.sub("", l))).split()).encode("utf-8")).hexdigest()

SECTION = """
### 3.8 The comparison on the drug-like part of the label

The label of this study counts every ligand that Kincore marks Allosteric, so Table 14 repeats the comparison of the six models on the drug-like part of it. [claim:C441] [evidence:E069,E023]
Both halves of Table 14 use the same 44 proteins, the ones that have at least one drug-like positive residue, in 35 clusters and 25,673 residues, so the two halves differ in the label and not in the set of proteins; the full label gives these proteins 1,207 positive residues and the drug-like label 985. [claim:C442] [evidence:E069,E023]
The scores are the stored out-of-fold scores of the same runs as Table 4, scored again against the other label, so no model was trained for this table. [claim:C443] [evidence:E069]

**Table 14. Comparison of the six models on the 44 proteins that have a drug-like positive residue, under the full label and under the drug-like label, evaluated by AUPR and AUROC (mean ± standard deviation over three training seeds)**

| Model | Label | Macro AUPR over clusters | Macro AUPR over proteins | Micro AUPR | Micro AUPR without fold 0 | AUROC |
|---|---|---:|---:|---:|---:|---:|
| ESM2+MLP | full | 0.1003 ± 0.0033 | 0.1235 ± 0.0035 | 0.0890 ± 0.0041 | 0.0613 ± 0.0046 | 0.7114 ± 0.0455 |
| ESM2+MLP | drug-like | 0.0849 ± 0.0031 | 0.1066 ± 0.0028 | 0.0735 ± 0.0022 | 0.0484 ± 0.0043 | 0.7013 ± 0.0500 |
| ESM2+MCNN | full | 0.0997 ± 0.0017 | 0.1249 ± 0.0021 | 0.0925 ± 0.0025 | 0.0645 ± 0.0008 | 0.7297 ± 0.0051 |
| ESM2+MCNN | drug-like | 0.0855 ± 0.0017 | 0.1083 ± 0.0018 | 0.0729 ± 0.0027 | 0.0476 ± 0.0007 | 0.7132 ± 0.0067 |
| ESM2+Pairformer+MCNN | full | 0.1151 ± 0.0048 | 0.1373 ± 0.0037 | 0.1281 ± 0.0008 | 0.0818 ± 0.0037 | 0.7760 ± 0.0008 |
| ESM2+Pairformer+MCNN | drug-like | 0.0982 ± 0.0045 | 0.1186 ± 0.0037 | 0.1031 ± 0.0074 | 0.0591 ± 0.0064 | 0.7595 ± 0.0104 |
| ESM2+Geometry+MCNN | full | 0.1091 ± 0.0035 | 0.1315 ± 0.0037 | 0.1003 ± 0.0165 | 0.0672 ± 0.0026 | 0.7608 ± 0.0254 |
| ESM2+Geometry+MCNN | drug-like | 0.0937 ± 0.0037 | 0.1137 ± 0.0039 | 0.0808 ± 0.0134 | 0.0501 ± 0.0007 | 0.7478 ± 0.0243 |
| ESM2+Probe+MCNN | full | 0.1546 ± 0.0102 | 0.1746 ± 0.0067 | 0.1275 ± 0.0089 | 0.0938 ± 0.0080 | 0.7804 ± 0.0070 |
| ESM2+Probe+MCNN | drug-like | 0.1408 ± 0.0097 | 0.1587 ± 0.0065 | 0.1119 ± 0.0118 | 0.0839 ± 0.0045 | 0.7755 ± 0.0167 |
| DeepCoF-MCNN | full | 0.1304 ± 0.0071 | 0.1538 ± 0.0063 | 0.1145 ± 0.0071 | 0.0802 ± 0.0034 | 0.7460 ± 0.0138 |
| DeepCoF-MCNN | drug-like | 0.1161 ± 0.0068 | 0.1378 ± 0.0067 | 0.1028 ± 0.0038 | 0.0742 ± 0.0055 | 0.7585 ± 0.0123 |
| random scores (mean of 200 draws) | full | 0.0504 | 0.0730 | 0.0473 | 0.0309 | 0.4995 |
| random scores (mean of 200 draws) | drug-like | 0.0410 | 0.0618 | 0.0387 | 0.0240 | 0.4998 |

In Table 14 the positive rate is 0.0470 under the full label and 0.0384 under the drug-like label, which is why the random level of every AUPR is lower in the drug-like half. [claim:C444] [evidence:E069]
Every model has lower AUPRs under the drug-like label, and so has the random level: the macro AUPR over clusters of DeepCoF-MCNN is 0.1304 ± 0.0071 against a random level of 0.0504 under the full label and 0.1161 ± 0.0068 against 0.0410 under the drug-like label, that is 2.6 and 2.8 times the random level. [claim:C445] [evidence:E069]
The order of the six models in the macro AUPR over clusters is the same under both labels, and the distance of DeepCoF-MCNN from ESM2+MCNN is the same as well, 0.0307 under the full label and 0.0306 under the drug-like label. [claim:C446] [evidence:E069]
The ranking of the models and their distance from the random level therefore do not depend on whether the ligands that are not drug-like are counted, which is the question this table was computed for. [claim:C447] [evidence:E069]
"""

EDITS = [
    # Results: the new last sub-section
    ("""A negative ligand entered the second pocket, so the check does not separate a ligand known to bind the second pocket from this decoy, which is not known to bind AURKA and was not tested for it. [claim:C253] [evidence:E042,E040]
""",
     """A negative ligand entered the second pocket, so the check does not separate a ligand known to bind the second pocket from this decoy, which is not known to bind AURKA and was not tested for it. [claim:C253] [evidence:E042,E040]
""" + SECTION),
    # Abstract: what the label counts, and that the comparison survives the stricter label
    ("""Boltz-2 and our labels both come from the Protein Data Bank, so memorisation cannot be excluded. [claim:C010] [evidence:E006]""",
     """The label counts every ligand of that class, additives and ions included; on the drug-like part of it the order of the models and their distance from the random level do not change. [claim:C448] [evidence:E069,E023]
Boltz-2 and our labels both come from the Protein Data Bank, so memorisation cannot be excluded. [claim:C010] [evidence:E006]"""),
    # Discussion 4.1: the sentence about the mixed label now has its answer
    ("""The label is the set of residues at which some molecule was seen in a crystal: 310 of the 1,295 positive residues touch only ligands that are not drug-like, and 14 of the 58 proteins have no drug-like ligand at all, so the set measures where molecules sit and not where a drug binds. [claim:C373] [evidence:E023,E007]""",
     """The label is the set of residues at which some molecule was seen in a crystal: 310 of the 1,295 positive residues touch only ligands that are not drug-like, and 14 of the 58 proteins have no drug-like ligand at all, so the set measures where molecules sit and not where a drug binds. [claim:C373] [evidence:E023,E007]
What the models learn does not rest on those residues: scored against the drug-like label on the 44 proteins that have one, the six models keep their order and their distance from the random level, and the distance between DeepCoF-MCNN and ESM2+MCNN is 0.0306 against 0.0307 under the full label (Table 14). [claim:C449] [evidence:E069]"""),
    # the drug-like label is no longer a next measurement
    ("""The next measurements are the two published models trained for the label of this study with the same folds and the same three seeds, the five measures recomputed on the drug-like part of the label, and a set of decoy ligands for the check with Boltz-2 that is fixed before the run. [claim:C394] [evidence:E005,E044]""",
     """The next measurements are the two published models trained for the label of this study with the same folds and the same three seeds, and a set of decoy ligands for the check with Boltz-2 that is fixed before the run. [claim:C394] [evidence:E005,E044]"""),
    ("""The next measurements are the two published models trained for this label, the measures on the drug-like part of the label, and a set of decoys fixed before the check with Boltz-2. [claim:C400] [evidence:E005,E044]""",
     """The next measurements are the two published models trained for this label and a set of decoys fixed before the check with Boltz-2. [claim:C400] [evidence:E005,E044]"""),
]

NEW_CLAIMS = {
    "C441": ("Results", "method", "E069;E023", "not_applicable"),
    "C442": ("Results", "numeric", "E069;E023", "descriptive"),
    "C443": ("Results", "method", "E069", "not_applicable"),
    "C444": ("Results", "numeric", "E069", "descriptive"),
    "C445": ("Results", "numeric", "E069", "descriptive"),
    "C446": ("Results", "numeric", "E069", "descriptive"),
    "C447": ("Results", "interpretive", "E069", "descriptive"),
    "C448": ("Abstract", "numeric", "E069;E023", "descriptive"),
    "C449": ("Discussion", "numeric", "E069", "descriptive"),
}

NEW_SOURCES = [
    ("E069", "Project test scores of the six models against the full label and against the drug-like label, on the 44 proteins that have a drug-like positive residue, three training seeds (2026, 2027, 2028)",
     "boltz_direction/experiments/results/m7_druglike_2026-11-30.md (sha256 computed by checks/apply_m7.py); "
     "tools/m7_score_druglike.py, tools/e1_score_typeIV58.py, tools/report_metrics.py; the file lists the sha256 of the 18 prediction files it read and records that every average precision and AUROC of the main model equals scikit-learn; the two labels are the columns pos and pos_drug of dataset_v2/c1_protein_labels_typeIV58.tsv"),
]

s = TAG.read_bytes().decode("utf-8")
crlf = "\r\n" in s
s = s.replace("\r\n", "\n")
for old, new in EDITS:
    assert s.count(old) == 1, ("not found once: " + old[:90])
    s = s.replace(old, new, 1)
seen = [int(n) for n in re.findall(r"\*\*Table (\d+)\.", s)]
assert seen == list(range(1, 15)), seen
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
missing = [r["claim_id"] for r in rows if r["claim_id"] not in newhash]
assert not missing, missing
changed = [r["claim_id"] for r in rows if r["claim_text_sha256"] != newhash[r["claim_id"]]]
for r in rows:
    r["claim_text_sha256"] = newhash[r["claim_id"]]
rows.sort(key=lambda r: int(r["claim_id"][1:]))
with CSVF.open("w", encoding="utf-8", newline=nl) as f:
    w = csv.DictWriter(f, fieldnames=fields, lineterminator=nl)
    w.writeheader()
    w.writerows(rows)

res = MS.parent / "experiments" / "results" / "m7_druglike_2026-11-30.md"
sha = hashlib.sha256(res.read_bytes()).hexdigest()
man = json.loads(MAN.read_text(encoding="utf-8"))
have = {x["evidence_id"] for x in man["sources"]}
for eid, title, locator in NEW_SOURCES:
    assert eid not in have, eid
    man["sources"].append({"authors": [], "confidentiality": "public", "evidence_id": eid,
                           "identifiers": {"doi": "", "isbn": "", "pmcid": "", "pmid": "", "url": ""},
                           "locator": locator.replace("(sha256 computed by checks/apply_m7.py)", f"(sha256 {sha})"),
                           "source_type": "other", "title": title,
                           "verification": {"source_opened": False, "status": "unverified", "verified_by": "", "verified_on": ""},
                           "year": None})
MAN.write_text(json.dumps(man, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
print("edits:", len(EDITS), "| claims:", len(rows), "| hashes written:", len(changed), "| sources:", len(man["sources"]))
