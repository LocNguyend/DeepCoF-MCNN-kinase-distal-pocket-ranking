"""One-off edit of 2026-11-29 (second pass, at the author's request; run once, backups in the scratchpad of the session).
- Random scores are no longer a row of any table: the random level is written once in the text of the sub-section (Tables 4 to 7).
- Table 4 (3.1) holds the six models of the project only. The published models get their own sub-section 3.2 with the main model and the published models (Table 5, 58 proteins)
  and the same rows on the 19 proteins that are in none of the lists of the LBS-pLM repository (Table 6). A published model is run once: it is not trained here, so no training seed applies.
- The tables of the AURKA case become Tables 7 and 8; the row 'Chance' of the first one is replaced by one sentence.
Every number is read from experiments/results/e2_seed_summary_2026-11-28.md, ext_lbsplm_scores_2026-11-28.md, ext_lbsplm_clean_subset_2026-11-29.md and the table that is edited.
Run: python -X utf8 checks/restructure2_2026-11-29.py   (from the folder manuscript)"""
import csv, hashlib, io, json, pathlib, re

MS = pathlib.Path(__file__).resolve().parent.parent
RES = MS.parent / "experiments" / "results"
h = lambda t: hashlib.sha256(" ".join(t.split()).encode()).hexdigest()
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
TAG = MS / "manuscript_tagged.md"
L = TAG.read_bytes().decode("utf-8").replace("\r\n", "\n").split("\n")
raw = (MS / "claims.csv").read_bytes().decode("utf-8")
rows = list(csv.DictReader(io.StringIO(raw))); byid = {r["claim_id"]: r for r in rows}


def setrow(cid, section, kind, t, ev, intent="descriptive"):
    r = byid.get(cid)
    if r is None:
        r = {"claim_id": cid}; rows.append(r); byid[cid] = r
    r.update(section=section, claim_kind=kind, claim_text_sha256=h(t), evidence_ids=";".join(ev.split(",")), verification_status="unverified", uncertainty="not_estimated", analysis_intent=intent)


def dropclaims(ids):
    for c in ids:
        rows.remove(byid.pop(c))


tg = lambda c, t, ev: f"{t} [claim:{c}] [evidence:{ev}]"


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
C4 = C5[:3] + ["AUROC"]
own = ["ESM2+MLP", "ESM2+MCNN", "ESM2+Pairformer+MCNN", "ESM2+Geometry+MCNN", "ESM2+Probe+MCNN", "DeepCoF-MCNN"]
M = {m: {c: E2[m][c] for c in C5} for m in own}
RAND = {c: E2["random scores (mean of 200 draws)"][c].split(" ± ")[0] for c in C5}
LBS = {c: EX["LBS-pLM (as it is)"][c] for c in C5}; P2R = {c: EX["P2Rank (probability)"][c] for c in C5}
S_DC, S_LBS, S_P2R, S_R = (SB["DeepCoF-MCNN"], SB["LBS-pLM (published)"], SB["P2Rank (published, probability)"], SB["random scores"])
fl = lambda s: float(s.split(" ± ")[0])
for c in C5:
    assert fl(M["DeepCoF-MCNN"][c]) > float(LBS[c]) > float(RAND[c]) and fl(M["DeepCoF-MCNN"][c]) > float(P2R[c]) > float(RAND[c]), c
for c in C4:
    assert fl(S_DC[c]) > float(S_LBS[c]) > float(S_R[c]) and fl(S_DC[c]) > float(S_P2R[c]) > float(S_R[c]), c
assert "19 proteins" in (RES / "ext_lbsplm_clean_subset_2026-11-29.md").read_text(encoding="utf-8") and "union 39 of 58" in (RES / "ext_lbsplm_clean_subset_2026-11-29.md").read_text(encoding="utf-8")

# ---- chance row of the AURKA hits table: read before it is removed ----
ci = [i for i, l in enumerate(L) if l.startswith("| Chance |")]; assert len(ci) == 1
chance = [x.strip() for x in L[ci[0]].strip("|").split("|")][1:]   # 5 hits expected + AP + (old AUROC column already removed)
assert len(chance) == 6, chance
del L[ci[0]]
cap = [i for i, l in enumerate(L) if l.startswith("**Table 5. Residues of the second pocket")]; assert len(cap) == 1
L[cap[0]] = "**Table 7. Residues of the second pocket (14 residues) among the k highest scores of the wild type of AURKA and average precision of the second pocket, by training seed**"
i = [k for k, l in enumerate(L) if l.startswith("**Table 6. Placement")]; assert len(i) == 1
L[i[0]] = L[i[0]].replace("**Table 6.", "**Table 8.", 1)
for cid, old, new in (("C247", "Table 6 gives", "Table 8 gives"), ("C237", "Table 5 gives", "Table 7 gives")):
    k = [j for j, l in enumerate(L) if f"[claim:{cid}]" in l]; assert len(k) == 1 and L[k[0]].startswith(old)
    L[k[0]] = new + L[k[0]][len(old):]
    body = re.sub(r" \[claim:C\d+\] \[evidence:[^\]]*\]\s*$", "", L[k[0]]); setrow(cid, "Results", "numeric", body, re.search(r"\[evidence:([^\]]*)\]", L[k[0]]).group(1))
# the sentence on chance goes after C238 (the sentence that names the hits)
k = [j for j, l in enumerate(L) if "[claim:C238]" in l]; assert len(k) == 1
t_ch = f"The numbers of these residues expected by chance are {chance[0]}, {chance[1]}, {chance[2]}, {chance[3]} and {chance[4]} at k = 10, 15, 20, 30 and 50, and the random level of the average precision is {chance[5]}."
L.insert(k[0] + 1, tg("C283", t_ch, "E042")); setrow("C283", "Results", "numeric", t_ch, "E042")

# ---- rebuild 3.1 and 3.2 ----
a = L.index("### 3.1 Comparison of the models on the 58 proteins"); b = L.index("### 3.2 Reproducibility controls for the AURKA case")
dropclaims(["C263"])


def row(name, v, runs, cols): return f"| {name} | {runs} | " + " | ".join(v[c] for c in cols) + " |"


H5 = "| Model | Runs | Macro AUPR over clusters | Macro AUPR over proteins | Micro AUPR | Micro AUPR without fold 0 | AUROC |"; S5 = "|---|---:|---:|---:|---:|---:|---:|"
H4 = "| Model | Runs | Macro AUPR over clusters | Macro AUPR over proteins | Micro AUPR | AUROC |"; S4 = "|---|---:|---:|---:|---:|---:|"
rl = ", ".join(RAND[c] for c in C5[:4]) + f" and {RAND['AUROC']}"
R1 = [
    ("C257", "Table 4 gives the macro AUPR over clusters, the macro AUPR over proteins, the micro AUPR, the micro AUPR without fold 0 and the AUROC of the six models on the 58 proteins.", "E029"),
    ("C273", f"The random level of these five measures is {RAND['macro AUPR by cluster']}, {RAND['macro AUPR by protein']}, {RAND['micro AUPR']}, {RAND['micro AUPR without fold 0']} and {RAND['AUROC']}.", "E029"),
    ("C274", "The scores are test scores: every protein is scored once, out of fold, by the model of the fold whose test part holds it, and the validation proteins of a fold are used only to stop the training.", "E019,E025,E029"),
]
cap4 = "**Table 4. Comparison of the six models evaluated by AUPR and AUROC on the 58 proteins (mean ± standard deviation over three training seeds)**"
todo = "[[TODO: the text on the four declared comparisons among the six models and on the choice of the settings of the network is not drafted yet.]]"
blk1 = ["### 3.1 Comparison of the models on the 58 proteins", ""] + [tg(*r) for r in R1] + ["", cap4, "", H5, S5] + [row(m, M[m], "3 seeds", C5) for m in own] + ["", todo, ""]

mc, mp, mi, mu = (f"{LBS[C5[0]]}", f"{LBS[C5[1]]}", f"{LBS[C5[2]]}", f"{LBS['AUROC']}")
dc = M["DeepCoF-MCNN"]
R2 = [
    ("C275", "Table 5 gives the five measures of Table 4 for DeepCoF-MCNN, the main model, and for the two published models, LBS-pLM and P2Rank, on the 58 proteins.", "E029,E044"),
    ("C258", "Each published model was run once, because it was not trained here and no training seed applies to it, and the scores of LBS-pLM are not out of fold for the proteins that are in its lists (Methods).", "E044"),
    ("C259", f"The macro AUPR over clusters was {LBS['macro AUPR by cluster']} for LBS-pLM and {P2R['macro AUPR by cluster']} for P2Rank, against {dc['macro AUPR by cluster']} for DeepCoF-MCNN and a random level of {RAND['macro AUPR by cluster']}.", "E029,E044"),
    ("C260", f"The micro AUPR was {LBS['micro AUPR']} for LBS-pLM and {P2R['micro AUPR']} for P2Rank, against {dc['micro AUPR']} for DeepCoF-MCNN and a random level of {RAND['micro AUPR']}.", "E029,E044"),
    ("C261", f"The AUROC was {LBS['AUROC']} for LBS-pLM and {P2R['AUROC']} for P2Rank, against {dc['AUROC']} for DeepCoF-MCNN and a random level of {RAND['AUROC']}.", "E029,E044"),
    ("C262", "DeepCoF-MCNN was above LBS-pLM and P2Rank in all five measures, and both published models were above the random level in all five.", "E029,E044"),
]
cap5 = "**Table 5. Comparison of DeepCoF-MCNN with two published models evaluated by AUPR and AUROC on the 58 proteins (mean ± standard deviation over three training seeds for DeepCoF-MCNN; one run for each published model)**"
R3 = [
    ("C276", "Table 6 gives the same measures, without the micro AUPR without fold 0, on the 19 proteins of the 58 that are in none of the lists of the LBS-pLM repository (Methods).", "E044"),
    ("C277", f"The random level of the four measures on these 19 proteins is {S_R[C4[0]]}, {S_R[C4[1]]}, {S_R[C4[2]]} and {S_R['AUROC']}.", "E044"),
    ("C278", f"The macro AUPR over clusters was {S_LBS[C4[0]]} for LBS-pLM and {S_P2R[C4[0]]} for P2Rank, against {S_DC[C4[0]]} for DeepCoF-MCNN.", "E044"),
    ("C279", f"The micro AUPR was {S_LBS['micro AUPR']} for LBS-pLM and {S_P2R['micro AUPR']} for P2Rank, against {S_DC['micro AUPR']} for DeepCoF-MCNN, and the AUROC was {S_LBS['AUROC']} and {S_P2R['AUROC']}, against {S_DC['AUROC']}.", "E044"),
    ("C280", "DeepCoF-MCNN was above LBS-pLM and P2Rank in all four measures on these 19 proteins, and both published models were above the random level in all four.", "E044"),
    ("C272", "These comparisons with the published models are exploratory: no test is run, each published model has one run, the 19 proteins are few, and neither model was trained for the label of this study.", "E044,E005"),
]
cap6 = "**Table 6. Comparison of DeepCoF-MCNN with two published models evaluated by AUPR and AUROC on the 19 proteins that are in none of the lists of the LBS-pLM repository (mean ± standard deviation over three training seeds for DeepCoF-MCNN; one run for each published model)**"
blk2 = ["### 3.2 Comparison with published models", ""] + [tg(*r) for r in R2[:1]] + ["", cap5, "", H5, S5, row("DeepCoF-MCNN", dc, "3 seeds", C5), row("LBS-pLM (published)", LBS, "1", C5), row("P2Rank (published)", P2R, "1", C5), ""] + \
       [tg(*r) for r in R2[1:]] + ["", tg(*R3[0]), "", cap6, "", H4, S4, row("DeepCoF-MCNN", S_DC, "3 seeds", C4), row("LBS-pLM (published)", S_LBS, "1", C4), row("P2Rank (published)", S_P2R, "1", C4), ""] + \
       [tg(*r) for r in R3[1:]] + [""]
L[a:b] = blk1 + blk2
for c, t, ev in R1 + R2 + R3:
    setrow(c, "Results", "numeric", t, ev)

# renumber the headings 3.2 .. 3.5 -> 3.3 .. 3.6 (from the last)
for old, new in (("### 3.5 Co-folding of seven ligands with AURKA", "### 3.6 Co-folding of seven ligands with AURKA"), ("### 3.4 Effect of substitutions in the mutant forms of AURKA", "### 3.5 Effect of substitutions in the mutant forms of AURKA"),
                 ("### 3.3 Scores of the second-pocket residues in wild-type AURKA", "### 3.4 Scores of the second-pocket residues in wild-type AURKA"), ("### 3.2 Reproducibility controls for the AURKA case", "### 3.3 Reproducibility controls for the AURKA case")):
    k = [i for i, l in enumerate(L) if l == old]; assert len(k) == 1, old; L[k[0]] = new

# ---- Methods 2.8: definition of the subset ----
t282 = "To remove this overlap from the comparison, the measures are also computed on the proteins of the 58 whose UniProt accession is in none of the three lists (the training and validation lists of the filtered data set and the training list of the unfiltered one), which are 19 proteins in 16 clusters, with 516 positive residues; only the accession is compared, so a relative of a listed protein is not removed."
k = [j for j, l in enumerate(L) if "[claim:C267]" in l]; assert len(k) == 1
L.insert(k[0] + 1, tg("C282", t282, "E044")); setrow("C282", "Methods", "method", t282, "E044", intent="not_applicable")
# the Methods statement of the abstract sentence: random scores stay in the Abstract text (once); E044 now also lists the subset file
man = json.loads((MS / "source_manifest.json").read_text(encoding="utf-8"))
for s in man["sources"]:
    if s["evidence_id"] == "E044":
        f2 = RES / "ext_lbsplm_clean_subset_2026-11-29.md"
        s["locator"] = s["locator"].replace("; tools/ext_lbsplm_predict.py", f"; ext_lbsplm_clean_subset_2026-11-29.md (sha256 {sha(f2)}); tools/ext_lbsplm_predict.py, tools/ext_lbsplm_clean_subset.py") if "clean_subset" not in s["locator"] else s["locator"]
        s["title"] = "Project scores of two published predictors, LBS-pLM and P2Rank, run as they are on the 58 proteins and on the 19 proteins outside the lists of the LBS-pLM repository"
(MS / "source_manifest.json").write_text(json.dumps(man, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

TAG.write_bytes("\n".join(L).encode("utf-8"))
out = io.StringIO(newline=""); w = csv.DictWriter(out, fieldnames=csv.DictReader(io.StringIO(raw)).fieldnames, lineterminator="\r\n" if "\r\n" in raw else "\n")
w.writeheader(); w.writerows(rows)
(MS / "claims.csv").write_bytes(out.getvalue().encode("utf-8"))
print("done; claims", len(rows))
