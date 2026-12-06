"""One-off edit of 2026-11-29 (fourth pass, at the author's request; run once, backups in the scratchpad of the session).
1. The words "case study" leave the title, the headings and the prose: the title ends "with an evaluation on Aurora kinase A", heading 2.9 is "Pockets, scoring rule and mutant forms
   of Aurora kinase A" and heading 3.4 is "Reproducibility controls for Aurora kinase A"; the sentences that said "the case" now name AURKA or the evaluation.
2. The table of the 19 settings of the multi-scale block is split in two: Table 5 holds the seven sets of windows at the block width of 1,280, Table 6 the four block widths for each of the
   four sets of windows that were run at every width. Each table has its own figure (Figure 2 for the windows, Figure 3 for the widths) and its own explanation.
3. The tables and figures that follow are renumbered: Tables 6 to 9 become 7 to 10, Figures 3 and 4 become 4 and 5.
Numbers come from experiments/results/e3_valid_and_test_2026-11-28.md, e3_mcnn_selection_2026-11-28.md and curves_typeIV58_2026-11-29.json; every statement of order is asserted.
Run: python -X utf8 checks/restructure4_2026-11-29.py   (from the folder manuscript)"""
import csv, hashlib, io, json, pathlib, re

MS = pathlib.Path(__file__).resolve().parent.parent
RES = MS.parent / "experiments" / "results"
h = lambda t: hashlib.sha256(" ".join(t.split()).encode()).hexdigest()
TAG = MS / "manuscript_tagged.md"
L = TAG.read_bytes().decode("utf-8").replace("\r\n", "\n").split("\n")
raw = (MS / "claims.csv").read_bytes().decode("utf-8")
rows = list(csv.DictReader(io.StringIO(raw))); byid = {r["claim_id"]: r for r in rows}
nxt = max(int(c[1:]) for c in byid) + 1


def setrow(cid, section, kind, t, ev, intent="descriptive"):
    r = byid.get(cid)
    if r is None:
        r = {"claim_id": cid}; rows.append(r); byid[cid] = r
    r.update(section=section, claim_kind=kind, claim_text_sha256=h(t), evidence_ids=";".join(ev.split(",")), verification_status="unverified", uncertainty="not_estimated", analysis_intent=intent)


def S(section, t, ev, intent="descriptive"):
    global nxt
    cid = f"C{nxt}"; nxt += 1
    setrow(cid, section, "numeric" if re.search(r"\d", t) else "factual", t, ev, intent)
    return f"{t} [claim:{cid}] [evidence:{ev}]"


def one(pat, repl, regex=False):
    """exactly one line matches; replace the text and refresh the hash of its claim."""
    k = [i for i, l in enumerate(L) if (re.search(pat, l) if regex else pat in l)]
    assert len(k) == 1, (pat, len(k))
    i = k[0]
    L[i] = re.sub(pat, repl, L[i]) if regex else L[i].replace(pat, repl)
    m = re.search(r"\[claim:(C\d+)\] \[evidence:([^\]]*)\]\s*$", L[i])
    if m:
        setrow(m.group(1), byid[m.group(1)]["section"], byid[m.group(1)]["claim_kind"], re.sub(r" \[claim:C\d+\] \[evidence:[^\]]*\]\s*$", "", L[i]), m.group(2), byid[m.group(1)]["analysis_intent"])


# ---------------- 1. the words "case study" ----------------
one("with a case study on Aurora kinase A", "with an evaluation on Aurora kinase A")
one("### 2.9 Case study design: Aurora kinase A", "### 2.9 Pockets, scoring rule and mutant forms of Aurora kinase A")
one("### 3.4 Reproducibility controls for the AURKA case", "### 3.4 Reproducibility controls for Aurora kinase A")
one("AURKA is one protein, so the case is not an estimate for kinases in general.", "AURKA is one protein, so its scores are not an estimate for kinases in general.")
one("The third question is answered by the rule of the AURKA case, which was written before the case was scored.", "The third question is answered by the rule for AURKA, which was written before the scores of AURKA were read.")
one("AURKA (UniProt O14965, 403 residues) is the case of this study:", "AURKA (UniProt O14965, 403 residues) is the protein that is studied in detail here:")
one("because the pockets of the case are defined from every ligand", "because the pockets are defined from every ligand")
one("before any score of the case was made", "before any score of AURKA was read")
one("The model of the case is DeepCoF-MCNN, in the weights that it has when AURKA is in the test part (fold 2), the case uses the scores that this model gives",
    "The model used here is DeepCoF-MCNN, in the weights that it has when AURKA is in the test part (fold 2), the evaluation uses the scores that this model gives")
one("The case passes this part at", "The evaluation passes this part at")
one("Two controls are read before the scores of the case:", "Two controls are read before the scores of AURKA are read:")
one("so the case does not report which site the model ranks first", "so this evaluation does not report which site the model ranks first")
one("The rule was written on 2026-11-27, before the case was scored with it; the case is one protein, so it has no interval and no test.",
    "The rule was written on 2026-11-27, before the scores were read; AURKA is one protein, so there is no interval and no test.")
one("The case is scored by a script that uses the same average-precision function", "AURKA is scored by a script that uses the same average-precision function")
one("The measures of the case count the residues of the second pocket only and do not compare them with the residues of the ATP pocket, so the case does not show that the model separates the two pockets.",
    "These measures count the residues of the second pocket only and do not compare them with the residues of the ATP pocket, so they do not show that the model separates the two pockets.")
one("so the case does not show an effect of a substitution inside the pocket", "so the data do not show an effect of a substitution inside the pocket")
assert not any("case study" in l or "the case " in l for l in L), [l[:80] for l in L if "case study" in l or "the case " in l]

# ---------------- 2. renumber what follows (from the last) ----------------
for a, b in (("**Table 9. Placement", "**Table 10. Placement"), ("Table 9 gives, for each ligand", "Table 10 gives, for each ligand"), ("In Table 9 each row is one ligand", "In Table 10 each row is one ligand"),
             ("**Table 8. Residues of the second pocket", "**Table 9. Residues of the second pocket"), ("Table 8 gives, for each of the three seeds", "Table 9 gives, for each of the three seeds"),
             ("In Table 8 each row is one training seed", "In Table 9 each row is one training seed"),
             ("**Table 7. Comparison of DeepCoF-MCNN", "**Table 8. Comparison of DeepCoF-MCNN"), ("Table 7 gives the same measures", "Table 8 gives the same measures"), ("In Table 7 the measures are computed", "In Table 8 the measures are computed"),
             ("**Table 6. Comparison of DeepCoF-MCNN", "**Table 7. Comparison of DeepCoF-MCNN"), ("Table 6 gives the five measures of Table 4", "Table 7 gives the five measures of Table 4"), ("In Table 6 the row of DeepCoF-MCNN", "In Table 7 the row of DeepCoF-MCNN"),
             ("**Figure 4. ROC curve", "**Figure 5. ROC curve"), ("![Figure 4](figures/figure4_published_19.png)", "![Figure 5](figures/figure5_published_19.png)"), ("Figure 4 shows the curves on the 19 proteins", "Figure 5 shows the curves on the 19 proteins"),
             ("**Figure 3. ROC curve", "**Figure 4. ROC curve"), ("![Figure 3](figures/figure3_published_58.png)", "![Figure 4](figures/figure4_published_58.png)"), ("Figure 3 shows the curves of the three models", "Figure 4 shows the curves of the three models")):
    one(a, b)

# ---------------- 3. the two tables of the settings ----------------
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
assert len(A) == 19 and sum(v["default"] for v in A.values()) == 1
sel = (RES / "e3_mcnn_selection_2026-11-28.md").read_text(encoding="utf-8")
m = re.search(r"default \(windows 4,8,16, filters 1280\): mean ([\d.]+), SD over seeds ([\d.]+); highest mean: windows \(4, 8\) filters 1280, ([\d.]+), gain over default \+([\d.]+)\n(\d+) of 19 settings", sel)
d_mean, d_sd, h_mean, gain, nbeat = m.groups(); assert nbeat == "0"
CV = json.loads((RES / "curves_typeIV58_2026-11-29.json").read_text(encoding="utf-8"))
FPR, REC = CV["fpr"], CV["recall"]; i02 = FPR.index(0.2)
mu = lambda s: float(s.split(" ± ")[0]); sd = lambda s: float(s.split(" ± ")[1])
cur = lambda w, f: CV["ablation"][f"{w} · {f}"]
for (w, f), v in A.items():
    c = cur(w, f)
    assert abs(sum(c["ap_runs"]) / 3 - mu(v["tmicro"])) < 6e-5 and abs(sum(c["auroc_runs"]) / 3 - mu(v["tauroc"])) < 6e-5, (w, f)
WIN = ["4,8", "2,4,8", "4,8,16", "8,16,32", "16,32,64", "4,8,16,32", "4,8,16,32,64"]
SETS = ["4,8", "4,8,16", "4,8,16,32", "4,8,16,32,64"]
WIDTHS = ["64", "128", "256", "1280"]
assert set(w for (w, f) in A if f == "1280") == set(WIN) and all((w, f) in A for w in SETS for f in WIDTHS)
dflt = A[("4,8,16", "1280")]; assert dflt["default"] and f"{mu(dflt['val']):.4f}" == d_mean and f"{sd(dflt['val']):.4f}" == d_sd
fmt = lambda w: ", ".join(w.split(","))

# --- Table 5: the windows at the block width of 1,280 ---
v1280 = {w: A[(w, "1280")] for w in WIN}
val = {w: mu(v["val"]) for w, v in v1280.items()}; tmi = {w: mu(v["tmicro"]) for w, v in v1280.items()}
best_val = max(val, key=val.get); assert best_val == "4,8" and f"{val[best_val]:.4f}" == h_mean
assert max(val.values()) - min(val.values()) < sd(dflt["val"])
assert min(tmi, key=tmi.get) == "4,8,16"                      # the default has the lowest test micro AUPR of the seven
par_w = [v["par"] for v in v1280.values()]
pr0 = [cur(w, "1280")["pr"][0] for w in WIN]; roc02 = [cur(w, "1280")["roc"][i02] for w in WIN]
T5 = ["| Windows | Parameters | Validation AUPR | Test micro AUPR | Test macro AUPR over clusters | Test AUROC |", "|---|---:|---:|---:|---:|---:|"]
T5 += [f"| {fmt(w)}{' (default)' if v1280[w]['default'] else ''} | {v1280[w]['par']:,} | {v1280[w]['val']} | {v1280[w]['tmicro']} | {v1280[w]['tmacro']} | {v1280[w]['tauroc']} |" for w in WIN]
cap5 = "**Table 5. Comparison of seven sets of windows of the multi-scale convolutional block of DeepCoF-MCNN, at the block width of 1,280, evaluated by validation AUPR and by test AUPR and AUROC on the 58 proteins (mean ± standard deviation over three training seeds)**"
cap_f2 = "**Figure 2. ROC curve (A) and precision–recall curve (B) of the pooled out-of-fold test scores of the seven sets of windows of Table 5 on the 58 proteins (mean of the curves of the three training seeds; dashed line, random level)**"
blk5 = [
    S("Results", "Table 5 gives the seven sets of windows of the multi-scale convolutional block of DeepCoF-MCNN that were run at the block width of 1,280, with the number of parameters, the validation AUPR that was used for the choice of the setting and the test scores next to it.", "E038"),
    "", cap5, ""] + T5 + ["",
    S("Results", "In Table 5 each row is one set of windows, a window being the number of consecutive residues that one convolution of the block reads, so that the set 4, 8, 16 holds three convolutions that read 4, 8 and 16 residues; the block width is held at 1,280, the width of the ESM-2 embedding.", "E038,E028"),
    S("Results", "The validation AUPR of a row is the average precision of the validation proteins of a fold, averaged over the five folds and over the three seeds, and the three test columns are the scores of the 58 proteins out of fold; the test columns were not used for the choice of the setting.", "E038,E019"),
    S("Results", f"The number of parameters grows with the number and the size of the windows, from {min(par_w):,} to {max(par_w):,}.", "E038"),
    S("Results", f"The validation AUPR of the seven sets ranged from {min(val.values()):.4f} to {max(val.values()):.4f}, the highest belonging to the windows 4 and 8 ({v1280['4,8']['val']}) and the default, the windows 4, 8 and 16, reaching {dflt['val']}; the seven values differ by less than the standard deviation of the default over the three seeds, and by the rule of the Methods the default was kept.", "E038"),
    S("Results", f"The test micro AUPR of the seven sets ranged from {min(tmi.values()):.4f} to {max(tmi.values()):.4f}, and the default had the lowest of the seven values ({dflt['tmicro']}).", "E038"),
    "", "![Figure 2](figures/figure2_mcnn_windows.png)", "", cap_f2, "",
    S("Results", f"Figure 2 shows the curves behind the test AUROC and the test micro AUPR of Table 5: at a recall of {REC[0]} the precision of the seven sets ranged from {min(pr0):.4f} to {max(pr0):.4f}, and at a false-positive rate of 0.2 the true-positive rate ranged from {min(roc02):.4f} to {max(roc02):.4f}.", "E038,E045"),
    ""]

# --- Table 6: the block width ---
gridv = {(w, f): mu(A[(w, f)]["val"]) for w in SETS for f in WIDTHS}
gridt = {(w, f): mu(A[(w, f)]["tmicro"]) for w in SETS for f in WIDTHS}
assert all(max(WIDTHS, key=lambda f: gridv[(w, f)]) == "1280" for w in SETS)
n_t1280 = sum(max(WIDTHS, key=lambda f: gridt[(w, f)]) == "1280" for w in SETS)
small = [gridv[(w, f)] for w in SETS for f in ("64", "128", "256")]; big = [gridv[(w, "1280")] for w in SETS]
assert min(big) > max(small)
par_f = {f: [A[(w, f)]["par"] for w in SETS] for f in WIDTHS}
pr0b = [cur(w, f)["pr"][0] for w in SETS for f in WIDTHS]; roc02b = [cur(w, f)["roc"][i02] for w in SETS for f in WIDTHS]
T6 = ["| Windows | Block width | Parameters | Validation AUPR | Test micro AUPR | Test macro AUPR over clusters | Test AUROC |", "|---|---:|---:|---:|---:|---:|---:|"]
for w in SETS:
    for f in WIDTHS:
        v = A[(w, f)]
        T6.append(f"| {fmt(w)}{' (default)' if v['default'] else ''} | {int(f):,} | {v['par']:,} | {v['val']} | {v['tmicro']} | {v['tmacro']} | {v['tauroc']} |")
cap6 = "**Table 6. Comparison of four block widths of the multi-scale convolutional block of DeepCoF-MCNN, for each of the four sets of windows run at every width, evaluated by validation AUPR and by test AUPR and AUROC on the 58 proteins (mean ± standard deviation over three training seeds)**"
cap_f3 = "**Figure 3. ROC curve (A) and precision–recall curve (B) of the pooled out-of-fold test scores of the sixteen settings of Table 6 on the 58 proteins, with one colour per set of windows and one line style per block width (mean of the curves of the three training seeds; dashed grey line, random level)**"
blk6 = [
    S("Results", "Table 6 gives the four block widths for each of the four sets of windows that were run at every width, with the same columns as Table 5; the rows with the width of 1,280 are the runs that Table 5 also holds.", "E038"),
    "", cap6, ""] + T6 + ["",
    S("Results", "In Table 6 the block width is the number of numbers that the block keeps for each residue, so a width of 1,280 keeps the width of the ESM-2 embedding and a smaller width reads the embedding through a narrower block.", "E038,E028"),
    S("Results", f"At a given set of windows the number of parameters is not ordered by the width, because the narrow widths add the two maps that enter and leave the block: for the four sets it is {min(par_f['64']):,} to {max(par_f['64']):,} at the width 64, {min(par_f['256']):,} to {max(par_f['256']):,} at the width 256 and {min(par_f['1280']):,} to {max(par_f['1280']):,} at the width 1,280.", "E038"),
    S("Results", f"In each of the four sets of windows the width of 1,280 had the highest validation AUPR, and the four values at that width ({min(big):.4f} to {max(big):.4f}) were above the twelve values at the widths 64, 128 and 256 ({min(small):.4f} to {max(small):.4f}).", "E038"),
    S("Results", f"The test micro AUPR of the sixteen settings ranged from {min(gridt.values()):.4f} to {max(gridt.values()):.4f}, and the width of 1,280 had the highest test micro AUPR of its set of windows in {n_t1280} of the four sets.", "E038"),
    "", "![Figure 3](figures/figure3_mcnn_width.png)", "", cap_f3, "",
    S("Results", f"Figure 3 shows the curves behind the test AUROC and the test micro AUPR of Table 6: at a recall of {REC[0]} the precision of the sixteen settings ranged from {min(pr0b):.4f} to {max(pr0b):.4f}, and at a false-positive rate of 0.2 the true-positive rate ranged from {min(roc02b):.4f} to {max(roc02b):.4f}.", "E038,E045"),
    ""]

a = L.index("### 3.2 Comparison of the settings of the multi-scale block"); b = L.index("### 3.3 Comparison with published models")
for l in L[a:b]:
    mm = re.search(r"\[claim:(C\d+)\]", l)
    if mm:
        rows.remove(byid.pop(mm.group(1)))
L[a:b] = ["### 3.2 Comparison of the settings of the multi-scale block", ""] + blk5 + blk6

TAG.write_bytes("\n".join(L).encode("utf-8"))
w = csv.DictWriter(buf := io.StringIO(newline=""), fieldnames=csv.DictReader(io.StringIO(raw)).fieldnames, lineterminator="\r\n" if "\r\n" in raw else "\n")
w.writeheader(); w.writerows(rows)
(MS / "claims.csv").write_bytes(buf.getvalue().encode("utf-8"))
print("done; claims", len(rows))
