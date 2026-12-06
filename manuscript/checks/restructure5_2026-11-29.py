"""One-off edit of 2026-11-29 (fifth pass, at the author's request; run once, backups in the scratchpad of the session).
1. Introduction 1.3 gets three sentences on the role of AURKA in disease, read in the full text of reference 12 (Europe PMC, PMC7809767, 2026-11-29): the tumour types in which
   AURKA is not overexpressed, the eleven tumour types in which high expression may be a prognostic marker, and alisertib (MLN8237) with its phase III assessment and its effect in childhood neuroblastoma.
2. Table 6 is split: Table 6 now holds the four block widths at the default set of windows (4, 8, 16) and Table 7 the validation AUPR of the four widths for each of the four sets of
   windows, as a grid. Figure 3 is redrawn with the four curves of Table 6 only. Tables 7 to 10 become 8 to 11.
Numbers come from experiments/results/e3_valid_and_test_2026-11-28.md and curves_typeIV58_2026-11-29.json; every statement of order is asserted.
Run: python -X utf8 checks/restructure5_2026-11-29.py   (from the folder manuscript)"""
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


def one(pat, repl):
    k = [i for i, l in enumerate(L) if pat in l]
    assert len(k) == 1, (pat, len(k))
    i = k[0]; L[i] = L[i].replace(pat, repl)
    m = re.search(r"\[claim:(C\d+)\] \[evidence:([^\]]*)\]\s*$", L[i])
    if m:
        r = byid[m.group(1)]
        setrow(m.group(1), r["section"], r["claim_kind"], re.sub(r" \[claim:C\d+\] \[evidence:[^\]]*\]\s*$", "", L[i]), m.group(2), r["analysis_intent"])


# ---------------- 1. the role of AURKA in disease ----------------
k = [i for i, l in enumerate(L) if l.startswith("Amplification and overexpression of AURKA are common in many types of solid tumour")]
assert len(k) == 1
add = [
    S("Introduction", "Of the 33 tumour types of the TCGA database, most express AURKA more strongly in tumour tissue than in normal tissue, the exceptions reported being pancreatic adenocarcinoma, pheochromocytoma and paraganglioma, skin cutaneous melanoma and thymoma [12].", "E032"),
    S("Introduction", "High expression of AURKA may be a prognostic marker in eleven tumour types of that database, among them liver hepatocellular carcinoma, lung adenocarcinoma, clear-cell renal cell carcinoma and uveal melanoma [12].", "E032"),
    S("Introduction", "Alisertib (MLN8237), a selective inhibitor of AURKA with a half-maximal inhibitory concentration of 1 nM, has finished a phase III clinical assessment, and it induces the proteasomal degradation of N-Myc in childhood neuroblastoma [12].", "E032"),
]
L[k[0] + 1:k[0] + 1] = add

# ---------------- 2. renumber the tables that follow (from the last) ----------------
for a, b in (("**Table 10. Placement", "**Table 11. Placement"), ("Table 10 gives, for each ligand", "Table 11 gives, for each ligand"), ("In Table 10 each row is one ligand", "In Table 11 each row is one ligand"),
             ("**Table 9. Residues of the second pocket", "**Table 10. Residues of the second pocket"), ("Table 9 gives, for each of the three seeds", "Table 10 gives, for each of the three seeds"), ("In Table 9 each row is one training seed", "In Table 10 each row is one training seed"),
             ("**Table 8. Comparison of DeepCoF-MCNN", "**Table 9. Comparison of DeepCoF-MCNN"), ("Table 8 gives the same measures", "Table 9 gives the same measures"), ("In Table 8 the measures are computed", "In Table 9 the measures are computed"),
             ("**Table 7. Comparison of DeepCoF-MCNN", "**Table 8. Comparison of DeepCoF-MCNN"), ("Table 7 gives the five measures of Table 4", "Table 8 gives the five measures of Table 4"), ("In Table 7 the row of DeepCoF-MCNN", "In Table 8 the row of DeepCoF-MCNN")):
    one(a, b)

# ---------------- 3. the two tables of the block width ----------------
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
CV = json.loads((RES / "curves_typeIV58_2026-11-29.json").read_text(encoding="utf-8"))
REC, FPR = CV["recall"], CV["fpr"]; i02 = FPR.index(0.2)
mu = lambda s: float(s.split(" ± ")[0])
SETS = ["4,8", "4,8,16", "4,8,16,32", "4,8,16,32,64"]; WIDTHS = ["64", "128", "256", "1280"]
fmt = lambda w: ", ".join(w.split(","))
DEF = "4,8,16"
d = {f: A[(DEF, f)] for f in WIDTHS}
val = {f: mu(v["val"]) for f, v in d.items()}; tmi = {f: mu(v["tmicro"]) for f, v in d.items()}
assert max(val, key=val.get) == "1280"
grid = {(w, f): mu(A[(w, f)]["val"]) for w in SETS for f in WIDTHS}
assert all(max(WIDTHS, key=lambda f: grid[(w, f)]) == "1280" for w in SETS)
big = [grid[(w, "1280")] for w in SETS]; small = [grid[(w, f)] for w in SETS for f in WIDTHS[:3]]
assert min(big) > max(small)
cur = lambda w, f: CV["ablation"][f"{w} · {f}"]
pr0 = [cur(DEF, f)["pr"][0] for f in WIDTHS]; roc02 = [cur(DEF, f)["roc"][i02] for f in WIDTHS]
T6 = ["| Block width | Parameters | Validation AUPR | Test micro AUPR | Test macro AUPR over clusters | Test AUROC |", "|---:|---:|---:|---:|---:|---:|"]
T6 += [f"| {int(f):,}{' (default)' if d[f]['default'] else ''} | {d[f]['par']:,} | {d[f]['val']} | {d[f]['tmicro']} | {d[f]['tmacro']} | {d[f]['tauroc']} |" for f in WIDTHS]
cap6 = "**Table 6. Comparison of four block widths of the multi-scale convolutional block of DeepCoF-MCNN, at the default set of windows (4, 8 and 16), evaluated by validation AUPR and by test AUPR and AUROC on the 58 proteins (mean ± standard deviation over three training seeds)**"
cap_f3 = "**Figure 3. ROC curve (A) and precision–recall curve (B) of the pooled out-of-fold test scores of the four block widths of Table 6 on the 58 proteins (mean of the curves of the three training seeds; dashed line, random level)**"
T7 = ["| Windows | Width 64 | Width 128 | Width 256 | Width 1,280 |", "|---|---:|---:|---:|---:|"]
T7 += [f"| {fmt(w)}{' (default)' if w == DEF else ''} | " + " | ".join(A[(w, f)]["val"] for f in WIDTHS) + " |" for w in SETS]
cap7 = "**Table 7. Validation AUPR of four block widths of the multi-scale convolutional block of DeepCoF-MCNN, for each of the four sets of windows run at every width (mean ± standard deviation over three training seeds)**"
blk = [
    S("Results", "Table 6 gives the four block widths that were run at the default set of windows, 4, 8 and 16, with the same columns as Table 5.", "E038"),
    "", cap6, ""] + T6 + ["",
    S("Results", "In Table 6 each row is one block width, which is the number of numbers that the block keeps for each residue, so a width of 1,280 keeps the width of the ESM-2 embedding and a smaller width reads the embedding through a narrower block.", "E038,E028"),
    S("Results", f"The number of parameters is not ordered by the width ({d['64']['par']:,} at the width 64, {d['128']['par']:,} at 128, {d['256']['par']:,} at 256 and {d['1280']['par']:,} at 1,280), because a width below 1,280 adds a linear map from the 1,280 numbers of the embedding to the width of the block, which the width of 1,280 does not need.", "E038,E028"),
    S("Results", f"The width of 1,280 had the highest validation AUPR of the four ({d['1280']['val']} against {min(val[f] for f in WIDTHS[:3]):.4f} to {max(val[f] for f in WIDTHS[:3]):.4f}), while the test micro AUPR of the four widths ranged from {min(tmi.values()):.4f} to {max(tmi.values()):.4f} and the width of 1,280 reached {d['1280']['tmicro']}.", "E038"),
    "", "![Figure 3](figures/figure3_mcnn_width.png)", "", cap_f3, "",
    S("Results", f"Figure 3 shows the curves behind the test AUROC and the test micro AUPR of Table 6: at a recall of {REC[0]} the precision of the four widths ranged from {min(pr0):.4f} to {max(pr0):.4f}, and at a false-positive rate of 0.2 the true-positive rate ranged from {min(roc02):.4f} to {max(roc02):.4f}.", "E038,E045"),
    "",
    S("Results", "Table 7 repeats the four widths for each of the four sets of windows that were run at every width, with the validation AUPR alone, which is the measure that the choice of the setting used.", "E038"),
    "", cap7, ""] + T7 + ["",
    S("Results", f"In Table 7 each row is one set of windows and each column one block width, and a cell is the validation AUPR of that setting; the four values of the column of the width 1,280 are the four rows of Table 5 that carry these sets of windows.", "E038"),
    S("Results", f"In each of the four sets of windows the width of 1,280 had the highest validation AUPR, and the four values at that width ({min(big):.4f} to {max(big):.4f}) were above the twelve values at the widths 64, 128 and 256 ({min(small):.4f} to {max(small):.4f}).", "E038"),
    S("Results", "The test scores of the twelve settings with a width below 1,280 are in the result file of this comparison and are not repeated here, because the choice of the setting used the validation AUPR alone.", "E038"),
    ""]
a = [i for i, l in enumerate(L) if l.startswith("Table 6 gives the four block widths for each of the four sets of windows")]
assert len(a) == 1
b = L.index("### 3.3 Comparison with published models")
for l in L[a[0]:b]:
    m = re.search(r"\[claim:(C\d+)\]", l)
    if m:
        rows.remove(byid.pop(m.group(1)))
L[a[0]:b] = blk

TAG.write_bytes("\n".join(L).encode("utf-8"))
w = csv.DictWriter(buf := io.StringIO(newline=""), fieldnames=csv.DictReader(io.StringIO(raw)).fieldnames, lineterminator="\r\n" if "\r\n" in raw else "\n")
w.writeheader(); w.writerows(rows)
(MS / "claims.csv").write_bytes(buf.getvalue().encode("utf-8"))
man = json.loads((MS / "source_manifest.json").read_text(encoding="utf-8"))
for s in man["sources"]:
    if s["evidence_id"] == "E032" and "full text" not in s["locator"]:
        s["locator"] += "; full text read in Europe PMC (PMC7809767) on 2026-11-29 for the sentences on the TCGA tumour types, the prognostic marker and alisertib"
(MS / "source_manifest.json").write_text(json.dumps(man, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
print("done; claims", len(rows))
