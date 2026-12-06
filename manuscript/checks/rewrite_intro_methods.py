"""Rewrite the Introduction and correct and complete the Methods of manuscript.md, at the author's request of 2026-11-28 ("check and rewrite, check the numbers exactly").
Numbers are read from the project files (labels, split, the summary of the AURKA structures, the selection of the MCNN setting, the parameter columns of the training results) or from the sentences replaced;
the checks that found errors are listed in the review notes. Runs once. No network.
  python -I -X utf8 rewrite_intro_methods.py
"""
import csv, hashlib, io, json, pathlib, re

MS = pathlib.Path(__file__).resolve().parent.parent
ROOT = MS.parent
V2 = ROOT / "dataset_v2"
ms = (MS / "manuscript.md").read_bytes().decode("utf-8").split("\n")
assert "C187" not in "\n".join(ms) and "Slot M2" in "\n".join(ms), "already applied"


def text(l): return " ".join(re.sub(r"\[claim:[^\]]*\]|\[evidence:[^\]]*\]", "", l).split())
def h(t): return hashlib.sha256(t.encode()).hexdigest()
def tagged(cid, t, ev): return f"{t} [claim:{cid}] [evidence:{ev}]"
def sha(p): return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


# ---- numbers -----------------------------------------------------------------------------------------------------
tsv = lambda p: list(csv.DictReader(open(V2 / p, encoding="utf-8", newline=""), delimiter="\t"))
l58, l68 = tsv("c1_protein_labels_typeIV58.tsv"), tsv("c1_protein_labels_typeIV.tsv")
s58 = {r["uniprot"] for r in l58}
out = [r for r in l68 if r["uniprot"] not in s58]
n_out, res_out = len(out), sum(int(r["length"]) for r in out)
pos_out = sum(len([x for x in r["pos"].split(",") if x]) for r in out)
len_lo, len_hi = min(int(r["length"]) for r in out), max(int(r["length"]) for r in out)
assert (n_out, res_out, pos_out) == (10, 13569, 178) and max(int(r["length"]) for r in l58) == 1132
c7 = (V2 / "c7_aurka_summary_2026-11-28.txt").read_text(encoding="utf-8")
usable = int(re.search(r"entries of AURKA kept: (\d+); chains dropped for low identity: (\d+)", c7).group(1))
wt_n, unread_n, mut_struct = (int(x) for x in re.search(r"\(WT\): (\d+);.*?\('\?'\): (\d+); entries with at least one resolved mutation: (\d+)", c7).groups())
n_forms, n_subs = (int(x) for x in re.search(r"distinct mutation forms \(resolved\): (\d+); distinct single substitutions: (\d+)", c7).groups())
n_unmapped = len(re.findall(r"'[A-Z]\d+[A-Z]': \d+", c7))
assert (usable, wt_n, unread_n, mut_struct, n_forms, n_subs, n_unmapped) == (200, 119, 16, 65, 18, 21, 2)
sel = (ROOT / "experiments" / "results" / "e3_mcnn_selection_2026-11-28.md").read_text(encoding="utf-8")
m = re.search(r"default \(windows 4,8,16, filters 1280\): mean ([\d.]+), SD over seeds ([\d.]+); highest mean: windows \(([\d, ]+)\) filters (\d+), ([\d.]+), gain over default ([+\-][\d.]+)", sel)
d_mean, d_sd, b_win, b_f, b_mean, b_gain = m.groups()
n_set = int(re.search(r"(\d+) settings", sel).group(1))
n_beat = int(re.search(r"(\d+) of \d+ settings beat the default by more than its SD", sel).group(1))
tv = (ROOT / "experiments" / "results" / "e3_valid_and_test_2026-11-28.md").read_text(encoding="utf-8")
par = {}
for l in tv.splitlines():
    c = [x.strip() for x in l.strip("|").split("|")]
    if l.startswith("| ") and len(c) >= 2 and c[1].isdigit() and c[0] in ("ESM2+MLP", "ESM2+MCNN", "ESM2+Probe+MCNN", "ESM2+Pairformer+MCNN", "ESM2+Geometry+MCNN", "DeepCoF-MCNN"):
        par[c[0]] = int(c[1])
assert par == {"ESM2+MLP": 86337, "ESM2+MCNN": 124289, "ESM2+Probe+MCNN": 130689, "ESM2+Pairformer+MCNN": 236227, "ESM2+Geometry+MCNN": 131969, "DeepCoF-MCNN": 250307}, par
assert 1280 * 5 + 1280 == par["ESM2+Geometry+MCNN"] - par["ESM2+MCNN"]

# ---- evidence -----------------------------------------------------------------------------------------------------
man_text = (MS / "source_manifest.json").read_text(encoding="utf-8")
man = json.loads(man_text)
indent = len(man_text.split("\n")[1]) - len(man_text.split("\n")[1].lstrip(" "))
assert json.dumps(man, indent=indent, ensure_ascii=False) == man_text.rstrip("\n")
e_next = max(int(s["evidence_id"][1:]) for s in man["sources"]) + 1
E_FEAT, E_RES, E_C7 = f"E{e_next:03d}", f"E{e_next + 1:03d}", f"E{e_next + 2:03d}"
unver = {"source_opened": False, "status": "unverified", "verified_by": "", "verified_on": ""}


def add_src(eid, title, files, extra=""):
    man["sources"].append({"authors": [], "confidentiality": "public", "evidence_id": eid, "identifiers": {"doi": "", "isbn": "", "pmcid": "", "pmid": "", "url": ""},
                           "locator": "boltz_direction/: " + "; ".join(f"{p} (sha256 {sha(ROOT / p)})" for p in files) + extra, "source_type": "other", "title": title, "verification": dict(unver), "year": None})


add_src(E_FEAT, "Project scripts that make the Boltz-2 groups S, G and Q, and the notes of the pilot runs", ["tools/s_run.py", "tools/q_run.py", "tools/g_features.py", "tools/q_features.py", "experiments/m3_notes.md"])
add_src(E_RES, "Project results of the choice of the MCNN setting and the parameter counts of the six models", ["experiments/results/e3_mcnn_selection_2026-11-28.md", "experiments/results/e3_valid_and_test_2026-11-28.md", "tools/e0_train_typeIV.py"])
add_src(E_C7, "Project count of the structural mutants of AURKA and the case scoring script", ["dataset_v2/c7_aurka_summary_2026-11-28.txt", "dataset_v2/c7_aurka_structures_2026-11-28.tsv", "dataset_v2/c7_aurka_mutant_sequences_2026-11-28.tsv", "tools/c7_aurka_mutants.py", "tools/case_features.py", "tools/case_score.py"])

# ---- helpers on the manuscript ------------------------------------------------------------------------------------
changed, added, deleted = {}, [], set()
cmax = max(int(x) for x in re.findall(r"\[claim:C(\d+)\]", "\n".join(ms)))
counter = [cmax]


def idx(cid):
    hit = [i for i, l in enumerate(ms) if f"[claim:{cid}]" in l]
    assert len(hit) == 1, (cid, hit)
    return hit[0]


def setc(cid, kind, t, ev):
    ms[idx(cid)] = tagged(cid, t, ev); changed[cid] = (kind, t, ev)


def newc(kind, t, ev, section="Methods"):
    counter[0] += 1; cid = f"C{counter[0]}"
    added.append((cid, section, kind, t, ev)); return cid, tagged(cid, t, ev)


def after(cid_or_line, items):
    i = idx(cid_or_line) if isinstance(cid_or_line, str) else cid_or_line
    lines = [newc(*it)[1] for it in items]
    ms[i + 1:i + 1] = lines
    return i + len(lines)


def drop(cid):
    del ms[idx(cid)]; deleted.add(cid)


# ---- Introduction -------------------------------------------------------------------------------------------------
a, b = ms.index("## 1 Introduction"), ms.index("## 2 Materials and Methods")
old = {}
for l in ms[a:b]:
    mm = re.search(r"\[claim:(C\d+)\]", l)
    if mm: old[mm.group(1)] = l
intro_changed = {
    "C031": ("factual", "The second study reports the same ordering, with per-structure medians of the AUPR of about 0.36 for type III and about 0.08 for type IV, and of the AUROC of about 0.91 and about 0.68 [3].", "E009"),
    "C036": ("factual", "The two studies share five of the first six authors [2,3].", "E008,E009"),
}
order = [["C011", "C012", "C029"], ["C014", "C013", "C030", "C031", "C036", "C015", "C032"], ["C016", "C017", "C018"], ["C019", "C020", "C021", "C037", "C022", "C033"],
         ["C152", "C153", "C154", "C155"], ["C156", "C157", "C158", "C159", "C160", "C185", "C186"], ["C023"], ["C024", "C025", "C035", "C161"], ["C026"]]
assert set(sum(order, [])) == set(old), set(old) ^ set(sum(order, []))
new_intro = [""]
for para in order:
    for cid in para:
        if cid in intro_changed:
            k, t, e = intro_changed[cid]; new_intro.append(tagged(cid, t, e)); changed[cid] = (k, t, e)
        else:
            new_intro.append(old[cid])
    new_intro.append("")
ms[a + 1:b] = new_intro

# ---- Methods ------------------------------------------------------------------------------------------------------
c122 = ms[idx("C122")]
c122 = re.sub(r"the 10 proteins of 1,161 to 1,711 residues \(139 positive residues, 11,226 residues\)", f"the {n_out} proteins of {len_lo:,} to {len_hi:,} residues ({pos_out} positive residues, {res_out:,} residues)", c122)
assert f"{pos_out} positive residues" in c122
setc("C122", "numeric", text(c122), "E026,E023")
setc("C112", "method", "The features of a protein are stored in one file for each group, named by its UniProt accession, and a feature that is missing is recorded as a flag and not filled.", "E005,E" + E_FEAT[1:])
# Boltz-2 settings (Slot M2)
i = next(k for k, l in enumerate(ms) if l.startswith("**[Slot M2:"))
del ms[i]
items = [("method", "Boltz-2 version 2.2.1 was run in its own environment (Python 3.11.7, torch 2.5.1 with CUDA 12.1, numpy 1.26.4) on one GPU with 16 GB, with the weights read from a local copy and the optimised kernels switched off.", f"{E_FEAT},E020"),
         ("method", "Every input holds the full UniProt sequence of one protein as a single chain with an empty multiple sequence alignment, so that Boltz-2 reads the sequence only, and the numbers of recycling and of sampling steps are the defaults of the program and were not set.", E_FEAT),
         ("method", "For the groups S and G one structure sample was drawn with seed 2026 and the representations of the Pairformer were written, and for the group Q three samples were drawn with seed 2026 for each of the three fragments in each of the two conditions.", E_FEAT)]
lines = [newc(*it)[1] for it in items]
ms[i:i] = lines
ms.insert(i + len(lines), "**[Slot M2: the number of the 58 proteins for which one of the groups S, G and Q is missing and receives the flag. Not read yet.]**")
setc("C075", "method", "Group G holds five numbers for each residue, taken from the apo structure that Boltz-2 predicts without a ligand: the confidence that Boltz-2 gives to the residue, the number of residues whose C-beta lies within 10 Å of its own C-beta (C-alpha for glycine) divided by 40, its relative solvent accessibility (Shrake–Rupley, probe radius 1.4 Å), the distance of its C-beta to the centre of the anchors of the ATP pocket divided by 50, and its position in the chain divided by the length of the chain; the anchors are the glycine-rich loop, the lysine of the VAIK motif and the aspartate of the DFG motif, found from the sequence and not from any ligand.", E_FEAT + ",E005")
setc("C084", "method", "The geometry vector <i>γ</i><sub><i>i</i></sub> of group G (five numbers) and the four numbers <i>q</i><sub><i>i</i></sub> of group Q each pass through one linear map to 1,280 numbers, <i>W</i><sub>G</sub> and <i>W</i><sub>Q</sub>, without a gate, and all maps are learned together with the layers of ESM2+MCNN.", "E005," + E_RES)
setc("C085", "numeric", f"The parameter counts of the training runs are {par['ESM2+Pairformer+MCNN']:,} for ESM2+Pairformer+MCNN, {par['ESM2+Geometry+MCNN']:,} for ESM2+Geometry+MCNN, {par['ESM2+Probe+MCNN']:,} for ESM2+Probe+MCNN and {par['DeepCoF-MCNN']:,} for DeepCoF-MCNN.", E_RES)
setc("C086", "method", "During training the Boltz-2 terms of a whole protein are set to zero with probability 0.2, so that the network does not depend on them for every protein.", "E005,E019")
j = next(k for k, l in enumerate(ms) if l.startswith("**[Slot M3:"))
del ms[j]
for k, l in enumerate(ms):
    if l.startswith("| ESM2+Geometry+MCNN |"): ms[k] = l.replace("[Slot M3]", f"{par['ESM2+Geometry+MCNN']:,}")
    if l.startswith("| DeepCoF-MCNN |"): ms[k] = l.replace("[Slot M3]", f"{par['DeepCoF-MCNN']:,}")
assert not any("[Slot M3]" in l for l in ms)
# choice of the MCNN setting, after the neighbourhood paragraph
k = idx("C130")
after(k, [("numeric", f"The windows 4, 8 and 16 with no projection were set before any model was trained; on 2026-11-28 {n_set} settings of DeepCoF-MCNN (two to five windows and a block width of 64, 128, 256 or 1,280) were compared on the validation AUPR over the three seeds, by a rule fixed before the comparison: a setting replaces the default only when its mean validation AUPR exceeds that of the default by more than the standard deviation of the default over the seeds, and no test score is read for this choice.", E_RES),
          ("numeric", f"The default had a mean validation AUPR of {d_mean} with a standard deviation of {d_sd} over the seeds, the highest mean was {b_mean} for the windows {b_win.replace(' ', '')} with the width {b_f}, a gain of {b_gain.lstrip('+')}, and {n_beat} of the {n_set} settings passed the rule, so the default was kept.", E_RES)])
# random level
k = idx("C099")
after(k, [("method", "The random level of a measure is its mean over 200 draws, in each of which every residue of the 58 proteins receives a score drawn uniformly at random, with seed 2026.", "E019,E029")])
# software and hardware
setc("C103", "method", "The embedding and the training were run on one server with an NVIDIA GeForce RTX 4060 Ti GPU of 16 GB in an environment with torch 2.5.1 (CUDA 12.1), transformers 4.48.1, numpy 2.3.4 and scikit-learn 1.7.2, with the model weights read offline, and Boltz-2 was run on the same server in the environment described above.", "E016," + E_FEAT)
# the case
setc("C177", "numeric", f"The mutant forms of AURKA are the distinct sets of substitutions that the headers of the {usable} usable structures list for their polymer chains, translated into the numbering of UniProt and kept only when the amino acid replaced is the one of UniProt at that position; {wt_n} structures carry no substitution, {mut_struct} carry substitutions that make {n_forms} distinct mutant forms with {n_subs} distinct substitutions, {unread_n} structures have a field that gives no substitution, and {n_unmapped} substitutions written in a header cannot be placed on the UniProt sequence and are not used.", E_C7)
setc("C178", "method", "The sequence of a form is the sequence of UniProt with its substitutions, the wild-type letter of each substitution being checked, and it is read in full (403 residues) although the structures cover only part of it; its features are made by the same code as for the 58 proteins, with the same settings (ESM-2 embedding, the apo run for the groups S and G, the probe runs for the group Q, empty alignment, seed 2026), and the wild type is run again through the whole chain as a control.", E_C7 + ",E005")
setc("C172", "method", "The model of the case is DeepCoF-MCNN, in the weights that it has when AURKA is in the test part (fold 2), the case uses the scores that this model gives to the residues of AURKA in each of the three training seeds, and the mutant forms are scored by the same weights and are never used in training.", f"E028,E025,{E_C7}")
setc("C179", "method", "For each seed, and for each <i>k</i>, <i>M</i> is the set of the Jaccard indices (Equation 9) between <i>T</i><sub><i>k</i></sub> of each mutant form and <i>T</i><sub><i>k</i></sub> of the wild type of the same seed, and <i>S</i> is the set of the Jaccard indices between <i>T</i><sub><i>k</i></sub> of the wild type of each of the two other seeds and <i>T</i><sub><i>k</i></sub> of the wild type of this seed; the case passes this part at <i>k</i> when the median of <i>M</i> is at least the median of <i>S</i>, so that a substitution moves the highest scores no more than the training seed does, and no threshold is set; seed 2026 is the declared reference and the other two seeds are shown in the same way.", E_C7 + ",E035")
cc = idx("C179")
after(cc, [("method", "Two controls are read before the scores of the case: the out-of-fold scores of the run that scores the forms must equal, file for file, those of the earlier run of the same seed, and the wild type run again through the whole chain is compared with the stored scores of AURKA, which measures the noise of the chain itself.", E_C7)])

# review notes
npt = max(int(x) for x in re.findall(r"^(\d+)\. ", "\n".join(ms[ms.index("# REVIEW NOTES — delete before submission"):]), flags=re.M))
while ms[-1] == "":
    ms.pop()
ms += ["", f"{npt + 1}. CHECKED AND REWRITTEN 2026-11-28 at the author's request (`checks/rewrite_intro_methods.py`). Numbers recomputed from the files: the 58 proteins (35,188 residues, 1,295 positive, 4 longer than 1,022, longest 1,132, shortest 298), the clusters (45, 39 single, largest 9 proteins with 524 positives), the five folds (all rows of Table 2 and the validation parts of 8 to 10 proteins and 140 to 284 positives), the parameter counts (86,337; 124,289; 236,227; 130,689; 131,969; 250,307), and the case (200 usable structures, 119 without substitution, 65 with, 18 forms, 21 substitutions, 16 unreadable). "
       f"Errors found and corrected: (a) C122 gave 139 positive residues and 11,226 residues for the ten proteins that were left out; the files give {pos_out} and {res_out:,} (the 68 proteins hold 1,473 positives, the 58 hold 1,295); "
       "(b) C112 said that the features are keyed by a hash of the sequence, the version, the numbers of steps and the seed, which no script does (the files are named by the UniProt accession), and is rewritten; "
       "(c) Slot M3: the group G has five numbers (not six), so ESM2+Geometry+MCNN has 131,969 and DeepCoF-MCNN 250,307 parameters (counted by the training runs; the self-test of the trainer still uses six numbers for G and asserts the older counts 133,249 and 251,587); "
       "(d) the probability of switching off the Boltz-2 terms is 0.2 (decided 2026-11-27); (e) the case: the forms are scored by the fold-2 model for each of the three seeds, the reference is the wild type of the same seed, and the other seeds are shown in the same way (as in `tools/case_score.py`); the earlier text used the weights of seed 2026 only. "
       "The numbers quoted from references 2 and 3 were found again in their full texts (Europe PMC, PMC13217555 and PMC13347374) and those of reference 7 in the arXiv record; references 4, 5, 6, 8, 9 and 10 were compared with their abstracts only. "
       "Introduction: the order of the first citations is now 1 to 14 (Boltz-2 and ESM-2 before AF2BIND), C031 and C036 are shorter, and the sentences are grouped in nine paragraphs. "
       "Methods: new sentences for the Boltz-2 settings, the five numbers of G, the choice of the MCNN setting, the random level, and the controls of the case; the sentence on the hardware now covers the Boltz-2 runs. "
       "Not done: Slot M2 (the number of proteins without Boltz-2 features; it is in the server files `s_qc.tsv` and `q_qc.tsv`), Slot M4 (times), the co-folding test of seven ligands (a plausibility test declared in `17_mutation_pocket_test.md` section 5i and not run; it is left out of the Methods until it is run), and the features and scores of the mutant forms (the run was in progress). "
       "The maximum areas for the solvent accessibility of group G come from the literature as written in the code and were not checked in this project.", ""]
(MS / "manuscript.md").write_bytes("\n".join(ms).encode("utf-8"))
(MS / "source_manifest.json").write_bytes((json.dumps(man, indent=indent, ensure_ascii=False) + "\n").encode("utf-8"))

# claims.csv
raw = (MS / "claims.csv").read_bytes()
lines = raw.decode("utf-8").split("\r\n")[:-1]


def csv_line(f):
    buf = io.StringIO(); csv.writer(buf, lineterminator="").writerow(f); return buf.getvalue()


outl = []
for l in lines:
    cid = l.split(",")[0]
    if cid in deleted:
        continue
    if cid in changed:
        f = next(csv.reader([l])); k, t, e = changed[cid]
        f[2], f[3], f[4] = k, h(" ".join(t.split())), e.replace(",", ";"); l = csv_line(f)
    outl.append(l)
for cid, sec, k, t, e in added:
    outl.append(csv_line([cid, sec, k, h(" ".join(t.split())), e.replace(",", ";"), "unverified", "not_estimated", "descriptive" if k == "numeric" else "not_applicable"]))
(MS / "claims.csv").write_bytes(("\r\n".join(outl) + "\r\n").encode("utf-8"))
print("changed", sorted(changed), "added", [c[0] for c in added], "evidence", E_FEAT, E_RES, E_C7)
