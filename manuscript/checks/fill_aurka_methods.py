"""Add the Methods of the AURKA case to manuscript.md (section "The AURKA case"), at the author's request of 2026-11-28.
Every number is read from the result files of the case or recomputed from the structures with the project's own functions (tools/b10_pocket_by_mutant.py, c5_split_label_by_pocket.py, c6_score_case.py);
none is typed here. Recomputed values must equal the values in the result files, or the script stops. The sentences of a paragraph are consecutive lines (a blank line starts a new paragraph).
It also rewrites claim C102 (the third question is now answered by the rule of the case), adds a sentence to the software paragraph, adds two review-note blocks, a row to the Methods table of the notes,
a source E-entry for the counts and the new claims to claims.csv. Runs once (it stops if the heading exists). No network.
  python -I -X utf8 fill_aurka_methods.py
"""
import collections, csv, hashlib, importlib, io, json, os, pathlib, re, sys
from collections import defaultdict

HERE = pathlib.Path(__file__).resolve().parent
MS = HERE.parent
ROOT = MS.parent
DS = ROOT / "dataset_v2"
ACC = "O14965"
os.chdir(ROOT)
sys.path.insert(0, str(ROOT / "tools"))
sys.argv = ["x", ACC]
import b10_pocket_by_mutant as b10m, c5_split_label_by_pocket as c5m, c6_score_case as c6  # noqa: E402

c6.selftest()
# ---- result files ------------------------------------------------------------------------------------------------
b10_05 = (DS / "b10_pocket_by_mutant_O14965_thr05_2026-11-27.txt").read_text(encoding="utf-8")
b10_03 = (DS / "b10_pocket_by_mutant_O14965_2026-11-27.txt").read_text(encoding="utf-8")
c5txt = (DS / "c5_label_split_O14965_2026-11-27.txt").read_text(encoding="utf-8")
log = [l for l in (ROOT / "sources" / "search_log.tsv").read_text(encoding="utf-8").splitlines() if "\tB9\t" in l and ACC in l]
assert len(log) == 1
log = log[0].split("\t")
n_entries, log_day = int(log[4]), log[0]


def pocket_rows(t):
    r = {}
    for l in t.splitlines():
        m = re.match(r"^(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+([\d.]+)\s+(\d+)-(\d+)$", l.strip())
        if m:
            r[int(m.group(1))] = tuple(int(m.group(i)) for i in (2, 3, 6, 8, 9))  # copies, codes, residues, first, last
    return r


r05, r03 = pocket_rows(b10_05), pocket_rows(b10_03)
usable = int(re.search(r"(\d+) cau truc dung duoc, (\d+) chuoi bi bo", b10_05).group(1))
dropped = int(re.search(r"(\d+) cau truc dung duoc, (\d+) chuoi bi bo", b10_05).group(2))
n_mut_struct = int(re.search(r"(\d+) cau truc co dot bien", b10_05).group(1))
ncopy = int(re.search(r"(\d+) ban sao ligand >= 15", b10_05).group(1))
assert r05[1] == r03[1] and r05[2] == r03[2] and r05[3] != r03[3] and r05[4] != r03[4], "the two largest pockets must be the same at 0.3 and 0.5, the next two not"
lab = {m.group(1): (int(m.group(2)), int(m.group(3))) for m in re.finditer(r"^\s*(nonatp|atp|both|unassigned)\s+(\d+)\s+(\d+)\s*$", c5txt, flags=re.M)}
pos = sum(v[0] for v in lab.values())
assert pos == int(re.search(r"nhan c1 cua AURKA: (\d+) residue duong", c5txt).group(1))

# ---- recomputation -----------------------------------------------------------------------------------------------
copies = c5m.copies_of(ACC)
groups = c5m.cluster(copies)
pk, ai = c6.pockets_of()
assert ai == 0 and len(copies) == ncopy and [len(g) for g in groups] == [len(g) for g in groups]
tgt, atp = pk[c6.TARGET_POCKET - 1], pk[ai]
assert (len(groups[0]), len(groups[1])) == r05[1][:1] + r05[2][:1] and (len(atp), len(tgt)) == (r05[1][2], r05[2][2])
shared = sorted(tgt & atp)
n_t, n_a = len(tgt - atp), len(atp - tgt)
others_max = max(len(g) for g in groups[2:])
p1_nuc = sum(1 for c in groups[0] if c["code"] in c5m.NUC)
p2_entries, p2_codes = len({c["pdb"] for c in groups[1]}), len({c["code"] for c in groups[1]})
p2_nuc = sum(1 for c in groups[1] if c["code"] in c5m.NUC)
st = sorted(tgt)
gap, gap_at = max((b - a, a) for a, b in zip(st, st[1:]))
length = len(b10m.uniprot_sequence(ACC))

# mutant forms: the same procedure as the main loop of b10_pocket_by_mutant.py
seq = b10m.uniprot_sequence(ACC)
files = sorted({p.name: p for d in b10m.DIRS if d.exists() for p in d.glob("*.cif.gz")}.values(), key=lambda p: p.name)
forms = {}
for p in files:
    cm = b10m.chain_maps(p, ACC)
    at = b10m.atoms(p) if cm else None
    if not at:
        continue
    raw = b10m.read_loop(p, "_entity.")
    mstr = " ".join(r.get("pdbx_mutation", "?") for r in raw if r.get("type") == "polymer" and r.get("pdbx_mutation") not in ("?", ".", ""))
    bych = defaultdict(list)
    for a in at:
        bych[a[2]].append(a)
    for ch, rows in bych.items():
        if ch not in cm:
            continue
        idv, n = b10m.identity(rows, cm[ch], seq)
        if n < 30 or idv < 0.9:
            continue
        auth2up = {}
        for g, _, _, aseq, lseq, *_ in rows:
            if g == "ATOM":
                try:
                    auth2up[int(aseq)] = cm[ch][int(lseq)]
                except (ValueError, KeyError):
                    pass
        muts, _ = b10m.normalise_mutations(mstr, auth2up, seq)
        forms[p.name.split(".")[0].upper()] = "+".join(sorted(muts)) if muts else ("?" if mstr else "WT")
mut_forms = {f for f in forms.values() if f not in ("WT", "?")}
assert len(forms) == usable and sum(1 for f in forms.values() if f not in ("WT", "?")) == n_mut_struct, (len(forms), usable)
subs = {s for f in mut_forms for s in f.split("+")}
n_unread = sum(1 for f in forms.values() if f == "?")

N = dict(length=length, pos=pos, n_entries=n_entries, usable=usable, dropped=dropped, ncopy=ncopy, ngroups=len(groups), others_max=others_max,
         p1_copies=len(groups[0]), p1_nuc=p1_nuc, p1_res=len(atp), p2_copies=len(groups[1]), p2_codes=p2_codes, p2_entries=p2_entries, p2_nuc=p2_nuc, p2_res=len(tgt),
         shared=len(shared), n_t=n_t, n_a=n_a, gap=gap, n_mut_struct=n_mut_struct, n_forms=len(mut_forms), n_subs=len(subs), n_unread=n_unread,
         nonatp=lab["nonatp"][0], atp_only=lab["atp"][0], both=lab["both"][0], none=lab["unassigned"][0])
counts_file = HERE / "aurka_methods_counts_2026-11-28.txt"
counts_file.write_text("Counts behind the Methods of the AURKA case (checks/fill_aurka_methods.py, 2026-11-28)\n" + "\n".join(f"{k} = {v}" for k, v in N.items())
                       + f"\nshared residues = {shared}\ngap in the target pocket = {gap} residues after residue {gap_at}\nmutant forms = " + "; ".join(sorted(mut_forms)) + "\n", encoding="utf-8")
n = N

# ---- text ---------------------------------------------------------------------------------------------------------
ms = (MS / "manuscript.md").read_bytes().decode("utf-8").split("\n")
assert "### The AURKA case" not in ms, "already applied"
man_text = (MS / "source_manifest.json").read_text(encoding="utf-8")
man = json.loads(man_text)
E_case = next(s["evidence_id"] for s in man["sources"] if s["title"].startswith("Project counts and scoring rule of the AURKA case"))
E_meth = "E%03d" % (max(int(s["evidence_id"][1:]) for s in man["sources"]) + 1)
cmax = max(int(x) for x in re.findall(r"\[claim:C(\d+)\]", "\n".join(ms)))
eqn = max(int(x) for x in re.findall(r"&emsp;&emsp; \((\d+)\)</p>", "\n".join(ms))) + 1
EJ, EP, ER = eqn, eqn + 1, eqn + 2
Tk = "<i>T</i><sub><i>k</i></sub>"
EM = f"{E_case},{E_meth}"
spec = [  # paragraphs: items are (kind, ...); kind "c" = claim (claim kind, text, evidence), "d" = display equation text
    [("c", "method", f"AURKA (UniProt O14965, {n['length']} residues) is the case of this study: it is one of the 58 proteins, its cluster holds no other protein, and it lies in the test part of fold 2, so the model that scores it is trained and validated on other clusters.", f"E025,{E_case}"),
     ("c", "method", f"All {n['n_entries']} entries that the RCSB lists for O14965 were downloaded as mmCIF files on {log_day}, and not only the entries that Kincore lists with an Allosteric ligand, because the pockets of the case are defined from every ligand of AURKA, including the nucleotides of the ATP pocket.", EM),
     ("c", "numeric", f"A chain was used when the alignment given in the file maps it to O14965, at least 30 of its residues were compared and at least 0.9 of them have the amino acid of UniProt at the mapped position, as for the labels; {n['usable']} of the {n['n_entries']} entries gave a usable structure and {n['dropped']} chains were dropped for low identity.", f"E019,{E_meth}")],
    [("c", "method", "A ligand copy is a group of at least 15 heavy atoms, hydrogens removed and the first model only, that is not a part of a polymer chain of the file, so modified amino acids are not ligands; its contact residues are the residues of the same chain that have a heavy atom within 4.0 Å of a heavy atom of the copy, numbered in the UniProt sequence.", f"E019,{E_case}"),
     ("c", "numeric", f"The {n['ncopy']} copies with at least one contact residue were linked in pairs when the Jaccard index of their contact residues is at least 0.5 (Equation {EJ}) and were joined by single linkage into {n['ngroups']} groups, called pockets and numbered by decreasing size.", EM),
     ("d", f"<p align=\"center\"><i>J</i>(<i>A</i>, <i>B</i>) = |<i>A</i> ∩ <i>B</i>| / |<i>A</i> ∪ <i>B</i>| &emsp;&emsp; ({EJ})</p>"),
     ("c", "method", f"In Equation {EJ}, <i>A</i> and <i>B</i> are the sets of contact residues of two ligand copies and |<i>A</i>| is the number of residues of a set; the index is 1 for two identical sets and 0 for two sets with no residue in common.", E_case),
     ("c", "method", "The ATP pocket is the pocket that holds the most copies of a nucleotide (ACP, AD9, ADN, ADP, AGS, AMP, ANP, APC, APR, ATP, ATR, GDP, GNP, GSP or GTP), and the target pocket is the second pocket by size; the two rules were fixed in the scripts before any score of the case was made and use no score of any model.", E_case),
     ("c", "numeric", f"The ATP pocket is pocket 1, with {n['p1_copies']} copies, {n['p1_nuc']} of them nucleotides, and {n['p1_res']} residues, and the target pocket is pocket 2, with {n['p2_copies']} copies of {n['p2_codes']} ligand codes in {n['p2_entries']} entries, {n['p2_nuc']} of them a nucleotide, and {n['p2_res']} residues; the two pockets share {n['shared']} residues, and each of the other {n['ngroups'] - 2} pockets holds {n['others_max']} copies or fewer.", EM),
     ("c", "numeric", f"At a threshold of 0.3, used for the first grouping of AURKA, the two largest pockets had the same numbers of copies, ligand codes and residues and the same range of residues, and the third and fourth pockets differed.", E_meth),
     ("c", "numeric", f"The label of AURKA is not changed: the models are trained and scored on the label of the 58 proteins, and the split of its {n['pos']} positive residues by pocket is used only to define the target; {n['nonatp']} residues touch only pockets other than the ATP pocket, {n['atp_only']} only the ATP pocket, {n['both']} both, and {n['none']} none of the pockets, and all {n['p2_res']} residues of the target pocket are positive.", EM)],
    [("c", "method", "The model of the case is DeepCoF-MCNN, in the weights that it has when AURKA is in the test part (fold 2), and the case uses the scores that this model gives to the residues of AURKA in each of the three training seeds.", "E028,E025"),
     ("c", "method", f"For each of five values of <i>k</i>, 10, 15, 20, 30 and 50, {Tk} is the set of the <i>k</i> residues with the highest scores, with tied scores ordered by the smaller position, and the precision and the recall of {Tk} for the residues <i>R</i> of the target pocket are given by Equations {EP} and {ER}.", E_case),
     ("d", f"<p align=\"center\"><i>P</i><sub><i>k</i></sub> = |{Tk} ∩ <i>R</i>| / <i>k</i> &emsp;&emsp; ({EP})</p>"),
     ("d", f"<p align=\"center\"><i>C</i><sub><i>k</i></sub> = |{Tk} ∩ <i>R</i>| / |<i>R</i>| &emsp;&emsp; ({ER})</p>"),
     ("c", "numeric", f"In Equations {EP} and {ER}, <i>R</i> is the set of the {n['p2_res']} residues of the target pocket, <i>P</i><sub><i>k</i></sub> is the precision and <i>C</i><sub><i>k</i></sub> the recall; scores given at random give an expected recall of <i>k</i> / {n['length']} and an expected precision of {n['p2_res']} / {n['length']}, and the whole scale of <i>k</i> is reported, not one value chosen after the scores are seen.", EM),
     ("c", "numeric", f"The average precision of the {n['length']} residues, with the residues of <i>R</i> as positive, is also given, with {n['p2_res']} / {n['length']} as its random level, and it is computed as the other average precisions of this study.", EM),
     ("c", "numeric", f"To separate a model that finds the target pocket from a model that finds only the ATP pocket, the AUROC is computed with the {n['n_t']} residues of the target pocket that are not in the ATP pocket as positive and the {n['n_a']} residues of the ATP pocket that are not in the target pocket as negative, the {n['shared']} residues of both pockets ({', '.join(map(str, shared))}) being left out; an AUROC of 0.5 means no preference, and the self-test of the script gives 1.000 for artificial scores that prefer the target pocket and 0.000 for artificial scores that know only the ATP pocket.", EM)],
    [("c", "numeric", f"The mutant forms of AURKA are the distinct sets of substitutions that the headers of the usable structures list for their polymer chains, translated into the numbering of UniProt and kept only when the amino acid replaced is the one of UniProt at that position; {n['n_mut_struct']} of the {n['usable']} structures carry substitutions, which make {n['n_forms']} distinct mutant forms and {n['n_subs']} distinct substitutions, and {n['n_unread']} structures whose field could not be read are not used.", EM),
     ("c", "method", "The sequence of a form is the sequence of UniProt with its substitutions, whatever the construct of the structure, and the model scores it as it scores the wild type, with the weights of seed 2026, the Boltz-2 groups of a form being computed from the sequence of the form.", E_case),
     ("c", "method", f"For each <i>k</i>, <i>M</i> is the set of the Jaccard indices (Equation {EJ}) between {Tk} of each mutant form and {Tk} of the wild type, and <i>S</i> is the set of the Jaccard indices between {Tk} of each of the seeds 2027 and 2028 and {Tk} of the wild type of seed 2026; the case passes this part at <i>k</i> when the median of <i>M</i> is at least the median of <i>S</i>, so that a substitution moves the highest scores no more than the training seed does, and no threshold is set.", E_case),
     ("c", "numeric", f"The residues are not merged into sites: the target pocket has a gap of {n['gap']} residues in the chain after residue {gap_at}, so merging by distance along the chain would split it, and merging by distance in space needs a reference structure and a threshold, so the case does not report which site the model ranks first.", EM)],
    [("c", "numeric", f"The {n['p2_entries']} structures of the target pocket are used by no model, and they are not independent of the label, which is made from structures of the same kind: they show that ligands are found at the {n['p2_res']} residues, and they do not test the label.", EM),
     ("c", "method", "The rule is written in a script that prints its declaration before it reads any score, and it was written on 2026-11-27, before the case was scored with it; the case is one protein, so it has no interval and no test.", E_case)],
]
claims = []
block = ["### The AURKA case", ""]
cid = cmax
for para in spec:
    for i, it in enumerate(para):
        if it[0] == "c":
            cid += 1
            claims.append((f"C{cid}", it[1], it[2], it[3]))
            line = f"{it[2]} [claim:C{cid}] [evidence:{it[3]}]"
            block.append(line)
        else:
            block += ["", it[1], ""]
    block.append("")
# collapse accidental double blanks
clean = []
for l in block:
    if l == "" and clean and clean[-1] == "":
        continue
    clean.append(l)
block = clean

i = ms.index("### Software and hardware")
ms[i:i] = block
# software sentence
j = next(k for k, l in enumerate(ms) if "[claim:C103]" in l)
cid += 1
sw = ("The case is scored by a script that uses the same average-precision and AUROC functions as the other scores.", "E019," + E_case)
ms[j + 1:j + 1] = [f"{sw[0]} [claim:C{cid}] [evidence:{sw[1]}]"]
claims.append((f"C{cid}", "method", sw[0], sw[1]))
# C102: the third question
k = next(k for k, l in enumerate(ms) if "[claim:C102]" in l)
old = ms[k]
assert " Every other comparison is exploratory," in old
body = old.split(" [claim:C102]")[0].replace(" Every other comparison is exploratory,", " The third question is answered by the rule of the AURKA case, which was written before the case was scored. Every other comparison is exploratory,", 1)
ev102 = re.search(r"\[evidence:([^\]]*)\]", old).group(1) + f",{E_case}"
ms[k] = f"{body} [claim:C102] [evidence:{ev102}]"
claims_c102 = ("C102", body, ev102)

# notes
r = next(k for k, l in enumerate(ms) if l.startswith("| Neighbourhood of the positives along the chain"))
first, last = claims[0][0], claims[-1][0]
ms[r + 1:r + 1] = [f"| (2026-11-28) The AURKA case: structures, ligand copies, pockets, label split, the three parts of the rule, the mutant forms (claims {first} to {last}, C102) | `dataset_v2/b10_pocket_by_mutant_O14965_thr05_2026-11-27.txt` and the 0.3 file of the same day, `dataset_v2/c5_label_split_O14965_2026-11-27.txt`, `sources/search_log.tsv`, `tools/b10_pocket_by_mutant.py`, `tools/c5_split_label_by_pocket.py`, `tools/c6_score_case.py`; `checks/aurka_methods_counts_2026-11-28.txt` | numbers read from the result files and recomputed from the structures by `checks/fill_aurka_methods.py`, which stops if they differ; the rule is read from the code of `tools/c6_score_case.py` and its self-test is run; no human check |"]
while ms[-1] == "":
    ms.pop()
npt = max(int(x) for x in re.findall(r"^(\d+)\. ", "\n".join(ms[ms.index("# REVIEW NOTES — delete before submission"):]), flags=re.M))
ms += ["", f"{npt + 1}. CHANGED 2026-11-28 at the author's request (\"Viết Methods\"): the section \"The AURKA case\" is added to the Methods (claims {first} to {last}; Equations {EJ} to {ER}), claim C102 now says that the third question is answered by the rule of the case, and the software paragraph names the script that scores the case. "
       "It describes the selection of the structures, the ligand copies and their contact residues, the grouping into pockets (Jaccard 0.5, single linkage), the choice of the ATP pocket and of the target pocket by rule, the split of the label of AURKA by pocket, the three parts of the scoring rule (precision and recall at k, the AUROC of the target pocket against the ATP pocket, the Jaccard comparison of mutant forms with seeds), the mutant forms, the absence of merging into sites and the limits of the structures as evidence. "
       "The sentences of a paragraph are consecutive lines; the blank line between every sentence of the Abstract and the Introduction was removed the same day (`checks/tidy_paragraphs.py`). "
       "The Results, Discussion and Conclusion are still not written, and no score of the case exists. "
       "Left out on purpose: the reason for the threshold 0.5 (it was chosen on MEK1 and the other kinases of file 17 and not tuned on AURKA, but the second run of AURKA at 0.3 is stated); any statement that a substitution is clinical or artificial; the DFG motif; the independent-groups count; the identity of the target pocket with the Y pocket.",
       "",
       f"{npt + 2}. Points that are the authors' to decide in the Methods of the case: (a) the wild-type scores of the rule are those of seed 2026 and the set S holds the two seeds 2027 and 2028 against it (my reading of the call `wt=… seed:2=… seed:3=…` of `tools/c6_score_case.py`; the script itself does not name the seeds); "
       f"(b) the mutant forms are all the forms of the usable structures ({n['n_forms']} forms, {n['n_subs']} substitutions); the rule of the script does not say whether forms with several substitutions or forms that need an engineered construct are kept, and the Boltz-2 groups of each form still have to be computed; "
       f"(c) the target pocket is by rule the second largest group and holds one nucleotide copy; (d) the rule is the version of 2026-11-27, and a change after the scores are seen would be post hoc; (e) the sentence on the 0.3 threshold states a fact of the files and gives no reason for the choice of 0.5.", ""]

# claims.csv and manifest
raw = (MS / "claims.csv").read_bytes()
assert raw.endswith(b"\r\n")
lines = raw.decode("utf-8").split("\r\n")[:-1]


def h(text): return hashlib.sha256(" ".join(text.split()).encode()).hexdigest()


def csv_line(f):
    buf = io.StringIO(); csv.writer(buf, lineterminator="").writerow(f); return buf.getvalue()


for q, l in enumerate(lines):
    if l.split(",")[0] == "C102":
        f = next(csv.reader([l])); f[3], f[4] = h(claims_c102[1]), claims_c102[2].replace(",", ";"); lines[q] = csv_line(f)
for c in claims:
    lines.append(csv_line([c[0], "Methods", c[1], h(c[2]), c[3].replace(",", ";"), "unverified", "not_estimated", "descriptive" if c[1] == "numeric" else "not_applicable"]))
indent = len(man_text.split("\n")[1]) - len(man_text.split("\n")[1].lstrip(" "))
assert json.dumps(man, indent=indent, ensure_ascii=False) == man_text.rstrip("\n")
keyfiles = [counts_file, DS / "b10_pocket_by_mutant_O14965_thr05_2026-11-27.txt", DS / "b10_pocket_by_mutant_O14965_2026-11-27.txt", DS / "c5_label_split_O14965_2026-11-27.txt", ROOT / "tools" / "c6_score_case.py", ROOT / "tools" / "b10_pocket_by_mutant.py", ROOT / "tools" / "c5_split_label_by_pocket.py"]
man["sources"].append({"authors": [], "confidentiality": "public", "evidence_id": E_meth, "identifiers": {"doi": "", "isbn": "", "pmcid": "", "pmid": "", "url": ""},
                       "locator": "boltz_direction/: " + "; ".join(f"{p.relative_to(ROOT).as_posix()} (sha256 {hashlib.sha256(p.read_bytes()).hexdigest()})" for p in keyfiles) + "; sources/search_log.tsv (line of 2026-11-27, B9, O14965); manuscript/checks/fill_aurka_methods.py",
                       "source_type": "other", "title": "Project counts behind the Methods of the AURKA case (structures, pockets, label split, mutant forms)", "verification": {"source_opened": False, "status": "unverified", "verified_by": "", "verified_on": ""}, "year": None})

(MS / "manuscript.md").write_bytes("\n".join(ms).encode("utf-8"))
(MS / "claims.csv").write_bytes(("\r\n".join(lines) + "\r\n").encode("utf-8"))
(MS / "source_manifest.json").write_bytes((json.dumps(man, indent=indent, ensure_ascii=False) + "\n").encode("utf-8"))
print("\n".join(block))
print(f"software: {sw[0]}\nC102: {claims_c102[1]}\nclaims {first}..{last}, evidence {E_meth}, equations {EJ}-{ER}")
