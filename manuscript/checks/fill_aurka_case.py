"""Add the AURKA case to the Abstract and the Introduction of manuscript.md, at the author's request of 2026-11-28.
Every number is read from the project files (the two result files of the pocket grouping and the label split of AURKA, the split table) or recomputed from the structures with tools/c5_split_label_by_pocket.py;
none is typed here. The recomputed values must equal the values in the result files, or the script stops.
It edits manuscript.md, claims.csv and source_manifest.json, writes checks/aurka_case_counts_2026-11-28.txt, and runs once (it stops if claim C146 exists).
Needs checks/aurka_refs_europepmc_2026-11-28.json (made by fetch_aurka_refs.py); no network.

  python -I -X utf8 fill_aurka_case.py
"""
import collections, csv, hashlib, io, json, os, pathlib, re, sys

HERE = pathlib.Path(__file__).resolve().parent
MS = HERE.parent
ROOT = MS.parent
DS = ROOT / "dataset_v2"
ACC = "O14965"

# ---- numbers from the result files ---------------------------------------------------------------------------------
b10 = (DS / "b10_pocket_by_mutant_O14965_thr05_2026-11-27.txt").read_text(encoding="utf-8")
c5 = (DS / "c5_label_split_O14965_2026-11-27.txt").read_text(encoding="utf-8")
usable = int(re.search(r"(\d+) cau truc dung duoc", b10).group(1))
ncopy = int(re.search(r"(\d+) ban sao ligand >= 15 nguyen tu", b10).group(1))
b10_rows = {}
for l in b10.splitlines():
    m = re.match(r"^(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+([\d.]+)\s+(\d+)-(\d+)$", l.strip())
    if m:
        b10_rows[int(m.group(1))] = (int(m.group(2)), int(m.group(3)), int(m.group(6)), int(m.group(8)), int(m.group(9)))  # copies, codes, residues, first, last
ngroups = len(b10_rows)
c5_rows = {}
for l in c5.splitlines():
    m = re.match(r"^\s*(\d+)\s+(CO|-)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)-(\d+)\s+\S.*$", l)
    if m:
        c5_rows[int(m.group(1))] = dict(atp=m.group(2) == "CO", copies=int(m.group(3)), entries=int(m.group(4)), codes=int(m.group(5)), nuc=int(m.group(6)), res=int(m.group(7)), lo=int(m.group(8)), hi=int(m.group(9)))
lab = re.search(r"nhan c1 cua AURKA: (\d+) residue duong \((\d+) tu ligand giong thuoc\)", c5)
pos, pos_drug = int(lab.group(1)), int(lab.group(2))
atp_only = [int(x) for x in re.search(r"khe ATP \(bo khoi nhan\)\s*: ([\d,]+)", c5).group(1).split(",")]
in_label = {}
for l in c5.splitlines():
    m = re.match(r"^\s*(\d+)\s+(CO|-)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+(?:,\d+)+)\s*$", l)
    if m:
        in_label[int(m.group(1))] = (int(m.group(3)), int(m.group(4)), int(m.group(5)))  # residues of the pocket, in the label, outside the label
p1, p2 = c5_rows[1], c5_rows[2]
assert p1["atp"] and not p2["atp"], "pocket 1 must be the ATP pocket and pocket 2 not"
assert in_label[2] == (p2["res"], p2["res"], 0), "all residues of the second pocket must be in the label"
assert (p1["copies"], p1["codes"], p1["res"]) == b10_rows[1][:3] and (p2["copies"], p2["codes"], p2["res"]) == b10_rows[2][:3] and (p2["lo"], p2["hi"]) == b10_rows[2][3:]
assert sum(v[0] for v in b10_rows.values()) == ncopy

rows = list(csv.DictReader((DS / "c4_split_k5_human58.tsv").open(encoding="utf-8"), delimiter="\t"))
me = next(r for r in rows if r["uniprot"] == ACC)
length, fold = int(me["length"]), next(k for k in range(5) if me[f"role_f{k}"] == "test")
assert int(me["positives"]) == pos
cluster_size = sum(1 for r in rows if r["cluster_id"] == me["cluster_id"])

# ---- recomputation from the structures -----------------------------------------------------------------------------
os.chdir(ROOT)
sys.path.insert(0, str(ROOT / "tools"))
sys.argv = ["c5", ACC]
import b10_pocket_by_mutant as b10m, c5_split_label_by_pocket as c5m  # noqa: E402

copies = c5m.copies_of(ACC)
groups = c5m.cluster(copies)
assert len(copies) == ncopy and len(groups) == ngroups, (len(copies), ncopy, len(groups), ngroups)
g1, g2 = groups[0], groups[1]
assert (len(g1), len(g2)) == (p1["copies"], p2["copies"])
assert (len({c["pdb"] for c in g2}), len({c["code"] for c in g2})) == (p2["entries"], p2["codes"])
assert sum(1 for c in g1 if c["code"] in c5m.NUC) == p1["nuc"]
p2_nuc = sum(1 for c in g2 if c["code"] in c5m.NUC)
files = {p.name.split(".")[0].upper(): p for d in b10m.DIRS if d.exists() for p in d.glob("*.cif.gz")}
cit = collections.Counter()
for pdb in sorted({c["pdb"] for c in g2}):
    rr = b10m.read_loop(files[pdb], "_citation.")
    r = ([x for x in rr if x.get("id") == "primary"] or rr[:1])[0]
    cit[r.get("title")] += 1
ncit = len(cit)
tpx_titles = [t for t in cit if "TPX2" in t]
n_tpx_entries = sum(cit[t] for t in tpx_titles)
assert sum(cit.values()) == p2["entries"]

N = dict(length=length, pos=pos, pos_drug=pos_drug, fold=fold, cluster_size=cluster_size, usable=usable, ncopy=ncopy, ngroups=ngroups,
         p1_copies=p1["copies"], p1_nuc=p1["nuc"], p1_res=p1["res"], p2_copies=p2["copies"], p2_entries=p2["entries"], p2_codes=p2["codes"], p2_res=p2["res"],
         p2_lo=p2["lo"], p2_hi=p2["hi"], p2_nuc=p2_nuc, atp_only=len(atp_only), n_citations=ncit, n_tpx_titles=len(tpx_titles), n_tpx_entries=n_tpx_entries)
assert cluster_size == 1 and N["fold"] == 2 and p2_nuc == 1 and n_tpx_entries <= p2["entries"]
(HERE / "aurka_case_counts_2026-11-28.txt").write_text(
    "Counts behind the AURKA case of the Abstract and the Introduction (checks/fill_aurka_case.py, 2026-11-28)\n"
    + "\n".join(f"{k} = {v}" for k, v in N.items()) + "\nresidues that touch only the ATP pocket = " + ",".join(map(str, atp_only))
    + "\nprimary citations of the entries of the second pocket (entries):\n" + "\n".join(f"  {n}  {t}" for t, n in cit.most_common()) + "\n", encoding="utf-8")

# ---- references ----------------------------------------------------------------------------------------------------
refs = json.loads((HERE / "aurka_refs_europepmc_2026-11-28.json").read_text(encoding="utf-8"))
JOURNAL = {"11": "Cellular and Molecular Life Sciences", "12": "Molecular Cancer", "13": "Cancer Cell", "14": "Scientific Reports"}


def ref_line(k):
    r = refs[k]
    au = r["authors"].split(", ")
    au = ", ".join(au[:6]) + (", et al." if len(au) > 6 else ".")
    return f"{k}. {au} {r['title']}. {JOURNAL[k]}. {r['year']}. doi:{r['doi']}".replace("..", ".")


# ---- the text ------------------------------------------------------------------------------------------------------
n = N
gap = ", ".join(map(str, atp_only))
abstract = [  # (claim id, kind, text, evidence ids)
    ("C146", "numeric", f"As a case we take AURKA (Aurora kinase A), a serine/threonine kinase of mitosis that is amplified or overexpressed in many types of solid tumour; it is one of the 58 proteins, its cluster holds no other protein, it lies in the test part of fold {n['fold']}, and {n['pos']} of its {n['length']} residues are positive.", "E031,E032,E035,E025"),
    ("C147", "numeric", f"The structures of AURKA in the Protein Data Bank hold ligands in more than one pocket, the ATP pocket of {n['p1_res']} residues with {n['p1_copies']} ligand copies, {n['p1_nuc']} of them nucleotides, and a second pocket of {n['p2_res']} residues, {n['p2_lo']} to {n['p2_hi']}, with {n['p2_copies']} ligand copies of {n['p2_codes']} ligand codes, and all {n['p2_res']} residues of the second pocket are positive.", "E035"),
    ("C150", "numeric", f"Of the {n['pos']} positive residues of AURKA, {n['atp_only']} touch only ligands of the ATP pocket, so the label of AURKA mixes the two pockets and the case is scored on the second pocket and not on the whole label.", "E035"),
    ("C148", "method", "For this case the model with all three groups, DeepCoF-MCNN, is scored on the second pocket by a rule written before the case was scored: the precision and the recall of the k highest scores for k of 10, 15, 20, 30 and 50, the average precision of the residues of the second pocket, the AUROC of the residues of the second pocket against those of the ATP pocket, and the median Jaccard index of the sets of k highest scores between each mutant form of AURKA in the Protein Data Bank and the wild type, compared with the same median between each training seed and the wild type.", "E035,E028"),
    ("C149", "factual", f"The {n['p2_entries']} structures that hold a ligand in the second pocket are experimental, and the model that scores AURKA is trained on clusters other than the cluster of AURKA.", "E035,E025"),
]
slot2a = "**[Slot 2A: the result of the AURKA case: the precision and the recall of the k highest scores at each of the five values of k, with the values expected from random scores; the average precision of the residues of the second pocket; the AUROC of the residues of the second pocket against those of the ATP pocket; the median Jaccard index of the mutant forms and of the seeds, each against the wild type; one sentence that states which of these were found. Not measured yet.]**"
abstract_limit = ("C151", "method", "AURKA is one protein, so the case shows how the model behaves on one kinase and is not an estimate for kinases in general.", "E035")

intro = [
    ("C152", "factual", "Aurora kinase A (AURKA) is a serine/threonine protein kinase that regulates centrosome maturation, entry into mitosis, formation of the bipolar spindle and cytokinesis [11,12].", "E031,E032"),
    ("C153", "factual", "Amplification and overexpression of AURKA are common in many types of solid tumour [11], its expression is higher in cancer tissue than in normal tissue for multiple tumour types in the TCGA database [12], and AURKA inhibitors have been tested in preclinical studies and in clinical trials, alone and with chemotherapy or other targeted therapies [12].", "E031,E032"),
    ("C154", "factual", "AURKA also has a function that does not need its kinase activity: the degradation of the MYCN protein is regulated in part by a kinase-independent function of AURKA, and a class of inhibitors that disrupts the native conformation of AURKA drives the degradation of MYCN across MYCN-driven cancers [13].", "E033"),
    ("C155", "factual", "AURKA is also activated allosterically on the mitotic spindle by binding to the protein TPX2, and the small molecule AurkinA binds a hydrophobic pocket, the Y pocket, that normally holds a Tyr-Ser-Tyr motif of TPX2, blocks the AURKA–TPX2 interaction and inhibits the catalytic activity without affecting ATP binding to the active site [14].", "E034"),
    ("C156", "numeric", f"AURKA is one of the 58 kinases of this study (UniProt O14965, {n['length']} residues, {n['pos']} positive residues); its cluster holds no other protein and it lies in the test part of fold {n['fold']}, so the models that score it are trained on other clusters.", "E035,E025,E023"),
    ("C157", "numeric", f"Of the {n['ncopy']} ligand copies of at least 15 heavy atoms in the {n['usable']} usable structures of AURKA, grouping by the residues they touch (Jaccard index of at least 0.5) gives {n['ngroups']} groups, and the two largest are an ATP pocket, the group with the most nucleotide copies, of {n['p1_res']} residues with {n['p1_copies']} ligand copies, {n['p1_nuc']} of them nucleotides, and a second pocket of {n['p2_res']} residues, {n['p2_lo']} to {n['p2_hi']}, with {n['p2_copies']} ligand copies of {n['p2_codes']} ligand codes in {n['p2_entries']} entries, one copy being the nucleotide AMP.", "E035"),
    ("C158", "numeric", f"The {n['p2_entries']} entries of the second pocket cite {n['n_citations']} primary publications in their headers, and the titles of {n['n_tpx_titles']} of these publications name the interaction between AURKA and TPX2 ({n['n_tpx_entries']} of the {n['p2_entries']} entries).", "E035"),
    ("C159", "numeric", f"The label of AURKA mixes the two pockets: {n['atp_only']} of its {n['pos']} positive residues ({gap}) touch only ligands of the ATP pocket, and all {n['p2_res']} residues of the second pocket are positive.", "E035"),
    ("C160", "method", "The case therefore asks for more than finding the ATP pocket: the scores of the second pocket are compared with the scores of the ATP pocket, by a rule that is written before the case is scored and that fixes the values of k in advance.", "E035"),
]
q3 = (" Third, for AURKA, a kinase of the 58 that lies in the test part of fold 2 and whose structures hold ligands in a second pocket besides the ATP pocket, does DeepCoF-MCNN give the residues of the second pocket higher scores than the residues of the ATP pocket?")
c155 = ("C161", "method", "The rule for the third question concerns AURKA only and is declared in the Methods; its result is reported after the four comparisons.", "E035")

# ---- manuscript.md -------------------------------------------------------------------------------------------------
ms = (MS / "manuscript.md").read_bytes().decode("utf-8").split("\n")
assert not any("[claim:C146]" in l for l in ms), "already applied"


def line_of(cid):
    hit = [i for i, l in enumerate(ms) if f"[claim:{cid}]" in l]
    assert len(hit) == 1, (cid, hit)
    return hit[0]


def tagged(c):
    return f"{c[2]} [claim:{c[0]}] [evidence:{c[3]}]"


def abstract_words():
    a, b = ms.index("## Abstract"), ms.index("## 1 Introduction")
    return len(re.sub(r"\[(claim|evidence):[^\]]*\]|\*\*\[Slot[^\n]*", "", " ".join(ms[a:b])).split())


words_before = abstract_words()
claims = {c[0]: c for c in abstract + intro + [abstract_limit, c155]}

# Introduction first (later lines), so the earlier indices stay valid
i = line_of("C035")
ms[i + 1:i + 1] = ["", tagged(c155)]
i = line_of("C023")
old = ms[i]
assert old.startswith("We ask two questions") and old.endswith(" [claim:C023] [evidence:E005]")
body = old[:-len(" [claim:C023] [evidence:E005]")].replace("We ask two questions", "We ask three questions", 1) + q3
c23 = ("C023", "method", body, "E005,E028,E035")
ms[i] = tagged(c23)
claims["C023"] = c23
i = line_of("C033")
ms[i + 1:i + 1] = sum([["", tagged(c)] for c in intro], [])
# references
j = next(k for k, l in enumerate(ms) if l.startswith("10. Gazizov"))
ms[j + 1:j + 1] = [ref_line(k) for k in ("11", "12", "13", "14")]
# Abstract
i = line_of("C010")
ms[i + 1:i + 1] = ["", tagged(abstract_limit)]
i = line_of("C139")
ms[i + 1:i + 1] = ["", slot2a]
i = line_of("C133")
ms[i:i] = sum([[tagged(c), ""] for c in abstract], [])
words_after = abstract_words()

# review notes
r = next(k for k, l in enumerate(ms) if l.startswith("| (2026-11-28) Three training seeds instead of one"))
ms[r + 1:r + 1] = [
    "| (2026-11-28) AURKA case in the Abstract (C146 to C151, Slot 2A): the tumour biology of the kinase; the counts of positives, pockets, ligand copies and ligand codes; the mixing of the two pockets in the label; the scoring rule | refs 11 and 12 (abstracts in Europe PMC, `checks/aurka_refs_europepmc_2026-11-28.json`); `dataset_v2/b10_pocket_by_mutant_O14965_thr05_2026-11-27.txt`, `dataset_v2/c5_label_split_O14965_2026-11-27.txt`, `dataset_v2/c4_split_k5_human58.tsv`, `tools/c6_score_case.py`; `checks/aurka_case_counts_2026-11-28.txt` | counts read from the two result files and recomputed from the structures by `checks/fill_aurka_case.py`, which stops if they differ; the rule is read from the declaration of `tools/c6_score_case.py`; the biology is as written in the two abstracts only; no human check |"]
r = next(k for k, l in enumerate(ms) if l.startswith("| C026 Boltz-2 trained on PDB structures"))
ms[r + 1:r + 1] = [
    "| C152 to C155 what AURKA does, its amplification or overexpression in tumours, inhibitors in trials, the kinase-independent function and the allosteric pocket | refs 11 to 14 | abstract of each in the Europe PMC record read by Claude 2026-11-28; the wording follows the abstract; full texts not opened; metadata matched in Europe PMC the same day |",
    "| C156 to C160 AURKA in the 58 proteins and in fold 2, the groups of ligand copies, the second pocket, the primary publications of its entries, the mixing in the label, the reason for the rule | project files (see the Abstract table) | counts recomputed 2026-11-28; the titles of the primary publications are read from the entry headers (mmCIF `_citation.title`), so \"names the interaction with TPX2\" is a statement about titles, not about the residues |",
    "| C161 the third question and its place in the order of the results | design | design; the Methods section it points to is not written |",
]
ms.append("")
ms += [
    f"39. CHANGED 2026-11-28 at the author's request (the Abstract and the Introduction to stress that the model is applied to the AURKA case): AURKA (UniProt O14965) is added as a case in the Abstract (C146 to C151 and Slot 2A) and in the Introduction (a paragraph, C152 to C160; a third question in C023; the sentence C161), with references 11 to 14 (evidence E031 to E034) and project evidence E035. "
    "Both sections give the design and the counts of the case and no result and no expected result, because no case score exists: `experiments/pred` is empty and `tools/c6_score_case.py` was run only to print its declaration. "
    "Not done: the Methods do not yet describe the case (grouping of the ligand copies at Jaccard 0.5, the split of the label, the scoring rule, the mutant forms), and the Results, Discussion and Conclusion are not written, so C161 points to a Methods section that does not exist. "
    f"The Abstract holds about {words_after} words without the slots (it held {words_before}); the guide is 280 to 360. "
    "Left out on purpose: the statement of file 17 that residues 274, 276 and 277 are the DFG motif (not checked in a source; the text says only that residues touch the ATP pocket alone); the number of mutant forms (the count of file 17 was not recomputed); any statement about independent research groups (the six primary publications of the entry headers are given instead); the identity of the second pocket with the Y pocket of ref 14 (only the titles of the primary publications are used, and no residue of the second pocket was compared with the Y pocket); drugs of AURKA; the clinical trials as such. "
    "Refs 11 to 14 were read as abstracts in Europe PMC and matched there on 2026-11-28; no full text was opened.",
    "",
    "40. Points that are the authors' to decide, for the AURKA case: (a) whether it is a third declared question, as written (the rule of `tools/c6_score_case.py` was written on 2026-11-27 before any case score exists, and the result is reported after C1 to C4), or an exploratory analysis; "
    "(b) the model of the case, DeepCoF-MCNN, is the one decided in `17_mutation_pocket_test.md` section 8 on 2026-11-27, before the test scores of the models with Boltz-2 features were produced on 2026-11-28, and the fallback order of that section is not needed because all six models were trained; "
    "(c) running the mutant forms through DeepCoF-MCNN needs the Boltz-2 features S, G and Q of each mutant sequence, which are not computed; (d) `tools/c6_score_case.py` needs the per-residue scores of fold 2 for each seed, and none is saved in the project; "
    f"(e) the second pocket holds one nucleotide copy (AMP), and the ATP pocket is by definition the group with the most nucleotide copies (`tools/c5_split_label_by_pocket.py`); (f) the Abstract is long.",
    "",
]

# ---- claims.csv ----------------------------------------------------------------------------------------------------
raw = (MS / "claims.csv").read_bytes()
assert raw.endswith(b"\r\n")
lines = raw.decode("utf-8").split("\r\n")[:-1]


def h(text): return hashlib.sha256(" ".join(text.split()).encode()).hexdigest()


def csv_line(f):
    buf = io.StringIO(); csv.writer(buf, lineterminator="").writerow(f); return buf.getvalue()


for k, l in enumerate(lines):
    if l.split(",")[0] == "C023":
        f = next(csv.reader([l])); f[3], f[4] = h(c23[2]), c23[3].replace(",", ";"); lines[k] = csv_line(f)
sec = {c[0]: "Abstract" for c in abstract + [abstract_limit]} | {c[0]: "Introduction" for c in intro + [c155]}
for cid in [c[0] for c in abstract + [abstract_limit] + intro + [c155]]:
    c = claims[cid]
    lines.append(csv_line([cid, sec[cid], c[1], h(c[2]), c[3].replace(",", ";"), "unverified", "not_estimated", "descriptive" if c[1] == "numeric" else "not_applicable"]))

# ---- source_manifest.json ------------------------------------------------------------------------------------------
man_text = (MS / "source_manifest.json").read_text(encoding="utf-8")
man = json.loads(man_text)
indent = len(man_text.split("\n")[1]) - len(man_text.split("\n")[1].lstrip(" "))
assert json.dumps(man, indent=indent, ensure_ascii=False) == man_text.rstrip("\n"), "manifest layout would change; edit by hand"
unver = {"source_opened": False, "status": "unverified", "verified_by": "", "verified_on": ""}
for k, eid in zip(("11", "12", "13", "14"), ("E031", "E032", "E033", "E034")):
    r = refs[k]
    man["sources"].append({"authors": r["authors"].split(", "), "confidentiality": "public", "evidence_id": eid,
                           "identifiers": {"doi": r["doi"], "isbn": "", "pmcid": "", "pmid": r["pmid"], "url": ""},
                           "locator": "Abstract read in the Europe PMC record by Claude on 2026-11-28 (checks/aurka_refs_europepmc_2026-11-28.json); full text not opened",
                           "source_type": "journal_article", "title": r["title"], "verification": dict(unver), "year": r["year"]})
keyfiles = [DS / "b10_pocket_by_mutant_O14965_thr05_2026-11-27.txt", DS / "c5_label_split_O14965_2026-11-27.txt", DS / "c4_split_k5_human58.tsv", ROOT / "tools" / "c6_score_case.py", HERE / "aurka_case_counts_2026-11-28.txt"]
man["sources"].append({"authors": [], "confidentiality": "public", "evidence_id": "E035", "identifiers": {"doi": "", "isbn": "", "pmcid": "", "pmid": "", "url": ""},
                       "locator": "boltz_direction/: " + "; ".join(f"{p.relative_to(ROOT).as_posix()} (sha256 {hashlib.sha256(p.read_bytes()).hexdigest()})" for p in keyfiles) + "; tools/c5_split_label_by_pocket.py; manuscript/checks/fill_aurka_case.py",
                       "source_type": "other", "title": "Project counts and scoring rule of the AURKA case (pockets, label split, fold, structures, rule fixed before scoring)", "verification": dict(unver), "year": None})

(MS / "manuscript.md").write_bytes("\n".join(ms).encode("utf-8"))
(MS / "claims.csv").write_bytes(("\r\n".join(lines) + "\r\n").encode("utf-8"))
(MS / "source_manifest.json").write_bytes((json.dumps(man, indent=indent, ensure_ascii=False) + "\n").encode("utf-8"))
print(f"abstract words without slots: {words_before} -> {words_after}")
print("\n".join(f"{c[0]}: {c[2]}" for c in abstract + [abstract_limit] + intro + [c155, c23]))
print("\n".join(ref_line(k) for k in ("11", "12", "13", "14")))
