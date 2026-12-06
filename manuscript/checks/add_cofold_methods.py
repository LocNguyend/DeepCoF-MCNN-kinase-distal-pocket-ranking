"""Add the co-folding test of seven ligands on AURKA to the Methods (and one sentence to the Introduction and the Abstract slot), at the author's request of 2026-11-28 ("đưa vào ngay").
The design is read from tools/cofold_ligands.py (ligands, conditions, reading rule) and from dataset_v2/c8_aurka_ligands_2026-11-28.tsv (heavy atoms); the heavy atoms of the seven SMILES are counted and must equal the table.
Also corrects C076 and C079: ADP is a second ligand that Boltz-2 places without any constraint (tools/q_run.py yaml_text), it is not "placed first in the ATP pocket". Runs once. No network.
  python -I -X utf8 add_cofold_methods.py
"""
import csv, hashlib, importlib.util, io, json, pathlib, re, sys

MS = pathlib.Path(__file__).resolve().parent.parent
ROOT = MS.parent
ms = (MS / "manuscript.md").read_bytes().decode("utf-8").split("\n")
assert not any("co-folding test" in l.lower() and "[claim:" in l for l in ms), "already applied"


def text(l): return " ".join(re.sub(r"\[claim:[^\]]*\]|\[evidence:[^\]]*\]", "", l).split())
def h(t): return " ".join(t.split()) and hashlib.sha256(" ".join(t.split()).encode()).hexdigest()
def sha(p): return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


# the ligands, read from the script (not imported: it needs the server paths)
src = (ROOT / "tools" / "cofold_ligands.py").read_text(encoding="utf-8")
LIG = dict(re.findall(r'"(\w{3})": \("([^"]+)", "([^"]+)"\)', src) and [(m[0], (m[1], m[2])) for m in re.findall(r'"(\w{3})": \("([^"]+)", "([^"]+)"\)', src)])
assert len(LIG) == 7 and sum(1 for r, _ in LIG.values() if r == "positive") == 5, LIG
heavy = lambda smi: len(re.findall(r"Br|Cl|[BCNOPSFI]|[cnos]", re.sub(r"\[(\w+)H\d*\]", r"\1", smi)))
tab = {r["code"]: r for r in csv.DictReader(open(ROOT / "dataset_v2" / "c8_aurka_ligands_2026-11-28.tsv", encoding="utf-8"), delimiter="\t")}
n = {c: heavy(s) for c, (_, s) in LIG.items()}
for c in ("5DN", "T4O", "JRW", "A6H", "A5W"):
    assert n[c] == int(tab[c]["atoms"]), (c, n[c], tab[c]["atoms"])
fx = lambda f: sum(int(x or 1) for x in re.findall(r"([A-Z][a-z]?)(\d*)", f) if True for x in [x[1]] if True)  # not used
vx6 = sum(int(k or 1) for el, k in re.findall(r"([A-Z][a-z]?)(\d*)", tab["VX6"]["formula"]) if el != "H")
assert n["VX6"] == vx6 == 33 and n["IBP"] == 15, (n, vx6)
assert (len(re.findall(r"\bTARGET\b", src)) > 0) and "fracT >= 0.5" in src and "3 diffusion samples" in src and "14 inputs in ONE" in src and "within 4.0 A" in src

# evidence
man_text = (MS / "source_manifest.json").read_text(encoding="utf-8")
man = json.loads(man_text)
indent = len(man_text.split("\n")[1]) - len(man_text.split("\n")[1].lstrip(" "))
assert json.dumps(man, indent=indent, ensure_ascii=False) == man_text.rstrip("\n")
E = "E%03d" % (max(int(s["evidence_id"][1:]) for s in man["sources"]) + 1)
files = ["tools/cofold_ligands.py", "dataset_v2/c8_aurka_ligands_2026-11-28.tsv", "tools/q_run.py"]
man["sources"].append({"authors": [], "confidentiality": "public", "evidence_id": E, "identifiers": {"doi": "", "isbn": "", "pmcid": "", "pmid": "", "url": ""},
                       "locator": "boltz_direction/: " + "; ".join(f"{p} (sha256 {sha(ROOT / p)})" for p in files) + "; 17_mutation_pocket_test.md section 5i (ligands approved by the author on 2026-11-28)",
                       "source_type": "other", "title": "Project design of the co-folding test of seven ligands on AURKA, declared before the run", "verification": {"source_opened": False, "status": "unverified", "verified_by": "", "verified_on": ""}, "year": None})

cmax = max(int(x) for x in re.findall(r"\[claim:C(\d+)\]", "\n".join(ms)))
cnt = [cmax]
added, changed = [], {}


def idx(cid):
    hit = [i for i, l in enumerate(ms) if f"[claim:{cid}]" in l]
    assert len(hit) == 1, (cid, hit)
    return hit[0]


def newc(section, kind, t, ev):
    cnt[0] += 1; cid = f"C{cnt[0]}"; added.append((cid, section, kind, t, ev)); return f"{t} [claim:{cid}] [evidence:{ev}]"


pos = [c for c, (r, _) in LIG.items() if r == "positive"]
M = [("method", "A separate check asks whether Boltz-2, run as a co-folding model, places a ligand into the second pocket of AURKA; it is a test of geometric plausibility and not independent evidence, because Boltz-2 is also the source of the groups S, G and Q of DeepCoF-MCNN.", E),
     ("numeric", f"Seven ligands were chosen by the authors on 2026-11-28: five that occupy the second pocket in crystal structures of four compound campaigns (codes {', '.join(pos[:-1])} and {pos[-1]}, with {', '.join(str(n[c]) for c in pos[:-1])} and {n[pos[-1]]} heavy atoms), and two negatives, tozasertib (code VX6, {n['VX6']} heavy atoms), a ligand of the ATP pocket of AURKA, and ibuprofen (code IBP, {n['IBP']} heavy atoms), a decoy of the size of A6H that is not known to bind AURKA, which was not checked.", E),
     ("method", "The SMILES are those of the Chemical Component Dictionary of the RCSB, except that ibuprofen is written without stereochemistry because the field of the dictionary is empty for its code.", E),
     ("method", "Each ligand was given to Boltz-2 with the full UniProt sequence of AURKA (403 residues), an empty alignment, seed 2026 and three samples, in two conditions, the ligand alone and the ligand together with ADP as a second ligand, which Boltz-2 places without any constraint; the 14 inputs went into one call, and no pocket and no contact constraint was given.", E + ",E005"),
     ("method", "For each sample the contact residues of the ligand are the residues of the protein with a heavy atom within 4.0 Å of a heavy atom of the ligand, and two shares are taken from them: the share that lies in the 14 residues of the second pocket and the share that lies in the 53 residues of the ATP pocket that are not in the second pocket.", E),
     ("method", "A ligand is placed in the second pocket when the first share is at least 0.5 in at least two of the three samples of the first condition; samples are never chosen by their confidence, and the interface confidence scores of Boltz-2 are only reported.", E),
     ("method", "The rule was fixed before the run, five positives and two negatives are described and not compared, no test is run, and if a negative ligand also enters the second pocket the check does not separate the two kinds of ligand and is reported so.", E)]
# the paragraph goes after the controls of the case and before the paragraph on the structures
k = next(i for i, l in enumerate(ms) if l.startswith("Two controls are read before the scores of the case"))
ms[k + 1:k + 1] = ["", *[newc("Methods", *it) for it in M]]
# C076 and C079
for cid, t, ev in (("C076", "Group Q holds contact frequencies of probe ligand fragments: Boltz-2 builds the kinase together with one fragment in two conditions, with the fragment alone and with ADP added as a second ligand, which Boltz-2 places without any constraint, and for each condition three structure samples are drawn.", "E005"),
                   ("C079", "Adding ADP as a blocker of the ATP pocket, to divert a fragment to other sites, follows CAFE [5], and no constraint forces the ADP into the ATP pocket.", "E011")):
    ms[idx(cid)] = f"{t} [claim:{cid}] [evidence:{ev}]"; changed[cid] = ("method", t, ev)
# Introduction
k = idx("C186")
ms[k + 1:k + 1] = [newc("Introduction", "method", "A second check, separate from the model, places seven ligands on AURKA with Boltz-2 and reads whether they enter the second pocket; it tests geometric plausibility and is not independent evidence.", E)]
# Abstract slot
i = next(i for i, l in enumerate(ms) if l.startswith("**[Slot 2A:"))
ms[i] = ms[i].replace("each against the wild type. Not measured yet.]**", "each against the wild type, and the placement of seven ligands by Boltz-2 in the second pocket. Not measured yet.]**")
assert "seven ligands" in ms[i]
# notes
while ms[-1] == "":
    ms.pop()
npt = max(int(x) for x in re.findall(r"^(\d+)\. ", "\n".join(ms[ms.index("# REVIEW NOTES — delete before submission"):]), flags=re.M))
ms += ["", f"{npt + 1}. ADDED 2026-11-28 at the author's request (\"đưa vào ngay\"): the co-folding test of seven ligands on AURKA is in the Methods (claims {added[0][0]} to {added[len(M) - 1][0]}), with one sentence in the Introduction ({added[-1][0]}) and a clause in Slot 2A of the Abstract; evidence {E}. "
       "It is described as a test of geometric plausibility and not as independent evidence, as `17_mutation_pocket_test.md` section 5f asks. The test was not run when the text was written (`tools/cofold_ligands.py` waits for the feature run of the mutant forms), so no result is stated. "
       "The reading rule (placed when the share in the second pocket is at least 0.5 in two of three samples of the first condition) is a default of the AI that the author has not changed (`17_mutation_pocket_test.md` section 5i); the authors confirm it or change it before the run. "
       "Corrected on the way: C076 said that ADP is placed first in the ATP pocket; the inputs give ADP as a second ligand without any constraint (`tools/q_run.py`), so C076 and C079 now say that. "
       "The statement that ibuprofen is not known to bind AURKA is not verified and is said so in the text. The Abstract does not name the test other than in Slot 2A.", ""]
(MS / "manuscript.md").write_bytes("\n".join(ms).encode("utf-8"))
(MS / "source_manifest.json").write_bytes((json.dumps(man, indent=indent, ensure_ascii=False) + "\n").encode("utf-8"))
raw = (MS / "claims.csv").read_bytes()
lines = raw.decode("utf-8").split("\r\n")[:-1]


def csv_line(f):
    buf = io.StringIO(); csv.writer(buf, lineterminator="").writerow(f); return buf.getvalue()


out = []
for l in lines:
    cid = l.split(",")[0]
    if cid in changed:
        f = next(csv.reader([l])); kd, t, e = changed[cid]; f[2], f[3], f[4] = kd, h(t), e.replace(",", ";"); l = csv_line(f)
    out.append(l)
for cid, sec, kd, t, e in added:
    out.append(csv_line([cid, sec, kd, h(t), e.replace(",", ";"), "unverified", "not_estimated", "descriptive" if kd == "numeric" else "not_applicable"]))
(MS / "claims.csv").write_bytes(("\r\n".join(out) + "\r\n").encode("utf-8"))
print("added", [a[0] for a in added], "evidence", E, "heavy atoms", n)
