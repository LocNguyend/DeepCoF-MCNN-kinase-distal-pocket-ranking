"""Shorten the Abstract of manuscript.md and move detail down to the Introduction, at the author's request of 2026-11-28.
Numbers are read from the result file of the seeds (experiments/results/e2_seed_summary_2026-11-28.md), from checks/aurka_case_counts_2026-11-28.txt and from the sentences being replaced; none is typed.
Claims C003, C005, C148, C149 and C150 leave the Abstract (their content stays in the Introduction and the Methods); C002, C004, C006, C007, C010, C133 to C139, C146 and C147 are rewritten and re-hashed;
three claims are added (one question line of the Abstract, two sentences of the Introduction). Runs once. No network.
  python -I -X utf8 shorten_abstract.py
"""
import csv, hashlib, io, pathlib, re

MS = pathlib.Path(__file__).resolve().parent.parent
ROOT = MS.parent
ms = (MS / "manuscript.md").read_bytes().decode("utf-8").split("\n")
a0, a1 = ms.index("## Abstract"), ms.index("## 1 Introduction")
old = {}
for l in ms[a0:a1]:
    m = re.search(r"\[claim:(C\d+)\]", l)
    if m:
        old[m.group(1)] = l
assert "C148" in old and "C003" in old, "already applied"


def text(l): return " ".join(re.sub(r"\[claim:[^\]]*\]|\[evidence:[^\]]*\]", "", l).split())
def h(t): return hashlib.sha256(t.encode()).hexdigest()


def words(lines):
    return sum(len(re.sub(r"\[(claim|evidence):[^\]]*\]", "", l).split()) for l in lines if l.strip() and "[Slot" not in l)


rows = {}
for l in (ROOT / "experiments" / "results" / "e2_seed_summary_2026-11-28.md").read_text(encoding="utf-8").splitlines():
    if l.startswith("| ") and "---" not in l:
        c = [x.strip() for x in l.strip("|").split("|")]
        rows.setdefault(c[0], c)
head = rows["model"]
ix = [head.index(k) for k in ("macro AUPR by cluster", "macro AUPR by protein", "micro AUPR", "AUROC")]
ix0 = head.index("micro AUPR without fold 0")
rnd = next(v for k, v in rows.items() if k.startswith("random scores"))
draws = re.search(r"mean of (\d+) draws", " ".join(rows)).group(1)


def four(name, strip=False):
    r = rnd if name == "random" else rows[name]
    v = [r[i] for i in ix]
    if strip:
        v = [x.split(" ± ")[0] for x in v]
    return f"{v[0]}, {v[1]}, {v[2]} and {v[3]}"


cnt = {}
for l in (MS / "checks" / "aurka_case_counts_2026-11-28.txt").read_text(encoding="utf-8").splitlines():
    if " = " in l and not l.startswith("residues"):
        k, v = l.split(" = ", 1)
        cnt[k] = v
c2, c3 = text(old["C002"]), text(old["C003"])
n_res = re.search(r"([\d,]+) residues, of which ([\d,]+) \(([\d.]+%)\)", c2)
n_cl = re.search(r"into (\d+) sequence clusters \(MMseqs2, sequence identity at least ([\d.]+) and coverage at least ([\d.]+)", c3)
assert n_res and n_cl, (c2, c3)

new = {
    "C002": ("numeric", f"The data are 58 human kinases with {n_res.group(1)} residues, of which {n_res.group(2)} ({n_res.group(3)}) lie within 4 Å of such a ligand in at least one crystal structure; the proteins fall into {n_cl.group(1)} sequence clusters (MMseqs2, identity at least {n_cl.group(2)}, coverage at least {n_cl.group(3)}), assigned to five folds, and every protein is scored once by a model trained on other clusters.", "E022,E023,E007,E025,E003"),
    "C004": ("method", "Three models read frozen ESM-2 embeddings: ESM2+MLP scores each residue alone, ESM2+MCNN adds a multi-scale convolutional network over neighbouring residues, and the main model, DeepCoF-MCNN (deep learning combined with a co-folding model), adds three groups of frozen Boltz-2 features; three further models add one group each.", "E005,E028"),
    "C006": ("method", "Four comparisons against ESM2+MCNN are declared in advance and reported first, and no difference between models is tested.", "E005,E028"),
    "C146": ("factual", "As a case we take AURKA (Aurora kinase A), a mitotic serine/threonine kinase that is amplified or overexpressed in many types of solid tumour and lies in the test part of fold 2.", "E030,E031,E034,E025"),
    "C147": ("numeric", f"Its structures hold ligands in the ATP pocket ({cnt['p1_res']} residues) and in a second pocket of {cnt['p2_res']} residues ({cnt['p2_lo']} to {cnt['p2_hi']}), and {cnt['atp_only']} of its {cnt['pos']} positive residues touch only the ATP pocket, so DeepCoF-MCNN is scored on the second pocket against the ATP pocket by a rule written before the case was scored.", "E034"),
    "C133": ("numeric", f"Scored out of fold on the 58 proteins, macro AUPR over clusters, macro AUPR over proteins, micro AUPR and AUROC were, as the mean ± standard deviation over three training seeds (2026, 2027 and 2028), {four('ESM2+MLP')} for ESM2+MLP, against {four('random', True)} for scores drawn at random (mean of {draws} draws).", "E029"),
    "C135": ("numeric", f"They were {four('ESM2+MCNN')} for ESM2+MCNN.", "E029"),
    "C136": ("numeric", f"They were {four('ESM2+Pairformer+MCNN')} for ESM2+Pairformer+MCNN, with the group S added.", "E029"),
    "C137": ("numeric", f"They were {four('ESM2+Geometry+MCNN')} for ESM2+Geometry+MCNN, with the group G added.", "E029"),
    "C138": ("numeric", f"They were {four('ESM2+Probe+MCNN')} for ESM2+Probe+MCNN, with the group Q added.", "E029"),
    "C139": ("numeric", f"They were {four('DeepCoF-MCNN')} for DeepCoF-MCNN, with the three groups added together.", "E029"),
    "C134": ("numeric", f"Without the test part of fold 0, the largest cluster, the micro AUPR of ESM2+MLP was {rows['ESM2+MLP'][ix0]}, against {rnd[ix0].split(' ± ')[0]} for random scores.", "E029"),
    "C007": ("method", "The spread over the three seeds is a standard deviation, which is a rough measure and not an interval.", "E005,E029"),
    "C105": ("method", "No control replaces a Boltz-2 group by noise or shuffles it, so a difference between models cannot be traced to the information in a group.", "E005"),
    "C010": ("factual", "Boltz-2 was trained on structures from the Protein Data Bank, as were our labels, so a difference caused by its features cannot be separated from memorisation.", "E006"),
}
cmax = max(int(x) for x in re.findall(r"\[claim:C(\d+)\]", "\n".join(ms)))
CQ, CI1, CI2 = f"C{cmax + 1}", f"C{cmax + 2}", f"C{cmax + 3}"
new[CQ] = ("method", "We ask how well these residues can be ranked from the kinase sequence on sequence clusters that the model has not seen, what frozen features of the co-folding model Boltz-2 add, and how the main model behaves on one kinase, AURKA.", "E005,E034")


def tag(cid): return f"{new[cid][1]} [claim:{cid}] [evidence:{new[cid][2]}]"


slot2a = "**[Slot 2A: the result of the AURKA case: the precision and the recall of the k highest scores at five values of k, the AUROC of the second pocket against the ATP pocket, and the overlap of the highest scores between mutant forms and seeds, each against the wild type. Not measured yet.]**"
slot3 = next(l for l in ms[a0:a1] if l.startswith("**[Slot 3:"))
abstract = ["", old["C001"], tag(CQ), "",
            tag("C002"), "",
            tag("C004"), tag("C006"), "",
            tag("C146"), tag("C147"), "",
            tag("C133"), tag("C135"), tag("C136"), tag("C137"), tag("C138"), tag("C139"), tag("C134"), slot2a, "",
            tag("C007"), tag("C105"), old["C008"], old["C009"], tag("C010"), old["C151"], slot3, ""]
before = words(ms[a0 + 1:a1])
ms[a0 + 1:a1] = abstract
after = words(abstract)

intro = [(CI1, "method", "The rule has three parts: the precision and the recall of the k highest scores for the second pocket at k of 10, 15, 20, 30 and 50, the AUROC of the residues of the second pocket against those of the ATP pocket, and the median overlap of the highest scores between each mutant form of AURKA in the Protein Data Bank and the wild type, compared with the median overlap between each training seed and the wild type.", "E034,E028"),
         (CI2, "factual", "The structures of the second pocket are experimental and are used by no model, and the model that scores AURKA is trained on clusters other than the cluster of AURKA.", "E034,E025")]
k = next(i for i, l in enumerate(ms) if "[claim:C160]" in l)
ms[k + 1:k + 1] = [f"{t} [claim:{c}] [evidence:{e}]" for c, _, t, e in intro]

while ms[-1] == "":
    ms.pop()
npt = max(int(x) for x in re.findall(r"^(\d+)\. ", "\n".join(ms[ms.index("# REVIEW NOTES — delete before submission"):]), flags=re.M))
ms += ["", f"{npt + 1}. CHANGED 2026-11-28 at the author's request (shorten the Abstract and move detail down to the Introduction): the Abstract went from {before} to {after} words without the slots and the markers (`checks/shorten_abstract.py`). "
       "The word counts of point 39 (741 and 881) were wrong, because that count cut the text after Slot 2A. "
       "Left the Abstract: C003 (merged into C002), C005 (merged into C004), C148 to C150 (the rule of the case, the counts of the pockets and the structures; the rule is now one clause of C147 and a sentence of the Introduction, and the counts stay in the Introduction and the Methods), and the expansion of the groups S, G and Q (Introduction, question 2). "
       f"Rewritten and re-hashed: C002, C004, C006, C007, C010, C133 to C139, C134, C146 and C147; the question line of the Abstract is claim {CQ}. Added to the Introduction: {CI1} (the three parts of the rule) and {CI2} (the structures are experimental). "
       "The numbers are read from the summary of the seeds, from the counts file of the case and from the replaced sentences, and each score is the same as before. The four measures are named once, in C133, and the next sentences give them in the same order.", ""]
(MS / "manuscript.md").write_bytes("\n".join(ms).encode("utf-8"))

raw = (MS / "claims.csv").read_bytes()
lines = raw.decode("utf-8").split("\r\n")[:-1]
delete = {"C003", "C005", "C148", "C149", "C150"}
out = []


def csv_line(f):
    buf = io.StringIO()
    csv.writer(buf, lineterminator="").writerow(f)
    return buf.getvalue()


for l in lines:
    cid = l.split(",")[0]
    if cid in delete:
        continue
    if cid in new:
        f = next(csv.reader([l]))
        f[2], f[3], f[4] = new[cid][0], h(text(tag(cid))), new[cid][2].replace(",", ";")
        l = csv_line(f)
    out.append(l)
out.append(csv_line([CQ, "Abstract", new[CQ][0], h(text(tag(CQ))), new[CQ][2].replace(",", ";"), "unverified", "not_estimated", "not_applicable"]))
for c, kind, t, e in intro:
    out.append(csv_line([c, "Introduction", kind, h(" ".join(t.split())), e.replace(",", ";"), "unverified", "not_estimated", "not_applicable"]))
(MS / "claims.csv").write_bytes(("\r\n".join(out) + "\r\n").encode("utf-8"))
print(f"abstract words: {before} -> {after}; new claims {CQ}, {CI1}, {CI2}")
