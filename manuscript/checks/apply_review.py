"""Apply the edits proposed by the review of 2026-11-28 (repeated definitions, long sentences, one claim per line, group names, tables) to manuscript_tagged.md and claims.csv, then re-hash.
Explicit replacements are applied only when the current text of the claim starts as the review quoted it; a claim that does not match is skipped and reported. Runs once. No network.
  python -X utf8 apply_review.py
"""
import csv, hashlib, io, pathlib, re

MS = pathlib.Path(__file__).resolve().parent.parent
TAG = MS / "manuscript_tagged.md"
lines = TAG.read_bytes().decode("utf-8").split("\n")
assert "C203" in "\n".join(lines) and not any("AURKA case" in l and l.startswith("### AURKA") for l in lines), "already applied"
raw = (MS / "claims.csv").read_bytes()
rows = raw.decode("utf-8").split("\r\n")[:-1]
HEAD = re.compile(r" \[claim:(C\d+)\] \[evidence:([^\]]*)\]\s*$")


def h(t): return hashlib.sha256(" ".join(t.split()).encode()).hexdigest()
def csv_line(f):
    buf = io.StringIO(); csv.writer(buf, lineterminator="").writerow(f); return buf.getvalue()


def find(cid):
    hit = [i for i, l in enumerate(lines) if f"[claim:{cid}]" in l]
    assert len(hit) == 1, (cid, hit)
    return hit[0]


def split_line(i):
    m = HEAD.search(lines[i]); return lines[i][:m.start()], m.group(1), m.group(2)


cmax = max(int(x) for x in re.findall(r"\[claim:C(\d+)\]", "\n".join(lines)))
counter = [cmax]
added, deleted, skipped, done = [], set(), [], []
kind_of = {r.split(",")[0]: next(csv.reader([r]))[2] for r in rows[1:]}
sec_of = {r.split(",")[0]: next(csv.reader([r]))[1] for r in rows[1:]}


def put(cid, texts, expect=None):
    """replace the claim by one or more sentences; the first keeps the id, the others get new ids"""
    texts = [texts] if isinstance(texts, str) else texts
    i = find(cid); old, _, ev = split_line(i)
    if expect and not old.startswith(expect):
        skipped.append(cid); return
    out = [f"{texts[0]} [claim:{cid}] [evidence:{ev}]"]
    for t in texts[1:]:
        counter[0] += 1; nid = f"C{counter[0]}"
        out.append(f"{t} [claim:{nid}] [evidence:{ev}]"); added.append((nid, sec_of[cid], kind_of[cid], t, ev))
    lines[i:i + 1] = out; done.append(cid)


def drop(cid):
    del lines[find(cid)]; deleted.add(cid); done.append(cid)


def edit(cid, fn):
    i = find(cid); old, _, ev = split_line(i); new = fn(old)
    assert new != old, cid
    put(cid, new)


# ---- Introduction ----
put("C014", "Two studies call the class that Kincore labels Type 3 type III, a proximal allosteric type next to the ATP site, and the class labelled Allosteric type IV, a distal allosteric type [2,3].", "Two studies call the class that Kincore labels Type 3 type III")
put("C012", "In this study the Kincore label Allosteric, called type IV in [2,3], is used, and a residue is positive when a heavy atom lies within 4 Å of a heavy atom of such a ligand in at least one structure.", "In this study the Kincore label Allosteric")
drop("C022")
put("C156", "AURKA is one of the 58 kinases of this study (UniProt O14965, 403 residues, 61 positive residues); its cluster holds no other protein and it lies in the test part of fold 2.", "AURKA is one of the 58 kinases")
put("C157", "Grouping the ligand copies of the 200 usable structures of AURKA by the residues they touch gives an ATP pocket of 56 residues and a second pocket of 14 residues, 166 to 206, with 36 ligand copies.", "Of the 284 ligand copies")
put("C160", "The scores of the second pocket are therefore compared with the scores of the ATP pocket, by a rule that is written before the case is scored and that fixes the values of k in advance.", "The case therefore asks")
drop("C185"); drop("C186"); drop("C201")
put("C035", "Four comparisons that answer the second question are declared in the Methods and reported first.", "Four comparisons that answer")
i = find("C023"); old, _, _ = split_line(i)
put("C023", re.split(r"(?<=[.?]) (?=(?:First|Second|Third),)", old))
i = find("C102"); old, _, _ = split_line(i)
put("C102", re.split(r"(?<=\.) (?=[A-Z])", old))
# ---- Abstract ----
put("C133", ["Scored out of fold on the 58 proteins, macro AUPR over clusters, macro AUPR over proteins, micro AUPR and AUROC were, as the mean ± standard deviation over three training seeds (2026, 2027 and 2028), 0.0861 ± 0.0033, 0.1036 ± 0.0039, 0.0697 ± 0.0026 and 0.7014 ± 0.0512 for ESM2+MLP.",
                "For scores drawn at random (mean of 200 draws) they were 0.0434, 0.0604, 0.0372 and 0.5006."], "Scored out of fold on the 58 proteins")
edit("C140", lambda t: t.replace("fixed by the author on", "fixed by the authors on"))
# ---- Methods ----
put("C050", "The 35,188 residues of the 58 proteins are the units that are scored.", "The 35,188 residues")
drop("C085")
put("C123", ["In the second network, ESM2+MCNN, a residue also uses its neighbours along the chain, and there is no projection to 64 numbers.",
             "The 1,280 numbers of the embedding go through a layer normalisation and a multi-scale convolutional block (MCNN), and the layers of Equation 2 then map the 1,280 numbers of each residue to a score."], "ESM2+MLP scores each residue alone, so we add")
put("C126", "A convolution never reads the positions of another protein, because the padding holds zeros, so the score of a residue does not depend on the other proteins of the batch; it depends on the residues of its own protein from 7 positions before it to 8 positions after it.", "The proteins of a batch are padded")
put("C072", "Boltz-2 is run without a ligand on each full UniProt sequence, and three groups of per-residue features are taken from it.", "Boltz-2 is run without a ligand")
put("C203", "The group G has no value for three proteins (P49759, Q13873 and Q8NB16), because no anchor of the ATP pocket was found in their sequences, and for 6 of the other 55 only the aspartate anchor was found; the three carry the missing-feature flag.", "The group G has no value")
put("C171", ["The label of AURKA is not changed: the models are trained and scored on the label of the 58 proteins, and the split of its 61 positive residues by pocket is used only to define the target.",
             "Of the 61, 39 residues touch only pockets other than the ATP pocket, 10 only the ATP pocket, 6 both, and 6 none of the pockets."], "The label of AURKA is not changed")
put("C182", "The rule was written on 2026-11-27, before the case was scored with it; the case is one protein, so it has no interval and no test.", "The rule is written in a script")
edit("C063", lambda t: t.replace("; the last layer followed by the sigmoid", ". The last layer followed by the sigmoid").replace(", and dropout with probability 0.3 acts on the 64 numbers after the GELU while the network is trained and not when it scores.", "."))
i = find("C063"); old, _, _ = split_line(i)
a63, b63 = old.split(". The last layer", 1)
put("C063", [a63 + ".", "The last layer" + b63])
put("C075", ["Group G holds five numbers for each residue, taken from the apo structure that Boltz-2 predicts: the confidence that Boltz-2 gives to the residue, the number of residues whose C-beta lies within 10 Å of its own C-beta (C-alpha for glycine) divided by 40, its relative solvent accessibility (Shrake–Rupley, probe radius 1.4 Å), the distance of its C-beta to the centre of the anchors of the ATP pocket divided by 50, and its position in the chain divided by the length of the chain.",
             "The anchors are the glycine-rich loop, the lysine of the VAIK motif and the aspartate of the DFG motif, found from the sequence and not from any ligand."], "Group G holds five numbers")
i = find("C125"); old, _, _ = split_line(i)
put("C125", old.split(", the positions before the first", 1)[0] + "." if ", the positions before the first" in old else old)
if ", the positions before the first" in old:
    rest = "The positions before the first" + old.split(", the positions before the first", 1)[1]
    counter[0] += 1; nid = f"C{counter[0]}"; j = find("C125"); ev = split_line(j)[2]
    lines.insert(j + 1, f"{rest} [claim:{nid}] [evidence:{ev}]"); added.append((nid, "Methods", kind_of["C125"], rest, ev))
put("C122", ["The data hold the 58 proteins of at most 1,132 residues among the 68 proteins of the Kincore table of human kinases, because the run time of the Boltz-2 probe runs on a 16 GB GPU rose steeply with the length of the protein and the 10 proteins of 1,161 to 1,711 residues (178 positive residues, 13,569 residues) are not run.",
             "The cut was made on 2026-11-26 after the lengths and the run times were seen and before any result of a model, and by length and not by label."], "The data hold the 58 proteins")
edit("C049", lambda t: t.replace("the 68 proteins of the earlier table, of which these are 58", "the 68 human proteins of the Kincore table, of which these are 58"))
put("C169", ["The ATP pocket is pocket 1, with 235 copies, 102 of them nucleotides, and 56 residues, and the target pocket is pocket 2, with 36 copies of 32 ligand codes in 36 entries, 1 of them a nucleotide, and 14 residues.",
             "The two pockets share 3 residues, and each of the other 7 pockets holds 4 copies or fewer."], "The ATP pocket is pocket 1")
put("C176", ["To separate a model that finds the target pocket from a model that finds only the ATP pocket, the AUROC is computed with the 11 residues of the target pocket that are not in the ATP pocket as positive and the 53 residues of the ATP pocket that are not in the target pocket as negative, the 3 residues of both pockets (169, 178, 182) being left out.",
             "An AUROC of 0.5 means no preference, and the self-test of the script gives 1.000 for artificial scores that prefer the target pocket and 0.000 for artificial scores that know only the ATP pocket."], "To separate a model")
put("C177", ["The mutant forms of AURKA are the distinct sets of substitutions that the headers of the 200 usable structures list for their polymer chains, translated into the numbering of UniProt and kept only when the amino acid replaced is the one of UniProt at that position.",
             "Of the 200 structures, 119 carry no substitution, 65 carry substitutions that make 18 distinct mutant forms with 21 distinct substitutions, and 16 have a field that gives no substitution; 2 substitutions written in a header cannot be placed on the UniProt sequence and are not used."], "The mutant forms of AURKA")
put("C178", ["The sequence of a form is the sequence of UniProt with its substitutions, the wild-type letter of each substitution being checked, and it is read in full (403 residues) although the structures cover only part of it.",
             "Its features are made by the same code and the same settings as for the 58 proteins (ESM-2 embedding, the apo run for groups S and G, the probe runs for group Q, empty alignment, seed 2026), and the wild type is run again through the whole chain as a control."], "The sequence of a form")
i = find("C179"); old, _, _ = split_line(i)
if "; the case passes this part at" in old and "; seed 2026 is the declared reference" in old:
    a, rest = old.split("; the case passes this part at", 1)
    b, c = rest.split("; seed 2026 is the declared reference", 1)
    fix = lambda s: s.replace("<i>S</i>", "<i>D</i>")
    put("C179", [fix(a) + ".", fix("The case passes this part at" + b + "."), "Seed 2026 is the declared reference" + c])
else:
    skipped.append("C179")
put("C195", ["Seven ligands were chosen by the authors on 2026-11-28.",
             "Five occupy the second pocket in crystal structures of four compound campaigns (codes 5DN, T4O, JRW, A6H and A5W, with 21, 33, 23, 16 and 20 heavy atoms), and two are negatives: tozasertib (code VX6, 33 heavy atoms), a ligand of the ATP pocket of AURKA, and ibuprofen (code IBP, 15 heavy atoms), a decoy of the size of A6H that is not known to bind AURKA, which was not checked."], "Seven ligands were chosen")
put("C197", ["Each ligand was given to Boltz-2 with the full UniProt sequence of AURKA (403 residues), an empty alignment, seed 2026 and three samples, in two conditions: the ligand alone, and the ligand together with ADP as a second ligand, which Boltz-2 places without any constraint.",
             "The 14 inputs went into one call, and no pocket and no contact constraint was given."], "Each ligand was given to Boltz-2")
put("C190", ["The windows 4, 8 and 16 with no projection were set before any model was trained.",
             "On 2026-11-28, 19 settings of DeepCoF-MCNN (two to five windows and a block width of 64, 128, 256 or 1,280) were compared on the validation AUPR over the three seeds, by a rule fixed before the comparison: a setting replaces the default only when its mean validation AUPR exceeds that of the default by more than the standard deviation of the default over the seeds, and no test score is read for this choice."], "The windows 4, 8 and 16")

# ---- group names, headings, tables (all lines) ----
for k, l in enumerate(lines):
    n = re.sub(r"\bThe groups? (?=[SGQ]\b)", lambda m: "Group " if m.group(0) == "The group " else "Groups ", l)
    n = re.sub(r"\bthe group (?=[SGQ]\b)", "group ", n)
    n = re.sub(r"\bthe groups (?=[SGQ]\b)", "groups ", n)
    n = n.replace("### The AURKA case", "### AURKA case")
    n = n.replace("| Other ligands | 81 | 203 | 21 | 310 only through these ligands |", "| Other ligands | 81 | 203 | 21 | 310 |")
    n = n.replace("**Table 2. Composition of the five folds by clusters, proteins and residues**", "**Table 2. Composition of the five folds by clusters, proteins, residues and positive residues (positive rate is the positive residues divided by the residues)**")
    n = n.replace("| real values |\n", "| real values |\n")
    if n.startswith("| DeepCoF-MCNN |") and n.endswith("| real values | 250,307 |"):
        n = n.replace("| real values | 250,307 |", "| real values, two gated terms (S) and one linear map each (G and Q) | 250,307 |")
    lines[k] = n
for k, l in enumerate(lines):  # right-align the numeric columns of Tables 1 and 2
    if l == "|---|---|---|---|---|" and "| Ligands |" in lines[k - 1]:
        lines[k] = "|---|---:|---:|---:|---:|"
    if l == "|---|---|---|---|---|---|---|---|" and "| Fold |" in lines[k - 1]:
        lines[k] = "|---|---:|---:|---:|---:|---:|---:|---:|"
    if l == "|---|---|---|---|---|---|" and "| Model |" in lines[k - 1] and "Parameters" in lines[k - 1]:
        lines[k] = "|---|---|---|---|---|---:|"
while "\n\n\n" in "\n".join(lines):
    s = "\n".join(lines).replace("\n\n\n", "\n\n"); lines[:] = s.split("\n")
TAG.write_bytes("\n".join(lines).encode("utf-8"))

# ---- claims.csv: deletions, new rows, new hashes for every claim line whose text changed ----
now = {}
for l in lines:
    m = HEAD.search(l)
    if m:
        now[m.group(1)] = (l[:m.start()], m.group(2))
out, rehashed = [], []
for r in rows:
    cid = r.split(",")[0]
    if cid in deleted:
        continue
    if cid == "claim_id":
        out.append(r); continue
    f = next(csv.reader([r]))
    t, ev = now[cid]
    if f[3] != h(t) or f[4] != ev.replace(",", ";"):
        f[3], f[4] = h(t), ev.replace(",", ";"); rehashed.append(cid)
    out.append(csv_line(f))
for cid, sec, kind, t, ev in added:
    out.append(csv_line([cid, sec, kind, h(t), ev.replace(",", ";"), "unverified", "not_estimated", "descriptive" if kind == "numeric" else "not_applicable"]))
(MS / "claims.csv").write_bytes(("\r\n".join(out) + "\r\n").encode("utf-8"))
print("done", len(done), "| deleted", sorted(deleted), "| added", [a[0] for a in added], "| skipped", skipped, "| rehashed", len(rehashed))
