"""Third naming step of 2026-11-28, on the author's instruction: a model name lists the inputs in the order they enter (ESM-2 embedding, Boltz-2 group, network over neighbours) and carries no one-letter abbreviation.
ESM2-MCNN+S -> ESM2+Pairformer+MCNN, ESM2-MCNN+G -> ESM2+Geometry+MCNN, ESM2-MCNN+Q -> ESM2+Probe+MCNN; ESM2+MLP, ESM2+MCNN and DeepCoF-MCNN stay. The letters S, G and Q still name the groups.
Re-hashes the claim lines that change, rewrites the sentence before Table 3 and adds a review-note block. Runs once. No network.
  python -I -X utf8 rename_models_v3.py
"""
import csv, hashlib, io, pathlib, re

MS = pathlib.Path(__file__).resolve().parent.parent
D = {"S": "ESM2+Pairformer+MCNN", "G": "ESM2+Geometry+MCNN", "Q": "ESM2+Probe+MCNN"}
ms = (MS / "manuscript.md").read_bytes().decode("utf-8").split("\n")
cut = ms.index("# REVIEW NOTES — delete before submission")
PAT = re.compile(r"ESM2-MCNN\+([SGQ])(?![\w+])")
assert any(PAT.search(l) for l in ms[:cut]) and not any("ESM2+Probe+MCNN" in l for l in ms[:cut])


def text(l): return " ".join(re.sub(r"\[claim:[^\]]*\]|\[evidence:[^\]]*\]", "", l).split())
def h(t): return hashlib.sha256(t.encode()).hexdigest()


old = ms[:cut]
new = [PAT.sub(lambda m: D[m.group(1)], l) for l in old]
k = next(i for i, l in enumerate(new) if "[claim:C091]" in l)
a = "and each other model is named by the ESM-2 embedding and what is added to it."
assert a in new[k]
new[k] = new[k].replace(a, "and each other model is named by its inputs in the order in which they enter: the ESM-2 embedding, the Boltz-2 group (Pairformer for the group S, Geometry for G and Probe for Q) and the network over neighbouring residues (MCNN).", 1)
raw = (MS / "claims.csv").read_bytes()
lines = raw.decode("utf-8").split("\r\n")[:-1]
rows = {l.split(",")[0]: i for i, l in enumerate(lines)}
changed = 0
for o, n in zip(old, new):
    m = re.search(r"\[claim:(C\d+)\]", n)
    if not m or o == n:
        continue
    i = rows[m.group(1)]
    f = next(csv.reader([lines[i]]))
    assert f[3] == h(text(o)), f"{m.group(1)}: the stored hash does not match the old line"
    f[3] = h(text(n))
    buf = io.StringIO(); csv.writer(buf, lineterminator="").writerow(f); lines[i] = buf.getvalue()
    changed += 1
notes = ms[cut:]
while notes and notes[-1] == "":
    notes.pop()
npt = max(int(x) for x in re.findall(r"^(\d+)\. ", "\n".join(notes), flags=re.M))
notes += ["", f"{npt + 1}. CHANGED 2026-11-28 at the author's third instruction (the order of the inputs in a model name, and no one-letter abbreviation in a name), which replaces the spelling of the one-group models in point {npt}: ESM2-MCNN+S → ESM2+Pairformer+MCNN, ESM2-MCNN+G → ESM2+Geometry+MCNN, ESM2-MCNN+Q → ESM2+Probe+MCNN. "
          f"{changed} claim lines were re-hashed. The words are my choice: Pairformer is the Boltz-2 trunk that gives the single and pair representations of group S (named in the Methods), Geometry is the predicted apo geometry of group G and Probe is the probe-fragment contacts of group Q; the authors decide the words, and the three names are one mapping line in `checks/rename_models_v3.py`. "
          "The letters S, G and Q still name the groups in the text, equations and Table 3. The result files, scripts, design files and slides keep the older names (see point " + str(npt) + ").", ""]
(MS / "manuscript.md").write_bytes("\n".join(new + notes).encode("utf-8"))
(MS / "claims.csv").write_bytes(("\r\n".join(lines) + "\r\n").encode("utf-8"))
print("claim lines changed:", changed)
