"""Correct the renaming of 2026-11-28 in the body of manuscript.md, on the author's second instruction: only the main model is renamed (DeepCoF-MCNN); the other models keep names built on ESM-2:
sequence only = ESM2+MLP, network over neighbours without Boltz-2 groups = ESM2+MCNN, and the models with one group = ESM2-MCNN+S, ESM2-MCNN+G, ESM2-MCNN+Q.
Re-hashes the claim lines that change, rewrites the sentence before Table 3, adds one review-note block. Runs once. No network.
  python -I -X utf8 rename_models_v2.py
"""
import csv, hashlib, io, pathlib, re

MS = pathlib.Path(__file__).resolve().parent.parent
M = "DeepCoF-MCNN"
MAP = [(M + "-noSGQ-noMCNN", "ESM2+MLP"), (M + "-noSGQ", "ESM2+MCNN"), (M + "-noGQ", "ESM2-MCNN+S"), (M + "-noSQ", "ESM2-MCNN+G"), (M + "-noSG", "ESM2-MCNN+Q")]
ms = (MS / "manuscript.md").read_bytes().decode("utf-8").split("\n")
cut = ms.index("# REVIEW NOTES — delete before submission")
assert any(a in l for a, _ in MAP for l in ms[:cut]) and not any("ESM2+MLP" in l for l in ms[:cut]), "not in the state after the first renaming"
PAT = re.compile("|".join(re.escape(a) for a, _ in sorted(MAP, key=lambda x: -len(x[0]))) + r"(?![\w-])")
D = dict(MAP)


def sub(l): return PAT.sub(lambda m: D[m.group(0)], l)
def text(l): return " ".join(re.sub(r"\[claim:[^\]]*\]|\[evidence:[^\]]*\]", "", l).split())
def h(t): return hashlib.sha256(t.encode()).hexdigest()


old = ms[:cut]
new = [sub(l) for l in old]
k = next(i for i, l in enumerate(new) if "[claim:C091]" in l)
a = "Table 3 lists the six models; the main model, which carries all three Boltz-2 groups, is called DeepCoF-MCNN, and each other model is named from it by the parts that it leaves out."
assert a in new[k]
new[k] = new[k].replace(a, "Table 3 lists the six models; the main model, which has the network over neighbouring residues and all three Boltz-2 groups, is called DeepCoF-MCNN, and each other model is named by the ESM-2 embedding and what is added to it.", 1)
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
notes += ["", f"{npt + 1}. CHANGED 2026-11-28 at the author's second instruction, which replaces the naming of point {npt}: only the main model is renamed, {M} (the former ESM2-MCNN+SGQ); the others keep names built on ESM-2: ESM2 → ESM2+MLP, ESM2-MCNN → ESM2+MCNN, and ESM2-MCNN+S, +G and +Q unchanged. "
          f"{changed} claim lines were re-hashed. The result files, the scripts that read them by row name (`tools/e2_summary.py`, `checks/fill_slot2.py`), the design files and the slides were not renamed: they still use ESM2 and ESM2-MCNN, which is read as ESM2+MLP and ESM2+MCNN, and ESM2-MCNN+SGQ, which is {M}. "
          "My reading of the instruction was: the author asked for the names ESM2 + MLP, ESM2 + MCNN and ESM2-MCNN+Q for the other models and for a new name for the model only. The hyphen in ESM2-MCNN+S/G/Q and the plus in ESM2+MCNN are as typed by the author; the authors decide whether the two spellings stay.", ""]
(MS / "manuscript.md").write_bytes("\n".join(new + notes).encode("utf-8"))
(MS / "claims.csv").write_bytes(("\r\n".join(lines) + "\r\n").encode("utf-8"))
print("claim lines changed:", changed)
