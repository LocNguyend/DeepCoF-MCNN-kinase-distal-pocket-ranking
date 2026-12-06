"""Rename the six models in the body of manuscript.md (above the review notes), at the author's request of 2026-11-28: the main model is DeepCoF-MCNN and each other model carries its name with the parts it leaves out
(the naming rule of the skill my-scientific-writing). The review notes keep the old names as history and get one block with the mapping. claims.csv is re-hashed for every claim line that changed. Runs once. No network.
  python -I -X utf8 rename_models.py
"""
import csv, hashlib, io, pathlib, re

MS = pathlib.Path(__file__).resolve().parent.parent
MAIN = "DeepCoF-MCNN"
MAP = [("ESM2-MCNN+SGQ", MAIN), ("ESM2-MCNN+S", MAIN + "-noGQ"), ("ESM2-MCNN+G", MAIN + "-noSQ"), ("ESM2-MCNN+Q", MAIN + "-noSG"),
       ("ESM2-MCNN", MAIN + "-noSGQ"), ("ESM2", MAIN + "-noSGQ-noMCNN")]
ms = (MS / "manuscript.md").read_bytes().decode("utf-8").split("\n")
assert not any(MAIN in l for l in ms), "already applied"
cut = ms.index("# REVIEW NOTES — delete before submission")


def sub(l):
    l = l.replace("### Sequence embedding and the ESM2 model", "### Sequence embedding and the sequence-only model")
    for a, b in MAP[:-1]:
        l = l.replace(a, b)
    return re.sub(r"\bESM2\b", MAP[-1][1], l)


def text(l): return " ".join(re.sub(r"\[claim:[^\]]*\]|\[evidence:[^\]]*\]", "", l).split())


def h(t): return hashlib.sha256(t.encode()).hexdigest()


old = ms[:cut]
new = [sub(l) for l in old]
k = next(i for i, l in enumerate(new) if "[claim:C091]" in l)
assert new[k].startswith("Table 3 lists the six models.")
new[k] = new[k].replace("Table 3 lists the six models.", f"Table 3 lists the six models; the main model, which carries all three Boltz-2 groups, is called {MAIN}, and each other model is named from it by the parts that it leaves out.", 1)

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
notes += ["", f"{npt + 1}. CHANGED 2026-11-28 at the author's request: the main model is named {MAIN} (a model for protein kinases) and the other models are named from it by the parts they leave out, as the naming rule of the skill asks. "
          f"Mapping used in the body of the manuscript: ESM2-MCNN+SGQ → {MAIN}; ESM2-MCNN+S → {MAIN}-noGQ; ESM2-MCNN+G → {MAIN}-noSQ; ESM2-MCNN+Q → {MAIN}-noSG; ESM2-MCNN → {MAIN}-noSGQ; ESM2 (sequence only, each residue alone) → {MAIN}-noSGQ-noMCNN. "
          f"{changed} claim lines changed and were re-hashed; Table 3 and the sentence before it carry the new names. The numbered points above, this block excepted, keep the old names as history. "
          "The old names are still used in: the result files and their summaries of `experiments/results/` (the rows are read by name by `tools/e2_summary.py` and `checks/fill_slot2.py`, and their sha256 is in E029), `tools/e0_train_typeIV.py`, `tools/e1_score_typeIV58.py`, the design files 07, 08, 11, 16, 18 and 19, the README and the slides; they were not changed. "
          "The title was not changed: it is the authors' to decide whether it carries the name. The name \"DeepCoF\" is not explained in the text; the authors decide whether to define it.", ""]
(MS / "manuscript.md").write_bytes("\n".join(new + notes).encode("utf-8"))
(MS / "claims.csv").write_bytes(("\r\n".join(lines) + "\r\n").encode("utf-8"))
print("claim lines changed:", changed, "| body lines changed:", sum(a != b for a, b in zip(old, new)))
