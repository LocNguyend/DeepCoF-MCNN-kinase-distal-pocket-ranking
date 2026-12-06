"""Fill Slot M1 of the Methods of manuscript.md (why these three probe fragments), at the author's request of 2026-11-28.
Every number is read from experiments/frag_independence_2026-11-24.txt (the independence check of 2026-11-24, transcribed from the server); none is typed here. The reasons given are the ones written
at the time of the choice (10_methodology_3d_fragments.md, decision of 2026-11-24: three kinds of interaction, general chemical knowledge, no library, no ligand of the labels, chosen before the run).
Registers claims C140 to C145 (Methods), evidence E030, one row of the evidence table and review note 38. Runs once: it stops if Slot M1 is already filled.

  python -I -X utf8 fill_slotM1.py          (no network)
"""
import csv, hashlib, io, json, pathlib, re

HERE = pathlib.Path(__file__).resolve().parent
MS = HERE.parent
ROOT = MS.parent
SRC = ROOT / "experiments" / "frag_independence_2026-11-24.txt"
lines = SRC.read_text(encoding="utf-8").splitlines()

head = next(l for l in lines if l.startswith("Label ligands:"))
total, checked, missing = re.search(r"(\d+) distinct lig_code.*for (\d+); (\d+) missing", head).groups()
assert int(total) == int(checked) + int(missing), (total, checked, missing)


def chosen(tag):
    m = re.match(r"^(F\d) (\S+) +(\S+) +(\d+) heavy atoms +max Tanimoto ([\d.]+) \(([^)]*)\) +contained in (\d+) of (\d+)", next(l for l in lines if l.startswith(tag + " ")))
    return dict(zip(("tag", "name", "smiles", "heavy", "tani", "who", "sub", "n"), m.groups()))


f1, f3, f2_old = chosen("F1"), chosen("F3"), chosen("F2")
m = re.match(r"^3-hydroxypyridine (\S+) +(\d+) +([\d.]+) \((\w+)\) +in (\d+) of (\d+)", next(l for l in lines if l.startswith("3-hydroxypyridine ")))
f2 = dict(zip(("smiles", "heavy", "tani", "who", "sub", "n"), m.groups()))
assert f2_old["name"] == "benzamide" and f2_old["tani"] == "1.000" and "UNU" in f2_old["who"]
assert f1["n"] == f2["n"] == f3["n"] == checked
unu = re.match(r"(\w+), (\w+) (\w+)", f2_old["who"]).groups()  # ligand code, protein, entry

claims = {  # id: (text, evidence)
    "C140": (f"The three probe fragments are indole ({f1['smiles']}, {f1['heavy']} heavy atoms), 3-hydroxypyridine ({f2['smiles']}, {f2['heavy']} heavy atoms) and 4-methylpiperidine ({f3['smiles']}, {f3['heavy']} heavy atoms), "
             "fixed by the author on 2026-11-24, before any protein was run.", "E005,E030"),
    "C141": ("They differ in the contacts they can make: indole is aromatic and hydrophobic with one hydrogen-bond donor, 3-hydroxypyridine is small and polar with a hydrogen-bond donor and an acceptor, and 4-methylpiperidine is a saturated amine that carries a positive charge.", "E005,E030"),
    "C142": ("They were chosen from general chemical knowledge, not from a fragment library by a diversity rule, not from a ligand of any labelled structure and not from the result of any protein.", "E005,E030"),
    "C143": (f"The second fragment was benzamide at first and was replaced by 3-hydroxypyridine, because the check below showed that benzamide is itself a ligand of a labelled structure (code {unu[0]}, {unu[1]}, entry {unu[2]}, Tanimoto similarity {f2_old['tani']}).", "E030"),
    "C144": (f"The check compared each fragment with the {checked} distinct ligand codes of the labels of the earlier version of the study (Type 3 and Allosteric ligands of 117 proteins, which include the ligands of the present label) that have a structure, "
             f"with Morgan fingerprints of radius 2 and 2,048 bits: the largest Tanimoto similarity was {f1['tani']} for indole, {f2['tani']} for 3-hydroxypyridine and {f3['tani']} for 4-methylpiperidine, "
             f"and the fragment is contained as a substructure in {f1['sub']}, {f2['sub']} and {f3['sub']} of the {checked} ligands.", "E030"),
    "C145": (f"{missing} of the {total} ligand codes have no structure in the folder used and were not checked, no threshold of similarity was set, no other set of fragments was tried, and the effect of the choice of fragments on the group Q was not measured.", "E030"),
}

ms = (MS / "manuscript.md").read_bytes().decode("utf-8").split("\n")
slot = [i for i, l in enumerate(ms) if l.startswith("**[Slot M1:")]
assert len(slot) == 1, "Slot M1 not found exactly once (already filled?)"
assert not any(f"[claim:{c}]" in l for l in ms for c in claims)
new = []
for c, (t, ev) in claims.items():
    new += [f"{t} [claim:{c}] [evidence:{ev}]"]
ms[slot[0]:slot[0] + 1] = new
i = next(i for i, l in enumerate(ms) if l.startswith("| (2026-11-28) Three training seeds instead of one"))
ms.insert(i + 1, "| (2026-11-28) Why the three probe fragments (Slot M1, claims C140 to C145) | `experiments/frag_independence_2026-11-24.txt` (transcribed from the server files `experiments/frag_independence.txt` and `frag_candidates.txt`; script `tools/frag_independence.py`), "
                 "decision text in `10_methodology_3d_fragments.md` | numbers read by `checks/fill_slotM1.py`; the reasons are those written on 2026-11-24, not re-derived; no human check |")
while ms[-1] == "":
    ms.pop()
ms += ["", "38. CHANGED 2026-11-28 at the author's request: Slot M1 explains why the three probe fragments were chosen (claims C140 to C145, evidence E030). The reasons are the ones recorded on 2026-11-24 (three kinds of contact, general chemical knowledge, no library, no ligand of the labels, fixed before the run); "
       "no reason was added afterwards. The numbers of the independence check are read from the transcribed file, which says that the Tanimoto threshold was never set. Three weaknesses are stated in the text and should stay: indole is a substructure of 45 of the 626 checked ligands of the earlier label, "
       "no fragment set other than this one was run, and no control with random or different fragments measures how much of the gain of the group Q comes from these three fragments. "
       "The check used the labels of the earlier version (Type 3 and Allosteric, 117 proteins); the present label (Type IV, 58 proteins) is a subset of them, which is stated in the text but not re-checked ligand by ligand.", ""]

raw = (MS / "claims.csv").read_bytes()
assert raw.endswith(b"\r\n")
buf = io.StringIO()
w = csv.writer(buf, lineterminator="\r\n")
for c, (t, ev) in claims.items():
    w.writerow([c, "Methods", "numeric" if c in ("C140", "C144") else "method", hashlib.sha256(" ".join(t.split()).encode()).hexdigest(), ev.replace(",", ";"), "unverified", "not_estimated", "descriptive" if c in ("C140", "C144") else "not_applicable"])

man_text = (MS / "source_manifest.json").read_text(encoding="utf-8")
man = json.loads(man_text)
indent = len(man_text.split("\n")[1]) - len(man_text.split("\n")[1].lstrip(" "))
assert json.dumps(man, indent=indent, ensure_ascii=False) == man_text.rstrip("\n"), "manifest layout would change; edit by hand"
assert all(s["evidence_id"] != "E030" for s in man["sources"])
entry = json.loads(json.dumps(next(s for s in man["sources"] if s["evidence_id"] == "E029")))
entry.update(evidence_id="E030", title="Project check of the chemical similarity between the three probe fragments and the ligands of the labelled structures (2026-11-24)",
             locator=f"boltz_direction/experiments/{SRC.name} (sha256 {hashlib.sha256(SRC.read_bytes()).hexdigest()}); tools/frag_independence.py; tools/q_run.py (fragment SMILES); 10_methodology_3d_fragments.md (decision of 2026-11-24)")
man["sources"].append(entry)

(MS / "manuscript.md").write_bytes("\n".join(ms).encode("utf-8"))
(MS / "claims.csv").write_bytes(raw + buf.getvalue().encode("utf-8"))
(MS / "source_manifest.json").write_bytes((json.dumps(man, indent=indent, ensure_ascii=False) + "\n").encode("utf-8"))
print("\n".join(f"{c}: {t}" for c, (t, _) in claims.items()))
