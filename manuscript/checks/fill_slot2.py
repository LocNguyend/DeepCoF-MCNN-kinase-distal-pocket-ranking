"""Fill Slot 2 of the Abstract of manuscript.md and bring the one-seed statements in line with three seeds (2026, 2027, 2028), at the author's request of 2026-11-28.
Every number is read from the result files (three score files, one per seed, and their summary made by tools/e2_summary.py); none is typed here. The summary is recomputed from the three files and must equal the file.
  - Slot 2: ESM2+MCNN and the models with Boltz-2 features, mean ± standard deviation (n - 1) over the three seeds, claims C135 to C139.
  - Slot 1 (C133, C134) is rewritten with the same three-seed mean ± standard deviation (the one-seed numbers of 2026-11-27 leave the text).
  - C007, C025, C068 and C100 said that one seed was run: rewritten. Evidence E029 now lists the files with their sha256.
Also adds two rows to the evidence table and review note 37. Runs once: it stops if Slot 2 is already filled.

  python -I -X utf8 fill_slot2.py          (no network)
"""
import csv, hashlib, importlib.util, io, json, pathlib, re

HERE = pathlib.Path(__file__).resolve().parent
MS = HERE.parent
ROOT = MS.parent
RES = ROOT / "experiments" / "results"
FILES = [RES / "e1_scores_typeIV58_2026-11-27_all_models.md", RES / "e1_scores_typeIV58_2026-11-28_seed2027.md", RES / "e1_scores_typeIV58_2026-11-28_seed2028.md"]
SUMMARY = RES / "e2_seed_summary_2026-11-28.md"

spec = importlib.util.spec_from_file_location("e2s", ROOT / "tools" / "e2_summary.py")
e2s = importlib.util.module_from_spec(spec); spec.loader.exec_module(e2s)
texts = [f.read_text(encoding="utf-8") for f in FILES]
fresh = e2s.seeds_table(texts).split("\n")
saved = SUMMARY.read_text(encoding="utf-8").splitlines()
assert fresh[1:] == saved[1:] + [""] or fresh[1:] == saved[1:], "the summary file is not what the three score files give"  # the first line carries the date of the run
for t in texts:
    assert t.splitlines()[1].startswith("58 proteins in 45 clusters, 35188 residues, 1295 positives"), t.splitlines()[1]

table = [[c.strip() for c in l.strip("|").split("|")] for l in saved if l.startswith("| ")]
head = table[0]
row = {t[0]: dict(zip(head[1:], t[1:])) for t in table[1:] if len(t) == len(head)}
four = ["macro AUPR by cluster", "macro AUPR by protein", "micro AUPR", "AUROC"]
rnd = next(v for k, v in row.items() if k.startswith("random scores"))
draws = re.search(r"mean of (\d+) draws", " ".join(row)).group(1)
assert all(v.endswith("± 0.0000") for v in rnd.values()), "random scores must not change between seeds"
r4 = {k: rnd[k].split(" ± ")[0] for k in rnd}  # the random level is the same draws in every seed: no spread to report


def four_of(name):
    r = row[name]
    return [r[k] for k in four]


def sentence(prefix, name):
    a, b, c, d = four_of(name)
    return f"{prefix} had a macro AUPR of {a} over clusters and of {b} over proteins, a micro AUPR of {c} and an AUROC of {d}."


esm = row["ESM2+MLP"]
claims = {  # claim id: (text, evidence ids)
    "C133": (f"Scored out of fold on the 58 proteins, ESM2+MLP had, as the mean ± standard deviation over three training seeds (2026, 2027 and 2028), a macro AUPR of {esm[four[0]]} over clusters and of {esm[four[1]]} over proteins, "
             f"a micro AUPR of {esm[four[2]]} and an AUROC of {esm[four[3]]}; the same four measures of scores drawn at random, as the mean of {draws} draws, were {r4[four[0]]}, {r4[four[1]]}, {r4[four[2]]} and {r4[four[3]]}.", "E029"),
    "C134": (f"Without the test part of fold 0, which is the largest cluster, the micro AUPR of ESM2+MLP was {esm['micro AUPR without fold 0']}, against {r4['micro AUPR without fold 0']} for random scores.", "E029"),
    "C135": (sentence("On the same measures and seeds, ESM2+MCNN", "ESM2+MCNN"), "E029"),
    "C136": (sentence("ESM2+Pairformer+MCNN, with the group S added,", "ESM2+Pairformer+MCNN"), "E029"),
    "C137": (sentence("ESM2+Geometry+MCNN, with the group G added,", "ESM2+Geometry+MCNN"), "E029"),
    "C138": (sentence("ESM2+Probe+MCNN, with the group Q added,", "ESM2+Probe+MCNN"), "E029"),
    "C139": (sentence("DeepCoF-MCNN, with the three groups added together,", "DeepCoF-MCNN"), "E029"),
}
new_slot = ["C135", "C136", "C137", "C138", "C139"]
seed_claims = {  # sentences that said one seed: new text, new evidence ids (the old ones are kept and E029 added)
    "C007": ("Three training seeds (2026, 2027 and 2028) were run for every model, so the spread between training runs is shown as the standard deviation of a score over the three seeds, which is a rough measure and not an interval.", "E005,E029"),
    "C025": ("The 58 proteins fall into 45 sequence clusters, the clusters are assigned to five folds, every protein is scored once by a model trained on other clusters, and three training seeds are run.", "E025,E005,E029"),
    "C068": ("A training seed was set at the start of each fold, and every model was trained with three seeds (2026, 2027 and 2028), so the spread between training runs is measured by the standard deviation of a score over the three seeds.", "E019,E016,E029"),
    "C100": ("No interval is computed and no test is run: models are compared by placing their scores side by side, and the spread between training runs is shown as the standard deviation over three seeds, which are too few to give an interval.", "E005,E029"),
}

ms = (MS / "manuscript.md").read_bytes().decode("utf-8").split("\n")
slot = [i for i, l in enumerate(ms) if l.startswith("**[Slot 2:")]
assert len(slot) == 1, "Slot 2 not found exactly once (already filled?)"
assert not any(f"[claim:{c}]" in l for l in ms for c in new_slot)


def line_of(cid):
    hit = [i for i, l in enumerate(ms) if f"[claim:{cid}]" in l]
    assert len(hit) == 1, (cid, hit)
    return hit[0]


for cid in ("C133", "C134", *seed_claims):  # replace the sentence of an existing claim, keep its place
    text, ev = (claims[cid] if cid in claims else seed_claims[cid])
    ms[line_of(cid)] = f"{text} [claim:{cid}] [evidence:{ev}]"
new = []
for cid in new_slot:
    new += [f"{claims[cid][0]} [claim:{cid}] [evidence:{claims[cid][1]}]", ""]
ms[slot[0]:slot[0] + 1] = new[:-1]

i = next(i for i, l in enumerate(ms) if l.startswith("| (2026-11-27) Test scores of ESM2+MLP and of random scores (Slot 1"))
names = ", ".join(f"`experiments/results/{f.name}`" for f in FILES)
ms[i:i + 1] = [
    f"| (2026-11-28) Test scores of ESM2+MLP and of random scores, mean ± standard deviation over three seeds (Slot 1, claims C133 and C134; the one-seed numbers of 2026-11-27 were replaced) | {names}, summary `experiments/results/{SUMMARY.name}` (script `tools/e2_summary.py`, recomputed by `checks/fill_slot2.py`) | "
    "computed on the server, copies equal byte for byte; average precision and AUROC equal scikit-learn; no human check |",
    f"| (2026-11-28) Test scores of ESM2+MCNN and of the models with Boltz-2 features, mean ± standard deviation over three seeds (Slot 2, claims C135 to C139) | same files | same checks; the numbers are read by `checks/fill_slot2.py`, none is typed |",
    "| (2026-11-28) Three training seeds instead of one (claims C007, C025, C068 and C100 rewritten) | same files; `tools/e0_train_typeIV.py` (option `--seed`; on the server `e0_train_typeIV_h.py`) | seeds 2027 and 2028 were run on the server on 2026-11-28 for all six models; seed 2026 on 2026-11-27 |",
]
while ms[-1] == "":
    ms.pop()
ms += ["", "37. CHANGED 2026-11-28 at the author's request: Slot 2 holds the test scores of ESM2+MCNN, ESM2+Pairformer+MCNN, +G, +Q and +SGQ (claims C135 to C139, evidence E029). Every score is the mean ± standard deviation (n - 1) over three training seeds (2026, 2027, 2028), "
       "written to four decimals as in the result files; the three seeds change the initial weights, the order of the proteins in training and the switching off of the Boltz-2 terms of whole proteins, not the folds. "
       "To keep the Abstract consistent, Slot 1 (C133, C134) was rewritten with the same three-seed numbers (the one-seed numbers of 2026-11-27 no longer appear), and the four sentences that said one seed was run were rewritten (C007, C025, C068, C100); their evidence now includes E029. "
       "A standard deviation over three seeds is a rough measure: no interval and no test is given, and a difference between two models smaller than the spread should not be read as a difference. "
       "The Methods do not yet describe the choice of the MCNN settings: on 2026-11-28 a family of 19 settings (window sizes, number of windows, number of filters) of DeepCoF-MCNN was compared on validation AUPR over the same three seeds and the rule kept the default (windows 4, 8 and 16, no projection); "
       "that comparison is in `19_ke_hoach_3_seed_va_mcnn.md` and `experiments/results/e3_*.md` and is not in the manuscript. The Results TODO still says that no result exists, and the random level is still defined only in the Abstract sentence. "
       "All test scores of the six models have now been seen, so a later change of the training settings is post hoc.", ""]

raw = (MS / "claims.csv").read_bytes()
assert raw.endswith(b"\r\n")
lines = raw.decode("utf-8").split("\r\n")[:-1]
ids = {l.split(",")[0] for l in lines}
assert not (set(new_slot) & ids)


def h(text): return hashlib.sha256(" ".join(text.split()).encode()).hexdigest()


for k, l in enumerate(lines):
    cid = l.split(",")[0]
    if cid in ("C133", "C134") or cid in seed_claims:
        f = next(csv.reader([l]))
        text, ev = claims[cid] if cid in claims else seed_claims[cid]
        f[3], f[4] = h(text), ev.replace(",", ";")
        buf = io.StringIO(); csv.writer(buf, lineterminator="").writerow(f); lines[k] = buf.getvalue()
for cid in new_slot:
    buf = io.StringIO(); csv.writer(buf, lineterminator="").writerow([cid, "Abstract", "numeric", h(claims[cid][0]), "E029", "unverified", "not_estimated", "descriptive"]); lines.append(buf.getvalue())

man_text = (MS / "source_manifest.json").read_text(encoding="utf-8")
man = json.loads(man_text)
indent = len(man_text.split("\n")[1]) - len(man_text.split("\n")[1].lstrip(" "))
assert json.dumps(man, indent=indent, ensure_ascii=False) == man_text.rstrip("\n"), "manifest layout would change; edit by hand"
e29 = next(s for s in man["sources"] if s["evidence_id"] == "E029")
files = [*FILES, SUMMARY]
e29["title"] = "Project test scores of the six models and of random scores on the 58 proteins, three training seeds (2026, 2027, 2028)"
e29["locator"] = ("boltz_direction/experiments/results/: " + "; ".join(f"{f.name} (sha256 {hashlib.sha256(f.read_bytes()).hexdigest()})" for f in files)
                  + "; tools/e1_score_typeIV58.py, tools/e2_summary.py")

(MS / "manuscript.md").write_bytes("\n".join(ms).encode("utf-8"))
(MS / "claims.csv").write_bytes(("\r\n".join(lines) + "\r\n").encode("utf-8"))
(MS / "source_manifest.json").write_bytes((json.dumps(man, indent=indent, ensure_ascii=False) + "\n").encode("utf-8"))
print("\n".join(f"{c}: {t}" for c, (t, _) in {**claims, **seed_claims}.items()))
