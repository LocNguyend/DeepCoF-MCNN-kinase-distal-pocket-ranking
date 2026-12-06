"""Fill Slot 1 of the Abstract of manuscript.md with the test scores of ESM2+MLP. Every number is read from the result file; none is typed here.
Also registers the two claims (C133, C134), the evidence entry E029, one row of the evidence table and review note 36. Runs once: it stops if the slot is already filled.

  python -I -X utf8 fill_slot1.py          (no network)
"""
import csv, hashlib, io, json, pathlib, re

HERE = pathlib.Path(__file__).resolve().parent
MS = HERE.parent
ROOT = MS.parent
RES = ROOT / "experiments" / "results" / "e1_scores_typeIV58_2026-11-27.md"

res = RES.read_text(encoding="utf-8").splitlines()
assert res[1].startswith("58 proteins in 45 clusters, 35188 residues, 1295 positives"), res[1]
table = [[c.strip() for c in l.strip("|").split("|")] for l in res if l.startswith("| ")]
columns = table[0][1:]
row = {t[0]: dict(zip(columns, t[1:])) for t in table[1:]}
esm = row["ESM2+MLP"]
rnd = next(v for k, v in row.items() if k.startswith("random scores"))
draws = re.search(r"mean of (\d+) draws", " ".join(row)).group(1)

split = list(csv.DictReader(open(ROOT / "dataset_v2" / "c4_split_k5_human58.tsv", encoding="utf-8"), delimiter="\t"))
sizes = {}
for r in split:
    sizes[r["cluster_id"]] = sizes.get(r["cluster_id"], 0) + 1
largest = max(sizes, key=sizes.get)
assert {r["uniprot"] for r in split if r["outer_fold"] == "0"} == {r["uniprot"] for r in split if r["cluster_id"] == largest}  # "fold 0 holds the largest cluster only"

four = ["macro AUPR by cluster", "macro AUPR by protein", "micro AUPR", "AUROC"]
claims = {
    "C133": f"Scored out of fold on the 58 proteins, ESM2+MLP had a macro AUPR of {esm[four[0]]} over clusters and of {esm[four[1]]} over proteins, a micro AUPR of {esm[four[2]]} and an AUROC of {esm[four[3]]}; "
            f"the same four measures of scores drawn at random, as the mean of {draws} draws, were {rnd[four[0]]}, {rnd[four[1]]}, {rnd[four[2]]} and {rnd[four[3]]}.",
    "C134": f"Without the test part of fold 0, which is the largest cluster, the micro AUPR of ESM2+MLP was {esm['micro AUPR without fold 0']}, against {rnd['micro AUPR without fold 0']} for random scores.",
}

ms = (MS / "manuscript.md").read_bytes().decode("utf-8").split("\n")
slot = [i for i, l in enumerate(ms) if l.startswith("**[Slot 1:")]
assert len(slot) == 1, "Slot 1 not found exactly once (already filled?)"
assert not any(f"[claim:{c}]" in l for l in ms for c in claims)
new = []
for c, text in claims.items():
    new += [f"{text} [claim:{c}] [evidence:E029]", ""]
ms[slot[0]:slot[0] + 1] = new[:-1]
i = next(i for i, l in enumerate(ms) if l.startswith("| Boltz-2 was trained on PDB structures |"))
ms.insert(i + 1, f"| (2026-11-27) Test scores of ESM2+MLP and of random scores (Slot 1, claims C133 and C134) | `experiments/results/{RES.name}` (script `tools/e1_score_typeIV58.py`), filled by `checks/fill_slot1.py` | "
                 "computed on the server, copy equal byte for byte; average precision and AUROC equal scikit-learn; no human check |")
while ms[-1] == "":
    ms.pop()
ms += ["", "36. CHANGED 2026-11-27 at the author's request: Slot 1 holds the test scores of ESM2+MLP (claims C133 and C134, evidence E029), written to four decimals as in the result file. "
       f"The random level (mean of {draws} draws of uniform random scores, seed 2026) was chosen by the AI and is defined only in that sentence, not in the Methods. "
       "ESM2+MCNN was scored in the same file but Slot 2 stays empty (the models with Boltz-2 features are not trained). The Results TODO still says that no result exists; it was not edited. "
       "One seed, no interval, no test; the test scores have now been seen, so a later change of the training settings is post hoc.", ""]

raw = (MS / "claims.csv").read_bytes()
assert raw.endswith(b"\r\n")
buf = io.StringIO()
w = csv.writer(buf, lineterminator="\r\n")
for c, text in claims.items():
    w.writerow([c, "Abstract", "numeric", hashlib.sha256(" ".join(text.split()).encode()).hexdigest(), "E029", "unverified", "not_estimated", "descriptive"])

man_text = (MS / "source_manifest.json").read_text(encoding="utf-8")
man = json.loads(man_text)
indent = len(man_text.split("\n")[1]) - len(man_text.split("\n")[1].lstrip(" "))
assert json.dumps(man, indent=indent, ensure_ascii=False) == man_text.rstrip("\n"), "manifest layout would change; edit by hand"
assert all(s["evidence_id"] != "E029" for s in man["sources"])
entry = json.loads(json.dumps(next(s for s in man["sources"] if s["evidence_id"] == "E028")))
entry.update(evidence_id="E029", locator=f"boltz_direction/experiments/results/{RES.name} (sha256 {hashlib.sha256(RES.read_bytes()).hexdigest()}); tools/e1_score_typeIV58.py",
             title="Project test scores of the models ESM2+MLP and ESM2+MCNN and of random scores on the 58 proteins")
man["sources"].append(entry)

(MS / "manuscript.md").write_bytes("\n".join(ms).encode("utf-8"))
(MS / "claims.csv").write_bytes(raw + buf.getvalue().encode("utf-8"))
(MS / "source_manifest.json").write_bytes((json.dumps(man, indent=indent, ensure_ascii=False) + "\n").encode("utf-8"))
print("\n".join(f"{c}: {t}" for c, t in claims.items()))
