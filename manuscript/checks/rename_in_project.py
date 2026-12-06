"""Rename the models in the result files, scripts and notes of the project, at the author's request of 2026-11-28, to the names of the manuscript:
ESM2-MCNN+SGQ -> DeepCoF-MCNN; ESM2 / ESM2-MLP / "ESM2 (MLP)" -> ESM2+MLP; ESM2-MCNN -> ESM2+MCNN; ESM2-MCNN+S/G/Q -> ESM2+Pairformer/Geometry/Probe+MCNN.
Names that build file names or paths (arm names such as ESM2-MCNN+Q-p0.3, the code of e0_train_typeIV.py and e2_run_all.py), the older un-trained models ESM2+S, ESM2+G, ESM2+Q, ESM2+SGQ, search logs and the slides are not touched.
The original result files are copied first to experiments/results/original_names_2026-11-28/ with their sha256. The sha256 of E029 in source_manifest.json is refreshed. Runs once.
  python -I -X utf8 manuscript/checks/rename_in_project.py   (from the project folder)
"""
import hashlib, json, pathlib, re, shutil

ROOT = pathlib.Path(__file__).resolve().parent.parent.parent
D = {"ESM2-MCNN+SGQ": "DeepCoF-MCNN", "ESM2-MCNN+S": "ESM2+Pairformer+MCNN", "ESM2-MCNN+G": "ESM2+Geometry+MCNN", "ESM2-MCNN+Q": "ESM2+Probe+MCNN",
     "ESM2-MCNN": "ESM2+MCNN", "ESM2-MLP": "ESM2+MLP", "ESM2 (MLP)": "ESM2+MLP", "ESM2 MLP": "ESM2+MLP", "ESM2": "ESM2+MLP"}
PAT = re.compile(r"(?<![\w.+-])(" + "|".join(re.escape(k) for k in D) + r")(?![\w+-])")
PRE = [("ESM2+SGQ+MCNN", "DeepCoF-MCNN"), ("ESM2 + SGQ + MCNN", "DeepCoF-MCNN")]


def sub(t):
    for a, b in PRE:
        t = t.replace(a, b)
    return PAT.sub(lambda m: D[m.group(1)], t)


res = sorted((ROOT / "experiments" / "results").glob("*.md"))
whole = res + [ROOT / "tools" / n for n in ("e2_summary.py", "case_score.py")] + [ROOT / "manuscript" / "checks" / n for n in (
    "fill_slot1.py", "fill_slot2.py", "model_design_counts.py", "model_design_counts_2026-11-26.txt", "model_design_counts_B_2026-11-26.txt", "fill_aurka_case.py", "fill_aurka_methods.py")] + [
    ROOT / n for n in ("README.md", "07_model_design.md", "11_experimental_design.md", "14_dataset_design.md", "15_application_story.md", "16_model_design_mcnn.md", "17_mutation_pocket_test.md",
                       "18_ke_hoach_chay_tat_ca_model.md", "19_ke_hoach_3_seed_va_mcnn.md")]
lines_only = {ROOT / "tools" / "e2_run_all.py": range(1, 7), ROOT / "tools" / "e0_train_typeIV.py": (51, 295, 303)}
backup = ROOT / "experiments" / "results" / "original_names_2026-11-28"
assert not backup.exists(), "already applied"
backup.mkdir()
log = []
for p in res:
    shutil.copy2(p, backup / p.name)
(backup / "SHA256.txt").write_text("Original result files, before the models were renamed (2026-11-28); sha256 of each\n" + "\n".join(f"{hashlib.sha256((backup / p.name).read_bytes()).hexdigest()}  {p.name}" for p in res) + "\n", encoding="utf-8")
for p in whole:
    a = p.read_bytes().decode("utf-8"); b = sub(a)
    if a != b:
        p.write_bytes(b.encode("utf-8")); log.append((p.relative_to(ROOT).as_posix(), sum(x != y for x, y in zip(a.split("\n"), b.split("\n")))))
for p, ln in lines_only.items():
    ls = p.read_bytes().decode("utf-8").split("\n"); n = 0
    for i in ln:
        new = sub(ls[i - 1])
        if new != ls[i - 1]:
            ls[i - 1] = new; n += 1
    p.write_bytes("\n".join(ls).encode("utf-8")); log.append((p.relative_to(ROOT).as_posix() + f" (lines {list(ln)})", n))
p = ROOT / "tools" / "e1_score_typeIV58.py"                      # the labels of the run example only; the paths keep their names
ls = p.read_bytes().decode("utf-8").split("\n")
ls[4] = ls[4].replace("ESM2-MCNN=", "ESM2+MCNN=").replace("ESM2=", "ESM2+MLP="); p.write_bytes("\n".join(ls).encode("utf-8")); log.append(("tools/e1_score_typeIV58.py (line 5)", 1))
# E029
mp = ROOT / "manuscript" / "source_manifest.json"; txt = mp.read_text(encoding="utf-8"); man = json.loads(txt)
indent = len(txt.split("\n")[1]) - len(txt.split("\n")[1].lstrip(" "))
e = next(s for s in man["sources"] if s["evidence_id"] == "E029")
for name in re.findall(r"([\w.-]+\.md) \(sha256 [0-9a-f]{64}\)", e["locator"]):
    e["locator"] = re.sub(re.escape(name) + r" \(sha256 [0-9a-f]{64}\)", f"{name} (sha256 {hashlib.sha256((ROOT / 'experiments' / 'results' / name).read_bytes()).hexdigest()})", e["locator"])
mp.write_bytes((json.dumps(man, indent=indent, ensure_ascii=False) + "\n").encode("utf-8"))
(backup / "rename_log.txt").write_text("Files changed by manuscript/checks/rename_in_project.py (lines changed)\n" + "\n".join(f"{n}  {c}" for n, c in log) + "\n", encoding="utf-8")
print("\n".join(f"{c:4d}  {n}" for n, c in log))
