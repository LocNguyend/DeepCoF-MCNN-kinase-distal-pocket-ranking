"""M5 of manuscript/review_q2/review_report.md: the second null of the AURKA case.
Table 10 of the manuscript compares the residues of the second pocket among the k highest scores with k x 14 / 403, the null that all 403 residues of
AURKA are exchangeable. The model was trained to rank the 61 positive residues of the AURKA label high, and the 14 residues of the second pocket are a
subset of those 61, so a model that had learned nothing but the label would already put second-pocket residues high. This script adds, for every seed and
every k, how many of the k highest scores are positive residues of the label, and three reference numbers:
  unconditional   k x 14 / 403   (the one already in Table 10)
  conditional     k x 14 / 61    (the k highest scores are all positive residues, which is the strongest form of "the model only learned the label")
  observed-conditional  m x 14 / 61,  m = positive residues among the k highest  (the same null given how many of the k are in fact positive)
No model is run and no number is chosen here: the stored out-of-fold scores of the case run are read, the same files as tools/case_score.py.

Run: python -I -X utf8 tools/m5_null_aurka.py [--selftest]      -> case_aurka/m5_null_report.txt
"""
import csv, importlib.util, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("cs", os.path.join(HERE, "case_score.py"))
cs = importlib.util.module_from_spec(spec); sys.path.insert(0, HERE); spec.loader.exec_module(cs)
c6, ACC, SEEDS, KS, TARGET = cs.c6, cs.ACC, cs.SEEDS, cs.KS, cs.TARGET
LABELS = os.path.join(cs.ROOT, "dataset_v2", "c1_protein_labels_typeIV58.tsv")


def label_positions(path=LABELS, acc=ACC):
    """The positive residues of one protein in the label of the study (column pos of the label table), and its length."""
    for r in csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"):
        if r["uniprot"] == acc:
            return {int(i) for i in r["pos"].split(",") if i}, int(r["length"])
    raise SystemExit(f"{acc} is not in {path}")


def rows(scores, pos, target, n):
    """Per k: hits of the target pocket, positive residues among the k highest, and the three reference numbers."""
    out = []
    for k in KS:
        t = c6.topk(scores, k)
        hit, m = len(t & target), len(t & pos)
        out.append((k, hit, m, k * len(target) / n, k * len(target) / len(pos), m * len(target) / len(pos)))
    return out


def report(oof, pos, n):
    L = [f"AURKA ({ACC}) case, main model DeepCoF-MCNN, seeds {SEEDS}: the residues of the second pocket among the k highest scores against three reference numbers",
         f"The label of the study has {len(pos)} positive residues of the {n} residues of AURKA; the second pocket has {len(target_of(pos))} residues, all of them positive.",
         "hits = residues of the second pocket among the k highest scores; labelled = positive residues of the label among the k highest scores",
         f"uncond = k x {len(TARGET)} / {n} (Table 10); cond = k x {len(TARGET)} / {len(pos)}; cond(obs) = labelled x {len(TARGET)} / {len(pos)}", ""]
    for s in SEEDS:
        L += [f"  seed {s}", f"    {'k':>3s} {'hits':>5s} {'labelled':>9s} {'uncond':>7s} {'cond':>6s} {'cond(obs)':>10s}"]
        for k, hit, m, u, c, co in rows(oof[s], pos, TARGET, n):
            L.append(f"    {k:>3d} {hit:>5d} {m:>9d} {u:>7.2f} {c:>6.2f} {co:>10.2f}")
        L.append("")
    return "\n".join(L) + "\n"


def target_of(pos):
    assert TARGET <= pos, f"the second pocket is not inside the label: {sorted(TARGET - pos)}"
    return TARGET


def selftest():
    n = 403
    pos = TARGET | set(range(1, 48))   # 61 positive residues of which the 14 of the target pocket, as in AURKA
    assert len(pos) == 61 and target_of(pos) == TARGET
    # a model that ranks the target pocket first: every one of the 14 is found as soon as k allows it, and the k highest are all labelled
    r = rows({p: (1.0 if p in TARGET else 0.0) for p in range(1, n + 1)}, pos, TARGET, n)
    assert [x[1] for x in r] == [10, 14, 14, 14, 14] and [x[2] for x in r] == [10, 15, 20, 30, 50]
    assert abs(r[0][3] - 10 * 14 / 403) < 1e-9 and abs(r[0][4] - 10 * 14 / 61) < 1e-9 and abs(r[0][5] - 10 * 14 / 61) < 1e-9
    # a model that ranks the positives that are NOT in the target pocket first: no hit, and labelled is as many as there are such positives
    other = sorted(pos - TARGET)
    r = rows({p: (1.0 if p in other else 0.0) for p in range(1, n + 1)}, pos, TARGET, n)
    assert [x[1] for x in r] == [0] * 5 and [x[2] for x in r] == [min(k, len(other)) for k in KS]
    assert abs(r[4][5] - len(other) * 14 / 61) < 1e-9
    # a model that ranks residues with no label first: cond(obs) is zero, the other two do not move
    r = rows({p: (1.0 if p not in pos else 0.0) for p in range(1, n + 1)}, pos, TARGET, n)
    assert [x[1] for x in r] == [0] * 5 and [x[2] for x in r] == [0] * 5 and r[0][5] == 0.0 and abs(r[0][4] - 10 * 14 / 61) < 1e-9
    print("m5_null_aurka selftest ok")


def main():
    pos, n = label_positions()
    target_of(pos)
    oof = {s: cs.read_rows(f"{cs.PRED}/caseSGQ-s{s}.tsv", {ACC})[ACC] for s in SEEDS}
    for s in SEEDS:
        assert len(oof[s]) == n, (s, len(oof[s]), n)
    t = report(oof, pos, n)
    open(os.path.join(cs.ROOT, "case_aurka", "m5_null_report.txt"), "w", encoding="utf-8").write(t)
    print(t)


if __name__ == "__main__":
    selftest() if sys.argv[1:] == ["--selftest"] else main()
