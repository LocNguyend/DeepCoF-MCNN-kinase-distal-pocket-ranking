"""Scores the AURKA case study with the rule declared in c6_score_case.py (17_mutation_pocket_test.md section 5h), on the server, from the predictions of the main model DeepCoF-MCNN.
Predictions: experiments/pred/caseSGQ-s<seed>.tsv (the out-of-fold scores of the 58 proteins, AURKA in the test part of fold 2) and caseSGQ-s<seed>_extra.tsv (the AURKA mutants and the re-run of the
wild type, scored by the same fold-2 model, never trained on), made by e0_train_typeIV_h.py --extra-dir case_aurka. Seeds 2026, 2027, 2028.
Residue sets are the declared ones, copied from the output of c6_score_case.py (threshold 0.5 on the 202 structures; they need the structure files, which are not on the server).
Controls first: (1) the out-of-fold scores of the case run equal the scores of the runs of 2026-11-27 and 2026-11-28 (the extra sequences change nothing in training);
(2) the wild type run again through the whole chain (embedding, Boltz-2 apo, fragments) against the stored scores of AURKA: this is the noise of the chain itself.
Then, for every seed s: A and B for the wild type of seed s; C with M = mutants of seed s against the wild type of seed s, S = the wild types of the other seeds against it (declared: seed 2026 is the
reference; the other two seeds are shown the same way). Nothing is chosen here.
Run: python -I -X utf8 tools/case_score.py [--selftest]      -> case_aurka/case_report.txt"""
import csv, hashlib, importlib.util, os, statistics, sys

ROOT = "C:/jupyter/Luck/ATPbinding-botlz/boltz_e0"
HERE = os.path.dirname(os.path.abspath(__file__))
PRED = ROOT + "/experiments/pred"
ACC, SEEDS, KS = "O14965", (2026, 2027, 2028), (10, 15, 20, 30, 50)
SKIP = ("O14965_D274N", "O14965_D274N_C290A_C393A")  # no G feature (Asp274 of the DFG motif is replaced): left out of the run on 2026-11-28 at the author's choice, option --extra-skip of the trainer
TARGET = {166, 169, 170, 175, 178, 179, 182, 183, 199, 200, 201, 202, 203, 206}
ATP = {137, 138, 139, 140, 141, 142, 143, 144, 145, 146, 147, 160, 162, 163, 164, 169, 174, 177, 178, 181, 182, 185, 194, 195, 196, 208, 210, 211, 212, 213, 214, 215, 216, 217, 219, 220, 221,
       223, 224, 256, 258, 260, 261, 263, 273, 274, 275, 276, 277, 278, 279, 280, 281, 282, 290, 291}
spec = importlib.util.spec_from_file_location("c6", os.path.join(HERE, "c6_score_case.py")); c6 = importlib.util.module_from_spec(spec); sys.path.insert(0, HERE); spec.loader.exec_module(c6)


def read_rows(path, ids=None):
    out = {}
    for r in csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"):
        if ids is None or r["uniprot"] in ids:
            out.setdefault(r["uniprot"], {})[int(r["position"])] = float(r["score"])
    return out


def mutated_positions(form): return [] if form == "WT" else [int(m[1:-1]) for m in form.split("+")]


def report(oof, extra, forms, ref_hash):
    """oof[seed] = scores of AURKA; extra[seed] = {id: scores}; forms[id] = mutation form; ref_hash[seed] = (equal bytes, case file name)."""
    L = []
    wt_id = f"{ACC}_WT"
    L += [f"AURKA case, main model DeepCoF-MCNN, seeds {SEEDS}; target = pocket 2 ({len(TARGET)} residues), ATP cleft = pocket 1 ({len(ATP)} residues), shared {sorted(TARGET & ATP)}", ""]
    L += ["CONTROL 1: out-of-fold scores of the case run against the earlier run of the same seed"] + [f"  seed {s}: {'identical file' if ref_hash[s] else 'DIFFERENT file'}" for s in SEEDS] + [""]
    L += ["CONTROL 2: the wild type run again through the whole chain against the stored scores of AURKA (noise of the chain; Jaccard 1.000 = same top-k)"]
    L += [f"  seed {s}: max |score difference| {max(abs(extra[s][wt_id][p] - oof[s][p]) for p in oof[s]):.6f}; Jaccard of the top-k, k = " +
          ", ".join(f"{k}: {c6.jaccard(c6.topk(extra[s][wt_id], k), c6.topk(oof[s], k)):.3f}" for k in KS) for s in SEEDS] + [""]
    n = len(oof[SEEDS[0]])
    L += ["A and B on the wild type (A: top-k of pocket 2; B: AUROC of pocket 2 against the ATP cleft, 0.5 = no preference)"]
    for s in SEEDS:
        rows, ap, base = c6.part_a(oof[s], TARGET, n)
        auc, nt, nn = c6.part_b(oof[s], TARGET, ATP)
        L += [f"  seed {s}: top-k hits of pocket 2 (k: hits/14): " + ", ".join(f"{k}: {h}" for k, h, *_ in rows) + f"; AP {ap:.3f} (random {base:.3f}); B AUROC {auc:.3f} ({nt} against {nn})"]
    L += [""]
    L += ["C: mutants against the wild type of the same seed (M) and the other seeds against it (S); passes when median(M) >= median(S)"]
    for s in SEEDS:
        muts = {i: v for i, v in extra[s].items() if i != wt_id}
        others = {str(o): oof[o] for o in SEEDS if o != s}
        L += [f"  reference seed {s}: {len(muts)} mutants, {len(others)} other seeds" + (" [declared]" if s == SEEDS[0] else "")]
        L += [f"    {'k':>3s} {'median J(mut,WT)':>17s} {'median J(seed,WT)':>18s} {'result':>7s}"]
        for k, nm, mm, ns, ms, ok in c6.part_c(oof[s], muts, others):
            L += [f"    {k:>3d} {mm:>17.3f} {ms:>18.3f} {('PASS' if ok else 'FAIL') if ok is not None else '-':>7s}"]
    L += [""]
    s0 = SEEDS[0]
    L += [f"Per mutant, seed {s0} (J = Jaccard with the wild-type top-k; hits = residues of pocket 2 among the top 20; B = AUROC pocket 2 against ATP cleft; marks: T = a mutated residue lies in pocket 2, A = in the ATP cleft set)"]
    L += [f"  {'mutant':<46s} {'J10':>5s} {'J20':>5s} {'J50':>5s} {'hits20':>6s} {'B':>6s}  marks"]
    wt = oof[s0]
    for i in sorted(extra[s0]):
        sc, f = extra[s0][i], forms[i]
        pos = mutated_positions(f)
        marks = ("T" if any(p in TARGET for p in pos) else "") + ("A" if any(p in ATP for p in pos) else "")
        auc = c6.part_b(sc, TARGET, ATP)[0]
        L += [f"  {f:<46s} " + " ".join(f"{c6.jaccard(c6.topk(sc, k), c6.topk(wt, k)):>5.2f}" for k in (10, 20, 50)) + f" {len(c6.topk(sc, 20) & TARGET):>6d} {auc:>6.3f}  {marks or '-'}"]
    return "\n".join(L) + "\n"


def selftest():
    c6.selftest()
    n = 403
    good = {p: (1.0 if p in TARGET else 0.0) for p in range(1, n + 1)}
    forms = {f"{ACC}_WT": "WT", f"{ACC}_X": "T287A"}
    oof = {s: dict(good) for s in SEEDS}
    extra = {s: {f"{ACC}_WT": dict(good), f"{ACC}_X": dict(good)} for s in SEEDS}
    t = report(oof, extra, forms, {s: True for s in SEEDS})
    assert "PASS" in t and "FAIL" not in t and "identical file" in t and "T287A" in t
    print("case_score selftest ok")


def main():
    forms = {r["id"]: r["form"] for r in csv.DictReader(open(ROOT + "/case_aurka/mutants.tsv", encoding="utf-8"), delimiter="\t") if r["id"] not in SKIP}
    assert len(forms) == 17, len(forms)  # the re-run of the wild type and 16 mutants
    oof, extra, ref = {}, {}, {}
    for s in SEEDS:
        f = f"{PRED}/caseSGQ-s{s}.tsv"
        earlier = f"{PRED}/ESM2-MCNN+SGQ-p0.3" + ("" if s == 2026 else f"-s{s}") + ".tsv"
        ref[s] = hashlib.sha256(open(f, "rb").read()).hexdigest() == hashlib.sha256(open(earlier, "rb").read()).hexdigest()
        oof[s] = read_rows(f, {ACC})[ACC]
        extra[s] = read_rows(f"{PRED}/caseSGQ-s{s}_extra.tsv")
        assert set(extra[s]) == set(forms), (s, sorted(set(forms) ^ set(extra[s]))[:3])
    t = "Left out, no G feature: " + ", ".join(SKIP) + f" (the run has {len(forms) - 1} mutants and the wild type run again)\n\n" + report(oof, extra, forms, ref)
    open(ROOT + "/case_aurka/case_report.txt", "w", encoding="utf-8").write(t)
    print(t)


if __name__ == "__main__":
    selftest() if sys.argv[1:] == ["--selftest"] else main()
