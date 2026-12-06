"""AURKA case, part A only (top-k hits of pocket 2 and average precision), for the six models of the project (three seeds each) and the two external models run as they are
(LBS-pLM, the fine-tuned ESM-2 of Riedlova et al.; P2Rank on the Boltz-2 apo structures). Reads the prediction files of the 58 proteins, takes the 403 rows of AURKA (O14965),
and scores them with the functions of the rule declared in c6_score_case.py (ties ordered by the smaller position). Nothing is trained or chosen here; part B is not computed.
Run on the server: python -I -X utf8 tools/case_compare_models.py [--selftest]      -> case_aurka/model_compare.txt"""
import csv, os, sys, importlib.util

ROOT = "C:/jupyter/Luck/ATPbinding-botlz/boltz_e0"
PRED = ROOT + "/experiments/pred"
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
spec = importlib.util.spec_from_file_location("c6", os.path.join(HERE, "c6_score_case.py")); c6 = importlib.util.module_from_spec(spec); spec.loader.exec_module(c6)
ACC, N, KS = "O14965", 403, (10, 15, 20, 30, 50)
TARGET = {166, 169, 170, 175, 178, 179, 182, 183, 199, 200, 201, 202, 203, 206}
# (name in the manuscript, file stem of the seed 2026 file); the files of seeds 2027 and 2028 add "-s2027", "-s2028" before ".tsv"
OWN = [("ESM2+MLP", "ESM2-MLP-p0.3"), ("ESM2+MCNN", "ESM2-MCNN-p0.3"), ("ESM2+Pairformer+MCNN", "ESM2-MCNN+S-p0.3"),
       ("ESM2+Geometry+MCNN", "ESM2-MCNN+G-p0.3"), ("ESM2+Probe+MCNN", "ESM2-MCNN+Q-p0.3"), ("DeepCoF-MCNN", "ESM2-MCNN+SGQ-p0.3")]
EXT = [("LBS-pLM (as it is)", "ext_LBS-pLM"), ("P2Rank (as it is, probability)", "ext_P2Rank")]


def read_aurka(path):
    out = {}
    for r in csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"):
        if r["uniprot"] == ACC:
            out[int(r["position"])] = float(r["score"])
    assert sorted(out) == list(range(1, N + 1)), (path, len(out))
    return out


def score(scores):
    rows, ap, base = c6.part_a(scores, TARGET, N)
    return {k: h for k, h, *_ in rows}, ap, base


def report(files):
    """files = list of (name, seed label, path)."""
    L = [f"AURKA case, part A only: top-k hits of pocket 2 ({len(TARGET)} residues of {N}) and average precision; ties ordered by the smaller position; part B is not computed.", ""]
    chance = {k: len(TARGET) * k / N for k in KS}
    L += [f"{'model':<32s} {'seed':<5s} " + " ".join(f"{'k=' + str(k):>6s}" for k in KS) + f" {'AP':>7s}"]
    for name, seed, path in files:
        hits, ap, base = score(read_aurka(path))
        L += [f"{name:<32s} {seed:<5s} " + " ".join(f"{hits[k]:>6d}" for k in KS) + f" {ap:>7.3f}"]
    L += [f"{'chance (expected)':<32s} {'':<5s} " + " ".join(f"{chance[k]:>6.2f}" for k in KS) + f" {base:>7.3f}"]
    return "\n".join(L) + "\n"


def selftest():
    import tempfile
    d = tempfile.mkdtemp(); p = os.path.join(d, "good.tsv")
    with open(p, "w", encoding="utf-8", newline="") as o:
        w = csv.writer(o, delimiter="\t"); w.writerow(["uniprot", "position", "score"])
        w.writerow(["OTHER", 1, 0.5]); [w.writerow([ACC, i, 1.0 if i in TARGET else 0.0]) for i in range(1, N + 1)]
    t = report([("perfect", "-", p)])
    assert "1.000" in t and t.count(" 10 ") >= 1, t  # AP 1.000 and 10 hits at k = 10
    print("case_compare_models selftest ok")


def main():
    files = []
    for name, stem in OWN:
        for seed in (2026, 2027, 2028):
            files.append((name, str(seed), f"{PRED}/{stem}" + ("" if seed == 2026 else f"-s{seed}") + ".tsv"))
    files += [(name, "-", f"{PRED}/{stem}.tsv") for name, stem in EXT]
    t = report(files)
    open(ROOT + "/case_aurka/model_compare.txt", "w", encoding="utf-8").write(t)
    print(t)


if __name__ == "__main__":
    selftest() if sys.argv[1:] == ["--selftest"] else main()
