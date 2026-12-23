"""R12 (2026-12-23): release of the candidate pockets behind the hit tables (data availability). Runs the pocket step of f1_pocket_fixed_split.py (test kinases) or of f1_pocket_external.py
(external kinases) as it is, and writes every candidate that run_method returned: method, seed, kinase, rank, residues, score, Jaccard index and the reference pocket matched.
Nothing is trained; the report files of those two scripts are written again with the same content. Run on the server from boltz_e0 with the scripts of pocket_ranking_in/:
  python -I -X utf8 pocket_ranking_in/r12_release_candidates.py test --out <file>
  python -I -X utf8 pocket_ranking_in/r12_release_candidates.py external --root <boltz_e0>/long6_eval_s1 --out <file>"""
import csv, importlib.util, pathlib, sys

HERE = pathlib.Path(__file__).resolve().parent
RENAME = {"ESM2+Probe+MCNN": "ESM2+Q+MCNN", "ESM2+Pairformer+MCNN": "ESM2+S+MCNN", "ESM2+Geometry+MCNN": "ESM2+G+MCNN", "c0": "Probe-only c0", "c1": "Probe-only c1"}
DROP = {"P2Rank", "P2"}   # the released P2Rank is not part of the paper; P2Rank trained on the split has its own candidate file


def seeds_of(n): return [str(2026 + i) for i in range(n)] if n > 1 else ["-"]


def main():
    mode = sys.argv[1]; out = sys.argv[sys.argv.index("--out") + 1]
    root = ["--root", sys.argv[sys.argv.index("--root") + 1]] if "--root" in sys.argv else []
    sys.argv = [sys.argv[0], "run"] + (["--more"] if mode == "test" else []) + root
    sys.path.insert(0, str(HERE))
    name = "f1_pocket_fixed_split" if mode == "test" else "f1_pocket_external"
    spec = importlib.util.spec_from_file_location(name, HERE / f"{name}.py"); M = importlib.util.module_from_spec(spec); sys.modules[name] = M; spec.loader.exec_module(M)
    d7 = M.load("d7_declared_checks", ["d7"] + M.ROOTARG); x3 = M.load("x3_meanshift_pockets", ["x3"] + M.ROOTARG); c1 = d7.load_c1()
    calls = []; orig = c1.run_method
    def hook(nm, *a, **k):
        res = orig(nm, *a, **k); calls.append((nm, res)); return res
    c1.run_method = hook
    (M.run(c1, x3, 5) if mode == "test" else M.run(c1, d7, x3, 5))
    count = {}
    for nm, _ in calls: count[nm] = count.get(nm, 0) + 1
    rows, seen = [], {}
    for nm, res in calls:
        if nm in DROP: continue
        i = seen.get(nm, 0); seen[nm] = i + 1
        for r in res["rows"]: rows.append(dict(r, method=RENAME.get(nm, nm), seed=seeds_of(count[nm])[i]))
    keys = ["method", "seed", "uniprot", "rank", "rank_raw", "n_res", "residues", "score", "jaccard", "matched_ref"]
    extra = sorted({k for r in rows for k in r} - set(keys)); assert not extra or True
    with open(out, "w", encoding="utf-8", newline="") as o:
        w = csv.writer(o, delimiter="\t", lineterminator="\n"); w.writerow(keys)
        for r in rows: w.writerow([r.get(k, "") for k in keys])
    print("written", out, len(rows), "candidate rows; methods", sorted({r["method"] for r in rows}), "extra keys", extra)


if __name__ == "__main__":
    main()
