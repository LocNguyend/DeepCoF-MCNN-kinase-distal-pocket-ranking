"""R8b report (revision plan, item 8, option 2): the model trained on T2 and T3 positives only (mcnn_h, Q_h, SGQ_h), next to the normal arms (mcnn, Q, SGQ), 7 test kinases, 5 seeds, mean (SD).
Residue: the measures of r8_report.py plus the micro AUPR for T2/T3 residues only (positives = residues of T2 or T3 pockets; the other positives, of T1 or of no stratum, are left out of the evaluation; negatives as usual).
Pocket: default configuration, Top-1/3/5/10 and Top-3 by stratum, as r8_report.py. Run on the server (CPU) from boltz_e0, the file in tools/ next to r8_report.py:
  python -I -X utf8 tools/r8b_report.py run [--root <boltz_e0>]      python -I -X utf8 tools/r8b_report.py selftest
Output: pocket_ranking_out/r8b/r8_residue.tsv, r8_pocket.tsv, r8_summary.md, r8b_t23_aupr.tsv"""
import argparse, csv, importlib.util, pathlib

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent


def load(name, p):
    spec = importlib.util.spec_from_file_location(name, str(p)); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


R8 = load("r8rep", HERE / "r8_report.py"); M = R8.M
PAIRS = [("mcnn", "mcnn_h", "ESM2+MCNN"), ("Q", "Q_h", "ESM2+Q+MCNN"), ("SGQ", "SGQ_h", "DeepCoF-MCNN")]
LAB = {a: l for a, b, l in PAIRS}; LAB.update({b: l + ", T2/T3 positives only" for a, b, l in PAIRS})
M.REF = [(a, LAB[a]) for a, b, l in PAIRS]; M.NEW = [(b, LAB[b]) for a, b, l in PAIRS]


def fname(arm, sd):
    if arm.endswith("_h"): return "pred_r8b", "pred_r8b_val", f"R8B-{arm}-s{sd}"
    return "pred_fixed_r1", "pred_fixed_r1_val", f"R1-{arm}" + (f"-s{sd}" if sd != 2026 else "")


def val_aupr(root, arm):
    import json
    out = []
    for sd in M.SEEDS:
        _, _, n = fname(arm, sd); f = root / "experiments" / ("logs_r8b" if arm.endswith("_h") else "logs_fixed_r1") / (n + ".json")
        if f.exists(): out.append(json.load(open(f, encoding="utf-8"))["best_validation_aupr"])
    return out


M.fname, M.val_aupr = fname, val_aupr
R8.fname = fname


def aupr_t23(root):
    """micro AUPR over the 7 test kinases against T2/T3 residues only; mean and SD over the 5 seeds, for every arm."""
    R1 = M.load("r1z", root / "tools" / "r1_zscore_ensemble.py"); rm = R1.load_rm(str(root))
    length, pos, keep = R1.read_labels(str(root / "s1_data" / "s1_labels_single_2026-12-04.tsv"))
    role = {r["uniprot"]: r["role"] for r in csv.DictReader(open(root / "s1_data" / "f1_split_70_15_15_2026-12-09.tsv", encoding="utf-8"), delimiter="\t")}
    units = sorted(u for u in role if role[u] == "test"); assert len(units) == 7
    st = {}
    for r in csv.DictReader(open(root / "s1_data" / "r8_positive_strata_2026-12-23.tsv", encoding="utf-8"), delimiter="\t"):
        for p in r["positions"].split(","):
            a, _, b = p.partition("-")
            for x in range(int(a), int(b or a) + 1): st[(r["uniprot"], x)] = r["stratum"]
    sel = {u: [p for p in sorted(keep[u]) if p not in pos[u] or st[(u, p)] in ("T2", "T3")] for u in units}
    y = [1 if p in pos[u] else 0 for u in units for p in sel[u]]; print("T2/T3 evaluation: residues", len(y), "positives", sum(y))
    rows = []
    for arm, lab in M.REF + M.NEW:
        v = []
        for sd in M.SEEDS:
            d, _, n = fname(arm, sd); f = root / "experiments" / d / (n + ".tsv")
            if not f.exists(): v = None; break
            full = rm.load_pred(str(f), {u: length[u] for u in units}); s = [full[u][p - 1] for u in units for p in sel[u]]
            v.append(rm.avg_precision(y, s))
        if v: rows.append((arm, lab, float(np.mean(v)), float(np.std(v, ddof=1))))
    return rows, sum(y), len(y)


def selftest():
    assert fname("SGQ_h", 2027) == ("pred_r8b", "pred_r8b_val", "R8B-SGQ_h-s2027") and fname("Q", 2026)[2] == "R1-Q"
    print("selftest ok")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("cmd", choices=("run", "selftest")); ap.add_argument("--root", default=str(HERE.parent)); a = ap.parse_args()
    if a.cmd == "selftest": selftest()
    else:
        root = pathlib.Path(a.root); out = root / "pocket_ranking_out" / "r8b"
        R8.write(M.residue(root), R8.pocket(root), out)
        rows, npos, n = aupr_t23(root)
        out.mkdir(parents=True, exist_ok=True)
        with open(out / "r8b_t23_aupr.tsv", "w", encoding="utf-8", newline="") as o:
            w = csv.writer(o, delimiter="\t", lineterminator="\n"); w.writerow(["arm", "label", "micro_aupr_T2T3_mean", "sd"])
            for r in rows: w.writerow([r[0], r[1], f"{r[2]:.4f}", f"{r[3]:.4f}"])
        print(f"micro AUPR against T2/T3 residues only ({npos} positives among {n} residues), mean (SD) over 5 seeds"); [print(f"  {r[1]}: {r[2]:.4f} ({r[3]:.4f})") for r in rows]
