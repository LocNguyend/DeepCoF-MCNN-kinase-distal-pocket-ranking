"""Tap test doc lap sau protein dai, cham bang cac mo hinh NHAN DON (12_rules_single_label_2026-12-04.md), viet 2026-12-04, theo 13_rules_long6_single_label_2026-12-04.md.
Doi voi long6_mini_root.py chi doi nguon diem: cac file experiments/pred_single/S1-<arm>-long6_extra.tsv cua s1_train_single_label_h6.py (--extra-all-folds, trung binh nam fold),
va thu muc ra long6_eval_s1/ (ban sao long6_eval/ - cau truc apo, contact fragment, c0_inputs, P2Rank khong phu thuoc huan luyen nen dung lai nguyen). Khong ghi long6_eval/.
CHAY TREN SERVER (CPU):  python -I -X utf8 tools/s1_long6_scores.py [--selftest | build | check]
build : sao long6_eval/ -> long6_eval_s1/ (neu chua co), ghi long6_eval_s1/experiments/pred/<arm cu>.tsv (uniprot = accession, position = so UniProt) cho 6 arm (hai model x ba seed)
check : (a) file out-of-fold chay lai <arm>-long6.tsv so voi <arm>.tsv da cong bo (cung seed thi phai trung); (b) O14965_WT o fold 2 so voi diem out-of-fold cua AURKA trong <arm>.tsv"""
import csv, os, shutil, sys

ROOT = "C:/jupyter/Luck/ATPbinding-botlz/boltz_e0"
R6, R6S = ROOT + "/long6_eval", ROOT + "/long6_eval_s1"
PRED = ROOT + "/experiments/pred_single"
TAG = "-long6"
WINDOWS = {"P00533": (584, 1143), "Q9UM73": (964, 1523), "P08069": (808, 1367), "O14976": (1, 560), "Q9NSY1": (1, 560), "Q9Y5S2": (1, 560)}
ID = {a: f"{a}_w{b[0]}_{b[1]}" for a, b in WINDOWS.items()}
SEEDS = ("", "-s2027", "-s2028")
OLD = [f"ESM2-MCNN+{g}-p0.3{s}" for g in ("Q", "SGQ") for s in SEEDS]      # ten arm trong c1.MODELS cua long6_eval
NEW = ["S1-" + a for a in OLD]                                              # ten arm cua s1_train_single_label.py
AURKA_FOLD = 2


def read_extra(path):
    """<arm>_extra.tsv -> {id: {position: score}}"""
    out = {}
    for r in csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"):
        out.setdefault(r["uniprot"], {})[int(r["position"])] = float(r["score"])
    return out


def to_uniprot(extra):
    """{id cua cua so: {vi tri trong cua so: diem}} -> dong (accession, vi tri UniProt, diem), vi tri = vi tri trong cua so + dau cua so - 1 (C4)."""
    rows = []
    for a, (s, e) in WINDOWS.items():
        sc = extra[ID[a]]
        assert sorted(sc) == list(range(1, e - s + 2)), (a, len(sc))
        rows += [(a, p + s - 1, f"{v:.8f}") for p, v in sorted(sc.items())]
    return rows


def build():
    if not os.path.exists(R6S):
        shutil.copytree(R6, R6S, ignore=shutil.ignore_patterns("out"))
    os.makedirs(f"{R6S}/experiments/pred", exist_ok=True)
    for old, new in zip(OLD, NEW):
        rows = to_uniprot(read_extra(f"{PRED}/{new}{TAG}_extra.tsv"))
        with open(f"{R6S}/experiments/pred/{old}.tsv", "w", encoding="utf-8", newline="") as o:
            w = csv.writer(o, delimiter="\t", lineterminator="\n"); w.writerow(["uniprot", "position", "score"]); w.writerows(rows)
    print("build ok:", R6S)


def read_pred(path, uni=None):
    out = {}
    for r in csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"):
        if uni is None or r["uniprot"] == uni:
            out[(r["uniprot"], int(r["position"]))] = float(r["score"])
    return out


def jaccard_topk(a, b, ks=(10, 20, 50)):
    out = {}
    for k in ks:
        x = set(sorted(a, key=lambda p: (-a[p], p))[:k]); y = set(sorted(b, key=lambda p: (-b[p], p))[:k])
        out[k] = len(x & y) / len(x | y)
    return out


def check():
    for arm in NEW:
        a, b = read_pred(f"{PRED}/{arm}.tsv"), read_pred(f"{PRED}/{arm}{TAG}.tsv")
        assert a.keys() == b.keys() and a, arm
        print(f"(a) {arm}: {len(a)} residue out-of-fold, max |diff| chay lai / da luu = {max(abs(a[k] - b[k]) for k in a):.6f}")
    for arm in NEW:
        stored = {p: v for (u, p), v in read_pred(f"{PRED}/{arm}.tsv", "O14965").items()}
        rerun = {}
        for r in csv.DictReader(open(f"{PRED}/{arm}{TAG}_extra_folds.tsv", encoding="utf-8"), delimiter="\t"):
            if r["uniprot"] == "O14965_WT" and int(r["fold"]) == AURKA_FOLD:
                rerun[int(r["position"])] = float(r["score"])
        assert sorted(stored) == sorted(rerun) and stored, arm
        d = max(abs(stored[p] - rerun[p]) for p in stored)
        print(f"(b) {arm}: AURKA WT fold {AURKA_FOLD} max |diff| {d:.6f}; Jaccard top-k " + ", ".join(f"{k}: {v:.3f}" for k, v in jaccard_topk(stored, rerun).items()))


def selftest():
    ex = {ID[a]: {i: float(i) for i in range(1, e - s + 2)} for a, (s, e) in WINDOWS.items()}
    rows = to_uniprot(ex)
    assert len(rows) == 6 * 560 and rows[0] == ("P00533", 584, "1.00000000") and rows[559] == ("P00533", 1143, "560.00000000") and rows[-1] == ("Q9Y5S2", 560, "560.00000000")
    ex[ID["O14976"]].pop(3)
    try:
        to_uniprot(ex); raise SystemExit("phai dung khi thieu mot vi tri")
    except AssertionError:
        pass
    assert OLD[3] == "ESM2-MCNN+SGQ-p0.3" and NEW[5] == "S1-ESM2-MCNN+SGQ-p0.3-s2028" and len(set(OLD)) == 6
    assert jaccard_topk({1: 3, 2: 2, 3: 1}, {1: 3, 2: 2, 3: 1}, (2,)) == {2: 1.0}
    print("selftest ok")


if __name__ == "__main__":
    {"--selftest": selftest, "build": build, "check": check}.get(sys.argv[1] if len(sys.argv) > 1 else "", lambda: sys.exit(__doc__))()
