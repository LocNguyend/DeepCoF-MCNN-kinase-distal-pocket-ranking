"""S1: cham diem test cua cac du doan huan luyen bang nhan duy nhat (s1_train_single_label.py), viet 2026-12-04.
Doc experiments/pred_single/<arm>.tsv va s1_data/ canh thu muc tools/; chi tinh tren residue duoc giu (duong + am, 12_rules L2), residue unknown bi loai.
Dung lai nguyen avg_precision, auroc, load_pred cua tools/report_metrics.py (cung ham da dung cho cac bang da cong bo).
Cot: macro AUPR theo cum, macro AUPR theo protein, micro AUPR, micro AUPR khong tinh fold 0, AUROC; trung binh ± do lech chuan mau (statistics.stdev) qua 3 seed.
Muc ngau nhien: trung binh {DRAWS} lan boc diem deu, seed 2026, cung cach voi tools/e1_score_typeIV58.py.
Khong bootstrap, khong khoang tin cay. shortcut: nang cap khi con so nay vao bai.

  python -I -X utf8 s1_score_single_label.py [--out FILE]      (chay tu thu muc tools/ cua goc du an tren server; can experiments/pred_single/)
  python -I -X utf8 s1_score_single_label.py --selftest"""
import argparse, importlib.util, os, random, statistics, sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
DRAWS, SEED = 200, 2026
COLS = ["macro AUPR by cluster", "macro AUPR by protein", "micro AUPR", "micro AUPR without fold 0", "AUROC"]


def mod(name, *paths):
    for p in paths:
        if os.path.exists(p):
            spec = importlib.util.spec_from_file_location(name, p); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
            return m
    raise SystemExit(f"khong thay {paths[0]}")


def labels(S):
    length, pos, keep, split = S.load()
    cl = {r["uniprot"]: r["cluster_id"] for r in split}
    fold = {r["uniprot"]: r["outer_fold"] for r in split}
    return length, pos, keep, cl, fold


def flat(units, pos, keep, pred):
    y, s = [], []
    for u in units:
        for p in sorted(keep[u]):
            y.append(1 if p in pos[u] else 0); s.append(pred[u][p - 1])
    return y, s


def cells(rm, lab, pred):
    length, pos, keep, cluster, fold = lab
    units = sorted(keep)
    per = {u: rm.avg_precision(*flat([u], pos, keep, pred)) for u in units}
    by = defaultdict(list)
    for u in units: by[cluster[u]].append(per[u])
    y, s = flat(units, pos, keep, pred)
    y0, s0 = flat([u for u in units if fold[u] != "0"], pos, keep, pred)
    return [sum(sum(v) / len(v) for v in by.values()) / len(by), sum(per.values()) / len(per), rm.avg_precision(y, s), rm.avg_precision(y0, s0), rm.auroc(y, s)]


def random_level(rm, lab, draws=DRAWS):
    length = lab[0]; rnd = random.Random(SEED); acc = None
    for _ in range(draws):
        v = cells(rm, lab, {u: [rnd.random() for _ in range(length[u])] for u in sorted(length)})
        acc = v if acc is None else [a + b for a, b in zip(acc, v)]
    return [x / draws for x in acc]


def fmt(runs):
    if len(runs) == 1: return [f"{x:.4f}" for x in runs[0]]
    return [f"{statistics.mean(r[i] for r in runs):.4f} ± {statistics.stdev(r[i] for r in runs):.4f}" for i in range(len(runs[0]))]


def selftest():
    rm = mod("rm", os.path.join(HERE, "report_metrics.py")); S = mod("s1", os.path.join(HERE, "s1_train_single_label.py"))
    lab = labels(S); length, pos, keep, cluster, fold = lab
    assert len(length) == 44 and sum(len(v) for v in pos.values()) == 984 and sum(len(v) for v in keep.values()) == 18683
    perfect = {u: [1.0 if (i + 1) in pos[u] else 0.0 for i in range(length[u])] for u in length}
    v = cells(rm, lab, perfect)
    assert all(abs(x - 1.0) < 1e-9 for x in v), v
    rate = 984 / 18683
    r5 = random_level(rm, lab, draws=5)
    assert abs(r5[2] - rate) < 0.01 and abs(r5[4] - 0.5) < 0.03, r5
    junk = {u: [x if (i + 1) in keep[u] else 7.0 - 1000 * i for i, x in enumerate(perfect[u])] for u in length}  # unknown: diem bat ky
    assert cells(rm, lab, junk) == v, "diem o residue unknown khong duoc anh huong"
    inv = {u: [1 - x for x in perfect[u]] for u in length}
    assert cells(rm, lab, inv)[4] < 1e-9, "diem dao nguoc phai co AUROC 0"
    assert fmt([[1.0] * 5, [3.0] * 5])[0] == "2.0000 ± 1.4142" and fmt([[0.5] * 5])[0] == "0.5000"
    print("selftest ok: diem hoan hao = 1, ngau nhien gan ty le duong, unknown khong anh huong, diem dao nguoc AUROC 0")


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--out"); ap.add_argument("--selftest", action="store_true"); a = ap.parse_args()
    if a.selftest: return selftest()
    rm = mod("rm", os.path.join(HERE, "report_metrics.py")); S = mod("s1", os.path.join(HERE, "s1_train_single_label.py"))
    lab = labels(S); length = lab[0]
    pd = os.path.join(S.EXP, "pred_single")
    names = {("mlp", ""): "ESM2+MLP", ("mcnn", ""): "ESM2+MCNN", ("mcnn", "S"): "ESM2+Pairformer+MCNN", ("mcnn", "G"): "ESM2+Geometry+MCNN",
             ("mcnn", "Q"): "ESM2+Probe+MCNN", ("mcnn", "SGQ"): "DeepCoF-MCNN"}
    rows = []
    for (net, g) in S.MODELS:
        runs = [cells(rm, lab, rm.load_pred(os.path.join(pd, S.arm_name(net, g, sd) + ".tsv"), length)) for sd in S.SEEDS]
        rows.append((names[(net, g)] + " (3 seeds)", fmt(runs)))
    rows.append(("DeepCoF-MCNN, labels permuted (seed 2026)", fmt([cells(rm, lab, rm.load_pred(os.path.join(pd, S.arm_name("mcnn", "SGQ", 2026, True) + ".tsv"), length))])))
    rows.append((f"random scores (mean of {DRAWS} draws)", fmt([random_level(rm, lab)])))
    nP, nK = sum(len(v) for v in lab[1].values()), sum(len(v) for v in lab[2].values())
    L = [f"Single-label test scores: {len(length)} proteins, {nK} scored residues, {nP} positives ({nP / nK:.2%}); unknown residues left out", "",
         "| model | " + " | ".join(COLS) + " |", "|---" * (len(COLS) + 1) + "|"] + [f"| {n} | " + " | ".join(c) + " |" for n, c in rows]
    txt = "\n".join(L) + "\n"
    if a.out: open(a.out, "w", encoding="utf-8").write(txt)
    print(txt)


if __name__ == "__main__":
    main()
