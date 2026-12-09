"""F1 G3 chan doan (HAU NGHIEM, 28_rules Phu luc I; khong thay the G3 da dat truoc): tach thong tin giua protein va trong protein cua diem tren 7 kinase test.
Voi moi lan chay (hoan vi nhan seed 2026-2030, DeepCoF-MCNN that, diem ngau nhien): micro AUROC; AUROC khi thay diem moi residue bang trung binh cua protein (chi thong tin giua protein);
AUROC khi tru trung binh protein (chi thong tin trong protein); trung binh AUROC theo protein. Hoan vi trong protein giu so duong moi protein, nen neu 'giua protein' cao thi do la ly do.
  python -I -X utf8 f1_g3_diag.py [--out FILE] | --selftest"""
import argparse, os, random, statistics, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import f1_score_fixed_split as SC


def parts(rm, units, pos, keep, pred):
    y, s = SC.flat(units, pos, keep, pred)
    mean = {u: statistics.mean(pred[u][p - 1] for p in keep[u]) for u in units}
    ybt, sbt, swi = [], [], []
    for u in units:
        for p in sorted(keep[u]): ybt.append(1 if p in pos[u] else 0); sbt.append(mean[u]); swi.append(pred[u][p - 1] - mean[u])
    per = [rm.auroc(*SC.flat([u], pos, keep, pred)) for u in units]
    return [rm.auroc(y, s), rm.auroc(ybt, sbt), rm.auroc(ybt, swi), statistics.mean(per)]


def selftest():
    rm = SC.mod("rm", "report_metrics.py")
    units = ["a", "b"]; pos = {"a": {1, 2}, "b": {5}}; keep = {u: set(range(1, 11)) for u in units}
    pred = {"a": [0.9] * 10, "b": [0.1] * 10}   # chi co thong tin giua protein
    v = parts(rm, units, pos, keep, pred); assert v[1] > 0.5 and abs(v[2] - 0.5) < 1e-9 and abs(v[3] - 0.5) < 1e-9, v
    pred = {"a": [0.9 if i in (0, 1) else 0.1 for i in range(10)], "b": [0.9 if i == 4 else 0.1 for i in range(10)]}   # chi co thong tin trong protein
    v = parts(rm, units, pos, keep, pred); assert abs(v[1] - 0.5) < 0.2 and v[2] > 0.99 and v[3] > 0.99, v
    print("selftest ok")


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--out"); ap.add_argument("--selftest", action="store_true"); a = ap.parse_args()
    if a.selftest: return selftest()
    rm = SC.mod("rm", "report_metrics.py"); F = SC.mod("f1t", "f1_train_fixed_split.py"); S = F.S
    length, pos, keep, _ = S.load(split=None); role = F.roles(); units = sorted(u for u in role if role[u] == "test")
    L_ = {u: length[u] for u in units}; pd = os.path.join(S.EXP, "pred_fixed_ext"); J = S.job
    rd = lambda j: rm.load_pred(os.path.join(pd, F.arm(j) + ".tsv"), L_)
    rate = {u: sum(1 for p in keep[u] if p in pos[u]) / len(keep[u]) for u in units}
    out = ["# G3 chan doan (hau nghiem): 7 kinase test, AUROC", "", "Ty le duong theo protein: " + ", ".join(f"{u} {rate[u]:.3f}" for u in units), "",
           "| lan chay | micro AUROC | chi giua protein | chi trong protein | trung binh theo protein |", "|---|---|---|---|---|"]
    row = lambda n, v: out.append(f"| {n} | " + " | ".join(f"{x:.3f}" for x in v) + " |")
    perm = [parts(rm, units, pos, keep, rd(J("mcnn", "SGQ", sd, True))) for sd in range(2026, 2031)]
    for i, v in enumerate(perm): row(f"hoan vi, seed {2026 + i}", v)
    row("hoan vi, trung binh 5 seed", [statistics.mean(v[i] for v in perm) for i in range(4)])
    real = [parts(rm, units, pos, keep, rd(J("mcnn", "SGQ", sd))) for sd in range(2026, 2031)]
    row("DeepCoF-MCNN that, trung binh 5 seed", [statistics.mean(v[i] for v in real) for i in range(4)])
    rnd = random.Random(SC.SEED); rr = [parts(rm, units, pos, keep, {u: [rnd.random() for _ in range(length[u])] for u in units}) for _ in range(200)]
    row("ngau nhien, trung binh 200 lan", [statistics.mean(v[i] for v in rr) for i in range(4)])
    out.append("| ngau nhien, khoang 2,5%-97,5% | " + " | ".join(f"{sorted(v[i] for v in rr)[5]:.3f}-{sorted(v[i] for v in rr)[194]:.3f}" for i in range(4)) + " |")
    txt = "\n".join(out) + "\n"
    if a.out: open(a.out, "w", encoding="utf-8", newline="\n").write(txt)
    print(txt)


if __name__ == "__main__":
    main()
