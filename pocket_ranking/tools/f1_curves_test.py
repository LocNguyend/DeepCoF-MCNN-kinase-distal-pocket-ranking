"""F1: du lieu ROC va precision-recall tren 7 kinase test cua split co dinh 70/15/15 (28_rules Phu luc L8), gop micro cac residue duoc cham (2829 residue, 133 duong),
sau model cua Table 3 (5 seed, trung binh duong cong) cung LBS-pLM va P2Rank (diem cong bo, mot lan). Cung luoi FPR/recall voi curves_five_state_2026-12-02.py.
Kiem: AUROC va AP trung binh phai bang micro AUPR va AUROC cua Table 3 (f1_residue_test.md) trong 6e-5; lech thi dung. Khong train.
CHAY TREN SERVER, tu thu muc tools/:  python -X utf8 f1_curves_test.py [--selftest] --out-dir <thu muc>"""
import os, sys
import numpy as np
from sklearn.metrics import average_precision_score, precision_recall_curve, roc_auc_score, roc_curve
import f1_score_fixed_split as G

FPR = [0, 0.001, 0.002, 0.005, 0.01, 0.02, 0.03, 0.05, 0.075, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1]
REC = [0.005, 0.01, 0.02, 0.03, 0.05, 0.075, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
# (ten, (net, groups) hoac stem cong bo, (AUROC, micro AUPR) cua Table 3 / f1_residue_test.md)
MODELS = [("ESM2+MLP", ("mlp", ""), (0.7398, 0.1008)), ("ESM2+MCNN", ("mcnn", ""), (0.7534, 0.1219)), ("ESM2+Pairformer+MCNN", ("mcnn", "S"), (0.8088, 0.1913)),
          ("ESM2+Geometry+MCNN", ("mcnn", "G"), (0.7572, 0.1008)), ("ESM2+Probe+MCNN", ("mcnn", "Q"), (0.7723, 0.1958)), ("DeepCoF-MCNN", ("mcnn", "SGQ"), (0.8181, 0.2552)),
          ("LBS-pLM (published)", "ext_LBS-pLM", (0.6719, 0.0734)), ("P2Rank (published, probability)", "ext_P2Rank", (0.6006, 0.0627))]


def curves(y, s):
    y, s = np.asarray(y), np.asarray(s)
    fpr, tpr, _ = roc_curve(y, s); prec, rec, _ = precision_recall_curve(y, s)
    return np.interp(FPR, fpr, tpr), np.array([float(prec[max(np.where(rec >= r)[0])]) for r in REC]), float(roc_auc_score(y, s)), float(average_precision_score(y, s))


def selftest():
    r, p, a, ap = curves([0, 0, 1, 1], [0.1, 0.2, 0.8, 0.9]); assert a == 1.0 and ap == 1.0 and all(v == 1 for v in r) and all(v == 1 for v in p)
    r, p, a, ap = curves([0, 1, 0, 1], [0.1, 0.2, 0.3, 0.4]); assert abs(a - 0.75) < 1e-9 and r[0] == 0.5 and r[-1] == 1
    print("selftest ok: duong cong cua diem hoan hao, AUROC 0,75 cua diem lech")


def main():
    if "--selftest" in sys.argv: return selftest()
    out_dir = sys.argv[sys.argv.index("--out-dir") + 1]
    rm = G.mod("rm", "report_metrics.py"); F = G.mod("f1t", "f1_train_fixed_split.py"); S = F.S
    length, pos, keep, _ = S.load(split=None); role = F.roles()
    units = sorted(u for u in role if role[u] == "test"); assert len(units) == 7
    nres, npos = sum(len(keep[u]) for u in units), sum(1 for u in units for p in keep[u] if p in pos[u]); assert (nres, npos) == (2829, 133), (nres, npos)
    L_ = {u: length[u] for u in units}; seeds = [2026 + i for i in range(5)]
    rows = ["model\tcurve\tx\ty"]; summ = ["model\tn_runs\tauroc_mean\tap_mean\tauroc_runs\tap_runs\ttable3_auroc\ttable3_micro_aupr"]
    for name, src, (ea, ep) in MODELS:
        files = [os.path.join(S.EXP, "pred", src + ".tsv")] if isinstance(src, str) else [os.path.join(S.EXP, "pred_fixed_ext", F.arm(S.job(src[0], src[1], sd)) + ".tsv") for sd in seeds]
        out = [curves(*G.flat(units, pos, keep, rm.load_pred(p, L_))) for p in files]
        au, ap_ = float(np.mean([o[2] for o in out])), float(np.mean([o[3] for o in out]))
        assert abs(au - ea) < 6e-5 and abs(ap_ - ep) < 6e-5, (name, au, ap_, ea, ep)
        roc, pr = np.mean([o[0] for o in out], axis=0), np.mean([o[1] for o in out], axis=0)
        rows += [f"{name}\troc\t{x}\t{v:.4f}" for x, v in zip(FPR, roc)] + [f"{name}\tpr\t{x}\t{v:.4f}" for x, v in zip(REC, pr)]
        summ.append(f"{name}\t{len(files)}\t{au:.4f}\t{ap_:.4f}\t{','.join('%.4f' % o[2] for o in out)}\t{','.join('%.4f' % o[3] for o in out)}\t{ea}\t{ep}")
        print(name, "AUROC %.4f AP %.4f" % (au, ap_), flush=True)
    open(os.path.join(out_dir, "f1_curves_test_2026-12-13.tsv"), "w", encoding="utf-8", newline="\n").write("\n".join(rows) + "\n")
    open(os.path.join(out_dir, "f1_curves_test_summary_2026-12-13.tsv"), "w", encoding="utf-8", newline="\n").write("\n".join(summ) + "\n")
    print("written;", len(units), "kinase", nres, "residue", npos, "duong, tan suat duong %.4f" % (npos / nres))


if __name__ == "__main__":
    main()
