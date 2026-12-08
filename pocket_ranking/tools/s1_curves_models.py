"""S1: ROC va precision-recall cua sau model (Bang 4) va bon doi chung xao tron nhom Boltz-2 (Bang 5), viet 2026-12-09, theo s1_curves_family.py.
Cung luoi FPR/recall, cung tap residue (44 protein, 18.683 residue, 984 duong; nhan single), trung binh duong cong cua ba seed; chi doc
experiments/pred_single/S1-*.tsv; khong huan luyen gi. Kiem: AUROC va AP trung binh moi model phai bang Bang 4 va Bang 5 cua bai trong 6e-5 (script dung neu lech).
CHAY TREN SERVER (CPU, vai giay), tu thu muc co curves_five_state_2026-12-02.py va a5_residue_metrics.py:
  python -I -X utf8 s1_curves_models.py --root <goc> --labels <a5_label_compact_2026-12-01.tsv> --out <s1_curves_models.json>
  python -I -X utf8 s1_curves_models.py --selftest"""
import importlib.util, json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
spec = importlib.util.spec_from_file_location("cf", os.path.join(HERE, "curves_five_state_2026-12-02.py")); cf = importlib.util.module_from_spec(spec); spec.loader.exec_module(cf)
import numpy as np

# (ten, stem cua file diem, (AUROC, micro AUPR) trung binh ba seed cua Bang 4 hoac Bang 5)
RUNS = [("ESM2+MLP", "S1-ESM2-MLP-p0.3", (0.6627, 0.0874)),
        ("ESM2+MCNN", "S1-ESM2-MCNN-p0.3", (0.6215, 0.0790)),
        ("ESM2+Pairformer+MCNN", "S1-ESM2-MCNN+S-p0.3", (0.7151, 0.1157)),
        ("ESM2+Geometry+MCNN", "S1-ESM2-MCNN+G-p0.3", (0.6542, 0.0819)),
        ("ESM2+Probe+MCNN", "S1-ESM2-MCNN+Q-p0.3", (0.5663, 0.0853)),
        ("DeepCoF-MCNN", "S1-ESM2-MCNN+SGQ-p0.3", (0.6776, 0.1310)),
        ("DeepCoF-MCNN, S shuffled", "S1-ESM2-MCNN+SGQ-p0.3-shufS", (0.6015, 0.1015)),
        ("DeepCoF-MCNN, G shuffled", "S1-ESM2-MCNN+SGQ-p0.3-shufG", (0.6111, 0.1148)),
        ("DeepCoF-MCNN, Q shuffled", "S1-ESM2-MCNN+SGQ-p0.3-shufQ", (0.6826, 0.1072)),
        ("DeepCoF-MCNN, SGQ shuffled", "S1-ESM2-MCNN+SGQ-p0.3-shufSGQ", (0.5711, 0.0692))]


def pred_files(root, stem):
    d = os.path.join(root, "experiments", "pred_single")
    return [os.path.join(d, stem + ("" if s == 2026 else f"-s{s}") + ".tsv") for s in cf.SEEDS]


def selftest():
    cf.selftest()
    assert len(RUNS) == 10 and len({r[0] for r in RUNS}) == 10 and len({r[1] for r in RUNS}) == 10
    assert pred_files("R", "S1-x-shufS")[1] == os.path.join("R", "experiments", "pred_single", "S1-x-shufS-s2027.tsv")
    print("selftest ok: 10 model khac nhau, ten file diem dung quy tac arm_name")


def main():
    import argparse
    ap = argparse.ArgumentParser(); ap.add_argument("--root", required=True); ap.add_argument("--labels", required=True); ap.add_argument("--out", required=True); a = ap.parse_args()
    import a5_residue_metrics as a5
    rm = a5.load_rm(a.root)
    length, pos, keep, cluster, fold = a5.read_labels(a.labels)
    units = sorted(keep)
    n_res, n_pos = sum(len(keep[u]) for u in units), sum(len(pos[u]) for u in units)
    assert (len(units), n_res, n_pos) == (44, 18683, 984), (len(units), n_res, n_pos)
    res = {"fpr": cf.FPR, "recall": cf.REC, "label": "single", "proteins": len(units), "residues": n_res, "positives": n_pos, "models": {}}
    for name, stem, (ea, ep) in RUNS:
        out = []
        for p in pred_files(a.root, stem):
            y, sc = a5.flat(rm, units, pos, keep, rm.load_pred(p, length))
            out.append(cf.curves(y, sc))
        au, ap_ = float(np.mean([o[2] for o in out])), float(np.mean([o[3] for o in out]))
        assert abs(au - ea) < 6e-5 and abs(ap_ - ep) < 6e-5, (name, au, ap_, ea, ep)
        res["models"][name] = {"roc": [round(float(v), 4) for v in np.mean([o[0] for o in out], axis=0)], "pr": [round(float(v), 4) for v in np.mean([o[1] for o in out], axis=0)],
                               "auroc_runs": [round(o[2], 4) for o in out], "ap_runs": [round(o[3], 4) for o in out]}
        print(name, "AUROC %.4f" % au, "AP %.4f" % ap_)
    open(a.out, "w", encoding="utf-8").write(json.dumps(res, separators=(",", ":")))
    print("written", a.out, os.path.getsize(a.out), "bytes")


if __name__ == "__main__":
    selftest() if "--selftest" in sys.argv else main()
