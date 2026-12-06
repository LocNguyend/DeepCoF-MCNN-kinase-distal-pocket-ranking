"""S1: duong ROC va precision-recall cua cac cau hinh cua so / rong cua khoi MCNN (DeepCoF-MCNN, nhan don), viet 2026-12-05, theo s1_curves_single_label.py.
Cung luoi FPR/recall, cung tap residue (44 protein, 18.683 residue, 984 duong), trung binh duong cong cua ba seed; 10 cau hinh: bay bo cua so o rong 1280 (hinh S2)
va bon do rong o cua so 4,8,16 (hinh S3; cau hinh mac dinh co mat o ca hai). Chi doc experiments/pred_single/S1-ESM2-MCNN+SGQ-p0.3[-w..][-f..][-s..].tsv; khong huan luyen gi.
Kiem: AUROC va AP trung binh moi cau hinh phai bang bang S16A/S16B cua bai trong 6e-5 (script dung neu lech).
CHAY TREN SERVER (CPU, vai giay), tu thu muc co curves_five_state_2026-12-02.py va a5_residue_metrics.py:
  python -I -X utf8 s1_curves_family.py --root <goc> --labels <a5_label_compact_2026-12-01.tsv> --out <s1_curves_family.json>
  python -I -X utf8 s1_curves_family.py --selftest"""
import importlib.util, json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
spec = importlib.util.spec_from_file_location("cf", os.path.join(HERE, "curves_five_state_2026-12-02.py")); cf = importlib.util.module_from_spec(spec); spec.loader.exec_module(cf)
import numpy as np

WINDOWS0 = (4, 8, 16)
SETS = [(4, 8), (2, 4, 8), (4, 8, 16), (8, 16, 32), (16, 32, 64), (4, 8, 16, 32), (4, 8, 16, 32, 64)]
WIDTHS = [64, 128, 256, 0]          # 0 = khong chieu, rong 1280
# (cua so, rong) -> (AUROC, micro AUPR) cua bang S16A, S16B (trung binh ba seed, 4 chu so)
EXPECT = {((4, 8), 0): (0.6546, 0.1289), ((2, 4, 8), 0): (0.6577, 0.1259), ((4, 8, 16), 0): (0.6776, 0.1310), ((8, 16, 32), 0): (0.6264, 0.1157),
          ((16, 32, 64), 0): (0.6427, 0.1254), ((4, 8, 16, 32), 0): (0.6516, 0.1271), ((4, 8, 16, 32, 64), 0): (0.6926, 0.1284),
          ((4, 8, 16), 64): (0.6359, 0.0841), ((4, 8, 16), 128): (0.6237, 0.0854), ((4, 8, 16), 256): (0.5299, 0.0747)}


def stem(windows, filters):
    """Cung quy tac voi s1_train_single_label.arm_name (net mcnn, nhom SGQ)."""
    a = "S1-ESM2-MCNN+SGQ-p0.3"
    if tuple(windows) != WINDOWS0: a += "-w" + "_".join(map(str, windows))
    if filters and filters != 1280: a += f"-f{filters}"
    return a


def key(windows, filters): return ",".join(map(str, windows)) + " \u00b7 " + str(filters or 1280)


def configs():
    return [(w, 0) for w in SETS] + [(WINDOWS0, f) for f in WIDTHS if f]


def selftest():
    cf.selftest()
    assert stem((4, 8, 16), 0) == "S1-ESM2-MCNN+SGQ-p0.3" and stem((4, 8), 0) == "S1-ESM2-MCNN+SGQ-p0.3-w4_8" and stem((4, 8, 16), 64) == "S1-ESM2-MCNN+SGQ-p0.3-f64"
    assert stem((4, 8, 16, 32, 64), 1280) == "S1-ESM2-MCNN+SGQ-p0.3-w4_8_16_32_64"
    c = configs(); assert len(c) == 10 and len(set(key(*x) for x in c)) == 10 and set(c) == set(EXPECT), len(c)
    print("selftest ok: 10 cau hinh khac nhau (mac dinh dung chung cho hai hinh), ten arm dung quy tac")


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
    d = os.path.join(a.root, "experiments", "pred_single")
    for w, f in configs():
        out = []
        for s in cf.SEEDS:
            p = os.path.join(d, stem(w, f) + ("" if s == 2026 else f"-s{s}") + ".tsv")
            y, sc = a5.flat(rm, units, pos, keep, rm.load_pred(p, length))
            out.append(cf.curves(y, sc))
        au, ap_ = float(np.mean([o[2] for o in out])), float(np.mean([o[3] for o in out]))
        ea, ep = EXPECT[(tuple(w), f)]
        assert abs(au - ea) < 6e-5 and abs(ap_ - ep) < 6e-5, (key(w, f), au, ap_, ea, ep)
        res["models"][key(w, f)] = {"roc": [round(float(v), 4) for v in np.mean([o[0] for o in out], axis=0)], "pr": [round(float(v), 4) for v in np.mean([o[1] for o in out], axis=0)],
                                    "auroc_runs": [round(o[2], 4) for o in out], "ap_runs": [round(o[3], 4) for o in out]}
        print(key(w, f), "AUROC %.4f" % au, "AP %.4f" % ap_)
    open(a.out, "w", encoding="utf-8").write(json.dumps(res, separators=(",", ":")))
    print("written", a.out, os.path.getsize(a.out), "bytes")


if __name__ == "__main__":
    selftest() if "--selftest" in sys.argv else main()
