"""G4 (28_rules, Phu luc E2): diem test cua lan chay lai co extra (pred_fixed_ext/) phai trung diem lan dau (pred_fixed/), lech lon nhat <= 1e-4.
  python -I -X utf8 f1_g4_check.py <experiments dir> | --selftest"""
import csv, glob, os, sys

def read(p): return {(r["uniprot"], int(r["position"])): float(r["score"]) for r in csv.DictReader(open(p, encoding="utf-8"), delimiter="\t")}

def diff(a, b):
    assert a.keys() == b.keys() and a, "hai file phai cung tap residue"
    return max(abs(a[k] - b[k]) for k in a)

def main(exp):
    worst = 0.0
    for p in sorted(glob.glob(os.path.join(exp, "pred_fixed", "F1-*.tsv"))):
        q = os.path.join(exp, "pred_fixed_ext", os.path.basename(p)); assert os.path.exists(q), q
        d = diff(read(p), read(q)); worst = max(worst, d); print(f"{os.path.basename(p)}: max |diff| = {d:.2e}")
    print(f"G4: lech lon nhat {worst:.2e} -> {'DAT' if worst <= 1e-4 else 'KHONG DAT'}")
    return worst <= 1e-4

if __name__ == "__main__":
    if "--selftest" in sys.argv:
        assert diff({("a", 1): 0.5}, {("a", 1): 0.50005}) < 1e-4 and diff({("a", 1): 0.5}, {("a", 1): 0.6}) > 1e-4; print("selftest ok")
    else: sys.exit(0 if main(sys.argv[1]) else 1)
