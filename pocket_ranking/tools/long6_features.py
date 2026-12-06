"""Dung dac trung cho sau chuoi da cat cua tap test doc lap (pocket_ranking/11_rules_independent_test_long_2026-12-02.md, muc 3 va 8 buoc 2), tren server.
Dung lai TOAN BO quy trinh cua ca AURKA (tools/case_features.py: ESM-2 650M, Boltz-2 apo nhom S, nhom G, nhom Q), chi doi thu muc va danh sach muc; khong sua case_features.py.
Muc: sau chuoi cat (UniProt[start-1:end], 560 residue) co id <acc>_w<start>_<end>, va chuoi AURKA hoang da O14965 chay lai de lam CONTROL M4 (id O14965_WT, giong case_aurka).
Chuoi day du lay tu pocket_ranking_in/long6_full_sequences.tsv (cua dataset_v2/c1_protein_labels_typeIV.tsv local, cot uniprot, length, sequence); khong doc nhan nao.
Che do: prepare | embed | boltz | check | --selftest   (embed dung python cua esm_env, HF_HUB_OFFLINE=1; boltz dung python cua boltz_venv; xem case_features.py)
Ra: C:/jupyter/Luck/ATPbinding-botlz/boltz_e0/long6_case/ ; file cua 58 protein khong bao gio bi ghi."""
import csv, importlib.util, os, sys

ROOT = "C:/jupyter/Luck/ATPbinding-botlz/boltz_e0"
CASE = ROOT + "/long6_case"
WINDOWS = {"P00533": (584, 1143), "Q9UM73": (964, 1523), "P08069": (808, 1367), "O14976": (1, 560), "Q9NSY1": (1, 560), "Q9Y5S2": (1, 560)}
LENGTH = {"P00533": 1210, "Q9UM73": 1620, "P08069": 1367, "O14976": 1311, "Q9NSY1": 1161, "Q9Y5S2": 1711}   # theo bang cua rules, de kiem


def item_id(acc): return f"{acc}_w{WINDOWS[acc][0]}_{WINDOWS[acc][1]}"


def crop(seq, acc):
    a, b = WINDOWS[acc]
    assert len(seq) == LENGTH[acc] and b - a + 1 == 560 and 1 <= a and b <= len(seq), (acc, len(seq))
    return seq[a - 1:b]


def load_cf():
    spec = importlib.util.spec_from_file_location("case_features", ROOT + "/tools/case_features.py")
    cf = importlib.util.module_from_spec(spec); spec.loader.exec_module(cf)
    cf.CASE = CASE
    cf.read_items = lambda case=CASE: [(r["id"], r["form"], r["sequence"]) for r in csv.DictReader(open(case + "/mutants.tsv", encoding="utf-8"), delimiter="\t")]
    return cf


def prepare():
    seqs = {r["uniprot"]: r["sequence"] for r in csv.DictReader(open(ROOT + "/pocket_ranking_in/long6_full_sequences.tsv", encoding="utf-8"), delimiter="\t")}
    wt = {r["uniprot"]: r["sequence"] for r in csv.DictReader(open(ROOT + "/dataset_v2/c1_protein_labels_typeIV58.tsv", encoding="utf-8"), delimiter="\t")}["O14965"]
    items = [(item_id(a), f"{a}:{WINDOWS[a][0]}-{WINDOWS[a][1]}", crop(seqs[a], a)) for a in WINDOWS] + [("O14965_WT", "WT", wt)]
    os.makedirs(CASE + "/dataset_v2", exist_ok=True)
    with open(CASE + "/mutants.tsv", "w", encoding="utf-8", newline="") as o:
        w = csv.writer(o, delimiter="\t"); w.writerow(["id", "form", "sequence"]); w.writerows(items)
    with open(CASE + "/dataset_v2/c1_protein_labels_typeIV58.tsv", "w", encoding="utf-8", newline="") as o:   # ten file giu nguyen: g_features doc dung ten nay
        w = csv.writer(o, delimiter="\t"); w.writerow(["uniprot", "length", "sequence"]); w.writerows((i, len(s), s) for i, _, s in items)
    print(len(items), "muc:", [(i, len(s)) for i, _, s in items])


def check():
    """CONTROL M4: O14965_WT chay lai qua toan chuoi, so voi dac trung da luu cua O14965 (giong case_features.check)."""
    import numpy as np
    for n, a, b in (("esm2", "esm2_650m", "esm2_650m"), ("g", "g", "g"), ("q", "q", "q")):
        x = np.load(f"{CASE}/experiments/features/{a}/O14965_WT.npy").astype(np.float32); y = np.load(f"{ROOT}/experiments/features/{b}/O14965.npy").astype(np.float32)
        print(f"{n}: shape {x.shape}, max abs difference {np.abs(x - y).max():.6g}, max abs value {np.abs(y).max():.4g}")
    a, b = np.load(f"{CASE}/experiments/features/s/O14965_WT.npz"), np.load(f"{ROOT}/experiments/features/s/O14965.npz")
    for k in ("s", "zeta"):
        print(f"{k}: shape {a[k].shape}, max abs difference {np.abs(a[k] - b[k]).max():.6g}, max abs value {np.abs(b[k]).max():.4g}")


def selftest():
    assert item_id("P00533") == "P00533_w584_1143" and item_id("O14976") == "O14976_w1_560"
    s = "".join(chr(65 + i % 26) for i in range(1210))
    c = crop(s, "P00533")
    assert len(c) == 560 and c[0] == s[583] and c[-1] == s[1142]
    try:
        crop(s[:-1], "P00533"); raise SystemExit("do dai sai phai bi tu choi")
    except AssertionError:
        pass
    assert all(b - a + 1 == 560 for a, b in WINDOWS.values())
    print("selftest ok")


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    if mode == "--selftest": selftest()
    elif mode == "prepare": prepare()
    elif mode == "check": check()
    elif mode in ("embed", "boltz"): getattr(load_cf(), mode)()
    else: sys.exit(__doc__)
