"""D4: huan luyen lai tren SPLIT SACH (S1-S4 cua pocket_ranking/07_rules_split_clean_2026-12-01.md).

CHAY TREN SERVER GPU (dac trung ESM-2 va Boltz-2 chi co o do):
  cd C:/jupyter/Luck/ATPbinding-botlz/boltz_e0
  python -I -X utf8 pocket_ranking_in/d4_retrain_clean.py [--selftest] [--root <duong dan>]

Doi dung MOT thu: bang split. Moi thu khac lay tu chinh lan chay da cong bo -
sieu tham so doc tu experiments/logs/<arm>.json (seed, net, groups, p_off), kien truc va cong thuc
huan luyen la cua tools/e0_train_typeIV.py, khong sua mot dong nao cua file do.
Cach lam: import e0_train_typeIV roi THAY ham load_tables() de no tra ve split sach; phan con lai
(nap dac trung, run(), write()) goi lai y nguyen.

Vao : pocket_ranking_in/d3_split_k5_clean_<date>.tsv (sinh o may local boi pocket_ranking/tools/d3_clean_split.py)
Ra  : experiments/pred/clean-<arm>.tsv va experiments/logs/clean-<arm>.json
      (tien to "clean-" nen khong bao gio ghi de file da cong bo)
"""
import csv, importlib.util, json, os, pathlib, sys

ARGV = sys.argv
ROOT = pathlib.Path(ARGV[ARGV.index("--root") + 1] if "--root" in ARGV else "C:/jupyter/Luck/ATPbinding-botlz/boltz_e0")
IN = ROOT / "pocket_ranking_in"
EXP = ROOT / "experiments"
DEVICE = ARGV[ARGV.index("--device") + 1] if "--device" in ARGV else "cuda"
# --published: huan luyen lai tren SPLIT CU, de co ban doi chung cung ma va cung thiet bi voi ban
# "clean-" (phu luc G2 cua 07_rules_split_clean). Tien to ghi theo thiet bi: gpuref- hoac cpuref-.
MODE = ("cpuref" if DEVICE == "cpu" else "gpuref") if "--published" in ARGV else "clean"

# Sau arm cua bang chinh giai doan C. KHONG huan luyen lai ESM2-MCNN-p0.3 (khong co nhom Boltz):
# log cua no thieu khoa groups va p_off, tuc no do mot ban truoc cua trainer sinh ra, nen huan luyen
# lai bang ban _h se khong con la so sanh ngang bang.
ARMS = ["ESM2-MCNN+SGQ-p0.3", "ESM2-MCNN+SGQ-p0.3-s2027", "ESM2-MCNN+SGQ-p0.3-s2028",
        "ESM2-MCNN+Q-p0.3", "ESM2-MCNN+Q-p0.3-s2027", "ESM2-MCNN+Q-p0.3-s2028"]


def load_e0():
    p = ROOT / "tools" / "e0_train_typeIV_h.py"   # ban _h la ban sinh ra cac file du doan da cong bo (byte-identical voi tools/e0_train_typeIV.py o may local)
    spec = importlib.util.spec_from_file_location("e0", p)
    m = importlib.util.module_from_spec(spec)
    sys.argv = ["e0"]                      # e0 khong chay gi luc import, nhung de cho chac
    spec.loader.exec_module(m)
    return m


def clean_split():
    f = max(IN.glob("d3_split_k5_clean_*.tsv"), key=lambda p: p.name)
    return list(csv.DictReader(open(f, encoding="utf-8"), delimiter="\t")), f


def patch(e0):
    """load_tables() tra ve nhan cu (S1: khong doi nhan) nhung SPLIT SACH.
    Che do --published thi khong thay gi, chi doi tien to ten arm."""
    if MODE != "clean":
        return pathlib.Path("c4_split_k5_human58.tsv (split da cong bo)")
    orig = e0.load_tables
    rows, f = clean_split()

    def patched():
        length, label, old = orig()
        assert {r["uniprot"] for r in rows} == {r["uniprot"] for r in old}, "split sach khac tap protein"
        assert all(f"role_f{k}" in rows[0] for k in range(5)) and "outer_fold" in rows[0]
        for r in rows:                      # moi protein dung mot fold test
            assert [k for k in range(5) if r[f"role_f{k}"] == "test"] == [int(r["outer_fold"])], r["uniprot"]
        return length, label, rows

    e0.load_tables = patched
    return f


def hyper(arm):
    """Sieu tham so cua chinh lan chay da cong bo."""
    j = json.loads((EXP / "logs" / f"{arm}.json").read_text(encoding="utf-8"))
    assert j["arm"] == arm and not j["label_perm"], j["arm"]
    return dict(seed=j["seed"], net=j["net"], groups=j["groups"], p_off=j["p_off"])


def selftest():
    rows, f = clean_split()
    assert len(rows) == 58, len(rows)
    folds = {r["outer_fold"] for r in rows}
    assert folds == {"0", "1", "2", "3", "4"}, folds
    for r in rows:
        assert [k for k in range(5) if r[f"role_f{k}"] == "test"] == [int(r["outer_fold"])], r["uniprot"]
    for arm in ARMS:
        h = hyper(arm)
        assert h["net"] == "mcnn" and h["p_off"] == 0.2, (arm, h)
    print(f"selftest ok: {f.name} co 58 protein, 5 fold, moi protein mot fold test; "
          f"doc duoc sieu tham so cua {len(ARMS)} arm tu experiments/logs/")


def main():
    import numpy as np
    e0 = load_e0()
    f_split = patch(e0)
    length, _, split = e0.load_tables()
    print(f"che do {MODE}, thiet bi {DEVICE}, split {f_split.name}; {len(split)} protein", flush=True)
    feats = {u: np.load(EXP / "features" / "esm2_650m" / f"{u}.npy") for u in length}
    gfeat = {u: {} for u in length}
    for u in length:
        q = EXP / "features" / "q" / f"{u}.npy"
        g = EXP / "features" / "g" / f"{u}.npy"
        s = EXP / "features" / "s" / f"{u}.npz"
        if q.exists():
            gfeat[u]["q"] = np.load(q)
        if g.exists():
            gfeat[u]["gamma"] = np.load(g)
        if s.exists():
            z = np.load(s); gfeat[u]["s"], gfeat[u]["zeta"] = z["s"], z["zeta"]
    done = []
    for arm in ARMS:
        h = hyper(arm)
        new = MODE + "-" + arm
        scores, log, _, _ = e0.run(feats, new, False, DEVICE, net=h["net"], groups=h["groups"],
                                   gfeat=gfeat, p_off=h["p_off"], seed=h["seed"], quiet=True)
        e0.write(scores, log, new)
        secs = sum(v["seconds"] for v in log["folds"].values())
        aupr = [round(v["best_validation_aupr"], 4) for v in log["folds"].values()]
        done.append(f"{new}: {secs:.1f} s, validation AUPR moi fold {aupr}")
        print(done[-1], flush=True)
    print("\n".join(["", "XONG " + str(len(done)) + " arm:"] + done))


if __name__ == "__main__":
    selftest() if "--selftest" in ARGV else main()
