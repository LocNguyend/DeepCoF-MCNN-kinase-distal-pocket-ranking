"""Kiem lai §3.4 (Table 12, nhan day du va nhan drug-like tren 44 protein): chep so, cac phep chia va hieu, thu lai khang dinh C447 tren moi cap model,
va muc ngau nhien tinh lai bang numpy rieng. Chi doc; ghi manuscript/claim_checks_druglike_2026-12-02.md.
Chay: python -X utf8 claim_checks_druglike_2026-12-02.py [--selftest]"""
import csv, itertools, re, sys
from pathlib import Path

import numpy as np

B = Path(__file__).resolve().parents[2]
DS, RS = B / "dataset_v2", B / "experiments" / "results"
MS = B / "manuscript" / "manuscript_tagged.md"
COLS = ["clu", "prot", "micro", "nof0", "auroc"]
SHA = "4df60bc162ef78c8945ced96c56bb8a2e57c63f3b6718ff3fe59c287b74637c0"
MODELS = ["ESM2+MLP", "ESM2+MCNN", "ESM2+Pairformer+MCNN", "ESM2+Geometry+MCNN", "ESM2+Probe+MCNN", "DeepCoF-MCNN"]


def ap_auc(y, s):
    o = np.argsort(-s, kind="stable")
    yy = y[o]
    prec = np.cumsum(yy) / np.arange(1, len(y) + 1)
    ap = float((prec * yy).sum() / yy.sum())
    r = np.empty(len(s))
    r[np.argsort(s, kind="stable")] = np.arange(1, len(s) + 1)
    n1 = yy.sum()
    return ap, float((r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * (len(y) - n1)))


def cell(x):
    m, _, s = x.partition("±")
    return float(m), (float(s) if s else 0.0)


def file_tables(txt):
    out = {}
    for lab, head in (("full", "**Full label"), ("drug-like", "**Drug-like label")):
        i = txt.index(head)
        rows = {}
        for ln in txt[i:].splitlines()[1:]:
            if ln.startswith("|") and "---" not in ln and not ln.startswith("| Model"):
                c = [x.strip() for x in ln.strip("|").split("|")]
                rows[c[0]] = [cell(x) for x in c[1:]]
            elif rows and not ln.startswith("|"):
                break
        out[lab] = rows
    return out


def main():
    L, bad = [], [0]

    def chk(name, got, exp):
        ok = str(got) == str(exp)
        bad[0] += not ok
        L.append(f"| {name} | {got} | {exp} | {'ok' if ok else 'KHAC'} |")

    def info(name, t):
        L.append(f"| {name} | {t} | | thong tin |")

    import hashlib
    fp = RS / "m7_druglike_2026-11-30.md"
    chk("sha256 m7_druglike_2026-11-30.md", hashlib.sha256(fp.read_bytes()).hexdigest() == SHA, True)
    F = file_tables(fp.read_text(encoding="utf-8"))
    text = MS.read_text(encoding="utf-8")
    i = text.index("**Table 12.")
    t15 = {}
    for ln in text[i:].splitlines()[1:]:
        if ln.startswith("|") and "---" not in ln and not ln.startswith("| Model"):
            c = [x.strip() for x in ln.strip("|").split("|")]
            t15[(c[0], c[1])] = [cell(x) for x in c[2:]]
        elif t15 and not ln.startswith("|"):
            break
    for m in MODELS + ["random scores (mean of 200 draws)"]:
        for lab in ("full", "drug-like"):
            chk(f"Table 12 {m} {lab} = file m7", t15[(m, lab)], F[lab][m])
    # nhan
    pl = list(csv.DictReader(open(DS / "c1_protein_labels_typeIV58.tsv", encoding="utf-8"), delimiter="\t"))
    p44 = [r for r in pl if int(r["n_pos_drug"]) > 0]
    tot = sum(int(r["length"]) for r in p44)
    nf, nd = sum(int(r["n_pos"]) for r in p44), sum(int(r["n_pos_drug"]) for r in p44)
    chk("C442 44 protein; 25,673 residue; positive day du 1,207; drug-like 985", (len(p44), tot, nf, nd), (44, 25673, 1207, 985))
    chk("C444 ty le positive: 0.0470 va 0.0384", (f"{nf / tot:.4f}", f"{nd / tot:.4f}"), ("0.0470", "0.0384"))
    sp = {r["uniprot"]: r for r in csv.DictReader(open(DS / "c4_split_k5_human58.tsv", encoding="utf-8"), delimiter="\t")}
    chk("C442 44 protein nam trong 35 cum", len({sp[r["uniprot"]]["cluster_id"] for r in p44}), 35)
    # C445
    d = {lab: dict(zip(MODELS, [F[lab][m][0][0] for m in MODELS])) for lab in F}
    chk("C445 moi model thap hon o ca 4 do AUPR duoi nhan drug-like", all(F["drug-like"][m][j][0] < F["full"][m][j][0] for m in MODELS for j in range(4)), True)
    chk("C445 muc ngau nhien thap hon o 4 AUPR duoi nhan drug-like", all(F["drug-like"]["random scores (mean of 200 draws)"][j][0] < F["full"]["random scores (mean of 200 draws)"][j][0] for j in range(4)), True)
    rnd = "random scores (mean of 200 draws)"
    chk("C445 DeepCoF-MCNN macro cum / ngau nhien: 0.1304/0.0504 = 2.6; 0.1161/0.0410 = 2.8", (round(F["full"]["DeepCoF-MCNN"][0][0] / F["full"][rnd][0][0], 1), round(F["drug-like"]["DeepCoF-MCNN"][0][0] / F["drug-like"][rnd][0][0], 1)), (2.6, 2.8))
    # C446
    rk = {lab: sorted(MODELS, key=lambda m: -d[lab][m]) for lab in d}
    info("C446 thu tu macro AUPR cum duoi hai nhan", rk)
    sw = [(a, b) for a, b in zip(rk["full"], rk["drug-like"]) if a != b]
    chk("C446 hai thu tu chi khac nhau o ESM2+MLP va ESM2+MCNN", sorted({x for p in sw for x in p}), ["ESM2+MCNN", "ESM2+MLP"])
    chk("C446 MLP va MCNN cach nhau 0.0006 duoi moi nhan", (round(abs(d["full"]["ESM2+MLP"] - d["full"]["ESM2+MCNN"]), 4), round(abs(d["drug-like"]["ESM2+MLP"] - d["drug-like"]["ESM2+MCNN"]), 4)), (0.0006, 0.0006))
    chk("C446 DeepCoF-MCNN tren ESM2+MCNN: 0.0307 va 0.0306", (round(d["full"]["DeepCoF-MCNN"] - d["full"]["ESM2+MCNN"], 4), round(d["drug-like"]["DeepCoF-MCNN"] - d["drug-like"]["ESM2+MCNN"], 4)), (0.0307, 0.0306))
    # C447: thu lai tren moi cap, moi do
    names = ["macro cum", "macro protein", "micro", "micro khong fold 0", "AUROC"]
    flips, vanish, big_change, nsig = [], [], [], 0
    for a, b in itertools.combinations(MODELS, 2):
        for j in range(5):
            (fa, sa), (fb, sb) = F["full"][a][j], F["full"][b][j]
            if abs(fa - fb) <= max(sa, sb):
                continue
            nsig += 1
            (da, ta), (db, tb) = F["drug-like"][a][j], F["drug-like"][b][j]
            df, dd = fa - fb, da - db
            if df * dd < 0:
                flips.append((a, b, names[j], round(df, 4), round(dd, 4)))
            elif abs(dd) <= max(ta, tb):
                vanish.append((a, b, names[j], round(df, 4), round(dd, 4)))
            elif not (0.5 <= dd / df <= 2.0):
                big_change.append((a, b, names[j], round(df, 4), round(dd, 4)))
    info("C447 so cap (model, do) co chenh lech > SD lon hon cua hai model duoi nhan day du", nsig)
    chk("C447 so cap doi chieu khi chuyen sang nhan drug-like", len(flips), 0)
    L.append(f"| C447 cap con chenh lech nhung khong con lon hon SD duoi nhan drug-like (cung chieu) | {len(vanish)}: {vanish} | | thong tin |")
    L.append(f"| C447 cap con lon hon SD nhung kich thuoc doi ngoai khoang 0.5-2 lan | {len(big_change)}: {big_change} | | thong tin |")
    chk("C447 'moi chenh lech lon hon SD giu chieu va kich thuoc' dung cho moi cap (khong mat va khong doi qua 2 lan)", len(flips) + len(vanish) + len(big_change), 0)
    # muc ngau nhien
    rng = np.random.default_rng(2026)
    ys, pid, fold, clu = {"full": [], "drug-like": []}, [], [], []
    for r in p44:
        Lp = int(r["length"])
        pid += [r["uniprot"]] * Lp
        fold += [int(sp[r["uniprot"]]["outer_fold"])] * Lp
        clu += [sp[r["uniprot"]]["cluster_id"]] * Lp
        for lab, col in (("full", "pos"), ("drug-like", "pos_drug")):
            y = np.zeros(Lp)
            y[[int(x) - 1 for x in r[col].split(",") if x]] = 1
            ys[lab].append(y)
    pid, fold, clu = np.array(pid), np.array(fold), np.array(clu)
    Y = {k: np.concatenate(v) for k, v in ys.items()}
    chk("positive tinh lai tu cot pos / pos_drug", (int(Y["full"].sum()), int(Y["drug-like"].sum())), (1207, 985))
    acc = {k: np.zeros(5) for k in Y}
    N = 100
    uni = sorted(set(pid))
    cl_of = {u: c for u, c in zip(pid, clu)}
    for _ in range(N):
        s = rng.random(len(pid))
        for lab in Y:
            y = Y[lab]
            ap_p = {u: ap_auc(y[pid == u], s[pid == u])[0] for u in uni}
            byc = {}
            for u, a in ap_p.items():
                byc.setdefault(cl_of[u], []).append(a)
            mic, auc = ap_auc(y, s)
            mf = fold != 0
            acc[lab] += [np.mean([np.mean(v) for v in byc.values()]), np.mean(list(ap_p.values())), mic, ap_auc(y[mf], s[mf])[0], auc]
    for lab in acc:
        acc[lab] /= N
        exp = [F[lab][rnd][j][0] for j in range(5)]
        info(f"muc ngau nhien tinh lai, nhan {lab} (numpy, {N} lan)", [round(float(x), 4) for x in acc[lab]])
        chk(f"muc ngau nhien nhan {lab} nam trong 0.003 so voi Table 12", all(abs(a - e) < 0.003 for a, e in zip(acc[lab], exp)), True)
    out = ["# Kiem lai §3.4 (Table 12) – 2026-12-02", "",
           "Doi chieu Table 12 voi `experiments/results/m7_druglike_2026-11-30.md` (sha256 doi voi manifest); nhan tinh lai tu `c1_protein_labels_typeIV58.tsv`; khang dinh C447 duoc thu lai tren moi cap model va moi do; muc ngau nhien dung numpy rieng (100 lan, khong co scikit-learn). Khong tinh lai diem tu file du doan tho (khong co o may nay).", "",
           "| Muc | Tinh lai | Trong bai | Ket qua |", "|---|---|---|---|"] + L + ["", f"Tong: {len(L)} dong, {bad[0]} khac."]
    return out


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        assert cell("0.1003 ± 0.0033") == (0.1003, 0.0033) and cell("0.0504") == (0.0504, 0.0)
        ap, auc = ap_auc(np.array([1, 0, 1, 0.0]), np.array([0.9, 0.8, 0.7, 0.1]))
        assert abs(ap - (1 + 2 / 3) / 2) < 1e-12 and abs(auc - 0.75) < 1e-12
        print("selftest ok")
        sys.exit(0)
    out = main()
    (B / "manuscript" / "claim_checks_druglike_2026-12-02.md").write_text("\n".join(out) + "\n", encoding="utf-8")
    print("\n".join(out[6:]))
