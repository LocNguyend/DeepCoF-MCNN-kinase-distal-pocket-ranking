"""Kiem lai muc 3.3, Table 10-11, Bang S16-S17, Hinh 1-2 va S1: tinh lai tu cac file diem theo seed (experiments/results) va curves json.
Chay: python -X utf8 claim_checks_s16_2026-12-02.py [--selftest]. Chi doc; khong ghi claims.csv; ghi manuscript/claim_checks_s16_2026-12-02.md."""
import hashlib, json, re, statistics as st, sys
from pathlib import Path

B = Path(__file__).resolve().parents[2]
RS = B / "experiments" / "results"
MS = B / "manuscript" / "manuscript_tagged.md"
M5 = ["macro AUPR by cluster", "macro AUPR by protein", "micro AUPR", "micro AUPR without fold 0", "AUROC"]
LAB = ["Macro AUPR over clusters", "Macro AUPR over proteins", "Micro AUPR", "Micro AUPR without fold 0", "AUROC"]
SHA = {  # sha256 ghi trong source_manifest.json (E029, E044, E045, E066)
    "e1_scores_typeIV58_2026-11-27_all_models.md": "2992b7d59ffd5730324f21cf159dff0067bfc70d1b4d6df6f93d8e89311d18a5",
    "e1_scores_typeIV58_2026-11-28_seed2027.md": "7d5a27e593b380e9ffa596e9e8a4fd8342f0e5031d408c39f212fe5dd62ebd66",
    "e1_scores_typeIV58_2026-11-28_seed2028.md": "fb28f957e4eecf2a30c169d38c4b996540563c8a9c2e13af2a7d8d9331ca9f19",
    "e1_scores_typeIV58_2026-11-30_m4_seed2026.md": "b0b5b3c5fb668a2aaaa47bb7d35b36e9dec110c45be567ac11f5373190e7f7f6",
    "e1_scores_typeIV58_2026-11-30_m4_seed2027.md": "fbe12d7c0935d0b10d59c8074b550ad04a98e56548ec132cfe6593b2ec7b62f5",
    "e1_scores_typeIV58_2026-11-30_m4_seed2028.md": "f3bf0d55f0d3eaec098ef9ec60c3b53848b1d215849e232a066701b3900a23d6",
    "ext_lbsplm_scores_2026-11-28.md": "f72ed61033e03e1bbbccc19ef1765d3cb18f028d695644c8802a883a2a3ad1c9",
    "ext_lbsplm_clean_subset_2026-11-29.md": "b8ce2a10d6367c189a73986f4fab82cd9f6d1043bef690b5aa28c06eea8dc12f",
    "curves_typeIV58_2026-11-29.json": "711281195e353f20f8e962d5fdec65063be06bf3b17e0733840904d2efa80196",
}


def table(path, first_header="| model"):
    """first markdown table whose header starts with first_header -> {row name: {column: float or str}}"""
    out, cols, on = {}, None, False
    for ln in Path(path).read_text(encoding="utf-8").splitlines():
        if ln.startswith(first_header) and cols is None:
            cols = [c.strip() for c in ln.strip("|").split("|")][1:]
            on = True
        elif on and ln.startswith("|---"):
            continue
        elif on and ln.startswith("|"):
            c = [x.strip() for x in ln.strip("|").split("|")]
            out[c[0]] = dict(zip(cols, [float(x) if re.fullmatch(r"-?\d+\.\d+", x) else x for x in c[1:]]))
        elif on:
            break
    return out


def ms(vals):
    return st.mean(vals), st.stdev(vals)


def f4(x):
    return f"{x:.4f}"


def cell(m, s):
    return f"{m:.4f} ± {s:.4f}"


def manu_table(text, caption_start):
    """rows of the manuscript table that follows the caption starting with caption_start -> {model: [cells]}"""
    i = text.index(caption_start)
    rows, started = {}, False
    for ln in text[i:].splitlines()[1:]:
        if ln.startswith("|"):
            started = True
            c = [x.strip() for x in ln.strip("|").split("|")]
            if not set(c[0]) <= set("-: ") and c[0] not in ("Model",):
                rows[c[0]] = c[1:]
        elif started:
            break
    return rows


def main():
    L, bad = [], [0]

    def chk(name, got, exp):
        ok = str(got) == str(exp)
        bad[0] += not ok
        L.append(f"| {name} | {got} | {exp} | {'ok' if ok else 'KHAC'} |")

    def info(name, text):
        L.append(f"| {name} | {text} | | thong tin |")

    for fn, sha in SHA.items():  # file nguon dung la file da ghi trong manifest
        chk(f"sha256 {fn}", hashlib.sha256((RS / fn).read_bytes()).hexdigest() == sha, True)
    text = MS.read_text(encoding="utf-8")

    seeds = [table(RS / "e1_scores_typeIV58_2026-11-27_all_models.md"), table(RS / "e1_scores_typeIV58_2026-11-28_seed2027.md"), table(RS / "e1_scores_typeIV58_2026-11-28_seed2028.md")]
    models = ["ESM2+MLP", "ESM2+MCNN", "ESM2+Pairformer+MCNN", "ESM2+Geometry+MCNN", "ESM2+Probe+MCNN", "DeepCoF-MCNN"]
    S = {m: {c: ms([s[m][c] for s in seeds]) for c in M5} for m in models}
    s16 = manu_table(text, "**Table S16.")
    for m in models:
        got = [cell(*S[m][c]) for c in M5]
        for c, g, lab in zip(LAB, got, s16[m][1:]):
            chk(f"S16 {m} {c}", g, lab)
    rnd = seeds[0]["random scores (mean of 200 draws)"]
    chk("C273 muc ngau nhien 5 do", [f4(rnd[c]) for c in M5], ["0.0434", "0.0604", "0.0372", "0.0246", "0.5006"])
    chk("C317 ESM2+MLP tren muc ngau nhien o ca 5 do", all(S["ESM2+MLP"][c][0] > rnd[c] for c in M5), True)

    # Table 10
    t10 = manu_table(text, "**Table 10.")
    ext = table(RS / "ext_lbsplm_scores_2026-11-28.md")
    lbs = ext["LBS-pLM (as it is)"]
    p2 = table(RS / "ext_lbsplm_scores_2026-11-28.md", "| model")  # bang dau chi co LBS; P2Rank o bang thu hai
    txt = (RS / "ext_lbsplm_scores_2026-11-28.md").read_text(encoding="utf-8")
    p2row = [ln for ln in txt.splitlines() if ln.startswith("| P2Rank (probability)")][0]
    pc = [float(x) for x in p2row.strip("|").split("|")[1:]]
    # cot cua bang P2Rank: macro cluster, macro protein, micro, AUROC, fold0..4, without fold 0
    P2 = dict(zip(["macro AUPR by cluster", "macro AUPR by protein", "micro AUPR", "AUROC", "f0", "f1", "f2", "f3", "f4", "micro AUPR without fold 0"], pc))
    for m in ("DeepCoF-MCNN", "ESM2+Probe+MCNN"):
        chk(f"Table 10 {m} = dong S16", t10[m][1:], s16[m][1:])
    for name, row in (("LBS-pLM (published)", lbs), ("P2Rank (published)", P2)):
        chk(f"Table 10 {name}", [f4(row[c]) for c in M5], t10[name][1:])
    for tag, d in (("DeepCoF-MCNN", S["DeepCoF-MCNN"]), ("ESM2+Probe+MCNN", S["ESM2+Probe+MCNN"])):
        chk(f"C262 {tag} tren LBS-pLM va P2Rank o ca 5 do", all(d[c][0] > max(lbs[c], P2[c]) for c in M5), True)
    chk("C262 hai model da cong bo tren muc ngau nhien o ca 5 do", all(lbs[c] > rnd[c] and P2[c] > rnd[c] for c in M5), True)
    chk("C259-C261 so trong bai", [f4(lbs["macro AUPR by cluster"]), f4(P2["macro AUPR by cluster"]), f4(lbs["micro AUPR"]), f4(P2["micro AUPR"]), f4(lbs["AUROC"]), f4(P2["AUROC"])],
        ["0.0785", "0.0759", "0.0728", "0.0506", "0.7270", "0.5920"])

    # Table 11 va 19 protein
    sub = table(RS / "ext_lbsplm_clean_subset_2026-11-29.md")
    raw = sub
    sub = {m: {c: (float(str(v).split()[0]) if isinstance(v, str) and "±" in v else v) for c, v in r.items()} for m, r in raw.items()}
    t11 = manu_table(text, "**Table 11.")
    c4 = ["macro AUPR by cluster", "macro AUPR by protein", "micro AUPR", "AUROC"]
    for m in models[4:] + ["LBS-pLM (published)", "P2Rank (published, probability)"]:
        pass
    for m, key in (("DeepCoF-MCNN", "DeepCoF-MCNN"), ("ESM2+Probe+MCNN", "ESM2+Probe+MCNN")):
        chk(f"Table 11 {m}", t11[m][1:], [str(raw[key][c]) for c in c4])
    chk("Table 11 LBS-pLM, P2Rank", [t11["LBS-pLM (published)"][1:], t11["P2Rank (published)"][1:]],
        [[str(sub["LBS-pLM (published)"][c]) for c in c4], [str(sub["P2Rank (published, probability)"][c]) for c in c4]])
    chk("C277 muc ngau nhien 19 protein", [str(sub["random scores"][c]) for c in c4], ["0.0603", "0.0703", "0.0482", "0.4991"])
    d = {c: round(sub["ESM2+Probe+MCNN"][c] - sub["DeepCoF-MCNN"][c], 4) for c in c4}
    chk("C428 ESM2+Probe+MCNN tren DeepCoF-MCNN o 19 protein", list(d.values()), [0.0130, 0.0140, 0.0069, 0.0326])
    mod = ["ESM2+MLP", "ESM2+MCNN", "ESM2+Pairformer+MCNN", "ESM2+Geometry+MCNN", "ESM2+Probe+MCNN", "DeepCoF-MCNN"]
    chk("C280 hai model tren hai model da cong bo o ca 4 do (19 protein)", all(sub[m][c] > max(sub["LBS-pLM (published)"][c], sub["P2Rank (published, probability)"][c]) for m in ("DeepCoF-MCNN", "ESM2+Probe+MCNN") for c in c4), True)
    chk("C280 hai model da cong bo tren muc ngau nhien o 4 do", all(sub[m][c] > sub["random scores"][c] for m in ("LBS-pLM (published)", "P2Rank (published, probability)") for c in c4), True)
    prots = [ln for ln in (RS / "ext_lbsplm_clean_subset_2026-11-29.md").read_text(encoding="utf-8").splitlines() if ln.startswith("Proteins:")][0]
    pr = re.findall(r"\(fold (\d), (\d+) residues, (\d+) positives\)", prots)
    f0 = [p for p in pr if p[0] == "0"]
    chk("C338/C410 19 protein, 16 cum, residue, positive", (len(pr), sum(int(p[1]) for p in pr), sum(int(p[2]) for p in pr)), (19, 10841, 516))
    chk("C410 protein o fold 0, positive o fold 0", (len(f0), sum(int(p[2]) for p in f0)), (4, 172))
    chk("Subset: 16 cum (dong tieu de trong file)", "16 clusters" in (RS / "ext_lbsplm_clean_subset_2026-11-29.md").read_text(encoding="utf-8"), True)

    # Bang S17 va cac chenh lech
    m4 = [table(RS / f"e1_scores_typeIV58_2026-11-30_m4_seed{y}.md") for y in (2026, 2027, 2028)]
    s17 = manu_table(text, "**Table S17.")
    rows17 = [("DeepCoF-MCNN", "DeepCoF-MCNN"), ("DeepCoF-MCNN, group S shuffled", "DeepCoF-MCNN-shufS"), ("DeepCoF-MCNN, group G shuffled", "DeepCoF-MCNN-shufG"),
              ("DeepCoF-MCNN, group Q shuffled", "DeepCoF-MCNN-shufQ"), ("DeepCoF-MCNN, three groups shuffled", "DeepCoF-MCNN-shufSGQ"),
              ("ESM2+MCNN", "ESM2+MCNN"), ("ESM2+MCNN, windows 4, 8, 16, 32 and 64", "ESM2+MCNN-w4_8_16_32_64")]
    S17 = {k: {c: ms([t[k][c] for t in m4]) for c in M5} for _, k in rows17}
    for lab, k in rows17:
        for c, l5, g in zip(LAB, s17[lab][1:], [cell(*S17[k][c]) for c in M5]):
            chk(f"S17 {lab} {c}", g, l5)
    chk("S17: DeepCoF-MCNN va ESM2+MCNN cung gia tri voi S16 (cung file du doan)", [cell(*S17["DeepCoF-MCNN"][c]) for c in M5] + [cell(*S17["ESM2+MCNN"][c]) for c in M5],
        [cell(*S["DeepCoF-MCNN"][c]) for c in M5] + [cell(*S["ESM2+MCNN"][c]) for c in M5])
    # chenh lech C325-C328, C427 (tu trung binh chua lam tron), kem so lam tron truoc khi tru
    def diff(a, b):
        return [round(S[a][c][0] - S[b][c][0], 4) for c in M5], [round(float(f4(S[a][c][0])) - float(f4(S[b][c][0])), 4) for c in M5]
    def larger(a, b):
        return [abs(S[a][c][0] - S[b][c][0]) > max(S[a][c][1], S[b][c][1]) for c in M5]
    for cid, a, exp, nlarge in (("C325", "DeepCoF-MCNN", [0.0303, 0.0285, 0.0243, 0.0152, 0.0469], 5), ("C326", "ESM2+Pairformer+MCNN", [0.0142, 0.0126, 0.0323, 0.0140, 0.0636], 5),
                                ("C327", "ESM2+Geometry+MCNN", [0.0051, 0.0029, 0.0106, 0.0046, 0.0437], 3), ("C328", "ESM2+Probe+MCNN", [0.0450, 0.0395, 0.0293, 0.0217, 0.0629], 5)):
        d1, d2 = diff(a, "ESM2+MCNN")
        chk(f"{cid} chenh lech so voi ESM2+MCNN (tu so da lam tron 4 chu so)", d2, exp)
        if d1 != d2:
            info(f"{cid} chenh lech tu trung binh chua lam tron", d1)
        chk(f"{cid} so do ma chenh lech lon hon SD lon hon cua hai model", sum(larger(a, "ESM2+MCNN")), nlarge)
    d1, d2 = diff("ESM2+Probe+MCNN", "DeepCoF-MCNN")
    chk("C427 ESM2+Probe+MCNN tren DeepCoF-MCNN o ca 5 do", d2, [0.0147, 0.0110, 0.0050, 0.0065, 0.0160])
    # C426
    w = S17["ESM2+MCNN-w4_8_16_32_64"]; dc = S["DeepCoF-MCNN"]; em = S["ESM2+MCNN"]
    chk("C426 DeepCoF-MCNN tren ESM2+MCNN o macro cum: 0.0303; model khong Boltz-2 dat 0.0098", (round(dc[M5[0]][0] - em[M5[0]][0], 4), round(w[M5[0]][0] - em[M5[0]][0], 4)), (0.0303, 0.0098))
    dm, da = dc["micro AUPR"][0] - w["micro AUPR"][0], dc["AUROC"][0] - w["AUROC"][0]
    chk("C426 chenh lech micro AUPR (tu bang S16-S17 da lam tron: 0.0941 - 0.0845) va AUROC", (round(float(f4(dc["micro AUPR"][0])) - float(f4(w["micro AUPR"][0])), 4), f4(da)), (0.0096, "0.0009"))
    info("C426 chenh lech micro AUPR tu trung binh chua lam tron, SD cua model khong Boltz-2", f"{dm:.5f} va {w['micro AUPR'][1]:.5f}")
    chk("C426 'nho hon SD cua chinh model khong Boltz-2' dung cho micro AUPR (bang da lam tron: 0.0096 < 0.0095)", 0.0096 < 0.0095, True)
    chk("C426 chenh lech nho hon SD cua model khong Boltz-2: AUROC", f"{da:.5f} < {w['AUROC'][1]:.5f} -> {da < w['AUROC'][1]}", f"{da:.5f} < {w['AUROC'][1]:.5f} -> True")
    chk("C425 model 249,729 tham so tren model 124,289 o ca 5 do", all(w[c][0] > em[c][0] for c in M5), True)
    chk("C423 lam xao tron Q va ba nhom ha macro cum; S va G khong", (S17["DeepCoF-MCNN-shufQ"][M5[0]][0] < dc[M5[0]][0], S17["DeepCoF-MCNN-shufSGQ"][M5[0]][0] < dc[M5[0]][0], round(S17["DeepCoF-MCNN-shufS"][M5[0]][0] - dc[M5[0]][0], 4), round(S17["DeepCoF-MCNN-shufG"][M5[0]][0] - dc[M5[0]][0], 4)), (True, True, -0.0001, 0.0016))
    chk("C424 shuffle S va G tang micro AUPR; S tang AUROC", (S17["DeepCoF-MCNN-shufS"]["micro AUPR"][0] > dc["micro AUPR"][0], S17["DeepCoF-MCNN-shufG"]["micro AUPR"][0] > dc["micro AUPR"][0], S17["DeepCoF-MCNN-shufS"]["AUROC"][0] > dc["AUROC"][0]), (True, True, True))

    # Duong cong
    J = json.loads((RS / "curves_typeIV58_2026-11-29.json").read_text(encoding="utf-8"))
    fpr, rec = J["fpr"], J["recall"]
    mo = J["models"]
    chk("C324 precision tai recall 0.005: Probe, DeepCoF, MLP", [mo[m]["pr"][rec.index(0.005)] for m in ("ESM2+Probe+MCNN", "DeepCoF-MCNN", "ESM2+MLP")], [0.2760, 0.0937, 0.0674])
    chk("C324 TPR tai FPR 0.2: Pairformer, DeepCoF, MLP", [mo[m]["roc"][fpr.index(0.2)] for m in ("ESM2+Pairformer+MCNN", "DeepCoF-MCNN", "ESM2+MLP")], [0.6533, 0.5704, 0.4293])
    chk("C409 precision tai recall 0.10: Probe, DeepCoF, MLP", [mo[m]["pr"][rec.index(0.1)] for m in ("ESM2+Probe+MCNN", "DeepCoF-MCNN", "ESM2+MLP")], [0.1237, 0.1098, 0.0804])
    chk("C409 0.005 va 0.10 cua 1295 positive", (round(0.005 * 1295, 1), round(0.1 * 1295, 1)), (6.5, 129.5))
    def count_above(key, curve, grid_inner):
        d = J[key]
        n = 0
        for i in grid_inner:
            n += d["DeepCoF-MCNN"][curve][i] > max(d["LBS-pLM"][curve][i], d["P2Rank"][curve][i])
        return n
    chk("C337 ROC DeepCoF-MCNN tren hai model o 12/18 diem FPR trong (58 protein)", count_above("pub58", "roc", range(1, 19)), 12)
    chk("C337 PR tren o 15/18 muc recall (58 protein)", count_above("pub58", "pr", range(18)), 15)
    chk("C339 ROC tren o 12/18 (19 protein)", count_above("pub19", "roc", range(1, 19)), 12)
    chk("C339 PR tren o 16/18 (19 protein)", count_above("pub19", "pr", range(18)), 16)
    chk("luoi duong cong: FPR 20 diem (18 diem trong), recall 18 diem", (len(fpr), len(fpr) - 2, len(rec)), (20, 18, 18))
    chk("C323 duong cong cua cac model: AUROC trung binh cua 3 seed = S16", [f4(st.mean(mo[m]["auroc_runs"])) for m in models], [f4(S[m]["AUROC"][0]) for m in models])
    rep = ["# Kiem lai muc 3.3, Table 10-11, Table S16-S17, Hinh 1-2 va S1 – 2026-12-02", "",
           "Tinh lai tu cac file diem theo seed trong `experiments/results` (sha256 doi chieu voi `source_manifest.json`), `ext_lbsplm_*.md` va `curves_typeIV58_2026-11-29.json`. Phep tinh: mean ± SD (n-1) tren ba seed 2026, 2027, 2028. Cac so cua 19 protein va cua hai model da cong bo chi duoc doi chieu voi file nguon vi khong con du doan tho tai may nay.", "",
           "| Muc | Tinh lai | Trong bai | Ket qua |", "|---|---|---|---|"] + L + ["", f"Tong: {len(L)} dong, {bad[0]} khac."]
    return rep, bad[0]


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        m, s = ms([1.0, 3.0])
        assert (m, round(s, 4)) == (2.0, 1.4142) and cell(m, s) == "2.0000 ± 1.4142"
        t = RS / "e1_scores_typeIV58_2026-11-27_all_models.md"
        assert table(t)["DeepCoF-MCNN"]["AUROC"] == 0.7650
        print("selftest ok")
        sys.exit(0)
    rep, nbad = main()
    out = B / "manuscript" / "claim_checks_s16_2026-12-02.md"
    out.write_text("\n".join(rep) + "\n", encoding="utf-8")
    print("\n".join(rep[6:]))
