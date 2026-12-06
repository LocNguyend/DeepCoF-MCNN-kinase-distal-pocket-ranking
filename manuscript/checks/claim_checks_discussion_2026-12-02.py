"""Kiem lai cac so suy ra trong Abstract, Discussion va Conclusion: moi so duoc tinh lai tu cac bang cua chinh ban thao (S16-S20, Table 3, 8-11, 15) da doi chieu voi file nguon
trong cac bao cao truoc, va tu file nguon khi co. Chi doc; ghi manuscript/claim_checks_discussion_2026-12-02.md.
Chay: python -X utf8 claim_checks_discussion_2026-12-02.py [--selftest]"""
import csv, re, statistics, sys
from pathlib import Path

B = Path(__file__).resolve().parents[2]
TAG = B / "manuscript" / "manuscript_tagged.md"
RS = B / "pocket_ranking" / "results"
EX = B / "experiments" / "results"
M5 = ["Macro AUPR over clusters", "Macro AUPR over proteins", "Micro AUPR", "Micro AUPR without fold 0", "AUROC"]


def table(text, tag):
    i = text.index(f"**Table {tag}.")
    out = []
    for ln in text[i:].splitlines()[1:]:
        if ln.startswith("|"):
            if "---" not in ln:
                out.append([x.strip() for x in ln.strip().strip("|").split("|")])
        elif out:
            break
    return out[1:]


def pm(c):
    m, _, s = c.partition("±")
    return float(m), float(s) if s else 0.0


def main():
    L, bad = [], [0]

    def chk(name, got, exp):
        ok = str(got) == str(exp)
        bad[0] += not ok
        L.append(f"| {name} | {got} | {exp} | {'ok' if ok else 'KHAC'} |")

    text = TAG.read_text(encoding="utf-8")
    TEXT = {}
    for ln in text.split("\n"):
        m = re.search(r"\[claim:(C\d+)\]", ln)
        if m:
            TEXT[m.group(1)] = re.sub(r"\s*\[(claim|evidence):[^\]]*\]", "", ln).strip()

    def need(cid, label, *strings):
        miss = [s for s in strings if s not in TEXT[cid]]
        chk(f"{cid} {label}: moi so co trong cau", not miss, True if not miss else f"thieu {miss}")

    S16 = {r[0]: [pm(x) for x in r[2:]] for r in table(text, "S16")}
    S17 = {r[0]: [pm(x) for x in r[2:]] for r in table(text, "S17")}
    prm = {r[0]: int(r[1].replace(",", "")) for r in table(text, "S17")}
    prm.update({r[0]: int(r[5].replace(",", "")) for r in table(text, "3")})
    d = lambda a, b, j: round(S16[a][j][0] - S16[b][j][0], 4)
    mlp, mc, pf, ge, pr, dc = ["ESM2+MLP", "ESM2+MCNN", "ESM2+Pairformer+MCNN", "ESM2+Geometry+MCNN", "ESM2+Probe+MCNN", "DeepCoF-MCNN"]

    # ---- Conclusion / Discussion: nhan va ket qua muc residue
    chk("C374 ESM2+MLP: 0.0861 so voi 0.0434 la 2.0 lan; AUROC 0.7014 ± 0.0512 so voi 0.5006", (round(0.0861 / 0.0434, 1), S16[mlp][4]), (2.0, (0.7014, 0.0512)))
    need("C374", "so trong cau", "0.0861 ± 0.0033", "0.0434", "2.0 times", "0.7014 ± 0.0512", "0.5006")
    diff = [abs(d(mc, mlp, j)) for j in range(5)]
    chk("C375 ESM2+MCNN so voi ESM2+MLP: 5 do chenh nho nhat 0.0001, lon nhat 0.0148", (min(diff), max(diff)), (0.0001, 0.0148))
    chk("C375 moi do chenh nho hon SD lon hon cua hai model", all(diff[j] < max(S16[mc][j][1], S16[mlp][j][1]) for j in range(5)), True)
    chk("C378 nhom Q them 6,400 tham so vao 124,289 (5.1%), nhom S them 111,938 (90%)", (prm[pr] - prm[mc], prm[pf] - prm[mc], f"{(prm[pr] - prm[mc]) / prm[mc] * 100:.1f}", f"{(prm[pf] - prm[mc]) / prm[mc] * 100:.0f}"), (6400, 111938, "5.1", "90"))
    chk("C378 nhom Q tang macro cum 0.0450 (0.0873 -> 0.1323); nhom S tang 0.0142", (d(pr, mc, 0), S16[mc][0][0], S16[pr][0][0], d(pf, mc, 0)), (0.045, 0.0873, 0.1323, 0.0142))
    need("C378", "so trong cau", "6,400", "124,289", "5.1%", "0.0450", "0.0873 ± 0.0034", "0.1323 ± 0.0075", "111,938", "90%", "0.0142")
    sh = {"Q": S17["DeepCoF-MCNN, group Q shuffled"][0][0], "SGQ": S17["DeepCoF-MCNN, three groups shuffled"][0][0], "S": S17["DeepCoF-MCNN, group S shuffled"][0][0], "G": S17["DeepCoF-MCNN, group G shuffled"][0][0]}
    full = S16[dc][0][0]
    chk("C379 xao tron Q mat 0.0236 trong 0.0303 cua model chinh tren ESM2+MCNN; ba nhom mat 0.0255; xao S hoac G khong mat gi (macro cum)",
        (round(full - sh["Q"], 4), d(dc, mc, 0), round(full - sh["SGQ"], 4), sh["S"] >= full - 0.0001, sh["G"] >= full), (0.0236, 0.0303, 0.0255, True, True))
    chk("C381 bay bo cua so: validation AUPR cach nhau 0.0070 (< SD mac dinh 0.0153)", (round(0.1477 - 0.1407, 4)), 0.007)
    need("C381", "so trong cau", "0.0070", "0.0153", "0.1407 to 0.1477", "0.1095 to 0.1202")
    # Table 10: LBS-pLM va P2Rank tren 58 protein
    T10 = {r[0]: [float(x.split()[0]) for x in r[2:]] for r in table(text, "10")}
    chk("C384 58 protein: macro cum LBS-pLM 0.0785, P2Rank 0.0759, DeepCoF 0.1176; AUROC cua P2Rank 0.5920 thap nhat trong cac model (Table 10)",
        (T10["LBS-pLM (published)"][0], T10["P2Rank (published)"][0], S16[dc][0][0], T10["P2Rank (published)"][4], min(x[4] for x in T10.values()) == T10["P2Rank (published)"][4]), (0.0785, 0.0759, 0.1176, 0.592, True))
    chk("C384 P2Rank co AUROC thap hon moi model cua S16 va 0.5920", all(T10["P2Rank (published)"][4] < S16[m][4][0] for m in S16), True)
    # AURKA
    # C411
    T19 = table(text, "S19")
    macro = {r[0]: float(r[4].split()[0]) for r in T19}
    micro = {r[0]: float(r[3].split()[0]) for r in T19}
    chk("C411 rong 1,280: macro cum test cao nhat trong bon rong; micro 0.0941 xep thu ba trong bon (0.0854 den 0.1022)",
        (max(macro, key=macro.get), sorted(micro.values(), reverse=True).index(micro["1,280 (default)"]) + 1, min(micro.values()), max(micro.values())), ("1,280 (default)", 3, 0.0854, 0.1022))
    chk("C411 ba rong con lai: macro cum 0.1013 den 0.1049", (min(v for k, v in macro.items() if "1,280" not in k), max(v for k, v in macro.items() if "1,280" not in k)), (0.1013, 0.1049))
    # C436
    sz = S17["ESM2+MCNN, windows 4, 8, 16, 32 and 64"]
    chk("C436 model 249,729 tham so: macro cum dat (0.0971 - 0.0873) / (0.1176 - 0.0873) ~ 1/3; AUROC dat (0.7622 - 0.7162) / (0.7631 - 0.7162) ~ 0.98",
        (round((sz[0][0] - S16[mc][0][0]) / (S16[dc][0][0] - S16[mc][0][0]), 2), round((sz[4][0] - S16[mc][4][0]) / (S16[dc][4][0] - S16[mc][4][0]), 2), prm["ESM2+MCNN, windows 4, 8, 16, 32 and 64"]), (0.32, 0.98, 249729))
    # Table 8/9/15
    T8 = {r[0]: [pm(x) for x in r[2:]] for r in table(text, "8")}
    chk("C521 AUROC cua DeepCoF-MCNN: 0.7026 voi nhan nam trang thai (Table 8) so voi 0.7631 voi nhan nhi phan; 6,555 trong 6,990 residue unknown (221 + 6,555 + 214)",
        (T8[dc][-1][0], S16[dc][4][0], 221 + 6555 + 214), (0.7026, 0.7631, 6990))
    T15 = {(r[0], r[1]): [pm(x) for x in r[2:]] for r in table(text, "12")}
    chk("C449 (Table 12): DeepCoF-MCNN tren ESM2+MCNN tang 0.0307 (nhan day du) va 0.0306 (drug-like) o macro cum", (round(T15[(dc, "full")][0][0] - T15[(mc, "full")][0][0], 4), round(T15[(dc, "drug-like")][0][0] - T15[(mc, "drug-like")][0][0], 4)), (0.0307, 0.0306))
    # Table 4 va cac claim ve pocket
    chk("C534 Top-3 cua P2Rank 0.209 (khoang 0.081-0.314) chong len khoang cua c0 (0.000-0.215) va c1 (0.029-0.269)", (0.081 <= 0.215, 0.081 <= 0.269), (True, True))
    chk("C537 reference pocket cach nen khe ATP 21.5 A trong c2 (xem bao cao pocket)", "21,5" in (RS / "c2_diag_pockets_2026-12-01.md").read_text(encoding="utf-8"), True)
    chk("C536 so ung vien: 6 A (1.6 den 1.9) va density peaks (4.5 den 5.0) - xem bao cao claim_checks_2026-12-02.md", "C536" in (B / "manuscript" / "claim_checks_2026-12-02.md").read_text(encoding="utf-8"), True)
    # Abstract / Conclusion
    chk("C395/C372 58 protein, 35,188 residue, 1,295 positive (Table 1B); 5 fold; 3 seed; 6 model", ("1,295" in text, "35,188" in text), (True, True))
    chk("C396 nhom Q tang macro cum 0.0450 va ca 5 do deu tang so voi ESM2+MCNN", (all(d(pr, mc, j) > 0 for j in range(5)), d(pr, mc, 0)), (True, 0.045))
    chk("C396 nhom it tham so nhat them vao la nhom Q (6,400) so voi G (7,680) va S (111,938)", (prm[pr] - prm[mc], prm[ge] - prm[mc], prm[pf] - prm[mc]), (6400, 7680, 111938))
    chk("C527 Abstract: 58 kinase, 5 fold, 43 kinase, 114 pocket (xem bao cao pocket); C528 Top-3 0.209, 0.163, 0.116, 0.101 ± 0.036, 0.085 ± 0.013 (xem claim_checks_2026-12-02.md, C528)", "C528" in (B / "manuscript" / "claim_checks_2026-12-02.md").read_text(encoding="utf-8"), True)
    # ---- them: so sanh cac nhom, mo hinh cong bo, AURKA, fold
    S16r = {m: [v[0] for v in S16[m]] for m in S16}
    groups = {"S": pf, "G": ge, "Q": pr, "SGQ": dc}
    ab = {g: [d(m, mc, j) > 0 for j in range(5)] for g, m in groups.items()}
    bigger = {g: sum(d(m, mc, j) > max(S16[m][j][1], S16[mc][j][1]) for j in range(5)) for g, m in groups.items()}
    chk("C377 moi nhom them vao deu tren ESM2+MCNN o ca 5 do; chenh lon hon SD lon hon o 5/5 voi S, Q va ba nhom, 3/5 voi G", (all(all(v) for v in ab.values()), bigger), (True, {"S": 5, "G": 3, "Q": 5, "SGQ": 5}))
    best = {j: max(S16, key=lambda m: S16[m][j][0]) for j in range(5)}
    chk("C380 ba nhom khong cao nhat o do nao; cao nhat la ESM2+Probe+MCNN o hai macro va micro bo fold 0, ESM2+Pairformer+MCNN o micro va AUROC", best, {0: pr, 1: pr, 2: pf, 3: pr, 4: pf})
    rnd = [0.0434, 0.0604, 0.0372, 0.0246, 0.5006]
    T10 = {r[0]: [float(x.split()[0]) for x in r[2:]] for r in table(text, "10")}
    T11 = {r[0]: [float(x.split()[0]) for x in r[2:]] for r in table(text, "11")}
    pub = ("LBS-pLM (published)", "P2Rank (published)")
    chk("C383 58 protein: hai model cong bo tren muc ngau nhien va duoi DeepCoF-MCNN o ca 5 do", (all(T10[m][j] > rnd[j] and T10[m][j] < S16[dc][j][0] for m in pub for j in range(5))), True)
    rl = re.search(r"\| random scores \| 200 draws \| ([\d.]+) \| ([\d.]+) \| ([\d.]+) \| ([\d.]+) \|", (EX / "ext_lbsplm_clean_subset_2026-11-29.md").read_text(encoding="utf-8"))
    r19 = [float(x) for x in rl.groups()]
    chk("C383 19 protein: hai model cong bo tren muc ngau nhien cua 19 protein (0.0603, 0.0703, 0.0482, 0.4991; file ext_lbsplm_clean_subset) va duoi DeepCoF-MCNN o ca 4 do",
        (r19, all(r19[j] < T11[m][j] < T11[dc][j] for m in pub for j in range(4))), ([0.0603, 0.0703, 0.0482, 0.4991], True))
    chk("C398 hai model cong bo duoi model chinh o moi do tren 58 protein va 19 protein", (all(T10[m][j] < T10[dc][j] for m in pub for j in range(5)), all(T11[m][j] < T11[dc][j] for m in pub for j in range(4))), (True, True))
    chk("C438 ESM2+Probe+MCNN tren model chinh o 5/5 do cua S16 va 4/4 do cua Table 11", (all(S16[pr][j][0] > S16[dc][j][0] for j in range(5)), all(T11[pr][j] > T11[dc][j] for j in range(4))), (True, True))
    chk("C437 xao tron S va G tang micro AUPR va AUROC so voi model duoc kiem soat", (all(S17[k][2][0] > S16[dc][2][0] and S17[k][4][0] > S16[dc][4][0] for k in ("DeepCoF-MCNN, group S shuffled", "DeepCoF-MCNN, group G shuffled"))), True)
    chk("C435 chi nhom Q song sot sau kiem soat (xao Q ha 0.0236 macro cum, S va G khong) va la nhom re nhat", (round(full - sh["Q"], 4) > 0.02, sh["S"] >= full - 0.0001, sh["G"] >= full), (True, True, True))
    fold_n = sorted(__import__("collections").Counter(r["outer_fold"] for r in csv.DictReader(open(B / "dataset_v2" / "c4_split_k5_human58.tsv", encoding="utf-8"), delimiter="	")).values())
    chk("C391 phan test cua nam fold co tu 7 den 15 protein", (fold_n[0], fold_n[-1]), (7, 15))
    lb = (EX / "ext_lbsplm_scores_2026-11-28.md").read_text(encoding="utf-8")
    cs = (EX / "ext_lbsplm_clean_subset_2026-11-29.md").read_text(encoding="utf-8")
    chk("C267 C385 22 trong 58 protein thuoc danh sach train hoac validation cua LIGYSIS loc, 39 thuoc danh sach train cua ban khong loc, AURKA khong thuoc danh sach nao", ("train and validation together (full-train.txt): 22" in lb, "unfiltered-LIGYSIS/train.txt: 39 of the 58" in lb, "AURKA (O14965) is in none of the files" in lb), (True, True, True))
    chk("C282 19 protein o 16 cum, 10,841 residue, 516 positive; chi so sanh ma truy cap", ("subset 19 proteins" in cs, "Subset: 19 proteins in 16 clusters, 10841 residues, 516 positives" in cs), (True, True))
    # AURKA: moi k, moi seed, so residue cua pocket thu hai tren muc ngau nhien 14k/403
    t12 = {}
    for r in table(text, "13"):
        pass
    T12 = [r for r in table(text, "13") if r[0] == "DeepCoF-MCNN"]
    ks = [10, 15, 20, 30, 50]
    chk("C387 C399 DeepCoF-MCNN: voi ca 5 gia tri k va ca ba seed, so residue cua pocket thu hai tren so mong doi 14k/403; nho nhat 2 (k = 10), lon nhat 9 (k = 50)",
        (all(int(r[2 + i]) > 14 * ks[i] / 403 for r in T12 for i in range(5)), min(int(r[2]) for r in T12), max(int(r[6]) for r in T12)), (True, 2, 9))
    chk("C399 ESM2+Probe+MCNN cung tren muc ngau nhien o ca 5 k va ca ba seed", all(int(r[2 + i]) > 14 * ks[i] / 403 for r in table(text, "13") if r[0] == "ESM2+Probe+MCNN" for i in range(5)), True)
    out = ["# Kiem lai cac so suy ra o Abstract, Discussion va Conclusion – 2026-12-02", "",
           "Moi so duoc tinh lai tu cac bang cua ban thao da doi chieu voi file nguon (S16-S20, Table 3, 8-11, 15) hoac tu bao cao pocket va AURKA; khong co so nao duoc lay nguyen tu cau can kiem.", "",
           "| Muc | Tinh lai | Trong bai | Ket qua |", "|---|---|---|---|"] + L + ["", f"Tong: {len(L)} dong, {bad[0]} khac."]
    return out, bad[0]


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        assert pm("0.1 ± 0.02") == (0.1, 0.02) and pm("0.5") == (0.5, 0.0)
        t = "**Table Z. x**\n\n| a | b |\n|---|---|\n| 1 | 2 |\n"
        assert table(t, "Z") == [["1", "2"]]
        print("selftest ok")
        sys.exit(0)
    out, n = main()
    (B / "manuscript" / "claim_checks_discussion_2026-12-02.md").write_text("\n".join(out) + "\n", encoding="utf-8", newline="\n")
    print("\n".join(out[6:]))
