"""Kiem lai §3.5-3.7 (AURKA): Table 13-13, kiem soat tai lap, Jaccard cua cac dang dot bien, doc o muc pocket.
Doc: experiments/results/aurka_*.txt (sha256 doi voi source_manifest), pocket_ranking/results/aurka_pockets + c0_inputs.
Chay: python -X utf8 claim_checks_aurka_2026-12-02.py [--selftest]. Chi doc; ghi manuscript/claim_checks_aurka_2026-12-02.md."""
import hashlib, re, sys
from pathlib import Path

B = Path(__file__).resolve().parents[2]
RS = B / "experiments" / "results"
PR = B / "pocket_ranking" / "results"
MS = B / "manuscript" / "manuscript_tagged.md"
SHA = {RS / "aurka_case_report_2026-11-28.txt": "2b7014edcb016d28e0ffd9f6554eb3382f0393e8a7bc1c1db28b5cd451a6e599",
       RS / "aurka_case_features_check_2026-11-28.txt": "3b8e5c13b63742d5b106e3f8db2d70a598d7fd43a8050072e4fcf51be36685e3",
       RS / "aurka_m5_null_2026-11-30.txt": "8a5ef1a5c96f4e900649c22d6155468fa6062dca54702dbafa238cff48196500",
       RS / "aurka_model_compare_2026-11-29.txt": "482d3cc5e3279518a20cbfe64474996df1ec34260415f3eb86d2e6d600fe61a3",
       PR / "aurka_pockets_2026-12-01.tsv": "2fe30e9223e7a49bf467e9950aeb741c869cf9f9d473c224a486af49234b4d21",
       PR / "c0_inputs_2026-12-01_res3.tsv": "92b369351cfcf2c201014a7e35ca265a10e30e440dd0132bd407050724e3fe7b"}


def expand(s):
    out = set()
    for t in s.split(","):
        t = t.strip()
        if not t:
            continue
        if "-" in t:
            a, b = map(int, t.split("-"))
            out |= set(range(a, b + 1))
        else:
            out.add(int(t))
    return out


def jac(a, b):
    return len(a & b) / len(a | b) if a | b else 0.0


def manu_table(text, caption):
    i = text.index(caption)
    rows, started = [], False
    for ln in text[i:].splitlines()[1:]:
        if ln.startswith("|"):
            started = True
            c = [x.strip() for x in ln.strip("|").split("|")]
            if not set(c[0]) <= set("-: ") and c[0] not in ("Model", "Seed"):
                rows.append(c)
        elif started:
            break
    return rows


def main():
    L, bad = [], [0]

    def chk(name, got, exp):
        ok = str(got) == str(exp)
        bad[0] += not ok
        L.append(f"| {name} | {got} | {exp} | {'ok' if ok else 'KHAC'} |")

    def info(name, t):
        L.append(f"| {name} | {t} | | thong tin |")

    for p, h in SHA.items():
        chk(f"sha256 {p.name}", hashlib.sha256(p.read_bytes()).hexdigest() == h, True)
    text = MS.read_text(encoding="utf-8")
    rep = (RS / "aurka_case_report_2026-11-28.txt").read_text(encoding="utf-8")
    # --- kiem soat C233-C236
    chk("C233 ba seed: file diem giong het file cu", re.findall(r"CONTROL 1:.*?\n((?:  seed \d+: identical file\n){3})", rep, re.S) != [], True)
    c2 = re.findall(r"seed (\d+): max \|score difference\| ([\d.]+); Jaccard of the top-k, k = 10: ([\d.]+), 15: ([\d.]+), 20: ([\d.]+), 30: ([\d.]+), 50: ([\d.]+)", rep)
    chk("C235 3 seed: sai khac 0 va Jaccard 1.000 o 5 k", [(a, b, set(c[2:])) for a, b, *c in [(x[0], x[1], *x[2:]) for x in c2]] == [(s, "0.000000", {"1.000"}) for s in ("2026", "2027", "2028")], True)
    ft = (RS / "aurka_case_features_check_2026-11-28.txt").read_text(encoding="utf-8")
    chk("C234 chenh lech lon nhat bang 0 o 5 mang (ESM-2, G, Q, hai mang S)", re.findall(r"^(\w+): .*max abs difference (\S+),", ft, re.M), [("esm2", "0"), ("g", "0"), ("q", "0"), ("s", "0"), ("zeta", "0")])
    # --- Table 13
    A = {}
    for m in re.finditer(r"seed (\d+): top-k hits of pocket 2 \(k: hits/14\): 10: (\d+), 15: (\d+), 20: (\d+), 30: (\d+), 50: (\d+); AP ([\d.]+) \(random ([\d.]+)\)", rep):
        A[m[1]] = [int(m[i]) for i in range(2, 7)] + [m[7]]
        rnd = m[8]
    cmp_ = (RS / "aurka_model_compare_2026-11-29.txt").read_text(encoding="utf-8")
    Q = {}
    for ln in cmp_.splitlines():
        p = ln.split()
        if ln.startswith("ESM2+Probe+MCNN") and len(p) == 8:
            Q[p[1]] = [int(x) for x in p[2:7]] + [p[7]]
    t12 = manu_table(text, "**Table 13.")
    for r in t12:
        mdl, seed = r[0], r[1]
        got = A[seed] if mdl == "DeepCoF-MCNN" else Q[seed]
        chk(f"Table 13 {mdl} {seed}", [str(x) for x in got], r[2:])
    chk("C340 hai nguon (report va model_compare) cung cho DeepCoF-MCNN", {s: [str(x) for x in A[s]] for s in A}, {s: [x.strip() for x in c[2:]] for s, c in ((r[1], r) for r in t12 if r[0] == "DeepCoF-MCNN")})
    chk("C283 ky vong ngau nhien 14k/403 va AP ngau nhien", ([round(14 * k / 403, 2) for k in (10, 15, 20, 30, 50)], round(14 / 403, 3), rnd), ([0.35, 0.52, 0.69, 1.04, 1.74], 0.035, "0.035"))
    ap = [float(A[s][5]) for s in A]
    chk("C239 AP 0.214-0.346; gap 6-10 lan muc ngau nhien 0.035", (min(ap), max(ap), round(min(ap) / 0.035, 1), round(max(ap) / 0.035, 1)), (0.214, 0.346, 6.1, 9.9))
    chk("C238 k=10: 5,4,2; k=50: 7,9,8", ([A[s][0] for s in A], [A[s][4] for s in A]), ([5, 4, 2], [7, 9, 8]))
    chk("C429 Probe: k=10 la 6,7,5; AP trong 0.322-0.439", ([Q[s][0] for s in ("2026", "2027", "2028")], min(float(Q[s][5]) for s in Q), max(float(Q[s][5]) for s in Q)), ([6, 7, 5], 0.322, 0.439))
    chk("C429 Probe tren DeepCoF-MCNN o k=10 va AP, ca 3 seed", all(Q[s][0] > A[s][0] and float(Q[s][5]) > float(A[s][5]) for s in A), True)
    # --- Table 14
    n5 = (RS / "aurka_m5_null_2026-11-30.txt").read_text(encoding="utf-8")
    N = {}
    cur = None
    for ln in n5.splitlines():
        m = re.match(r"\s+seed (\d+)", ln)
        if m:
            cur = m[1]
            continue
        m = re.match(r"\s+(\d+)\s+(\d+)\s+(\d+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)", ln)
        if m and cur:
            N[(cur, int(m[1]))] = [m[2], m[3], m[4], m[6]]
    t13 = manu_table(text, "**Table 14.")
    for r in t13:
        chk(f"Table 14 seed {r[0]} k={r[1]}", N[(r[0], int(r[1]))], r[2:])
    chk("C431 cot cuoi = (so cua cot 4) x 14/61", all(abs(int(N[k][1]) * 14 / 61 - float(N[k][3])) < 0.006 for k in N), True)
    chk("C432 dem o k=10, 20, 50 tren ca hai gia thuyet, ca 3 seed", all(int(N[(s, k)][0]) > max(float(N[(s, k)][2]), float(N[(s, k)][3])) for s in ("2026", "2027", "2028") for k in (10, 20, 50)), True)
    chk("C432 k=50: dem 7, 9, 8 va gia thuyet thu hai 5.74, 5.97, 5.97", ([N[(s, 50)][0] for s in ("2026", "2027", "2028")], [N[(s, 50)][3] for s in ("2026", "2027", "2028")]), (["7", "9", "8"], ["5.74", "5.97", "5.97"]))
    chk("C433 14k/61 tai k=10 va 50; 25-26 positive trong top 50", ([round(14 * 10 / 61, 2), round(14 * 50 / 61, 2)], sorted({N[(s, 50)][1] for s in ("2026", "2027", "2028")})), ([2.30, 11.48], ["25", "26"]))
    chk("C430 nhan: 61 positive trong 403 residue; pocket 2 co 14 residue (toan positive)", ("The label of the study has 61 positive residues of the 403 residues of AURKA; the second pocket has 14 residues, all of them positive." in n5), True)
    # --- §3.6
    med = {}
    for ref, blk in re.findall(r"reference seed (\d+): 16 mutants.*?\n(.*?)(?=\n  reference seed|\nPer mutant)", rep, re.S):
        med[ref] = re.findall(r"^\s+(\d+)\s+([\d.]+)\s+([\d.]+)\s+(PASS|FAIL)", blk, re.M)
    chk("C242 seed 2026 trung vi mutant: 0.667, 0.765, 0.861, 0.818, 0.852", [x[1] for x in med["2026"]], ["0.667", "0.765", "0.861", "0.818", "0.852"])
    chk("C242 seed 2026 trung vi giua cac seed: 0.429, 0.623, 0.603, 0.538, 0.494", [x[2] for x in med["2026"]], ["0.429", "0.623", "0.603", "0.538", "0.494"])
    chk("C243 15/15 PASS (3 seed x 5 k)", sum(x[3] == "PASS" for r in med.values() for x in r), 15)
    chk("C243 dung 'median(M) >= median(S)' trong tung o", all(float(x[1]) >= float(x[2]) for r in med.values() for x in r), True)
    rows = re.findall(r"^  (\S+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+(\d+)\s+([\d.]+)\s+(\S)\s*$", rep, re.M)
    mut = [r for r in rows if r[0] != "WT"]
    wt = [r for r in rows if r[0] == "WT"][0]
    chk("so dang dot bien", len(mut), 16)
    f = lambda i: (min(float(r[i]) for r in mut), max(float(r[i]) for r in mut))
    chk("C244 Jaccard voi WT: k=10, 20, 50 (16 dang dot bien)", (f(1), f(2), f(3)), ((0.54, 1.0), (0.74, 0.9), (0.69, 0.92)))
    chk("C244 so residue pocket 2 trong top 20: 6 den 8; WT: 6", (min(int(r[4]) for r in mut), max(int(r[4]) for r in mut), wt[4]), (6, 8, "6"))
    info("C244 'single forms'", "bang tren co ca dang nhieu thay the (vd. C290A+C393A); ket qua tren la cho ca 16 dang, 'single forms' o bai de gay hieu nham")
    p2 = expand("166,169-170,175,178-179,182-183,199-203,206")
    hit = []
    for r in mut:
        pos = {int(x) for x in re.findall(r"[A-Z](\d+)[A-Z]", r[0])}
        if pos & p2:
            hit.append((r[0], sorted(pos & p2)))
    chk("C245 chi dang bay thay the co residue thay the nam trong pocket 2 (vi tri 203)", hit, [("K124A+Q154N+A203S+R251K+T287A+T288A+E336D", [203])])
    chk("C245 cot T chi o dang bay thay the", [r[0] for r in mut if r[6] == "T"], ["K124A+Q154N+A203S+R251K+T287A+T288A+E336D"])
    # --- pocket
    ref = {}
    unk = set()
    for ln in (PR / "c0_inputs_2026-12-01_res3.tsv").read_text(encoding="utf-8").splitlines():
        c = ln.split("\t")
        if c[0] == "ref" and c[1] == "O14965":
            ref[c[2]] = expand(c[4])
        elif c[0] == "atp" and c[1] == "O14965":
            atp = expand(c[4])
        elif c[0] == "unk" and c[1] == "O14965":
            unk = expand(c[4])
    chk("pocket 2: 14 residue; pocket 3: 11 residue", (len(ref["O14965_p2"]), len(ref["O14965_p3"])), (14, 11))
    chk("cac pocket tham chieu cua AURKA o tang T1 (p2 p3) va khong co residue chung giua p2 va loi ATP", (not (ref["O14965_p2"] & atp)), True)
    cands = []
    for ln in (PR / "aurka_pockets_2026-12-01.tsv").read_text(encoding="utf-8").splitlines()[1:]:
        c = ln.split("\t")
        if c[2] not in ("ATP", ""):
            cands.append((c[0], c[1], c[2], c[4], c[5], expand(c[6])))
    best_ok = True
    for sp, mth, rk, mref, jv, res in cands:
        js = {k: jac(res - unk, v - unk) for k, v in ref.items()}
        k, v = max(js.items(), key=lambda t: t[1])
        exp_ref, exp_j = (k, f"{v:.3f}") if v >= 0.25 else ("", "")
        if (exp_ref, exp_j) != (mref, jv):
            best_ok = False
            info(f"khac: {sp} {mth} rank {rk}", f"tinh lai {exp_ref} {exp_j}, file {mref} {jv}")
    chk("moi ung vien: dong khop (ref, Jaccard) tinh lai tu residue (da bo unknown, nguong 0.25)", best_ok, True)
    chk("C546 khong ung vien nao co Jaccard >= 0.25 voi loi ATP", all(jac(r - unk, atp - unk) < 0.25 for *_, r in cands), True)
    def J(sp, mth, rk, name):
        for c in cands:
            if c[:3] == (sp, mth, rk):
                return f"{jac(c[5] - unk, ref[name] - unk):.2f}"
    chk("C547 P2Rank: 9 ung vien; khong ung vien nao chung residue voi pocket 2", (sum(c[1].startswith("P2Rank") for c in cands), any(c[5] & ref["O14965_p2"] for c in cands if c[1].startswith("P2Rank"))), (9, False))
    chk("C548 ESM2+Probe+MCNN stored: s2026, s2027 khop p2 o rank 1", [(c[3], c[4]) for c in cands if c[0] == "stored" and c[1].startswith("ESM2+Probe") and c[1][-6:] in ("s2026]", "s2027]")], [("O14965_p2", "0.333"), ("O14965_p2", "0.412")])
    chk("C548 s2028: ung vien 1 voi p2 = 0.26, khop p3 0.40; ung vien 2 khong cham p2", (J("stored", "ESM2+Probe+MCNN [s2028]", "1", "O14965_p2"), J("stored", "ESM2+Probe+MCNN [s2028]", "1", "O14965_p3"), jac(expand("346,347,348,351") - unk, ref["O14965_p2"] - unk)), ("0.26", "0.40", 0.0))
    chk("C549 DeepCoF-MCNN stored: p3 0.40 ba seed; Jaccard voi p2 0.26, 0.20, 0.09", ([c[3:5] for c in cands if c[0] == "stored" and c[1].startswith("DeepCoF")], [J("stored", f"DeepCoF-MCNN [s{y}]", "1", "O14965_p2") for y in (2026, 2027, 2028)]),
        ([("O14965_p3", "0.400")] * 3, ["0.26", "0.20", "0.09"]))
    chk("C550 probe-only: c1 (voi ADP) cham p2 0.26 va khop p3; c0 khong khop", (J("stored", "Probe-only c1 (max)", "1", "O14965_p2"), [c[3] for c in cands if c[1] == "Probe-only c1 (max)"], [c[3] for c in cands if c[1] == "Probe-only c0 (max)"], sum(c[1].startswith("Probe-only") for c in cands)), ("0.26", ["O14965_p3"], [""], 2))
    chk("C551 domain: ESM2+Probe+MCNN khop p2 o 1 seed (0.26); DeepCoF-MCNN khong khop p2 o seed nao", ([(c[1][-6:-1], c[4]) for c in cands if c[0] == "domain" and c[3] == "O14965_p2"]), [("s2027", "0.263")])
    chk("C551 domain DeepCoF-MCNN: khop p3 chi o s2028", [c[1][-6:-1] for c in cands if c[0] == "domain" and c[1].startswith("DeepCoF") and c[3]], ["s2028"])
    info("C552 'trong 3.6 A voi loi ATP' (tieu chi T1)", "chua kiem; can cau truc 3D va khoang cach nguyen tu")
    out = ["# Kiem lai §3.5-3.7 (AURKA) – 2026-12-02", "",
           "Doc lai tu `experiments/results/aurka_case_report_2026-11-28.txt`, `aurka_case_features_check_...`, `aurka_m5_null_2026-11-30.txt`, `aurka_model_compare_2026-11-29.txt` (sha256 doi voi manifest) va tu `pocket_ranking/results/aurka_pockets_2026-12-01.tsv`, `c0_inputs_2026-12-01_res3.tsv` (Jaccard tinh lai tu danh sach residue, bo unknown). Day la kiem chep so va phep tinh tu cac file ket qua; diem thu tu cac file du doan thô khong duoc tinh lai.", "",
           "| Muc | Tinh lai | Trong bai | Ket qua |", "|---|---|---|---|"] + L + ["", f"Tong: {len(L)} dong, {bad[0]} khac."]
    return out, bad[0]


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        assert expand("1-3,5") == {1, 2, 3, 5} and jac({1, 2}, {2, 3}) == 1 / 3
        print("selftest ok")
        sys.exit(0)
    out, n = main()
    (B / "manuscript" / "claim_checks_aurka_2026-12-02.md").write_text("\n".join(out) + "\n", encoding="utf-8")
    print("\n".join(out[6:]))
