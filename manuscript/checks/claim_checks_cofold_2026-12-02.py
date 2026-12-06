"""Kiem lai §3.8 (co-folding bay ligand voi AURKA): Table 15, quy tac 'placed', cac khoang so, kiem tra ADP.
Chay: python -X utf8 claim_checks_cofold_2026-12-02.py [--selftest]. Chi doc; ghi manuscript/claim_checks_cofold_2026-12-02.md."""
import csv, hashlib, re, sys
from pathlib import Path

B = Path(__file__).resolve().parents[2]
RS = B / "experiments" / "results"
PR = B / "pocket_ranking" / "results"
MS = B / "manuscript" / "manuscript_tagged.md"
SHA = {RS / "aurka_cofold_report_2026-11-28.txt": "d26c3cdba2cfdeda4b152a1db905038195157bdb7f8abd79064f70fe61ace8d3",
       B / "dataset_v2" / "c8_aurka_ligands_2026-11-28.tsv": "131f9163a117c398d9e32af11bbba5444e26a96fb61fcc7240adbd0d291aef84",
       PR / "d8_aurka_samples_2026-12-01.tsv": "a0c65549d306ba8364954268ac9b3aeb6070f6c6ced214cba1638f0da30f13db",
       PR / "d8_summary_2026-12-01.txt": "19b2f6ef2c425b5bd1ce336cbfc9e4b8cde5e4e48e2142de862da6cdf50f0b29"}


def placed(shares, thr=0.5, need=2):
    return sum(s >= thr for s in shares) >= need


def main():
    L, bad = [], [0]

    def chk(name, got, exp):
        ok = str(got) == str(exp)
        bad[0] += not ok
        L.append(f"| {name} | {got} | {exp} | {'ok' if ok else 'KHAC'} |")

    for p, h in SHA.items():
        chk(f"sha256 {p.name}", hashlib.sha256(p.read_bytes()).hexdigest() == h, True)
    rep = (RS / "aurka_cofold_report_2026-11-28.txt").read_text(encoding="utf-8")
    R = {}
    for m in re.finditer(r"^(\w+)\s+(positive|negative \(ATP cleft\)|negative \(decoy\))\s+(c[01])\s+([\d., ]+?)\s{2,}([\d., ]+?)\s{2,}([\d., ]+?)\s{2,}(YES|no)\s*$", rep, re.M):
        R[(m[1], m[3])] = dict(role=m[2], T=[float(x) for x in m[4].split(",")], iptm=[x.strip() for x in m[6].split(",")], placed=m[7] == "YES", Ts=[x.strip() for x in m[4].split(",")])
    chk("14 dong (7 ligand x 2 dieu kien) trong bao cao", len(R), 14)
    text = MS.read_text(encoding="utf-8")
    i = text.index("**Table 15.")
    rows = []
    for ln in text[i:].splitlines()[1:]:
        if ln.startswith("|"):
            c = [x.strip() for x in ln.strip("|").split("|")]
            if c[0] not in ("Ligand",) and not set(c[0]) <= set("-: "):
                rows.append(c)
        elif rows:
            break
    for lig, role, cond, share, iptm, pl in rows:
        r = R[(lig, cond)]
        chk(f"Table 15 {lig} {cond}", (", ".join(r["Ts"]), ", ".join(r["iptm"]), "yes" if r["placed"] else "no", r["role"]), (share, iptm, pl, role))
    chk("C345 quy tac tinh lai: share >= 0.5 o it nhat 2 trong 3 mau -> cot Placed (ca c0 va c1)", all(placed(r["T"]) == r["placed"] for r in R.values()), True)
    pos = ["5DN", "T4O", "JRW", "A6H", "A5W"]
    chk("C248 c0: 5DN, JRW, A5W dat; T4O, A6H khong", [(l, R[(l, "c0")]["placed"]) for l in pos], [("5DN", True), ("T4O", False), ("JRW", True), ("A6H", False), ("A5W", True)])
    chk("C248 T4O va A6H khong co residue tiep xuc nao trong pocket 2 o ca 3 mau (c0)", [R[(l, "c0")]["T"] for l in ("T4O", "A6H")], [[0.0] * 3, [0.0] * 3])
    chk("C249 JRW c0: hai mau >= 0.5, mau con lai 0", sorted(R[("JRW", "c0")]["T"]), [0.0, 0.57, 1.0])
    allc1 = [x for l in pos for x in R[(l, "c1")]["T"]]
    chk("C250 c1: ca 5 ligand dat; share trong 0.77-1.00", ([R[(l, "c1")]["placed"] for l in pos], min(allc1), max(allc1)), ([True] * 5, 0.77, 1.0))
    chk("C251 VX6: khong dat o c0 va c1; khong co residue tiep xuc trong pocket 2", ([R[("VX6", c)]["placed"] for c in ("c0", "c1")], [R[("VX6", c)]["T"] for c in ("c0", "c1")]), ([False, False], [[0.0] * 3] * 2))
    ib = [x for c in ("c0", "c1") for x in R[("IBP", c)]["T"]]
    ibt = [float(x) for c in ("c0", "c1") for x in R[("IBP", c)]["iptm"]]
    pt = [float(x) for l in pos for c in ("c0", "c1") for x in R[(l, c)]["iptm"]]
    chk("C252 IBP: dat o c0 va c1; share 0.67-0.89; ipTM 0.851-0.955", ([R[("IBP", c)]["placed"] for c in ("c0", "c1")], min(ib), max(ib), min(ibt), max(ibt)), ([True, True], 0.67, 0.89, 0.851, 0.955))
    chk("C252 khoang ipTM cua 5 ligand pocket 2: 0.654-0.973", (min(pt), max(pt)), (0.654, 0.973))
    chk("C253 ligand am (IBP) vao pocket 2 theo quy tac", R[("IBP", "c0")]["placed"], True)
    # tinh chat tinh thinh: 5 ligand chiem pocket 2 trong tinh the, VX6 o khe ATP
    lg = list(csv.DictReader(open(B / "dataset_v2" / "c8_aurka_ligands_2026-11-28.tsv", encoding="utf-8"), delimiter="\t"))
    cls = {r["code"]: r["pocket"] for r in lg}
    chk("C346 5DN, T4O, JRW, A6H, A5W o pocket 2 trong tinh the; VX6 o khe ATP (pocket 1) (file c8)", ([cls[l] for l in pos], cls["VX6"]), (["2"] * 5, "1"))
    chk("C346 VX6 = tozasertib: ten hoa hoc trong file c8 la chat ho pyrimidine (khong doi chieu ten thuong mai)", "N-[4-({4-(4-methylpiperazin-1-yl)" in [r["name"] for r in lg if r["code"] == "VX6"][0], True)
    # ADP
    d8 = list(csv.DictReader(open(PR / "d8_aurka_samples_2026-12-01.tsv", encoding="utf-8"), delimiter="\t"))
    chk("C560 21 mau c1", len(d8), 21)
    occ = [r for r in d8 if float(r["share"]) >= 0.5]
    non = [r for r in d8 if float(r["share"]) < 0.5]
    chk("C560 ADP chiem loi ATP o 19 mau; 2 mau con lai deu la VX6 (tozasertib) voi khoang cach 18.8, 21.1 A", (len(occ), [(r["lig"], f"{float(r['d_lig_adp']):.1f}") for r in non]), (19, [("VX6", "18.8"), ("VX6", "21.1")]))
    near = [r for r in d8 if float(r["d_lig_adp"]) < 4.0]
    chk("C560 ligand trong 4.0 A cua ADP chi o 1 mau (VX6, 3.2 A)", [(r["lig"], f"{float(r['d_lig_adp']):.1f}") for r in near], [("VX6", "3.2")])
    chk("C560 ADP o khe ATP trong moi mau cua 5 ligand pocket 2 va ibuprofen", all(float(r["share"]) >= 0.5 for r in d8 if r["lig"] != "VX6"), True)
    chk("C560 so mau: ligand co 3 mau moi ligand", sorted({(r["lig"], sum(x["lig"] == r["lig"] for x in d8)) for r in d8}), sorted({(l, 3) for l in ["5DN", "T4O", "JRW", "A6H", "A5W", "VX6", "IBP"]}))
    chk("C344 dinh nghia: tiep xuc = nguyen tu nang trong 4.0 A; pocket 2 = 14 residue (dau bao cao)", ("heavy atoms within 4.0 A" in rep and "pocket 2 = 14 residues" in rep), True)
    chk("C345 quy tac khai bao truoc cho c0 (dau bao cao)", "rule (declared): placed in pocket 2 when fracT >= 0.5 in >= 2 of 3 samples of condition c0" in rep, True)
    out = ["# Kiem lai §3.8 (co-folding bay ligand voi AURKA) – 2026-12-02", "",
           "Doc lai `experiments/results/aurka_cofold_report_2026-11-28.txt`, `dataset_v2/c8_aurka_ligands_2026-11-28.tsv`, `pocket_ranking/results/d8_aurka_samples_2026-12-01.tsv` (sha256 doi voi manifest); quy tac 'placed' ap dung lai tu cac so tung mau. Khong chay lai Boltz-2.", "",
           "| Muc | Tinh lai | Trong bai | Ket qua |", "|---|---|---|---|"] + L + ["", f"Tong: {len(L)} dong, {bad[0]} khac."]
    return out, bad[0]


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        assert placed([0.0, 1.0, 0.57]) and not placed([0.0, 0.0, 0.9]) and placed([0.5, 0.5, 0.0])
        print("selftest ok")
        sys.exit(0)
    out, n = main()
    (B / "manuscript" / "claim_checks_cofold_2026-12-02.md").write_text("\n".join(out) + "\n", encoding="utf-8")
    print("\n".join(out[6:]))
