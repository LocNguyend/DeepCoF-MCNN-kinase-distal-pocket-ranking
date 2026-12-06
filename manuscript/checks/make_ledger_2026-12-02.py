"""Lap so kiem tung claim (claim_verification_2026-12-02.csv) tu claims.csv, manuscript_tagged.md va cac bao cao claim_checks_*.md.
Co so (basis): recomputed = id xuat hien trong bao cao kiem; number_in_reports = moi so cua claim co trong bao cao (khong phai khang dinh rieng);
code_consistent = doi chieu voi code/provenance; lit_abstract = khop voi tom tat/trang web cua bai; lit_transcribed = chep tu ban in luc viet, chua mo lai;
lit_unchecked; own_design = mo ta thiet ke/dien giai cua bai nay, khong co so de tinh lai; not_verifiable = da thu va khong kiem duoc o may nay.
Chay: python -X utf8 make_ledger_2026-12-02.py [--selftest]"""
import csv, glob, re, sys
from pathlib import Path

M = Path(__file__).resolve().parents[1]
CODE = set("C158 C224 C255 C488 C489 C552 C157 C159 C059 C060 C072 C073 C074 C075 C076 C077 C078 C079 C080 C266 C416 C417 C418 C051 C103 C205".split())
LIT_OK = set("C011 C016 C017 C018 C020 C037 C403 C404 C406 C154 C155 C360 C361 C362 C314 C152 C153 C311 C312 C313 C401 C402 C021 C019".split())
LIT_FULL = set("C029 C013 C014 C015 C030 C031 C032 C036".split())
LIT_TRANS = set()
NOTE = {
    "C013": "texto completo da ban in JCTC (papers/Riedlova_2026_JCTC_PMC13217555.xml) va Gatlin: 453 kinase, ESM-2 650M tinh chinh tren LIGYSIS: khop",
    "C014": "khop texto completo JCTC va Gatlin (type III proximal, type IV distal)",
    "C029": "toan van JCTC (mo ta tieu chi Kincore): type III > 6.0 A tu hinge va >= 3 tiep xuc back pocket; type IV > 6.5 A tu hinge va Glu(+4): khop; chua doc bai Kincore goc",
    "C030": "khop toan van JCTC: AUROC 0.968, 0.975, 0.941, 0.910, 0.676; AUPR 0.629-0.749, 0.363, 0.077; ty le 5.40% va 3.22% (bang ghi 0.362 o mot cho)",
    "C031": "khop toan van Gatlin: trung vi AUPR khoang 0.36 va 0.08; AUROC khoang 0.91 va 0.68",
    "C032": "toan van JCTC ghi the current study does not establish causation: giu nguyen cau goc (da hoan tac sua doi)",
    "C015": "khop toan van JCTC va Gatlin (orthosteric o vung it frustration, allosteric o vung neutral; neutral frustration lam mon tin hieu cua PLM)",
    "C020": "0.745; 0.598 va 0.595; P2Rank 0.477 khop trang arXiv (nguon thu ba cung ghi 0.477; trang NeurIPS ghi 0.495 theo cach tinh khac); bai goi la AUPRC",
    "C403": "ban in ghi 64,782 site / 25,003 protein; bai lam tron 65,000 / 25,000",
    "C404": "AUROC 0.87 va 39 pocket khop ban preprint cua PocketMiner; chua thay trong tom tat ban in",
    "C361": "11 loai u khop bai tong quan Du et al. (UALCAN)",
    "C362": "IC50 1 nM va N-Myc dua tren ban tom tat cua trang, chua doc nguyen van",
    "C313": "khop tom tat Nikonova (aneuploidy, supernumerary centrosomes, defective spindles, resistance to apoptosis)",
    "C311": "khop tom tat Nikonova (neurite elongation, ciliary resorption); than bai chua doc nguyen van",
    "C152": "khop tom tat Nikonova",
    "C153": "khop tom tat Nikonova (amplification va overexpression pho bien o nhieu loai u dac)",
    "C312": "khop than bai Nikonova (nhieu co chat; RASSF1A u ac che, CENP-E dieu hoa phan bao)",
    "C401": "khop tom tat Roskoski (type I hoat dong, I.5 va II bat hoat, III canh pocket ATP, IV khong cham ATP hay co chat, III va IV allosteric)",
    "C402": "khop tom tat Wu et al. (pocket ATP bao toan, tinh chon loc kem va khang thuoc)",
    "C021": "Boltz-2: tom tat preprint ghi phat hanh weights, inference va training code duoi giay phep mo (khong neu ten); ESM-2: ban bioRxiv v3 ghi 15B tham so va du doan cau truc o muc nguyen tu; ban Science chua doc",
    "C224": "dem nguyen tu tu SMILES tren server: khop 7/7; VX6 la tozasertib chua doi chieu ten voi nguon; ibuprofen khong gan AURKA van chua kiem (bai ghi ro)",
    "C552": "d_min = 3.61 A, T1, khong chung residue; da doi cau thanh comes as close as 3.6 A (2026-12-02)",
    "C488": "chay lai c2_diag_pockets tren file res3 (sau P6): 9.8 den 11.2 va 21.5 A, khop",
    "C489": "doc c1_pockets res3 tren server: khop (c0 cung khop ABL1, bai khong neu)",
    "C255": "log server: lan 1 va lan 2 (C:/c8) deu FileNotFoundError tren duong dan dai, lan 3 ok; da them lan that bai thu hai vao cau (2026-12-02); nguyen nhan 260 ky tu suy tu do dai duong dan, khong co thong bao loi noi ro",
    "C157": "recomputed tu b1_copies res3: pocket 2 co 14 residue 166-206, 36 ban sao >=15 nguyen tu nang va 41 ban sao khong gioi han kich thuoc; da them tieu chi vao cau (2026-12-02)",
    "C158": "doc tren RCSB: 36 entry, 6 bai bao, 4 tieu de TPX2 (30 entry): claim_checks_server_2026-12-02.md",
    "C159": "10 residue trung chinh xac voi cac residue chi cham ligand cua pocket 3 trong b1_copies; da sua cau thanh ligands that lie next to the ATP pocket (pocket 3 of the pocket analysis) (2026-12-02)",
    "C397": "da sua 'all of it' thanh 'nearly all of it' (2026-12-02)",
}
NOTRANS = set()


def basis(cid, sec, kind, text, cov, repnums):
    if cid in NOTRANS: return "not_verifiable"
    if cid in LIT_FULL: return "lit_fulltext"
    if cid in LIT_OK: return "lit_abstract"
    if cid in LIT_TRANS: return "lit_transcribed"
    if cid in CODE: return "code_consistent"
    if cid in cov: return "recomputed"
    if sec == "Introduction" and kind == "factual" and not text.startswith(("We ", "The models of", "This pocket")): return "lit_unchecked"
    toks = {x.rstrip(".").replace(",", "") for x in re.findall(r"\d[\d,]*\.?\d*", re.sub(r"\[\d+(,\d+)*\]", "", text))} - set("1 2 3 4 5 6 8 10".split())
    if toks and toks <= repnums: return "number_in_reports"
    return "own_design"


def main():
    cov, rep = {}, ""
    for f in sorted(glob.glob(str(M / "claim_checks_*.md"))):
        t = open(f, encoding="utf-8").read()
        rep += t + "\n"
        for m in set(re.findall(r"\bC\d{3}\b", t)): cov.setdefault(m, set()).add(Path(f).stem.replace("claim_checks_", "").replace("_2026-12-02", "") or "main")
    rep += open(M / "review_notes.md", encoding="utf-8").read()
    repnums = {x.rstrip(".").replace(",", "") for x in re.findall(r"\d[\d,]*\.?\d*", rep)}
    T = {}
    for l in open(M / "manuscript_tagged.md", encoding="utf-8").read().split("\n"):
        for m in re.finditer(r"\[claim:(C\d+)\]", l): T[m[1]] = re.sub(r"<[^>]+>", "", re.sub(r"\s*\[(claim|evidence):[^\]]*\]", "", l)).strip()
    rows = []
    for r in csv.DictReader(open(M / "claims.csv", encoding="utf-8")):
        i = r["claim_id"]
        b = basis(i, r["section"], r["claim_kind"], T[i], cov, repnums)
        rows.append([i, r["section"], r["claim_kind"], b, ";".join(sorted(cov.get(i, []))), NOTE.get(i, "")])
    return rows


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        assert basis("C999", "Methods", "method", "text with 7 and 99", {}, set()) == "own_design"
        assert basis("C999", "Results", "numeric", "value 0.101", {}, {"0.101"}) == "number_in_reports"
        assert basis("C999", "Results", "numeric", "x", {"C999": {"s16"}}, set()) == "recomputed"
        NOTRANS.add("C998"); assert basis("C998", "Results", "numeric", "x", {"C998": {"a"}}, set()) == "not_verifiable"; NOTRANS.discard("C998")
        print("selftest ok"); sys.exit(0)
    rows = main()
    with open(M / "claim_verification_2026-12-02.csv", "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["claim_id", "section", "claim_kind", "basis", "reports", "note"]); w.writerows(rows)
    import collections
    print(len(rows), dict(collections.Counter(r[3] for r in rows)))
