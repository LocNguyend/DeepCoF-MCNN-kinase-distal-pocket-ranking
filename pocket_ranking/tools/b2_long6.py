"""GENERADO por long6_make.py desde b2_atp_core.py; no sua tay. Doi tap protein: long6_common.py."""
"""B2: tach rieng RESIDUE NEN CUA KHE ATP (atp_core) tung protein ra mot bang, de giai doan C dung.

  python -I -X utf8 pocket_ranking/tools/b2_atp_core.py [--selftest]

Thi hanh dung muc A2 cua pocket_ranking/04_rules_pocket_2026-12-01.md: atp_core = residue duoc tiep xuc
boi cac ban sao NUCLEOTIDE nam trong tui ATP, giu residue co mat o >= frac cac ban sao do; neu tui ATP
khong co ban sao nucleotide nao thi dung cac ban sao lop ATP cua Kincore trong tui do.

Khong doc lai cau truc: moi thu can thiet da co trong pocket_ranking/results/b1_copies_<date>.tsv
(mot dong moi ban sao, kem pocket_id va cac vi tri UniProt) va b1_pockets_<date>.tsv (kind = atp).
Vi vay day la phep tinh lai, khong phai chay lai b1.

Ra: pocket_ranking/results/b2_atp_core_<date>.tsv — mot dong moi (protein, frac), cot residues.
"""
import collections, csv, pathlib, sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from long6_common import MODE, N, patch_preamble   # ban sao long6: doi tap protein, xem long6_common.py
OUT = HERE.parent / "results_long6" / MODE
NUC = set("ATP ADP AMP ANP ACP AGS APC ATR ADX GTP GDP GNP GSP".split())
ATPTY = {"Type1", "Type1.5_Back", "Type1.5_Front", "Type2", "ATPlike"}
FRACS = (0.25, 0.5, 0.75)          # 0,25 la nguong chinh (muc A2)


def core(rows, frac):
    """rows = cac ban sao cua MOT tui ATP -> (tap residue nen, so ban sao dung)."""
    for sel in (lambda r: r["code"] in NUC, lambda r: r["ltype"] in ATPTY):
        mem = [r for r in rows if sel(r)]
        if mem:
            cnt = collections.Counter()
            for r in mem:
                cnt.update(int(x) for x in r["positions"].split(",") if x)
            return {q for q, k in cnt.items() if k >= frac * len(mem)}, len(mem)
    return set(), 0


def selftest():
    rows = [dict(code="ADP", ltype="Type1", positions="1,2,3"),
            dict(code="ATP", ltype="Type1", positions="1,2,9"),
            dict(code="XYZ", ltype="Type1", positions="50,51")]
    assert core(rows, 0.75) == ({1, 2}, 2), core(rows, 0.75)        # 3 va 9 chi o 1/2 ban sao nucleotide, duoi 75%
    assert core(rows, 0.5) == ({1, 2, 3, 9}, 2)                      # 1/2 = 50% thi dat nguong 50%
    assert core(rows, 0.25) == ({1, 2, 3, 9}, 2)
    only = [dict(code="XYZ", ltype="Type2", positions="7,8")]
    assert core(only, 0.5) == ({7, 8}, 1)                            # khong co nucleotide -> dung lop ATP
    assert core([dict(code="X", ltype="Allosteric", positions="1")], 0.5) == (set(), 0)
    print("selftest ok: atp_core theo A2 (nucleotide truoc, roi lop ATP, nguong dong thuan)")


def main():
    cop = max(OUT.glob("b1_copies_*.tsv"), key=lambda p: len(p.name) if "only" not in p.name and "limit" not in p.name else 0)
    pok = cop.with_name(cop.name.replace("b1_copies_", "b1_pockets_"))
    date = cop.stem.replace("b1_copies_", "")
    atp = {r["uniprot"]: r["pocket_id"] for r in csv.DictReader(open(pok, encoding="utf-8"), delimiter="\t") if r["kind"] == "atp"}
    by_pocket = collections.defaultdict(list)
    for r in csv.DictReader(open(cop, encoding="utf-8"), delimiter="\t"):
        by_pocket[r["pocket_id"]].append(r)
    recs = []
    for u in sorted(atp):
        for frac in FRACS:
            res, n = core(by_pocket[atp[u]], frac)
            recs.append(dict(uniprot=u, pocket_id=atp[u], frac=frac, n_copies=n, n_res=len(res),
                             residues=",".join(map(str, sorted(res)))))
    f = OUT / f"b2_atp_core_{date}.tsv"
    with open(f, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(recs[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(recs)
    for frac in FRACS:
        s = [r["n_res"] for r in recs if r["frac"] == frac]
        print(f"frac {frac}: {len(s)} protein, residue nen trung binh {sum(s) / len(s):.1f}, nho nhat {min(s)}, lon nhat {max(s)}")
    print(f"nguon: {cop.name} + {pok.name}; bang: {f.relative_to(HERE.parents[1]).as_posix()}")


if __name__ == "__main__":
    selftest() if "--selftest" in sys.argv else main()
