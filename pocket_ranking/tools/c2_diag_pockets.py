"""C2: chan doan - pocket hang 1 cua moi phuong phap nam o dau? (sau khi giai doan C cho T3 = 0,000)

CHAY TREN SERVER:
  cd C:/jupyter/Luck/ATPbinding-botlz/boltz_e0
  python -I -X utf8 pocket_ranking_in/c2_diag_pockets.py > pocket_ranking_in/diag.log 2>&1

Chi DOC. Khong gan nhan, khong sua file nao cua experiments/ hay dataset_v2/.
Dung lai read_apo / read_reference / unpack cua pocket_ranking_in/c1_pocket_ranking.py, khong viet lai.

Ba so cho moi phuong phap, tinh tren pocket HANG 1 cua tung kinase:
  - plDDT trung binh cua residue trong pocket (so voi plDDT trung binh ca chuoi): pocket roi vao
    vung trat tu hay vung vo dinh hinh cua cau truc apo Boltz-2?
  - khoang cach tam pocket toi tam residue nen khe ATP;
  - de so sanh: cung hai so do cho reference distal pocket.
"""
import collections, csv, pathlib, statistics, sys

import numpy as np

sys.path.insert(0, "pocket_ranking_in")
import c1_pocket_ranking as C


def plddt(u):
    with np.load(C.ROOT / "experiments/apo/plddt" / f"{u}.npz") as z:
        return z[z.files[0]]


def cen(coords, res):
    v = [x for q in res for x in coords.get(q, [])]
    return np.array(v).mean(0) if v else None


def main():
    refs, atp, unk, clu, length = C.read_reference()
    prot = sorted(refs)
    coords = {u: C.read_apo(u) for u in prot}
    pl = {u: plddt(u) for u in prot}
    get = lambda u, res: [float(pl[u][q - 1]) for q in res if 0 < q <= len(pl[u])]

    f = max(C.OUTD.glob("c1_pockets_*.tsv"), key=lambda p: p.name)
    rows = list(csv.DictReader(open(f, encoding="utf-8"), delimiter="\t"))
    print(f"doc {f.name}: {len(rows)} dong; {len(prot)} protein")
    print(f"plDDT trung binh ca chuoi: {statistics.mean(statistics.mean(pl[u]) for u in prot):.3f}")

    ref_pl, ref_d = [], []
    for u in prot:
        c = cen(coords[u], atp[u])
        for r in refs[u]:
            if r["stratum"] in ("T1", "T2", "T3"):
                ref_pl += get(u, r["res"])
                b = cen(coords[u], r["res"])
                if c is not None and b is not None:
                    ref_d.append(float(np.linalg.norm(b - c)))
    print(f"reference distal pocket: plDDT {statistics.mean(ref_pl):.3f}, "
          f"khoang cach tam toi nen khe ATP {statistics.mean(ref_d):.1f} A (trung vi {statistics.median(ref_d):.1f})")
    print()
    print("| Phuong phap | n kinase | residue/pocket | plDDT pocket hang 1 | d toi nen ATP (A) | pocket co plDDT < 0,5 |")
    print("|---|---:|---:|---:|---:|---:|")
    for m in dict.fromkeys(r["method"] for r in rows):
        P, D, N, low = [], [], [], 0
        for r in rows:
            if r["method"] != m or r["rank"] != "1":
                continue
            u = r["uniprot"]
            res = {int(x) for x in r["residues"].split(",") if x}
            v = get(u, res)
            if not v:
                continue
            P.append(statistics.mean(v)); N.append(len(res)); low += int(statistics.mean(v) < 0.5)
            a, b = cen(coords[u], atp[u]), cen(coords[u], res)
            if a is not None and b is not None:
                D.append(float(np.linalg.norm(b - a)))
        if P:
            print(f"| {m} | {len(P)} | {statistics.mean(N):.1f} | {statistics.mean(P):.3f} | "
                  f"{statistics.mean(D):.1f} | {low}/{len(P)} |")


if __name__ == "__main__":
    main()
