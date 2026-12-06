"""Kiem lai nhan (muc 2.1-2.2, Table 1-2): dem lai tu dataset_v2 va pocket_ranking/results, viet doc lap voi tools/c4_split_human58.py.
Chay: python claim_checks_labels_2026-12-02.py [--selftest]. Chi doc; khong ghi claims.csv."""
import csv, sys
from collections import defaultdict
from pathlib import Path

B = Path(__file__).resolve().parents[2]
DS = B / "dataset_v2"
RS = B / "pocket_ranking" / "results"


def tsv(p):
    return list(csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"))


def packing(items, nbins, key):
    """items (id, a, b); greedy: sorted by key, each to the bin with the least (a, b, index)."""
    st = [[0, 0, []] for _ in range(nbins)]
    for cid, a, b in sorted(items, key=key):
        j = min(range(nbins), key=lambda k: (st[k][0], st[k][1], k))
        st[j][0] += a
        st[j][1] += b
        st[j][2].append(cid)
    return st


def main():
    L, bad = [], [0]

    def chk(name, got, exp):
        ok = str(got) == str(exp)
        bad[0] += not ok
        L.append(f"| {name} | {got} | {exp} | {'ok' if ok else 'KHAC'} |")

    prot = tsv(DS / "c1_protein_labels_typeIV58.tsv")
    lig = tsv(DS / "c1_ligand_positions_typeIV58.tsv")
    ids = {r["uniprot"] for r in prot}

    def part(rows):
        pos = set()
        for r in rows:
            pos |= {(r["uniprot"], int(x)) for x in r["positions"].split(",") if x}
        return len({r["pdb"] for r in rows}), len(rows), len({r["uniprot"] for r in rows}), len(pos), pos

    allr = part(lig)
    drug = part([r for r in lig if r["drug_like"] == "1"])
    oth = part([r for r in lig if r["drug_like"] != "1"])
    chk("1A todos: entries, rows, proteins, positives", allr[:4], (445, 862, 58, 1295))
    chk("1A drug-like", drug[:4], (403, 659, 44, 985))
    chk("1A other: entries, rows, proteins", oth[:3], (81, 203, 21))
    chk("1A positive chi qua ligand khac", len(allr[4] - drug[4]), 310)
    chk("so ma ligand khac nhau, tat ca ligand (363 trong file dem, khong co trong bai)", len({r["lig_code"] for r in lig}), 363)
    chk("tong entries hai loai (> 445)", drug[0] + oth[0], 484)
    chk("protein khong co ligand drug-like", 58 - drug[2], 14)

    tot = sum(int(r["length"]) for r in prot)
    chk("1B tong residue 58 protein", tot, 35188)
    chk("1B negative = 35188 - 1295", tot - 1295, 33893)
    chk("1B ty le duong", f"{1295 / tot:.2%}", "3.68%")
    chk("so protein > 1022", sum(int(r["length"]) > 1022 for r in prot), 4)
    chk("protein dai nhat, ngan nhat", (max(int(r["length"]) for r in prot), min(int(r["length"]) for r in prot)), (1132, 298))

    a1 = [r for r in tsv(RS / "a1_label_states_2026-12-01_pdbfull_res3.tsv") if r["in_curated"] == "1"]
    s = lambda k: sum(int(r[k]) for r in a1)
    chk("1B 5 trang thai: protein, cum", (len(a1), len({r["cluster"] for r in a1})), (44, 35))
    chk("1B 5 trang thai: residue", s("length"), 25673)
    chk("1B pos, neg, A, B, C", (s("n_pos"), s("n_neg"), s("n_unknown_a"), s("n_unknown_b"), s("n_unknown_c")), (984, 17699, 221, 6555, 214))
    chk("5 trang thai cong lai = residue", s("n_pos") + s("n_neg") + s("n_unknown_a") + s("n_unknown_b") + s("n_unknown_c"), 25673)
    chk("unknown tong (C456)", s("n_unknown_a") + s("n_unknown_b") + s("n_unknown_c"), 6990)
    sc = s("n_pos") + s("n_neg")
    chk("residue duoc cham, ty le duong", (sc, f"{s('n_pos') / sc:.2%}"), (18683, "5.27%"))
    chk("44 protein = protein co positive drug-like", {r["uniprot"] for r in a1}, {r["uniprot"] for r in prot if int(r["n_pos_drug"]) > 0})
    a1pos = set()
    for r in a1:
        a1pos |= {(r["uniprot"], int(x)) for x in r["pos"].split(",") if x}
    L.append(f"| thong tin: positive drug-like (985) khac positive 5 trang thai (984) | chi o drug-like {sorted(drug[4] - a1pos)}; chi o 5 trang thai {sorted(a1pos - drug[4])} | | thong tin |")

    par = {u: u for u in ids}

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    for ln in open(DS / "mmseqs_hits_fullrule_117.tsv", encoding="utf-8").read().splitlines():
        q, t, idn, _, qc, tc = ln.split("\t")
        if float(idn) >= .30 and float(qc) >= .8 and float(tc) >= .8 and q in par and t in par:
            par[f(q)] = f(t)
    cl = defaultdict(list)
    for r in prot:
        cl[f(r["uniprot"])].append(r)
    sizes = sorted((len(v) for v in cl.values()), reverse=True)
    chk("cum: so cum, don le, lon nhat", (len(cl), sizes.count(1), sizes[0]), (45, 39, 9))
    big = max(cl.values(), key=len)
    bp = sum(int(r["n_pos"]) for r in big)
    chk("cum lon nhat: positives, ty le", (bp, f"{bp / 1295:.1%}"), (524, "40.5%"))
    info = {k: (sum(int(r["n_pos"]) for r in v), len(v)) for k, v in cl.items()}
    ordered = sorted(cl, key=lambda k: (-len(cl[k]), cl[k][0]["uniprot"]))
    hid = {k: f"H{i:03d}" for i, k in enumerate(ordered, 1)}
    outer = packing([(k, *info[k]) for k in cl], 5, lambda x: (-x[1], -x[2], hid[x[0]]))
    fold = {k: j for j, b in enumerate(outer) for k in b[2]}
    exp = {0: (1, 9, 3375, 524), 1: (6, 7, 4946, 193), 2: (12, 13, 7517, 193), 3: (13, 14, 7967, 193), 4: (13, 15, 11383, 192)}
    for j in range(5):
        ms = [r for k in cl if fold[k] == j for r in cl[k]]
        chk(f"Table 2 fold {j}: cum, protein, residue, positive", (len(outer[j][2]), len(ms), sum(int(r["length"]) for r in ms), sum(int(r["n_pos"]) for r in ms)), exp[j])
    chk("Table 2 tong ty le duong", f"{1295 / 35188:.3f}", "0.037")
    vals = []
    for j in range(5):
        pool = [k for k in cl if fold[k] != j]
        pp = sum(info[k][0] for k in pool)
        pr = sum(info[k][1] for k in pool)
        # inner bins: balance proteins first, then positives; state = [proteins, positives, ids]
        inner = packing([(k, info[k][1], info[k][0]) for k in pool], 5, lambda x: (-x[1], -x[2], hid[x[0]]))
        v = min(range(5), key=lambda i: (abs(inner[i][1] - .2 * pp) / pp + abs(inner[i][0] - .2 * pr) / pr, i))
        vals.append((inner[v][0], inner[v][1]))
    exp_v = [(10, 140), (10, 149), (9, 220), (8, 217), (8, 284)]
    for j, v in enumerate(vals):
        chk(f"Table 2 fold {j}: validation (protein, positive)", v, exp_v[j])
    chk("C121 validation: protein 8-10, positive 140-284", (min(v[0] for v in vals), max(v[0] for v in vals), min(v[1] for v in vals), max(v[1] for v in vals)), (8, 10, 140, 284))
    sp = {r["uniprot"]: r for r in tsv(DS / "c4_split_k5_human58.tsv")}
    chk("fold tinh lai = file c4_split_k5_human58", all(int(sp[r["uniprot"]]["outer_fold"]) == fold[k] for k in cl for r in cl[k]), True)
    p68 = tsv(DS / "c1_protein_labels_typeIV.tsv")
    cut = [r for r in p68 if int(r["length"]) > 1132]
    chk("C122 68 protein; 10 protein dai: so, ngan nhat, dai nhat, residue, positive", (len(p68), len(cut), min(int(r["length"]) for r in cut), max(int(r["length"]) for r in cut), sum(int(r["length"]) for r in cut), sum(int(r["n_pos"]) for r in cut)), (68, 10, 1161, 1711, 13569, 178))
    q = tsv(RS / "a4_quality_2026-12-01.tsv")
    nf = defaultdict(int)
    for r in q:
        nf[r["folder"]] += 1
    chk("C039, C455 entry: 835 + 3609 = 4444", (nf["structures"], nf["structures_mut"], len(q)), (835, 3609, 4444))
    chk("C455 entry dat do phan giai <= 3.0 A (X-ray, cryo-EM)", sum(("NMR" not in r["method"]) and r["resolution"] not in ("", "NA") and float(r["resolution"]) <= 3.0 for r in q), 4077)
    res = {r["id"]: r["resolution"] for r in q}
    L.append(f"| thong tin: 985 (Table 1A, drug-like) tru 984 (Table 1B) | residue P54646 24 chi tiep xuc ligand trong 4CFE; 4CFE co do phan giai {res.get('4CFE')} A, qua nguong 3.0 A cua R10 | | thong tin |")
    txt = (DS / "c1_validation_typeIV58_2026-11-26.txt").read_text(encoding="utf-8")
    for needle in ["6502", "6494", "0.12%", "chains 583", "'alignment': 20", "'deposited': 563"]:
        chk(f"c1_validation co '{needle}'", needle in txt, True)
    rep = ["# Kiem lai nhan (muc 2.1-2.2, Table 1-2) – 2026-12-02", "",
           "Dem lai tu `dataset_v2/c1_ligand_positions_typeIV58.tsv`, `c1_protein_labels_typeIV58.tsv`, `mmseqs_hits_fullrule_117.tsv` (cum bang single linkage, fold bang gom tham lam theo mo ta trong bai, viet lai khong chep tools/c4_split_human58.py) va `pocket_ranking/results/a1_label_states_2026-12-01_pdbfull_res3.tsv` (nhan 5 trang thai).", "",
           "| Muc | Tinh lai | Trong bai | Ket qua |", "|---|---|---|---|"] + L + ["", f"Tong: {len(L)} dong, {bad[0]} khac."]
    return rep, bad[0]


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        st = packing([("a", 5, 1), ("b", 3, 1), ("c", 3, 1)], 2, lambda x: (-x[1], -x[2], x[0]))
        assert [b[2] for b in st] == [["a"], ["b", "c"]]
        print("selftest ok")
        sys.exit(0)
    rep, nbad = main()
    out = Path(__file__).resolve().parents[1] / "claim_checks_labels_2026-12-02.md"
    out.write_text("\n".join(rep) + "\n", encoding="utf-8")
    print("\n".join(rep[5:]))
