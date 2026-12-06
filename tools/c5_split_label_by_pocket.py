"""C5: tach nhan Type IV cua MOT protein thanh "khe ATP" va "ngoai khe ATP".

Van de (do 2026-11-27, 17_mutation_pocket_test.md muc 5e): nhan Type IV la HOP
moi residue ma moi ligand giong thuoc cham, tren moi entry Kincore da chon. Mot
entry co the mang CA ligand allosteric LAN ligand khe ATP (AURKA 8C15: T4C o
residue 166-206 va T5L o 143-277), nen hai tui bi tron vao mot nhan, va mot model
chi tim ra khe ATP van duoc tinh dung mot phan.

QUAN TRONG, mot cach lam SAI da thu va bo: khong the xac dinh khe ATP tu
c1_ligand_positions_typeIV58.tsv. Bang do chi chua ligand Type IV, nen khe ATP
gan nhu khong co mat; nucleotide duy nhat cua AURKA trong bang la AMP o 178-199,
tuc nam trong tui ALLOSTERIC, va quy tac "tui nhieu nucleotide nhat la khe ATP"
cho ket qua NGUOC. Phai gom tui tren TOAN BO cau truc cua protein (tai bang
b9_fetch_by_uniprot.py), noi co ATP va ADP that o khe ATP.

Ba buoc, khong co tham so an:
  1. Gom moi ban sao ligand >= 15 nguyen tu trong MOI cau truc cua protein thanh
     tui: single-linkage tren do chong residue, Jaccard >= THR (0,5; xem 17_ muc
     5c vi sao khong phai 0,3). Dung lai ham cua b10_pocket_by_mutant.py.
  2. Tui nao chua NHIEU ban sao nucleotide nhat thi la KHE ATP (NUC khai duoi).
  3. Moi residue duong cua nhan c1 duoc gan vao: "atp" (chi thuoc tui khe ATP),
     "nonatp" (chi thuoc tui khac), "both", hoac "unassigned" (khong tui nao
     cham, vi nhan c1 lay ca ligand < 15 nguyen tu va ca chuoi b10 da bo).

  python -I -X utf8 tools/c5_split_label_by_pocket.py O14965 [nguong]

Ghi dataset_v2/c5_label_split_<ACC>_<ngay>.txt (bao cao) va
c5_label_nonatp_<ACC>_<ngay>.tsv (nhan moi, cung dinh dang c1 de train duoc).
KHONG sua file c1 nao.

shortcut: chi dung do chong residue, khong dung khoang cach 3D, nen hai tui ke
nhau ma khong chung residue van la hai tui; nang cap khi co cau truc apo
(15_application_story.md muc 3). Chay duoc cho protein da tai du cau truc; voi
protein chua tai, chay b9_fetch_by_uniprot.py truoc.
"""
import csv, datetime, pathlib, sys
from collections import Counter, defaultdict

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import b10_pocket_by_mutant as b10    # noqa: E402

V2 = HERE.parent / "dataset_v2"
LBL = V2 / "c1_protein_labels_typeIV58.tsv"
POS = V2 / "c1_ligand_positions_typeIV58.tsv"
ACC = (sys.argv[1] if len(sys.argv) > 1 else "O14965").upper()
THR = float(sys.argv[2]) if len(sys.argv) > 2 else 0.5
DAY = datetime.date.today().isoformat()

# Nucleotide va dong dang, ma ligand PDB. Khai bao truoc, khong suy tu du lieu.
NUC = {"ATP", "ADP", "AMP", "ANP", "ACP", "AGS", "ADN", "APC", "ATR",
       "GTP", "GDP", "GNP", "GSP", "AD9", "APR"}


def copies_of(acc):
    """Moi ban sao ligand >= MINAT nguyen tu trong moi cau truc cua acc."""
    seq = b10.uniprot_sequence(acc)
    files = sorted({p.name: p for d in b10.DIRS if d.exists()
                    for p in d.glob("*.cif.gz")}.values(), key=lambda p: p.name)
    out = []
    for p in files:
        cm = b10.chain_maps(p, acc)
        if not cm:
            continue
        at = b10.atoms(p)
        if not at:
            continue
        pdb = p.name.split(".")[0].upper()
        bych = defaultdict(list)
        for a in at:
            bych[a[2]].append(a)
        for ch, rr in bych.items():
            if ch not in cm:
                continue
            idv, n = b10.identity(rr, cm[ch], seq)
            if n < 30 or idv < 0.9:
                continue
            prot = [r for r in rr if r[0] == "ATOM"]
            ligs = defaultdict(list)
            for r in rr:
                if r[0] == "HETATM" and r[4] in (".", "?"):
                    ligs[(r[1], r[3])].append(r)
            for (code, _), la in ligs.items():
                if len(la) < b10.MINAT:
                    continue
                pos = b10.contacts(la, prot, cm[ch])
                if pos:
                    out.append({"pdb": pdb, "ch": ch, "code": code, "pos": pos})
    return out


def cluster(copies, thr=THR):
    par = list(range(len(copies)))

    def find(i):
        while par[i] != i:
            par[i] = par[par[i]]
            i = par[i]
        return i
    for i in range(len(copies)):
        for j in range(i + 1, len(copies)):
            if b10.jaccard(copies[i]["pos"], copies[j]["pos"]) >= thr:
                par[find(i)] = find(j)
    g = defaultdict(list)
    for i in range(len(copies)):
        g[find(i)].append(copies[i])
    return sorted(g.values(), key=len, reverse=True)


def atp_index(groups):
    """Tui co nhieu ban sao nucleotide nhat; None neu khong tui nao co."""
    n = [sum(1 for c in g if c["code"] in NUC) for g in groups]
    return n.index(max(n)) if max(n, default=0) > 0 else None


def classify(groups, ai, label):
    """Moi residue duong -> atp / nonatp / both / unassigned."""
    atp = set().union(*(c["pos"] for c in groups[ai])) if ai is not None else set()
    non = set()
    for k, g in enumerate(groups):
        if k != ai:
            non |= set().union(*(c["pos"] for c in g))
    out = {"atp": set(), "nonatp": set(), "both": set(), "unassigned": set()}
    for r in label:
        if r in atp and r in non:
            out["both"].add(r)
        elif r in atp:
            out["atp"].add(r)
        elif r in non:
            out["nonatp"].add(r)
        else:
            out["unassigned"].add(r)
    return out, atp, non


def selftest():
    assert b10.jaccard({1, 2, 3}, {2, 3, 4}) == 0.5
    cps = [{"code": "ATP", "pos": {10, 11, 12, 13}, "pdb": "X", "ch": "A"},
           {"code": "ADP", "pos": {10, 11, 12, 14}, "pdb": "Y", "ch": "A"},
           {"code": "DRG", "pos": {80, 81, 82, 83}, "pdb": "Z", "ch": "A"},
           {"code": "DRH", "pos": {80, 81, 82, 84}, "pdb": "W", "ch": "A"}]
    gs = cluster(cps)
    assert len(gs) == 2, gs
    ai = atp_index(gs)
    assert ai is not None and {c["code"] for c in gs[ai]} == {"ATP", "ADP"}
    c, atp, non = classify(gs, ai, {10, 80, 13, 84, 500})
    assert c["atp"] == {10, 13} and c["nonatp"] == {80, 84}, c
    assert c["unassigned"] == {500} and not c["both"], c
    # khong co nucleotide -> khong tui nao la khe ATP
    gs2 = cluster(cps[2:])
    assert atp_index(gs2) is None
    c2, a2, n2 = classify(gs2, None, {80, 84})
    assert c2["nonatp"] == {80, 84} and not c2["atp"]
    print("selftest ok")


def main():
    selftest()
    lab = {r["uniprot"]: r for r in csv.DictReader(open(LBL, encoding="utf-8"),
                                                   delimiter="\t")}
    if ACC not in lab:
        raise SystemExit(f"{ACC} khong co trong {LBL.name}")
    r = lab[ACC]
    label = {int(x) for x in r["pos"].split(",") if x}
    label_drug = {int(x) for x in r["pos_drug"].split(",") if x}

    cps = copies_of(ACC)
    if not cps:
        raise SystemExit(f"{ACC}: khong co ban sao ligand nao; chay "
                         f"b9_fetch_by_uniprot.py {ACC} truoc")
    gs = cluster(cps)
    ai = atp_index(gs)
    cl, atp, non = classify(gs, ai, label)
    cld, _, _ = classify(gs, ai, label_drug)

    L = [f"C5 tach nhan Type IV theo tui: {ACC} ({r['gene']}), nguong Jaccard "
         f"{THR}, {DAY}.",
         f"gom tui tren TOAN BO cau truc ({len({c['pdb'] for c in cps})} entry, "
         f"{len(cps)} ban sao ligand >= {b10.MINAT} nguyen tu), khong phai tren "
         f"bang Type IV.",
         f"nucleotide khai bao: {','.join(sorted(NUC))}",
         "",
         f"{'tui':>3s} {'khe_ATP':>7s} {'copy':>5s} {'entry':>5s} {'ligand':>6s} "
         f"{'nucl':>4s} {'n_res':>5s} {'dai':>9s}  ligand nhieu nhat"]
    for k, g in enumerate(gs):
        if len(g) < 2:
            continue
        ap = sorted(set().union(*(c["pos"] for c in g)))
        cnt = Counter(c["code"] for c in g)
        L.append(f"{k+1:>3d} {'CO' if k == ai else '-':>7s} {len(g):>5d} "
                 f"{len({c['pdb'] for c in g}):>5d} {len(cnt):>6d} "
                 f"{sum(1 for c in g if c['code'] in NUC):>4d} {len(ap):>5d} "
                 f"{str(ap[0])+'-'+str(ap[-1]):>9s}  "
                 + ", ".join(f'{c}x{n}' for c, n in cnt.most_common(6)))
    L += ["",
          "nhan c1 phan theo TUNG tui (mot residue co the thuoc nhieu tui):",
          f"{'tui':>3s} {'khe_ATP':>7s} {'n_res_tui':>9s} {'trong_nhan':>10s} "
          f"{'ngoai_nhan':>10s}  residue cua tui NAM TRONG nhan"]
    for k, g in enumerate(gs):
        if len(g) < 2:
            continue
        ap = set().union(*(c["pos"] for c in g))
        inl = sorted(ap & label)
        L.append(f"{k+1:>3d} {'CO' if k == ai else '-':>7s} {len(ap):>9d} "
                 f"{len(inl):>10d} {len(ap)-len(inl):>10d}  "
                 + ",".join(map(str, inl)))
    L += ["",
          f"nhan c1 cua {r['gene']}: {len(label)} residue duong "
          f"({len(label_drug)} tu ligand giong thuoc)",
          f"{'nhom':>11s} {'pos':>4s} {'pos_drug':>8s}"]
    for k in ("nonatp", "atp", "both", "unassigned"):
        L.append(f"{k:>11s} {len(cl[k]):>4d} {len(cld[k]):>8d}")
    L += ["",
          "ngoai khe ATP (nhan moi): " + ",".join(map(str, sorted(cl["nonatp"]))),
          "khe ATP (bo khoi nhan)  : " + ",".join(map(str, sorted(cl["atp"]))),
          "ca hai tui              : " + ",".join(map(str, sorted(cl["both"]))),
          "khong tui nao cham      : " + ",".join(map(str, sorted(cl["unassigned"])))]
    txt = V2 / f"c5_label_split_{ACC}_{DAY}.txt"
    txt.write_text("\n".join(L) + "\n", encoding="utf-8")

    out = V2 / f"c5_label_nonatp_{ACC}_{DAY}.tsv"
    with open(out, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["uniprot", "gene", "length", "seq_source", "n_pos_old",
                    "n_pos_nonatp", "n_pos_atp", "n_pos_both", "n_pos_unassigned",
                    "pos", "pos_drug", "sequence"])
        keep = sorted(cl["nonatp"] | cl["both"] | cl["unassigned"])
        keepd = sorted(cld["nonatp"] | cld["both"] | cld["unassigned"])
        w.writerow([ACC, r["gene"], r["length"], r["seq_source"], len(label),
                    len(cl["nonatp"]), len(cl["atp"]), len(cl["both"]),
                    len(cl["unassigned"]), ",".join(map(str, keep)),
                    ",".join(map(str, keepd)), r["sequence"]])
    print("\n".join(L))
    print(f"\nda ghi: {txt.name}, {out.name}")
    print("LUU Y: cot pos cua file nhan moi GIU ca 'both' va 'unassigned'; "
          "chi bo cac residue chi thuoc tui khe ATP.")


if __name__ == "__main__":
    main()
