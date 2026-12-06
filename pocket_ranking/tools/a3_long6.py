"""GENERADO por long6_make.py desde a3_newlig_site.py; no sua tay. Doi tap protein: long6_common.py."""
"""A3: cac ligand drug-like KHONG co nhan lop Kincore ngoi trong hay NGOAI khe ATP (2026-12-01).

  python -I -X utf8 pocket_ranking/tools/a3_newlig_site.py [--selftest] [--limit N]

Cho ho A5 cua pocket_ranking/02_rules_label_2026-12-01.md: entry tai them o dataset_v2/structures_mut/
chi dung cho DO PHU (R4), nen ligand cua chung khong bao gio sinh positive. a2_newlig_check.py da liet ke
182 ma thanh phan dat R1 ma khong co nhan lop trong bang Kincore, nhung do la CHAN TREN: chua tinh tiep
xuc 4,0 A va chua biet chung ngoi o site nao. Script nay tinh tiep xuc that va doi chieu voi pocket ATP
cua giai doan B:

  - ngoi TRONG khe ATP  -> vo hai, residue do da la negative dung (khong phai distal site).
  - ngoi NGOAI khe ATP  -> ung vien positive BI BO SOT, phai bao de tac gia quyet.

Khong gan nhan, khong sua nhan: chi doc va ghi bang. 985 positive cua giai doan A khong bi cham.

Dung lai nguyen ven, khong dinh nghia lai:
  - R1 (ham druglike), tap ma ligand Kincore, cach dem nguyen tu nang: a2_newlig_check.py.
  - doc file, map chuoi sang UniProt (chain_map / sw_map / identity, nguong 0,9): preamble cua
    tools/c1_merge_typeIV58.py, qua a2.
  - nguong tiep xuc 4,0 A va mat na alt-loc "occ": R2 va col["keep"] cua tools/b3_labels.py.
  - pocket ATP: cot residues cua cac dong kind == "atp" trong pocket_ranking/results/b1_pockets_<date>.tsv
    (quy tac P2 cua 04_rules_pocket_2026-12-01.md). KHONG tu xac dinh lai pocket ATP.
  - tang T0/T1/T2/T3: dung nguyen nguong cua P3 (chong lap / <5 A / 5-10 A / >=10 A). "Distal" = T2 hoac T3.

Khac mot cho so voi contacts() cua b3_labels.py: residue tiep xuc tra ve theo label_seq_id chu khong theo
auth_seq_id, vi duong map sang UniProt (chain_map) an theo label_seq_id. Nguong, mat na alt-loc va cach
loc nguyen tu giu y nguyen.

shortcut: chi quet entry co accession (theo manifest hoac _struct_ref_seq) thuoc tap curate 44 protein,
nen ligand o entry cua protein khac (vi du 678 entry P00533 cua dot 2026-11-26) khong vao bang; nang cap
khi nao: neu sau nay tap curate doi thi chay lai, con so entry da quet duoc in ra de doi chieu.
shortcut: d_min do tren CHINH entry do giua nguyen tu nang cua ligand va nguyen tu nang cua cac residue
thuoc pocket ATP CO MAT trong chuoi do; chuoi khong co residue nao cua pocket ATP thi tang = "khong do
duoc" chu khong doan.

Du lieu ngoai (file cau truc): chi doc, khong bao gio chay hay import.
Ra: pocket_ranking/results/a3_newlig_site_<date>.tsv va a3_summary_<date>.txt
"""
import collections, csv, datetime, pathlib, re, sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from long6_common import MODE, N, patch_preamble   # ban sao long6: doi tap protein, xem long6_common.py
ROOT = HERE.parents[1]
DS = ROOT / "dataset_v2"
OUT = HERE.parent / "results_long6" / MODE

sys.path.insert(0, str(HERE))
_argv, sys.argv = sys.argv, ["a2"]      # b3_labels.py doc sys.argv[1] lam RULE alt-loc; de trong = "occ"
import a2_long6 as A2            # noqa: E402  (exec preamble cua c1 khi import)
sys.argv = _argv

G = A2.G
parse_atoms, read_cat = A2.parse_atoms, A2.read_cat
chain_map, sw_map, identity = G["chain_map"], G["sw_map"], G["identity"]
ONE, seqs, NOUNI, KEEP58 = G["ONE"], G["seqs"], set(G["NOUNI"]), G["KEEP58"]
LIGROWS = G["rows"]
R2 = 4.0 ** 2                           # nguong tiep xuc, y nhu b3_labels.py
RULE = "occ"
T1, T2 = 5.0, 10.0                      # nguong tang cua P3


def atp_pockets():
    """-> ({uniprot: tap vi tri UniProt cua pocket ATP}, ten file) tu giai doan B."""
    f = sorted(p for p in OUT.glob("b1_pockets_*.tsv")
               if re.fullmatch(r"b1_pockets_\d{4}-\d{2}-\d{2}\.tsv", p.name))[-1]
    out, gene = {}, {}
    for r in csv.DictReader(open(f, encoding="utf-8"), delimiter="\t"):
        gene[r["uniprot"]] = r["gene"]
        if r["kind"] == "atp":
            out[r["uniprot"]] = {int(x) for x in r["residues"].split(",") if x}
    return out, gene, f


def curated():
    """-> {accession: tap vi tri positive drug-like} cua tap curate 44 protein, doc tu bang nhan cua bai.
    Dung de tra loi cau hoi that: residue tiep xuc ligand nay DA la positive chua, hay dang bi goi la negative."""
    out = {}
    for r in csv.DictReader(open(DS / "c1_protein_labels_typeIV.tsv", encoding="utf-8"), delimiter="\t"):
        p = {int(x) for x in r["pos_drug"].split(",") if x}
        if p and r["uniprot"] in KEEP58:
            out[r["uniprot"]] = p
    return out


def ref_distal():
    """-> {accession: [tap residue cua tung pocket ref_distal]} tu giai doan B."""
    f = sorted(p for p in OUT.glob("b1_pockets_*.tsv")
               if re.fullmatch(r"b1_pockets_\d{4}-\d{2}-\d{2}\.tsv", p.name))[-1]
    out = collections.defaultdict(list)
    for r in csv.DictReader(open(f, encoding="utf-8"), delimiter="\t"):
        if r["kind"] == "ref_distal":
            out[r["uniprot"]].append({int(x) for x in r["residues"].split(",") if x})
    return out


def jac(a, b):
    return len(a & b) / len(a | b) if a or b else 0.0


def new_entries(keep):
    """-> {pdb id: (duong dan, accession cua manifest)} cua entry structures_mut/ (khong co trong
    structures/) ma manifest gan voi mot accession thuoc keep."""
    old = {p.name.split(".")[0] for p in (DS / "structures").glob("*.cif.gz")}
    acc = {}
    for r in csv.DictReader(open(DS / "structures_mut_manifest.tsv", encoding="utf-8"), delimiter="\t"):
        if r["status"] == "ok" and r["uniprot"] in keep:
            acc[r["id"]] = r["uniprot"]
    return {i: (DS / "structures_mut" / f"{i}.cif.gz", acc[i]) for i in sorted(acc)
            if i not in old and (DS / "structures_mut" / f"{i}.cif.gz").exists()}


def copies_nolabel(col, kin):
    """-> ({(chuoi, auth_seq, ma): [chi so nguyen tu]}, {ma: so nguyen tu nang lon nhat}) cho ban sao
    ligand dat R1 va KHONG co nhan lop trong bang Kincore. Cach dem y nhu a2_newlig_check.copies()."""
    idx = collections.defaultdict(list)
    for i in range(len(col["label_comp_id"])):
        if (col["group_PDB"][i] == "HETATM" and col["label_seq_id"][i] == "."
                and col["label_comp_id"][i] not in A2.WATER):
            idx[(col["auth_asym_id"][i], col["auth_seq_id"][i], col["label_comp_id"][i])].append(i)
    best = collections.Counter()
    for (_, _, code), ii in idx.items():
        best[code] = max(best[code], len(ii))
    keep = {k: v for k, v in idx.items() if k[2] not in kin and A2.druglike(k[2], best[k[2]])}
    return keep, best


def maps_for(path, col, accs, ligchains_e):
    """-> {(accession, chuoi): {label_seq_id: vi tri UniProt}}, dung nguyen quy tac map cua a1_curate_label."""
    refrows = read_cat(path, "_struct_ref_seq.")
    obs = collections.defaultdict(dict)
    for i in range(len(col["label_seq_id"])):
        if col["label_seq_id"][i] != ".":
            obs[col["auth_asym_id"][i]][int(col["label_seq_id"][i])] = col["label_comp_id"][i]
    out = {}
    for u in sorted(accs):
        for ch, res in sorted(obs.items()):
            lab = {s: (s, c) for s, c in res.items()}
            if u in NOUNI:
                cm = {s: s for s in res}
            else:
                cm = chain_map(refrows, ch, u)
                idv = identity(cm, lab, u)
                if idv is None or idv < 0.9:
                    if (ch, u) in ligchains_e:
                        letters = {s: ONE.get(c, "X") for s, c in res.items()}
                        cm2 = dict(sw_map("".join(letters.get(s, "X") for s in range(1, max(letters) + 1)),
                                          seqs[u])) if letters else {}
                        id2 = identity(cm2, lab, u)
                        cm = cm2 if id2 is not None and id2 >= 0.9 else {}
                    else:
                        cm = {}
            if cm:
                out[(u, ch)] = {s: cm[s] for s in res if s in cm and 0 < cm[s] <= len(seqs[u])}
    return out


def near(col, lig_i, prot_i):
    """-> (tap label_seq_id trong 4,0 A, khoang cach nho nhat) giua ligand va cac nguyen tu protein da cho.
    Mat na alt-loc RULE ap cho ca hai ben, y nhu contacts() cua b3_labels.py."""
    mask = col["keep"][RULE]
    li = [i for i in lig_i if mask[i]]
    pi = [i for i in prot_i if mask[i]]
    if not li or not pi:
        return set(), None
    d2 = ((col["xyz"][pi][:, None, :] - col["xyz"][li][None, :, :]) ** 2).sum(-1)
    close = d2.min(1) <= R2
    return ({int(col["label_seq_id"][i]) for i, c in zip(pi, close) if c}, float(np.sqrt(d2.min())))


def stratum(cu, atpset, d_atp):
    """Tang theo P3 cua 04_rules_pocket_2026-12-01.md. 'distal' = T2 hoac T3."""
    if not cu:
        return "khong tiep xuc protein"
    if cu & atpset:
        return "T0 (chong lap pocket ATP)"
    if d_atp is None:
        return "khong do duoc (chuoi khong co residue pocket ATP)"
    if d_atp < T1:
        return "T1 (< 5 A)"
    if d_atp < T2:
        return "T2 (5-10 A)"
    return "T3 (>= 10 A)"


def selftest():
    assert stratum(set(), {1}, 1.0) == "khong tiep xuc protein"
    assert stratum({1, 2}, {2, 3}, 99.0).startswith("T0")
    assert stratum({1}, {9}, None).startswith("khong do duoc")
    assert stratum({1}, {9}, 4.9).startswith("T1") and stratum({1}, {9}, 5.0).startswith("T2")
    assert stratum({1}, {9}, 9.99).startswith("T2") and stratum({1}, {9}, 10.0).startswith("T3")
    assert jac({1, 2}, {2, 3}) == 1 / 3 and jac(set(), set()) == 0.0
    atp, gene, f = atp_pockets()
    assert len(atp) == 44, len(atp)
    keep = curated()
    assert len(keep) == 44 and set(atp) == set(keep), (len(keep), len(set(atp) ^ set(keep)))
    assert sum(len(v) for v in keep.values()) == 985, sum(len(v) for v in keep.values())
    rd = ref_distal()
    assert sum(len(v) for v in rd.values()) == 119, sum(len(v) for v in rd.values())
    col = parse_atoms(sorted((DS / "structures").glob("*.cif.gz"))[0])   # mot entry bat ky, chi de kiem ham
    kin = A2.kincore_codes()
    cp, best = copies_nolabel(col, kin)
    assert all(k[2] not in kin for k in cp)
    prot = [i for i in range(len(col["label_seq_id"])) if col["label_seq_id"][i] != "."]
    anylig = [i for i in range(len(col["label_comp_id"]))
              if col["group_PDB"][i] == "HETATM" and col["label_seq_id"][i] == "."
              and col["label_comp_id"][i] not in A2.WATER]
    if anylig:
        s, d = near(col, anylig, prot)
        assert d is None or d >= 0
    print(f"selftest ok: nguong tang, 44 pocket ATP tu {f.name}, tap curate khop, ham tiep xuc chay")


def main(limit=None):
    atp, gene, pf = atp_pockets()
    keep = curated()
    rd = ref_distal()
    kin = A2.kincore_codes()
    ents = new_entries(keep)
    if limit:
        ents = {k: v for k, v in list(ents.items())[:limit]}
    ligchains = collections.defaultdict(set)
    for r in LIGROWS:
        ligchains[r["pdb"]].add((r["chain"], r["uniprot"]))
    print(f"{len(ents)} entry structures_mut/ co accession thuoc tap curate 44 protein; "
          f"pocket ATP tu {pf.name}; tap ma Kincore {len(kin)} ma", flush=True)

    rows, skipped, n_hit_entry = [], [], 0
    for n, (e, (path, man_acc)) in enumerate(ents.items()):
        try:
            col = parse_atoms(path)
        except (ValueError, KeyError, AssertionError) as ex:
            skipped.append((e, str(ex)[:60]))
            continue
        cp, best = copies_nolabel(col, kin)
        if not cp:
            continue
        n_hit_entry += 1
        refaccs = {r.get("pdbx_db_accession", "").split("-")[0] for r in read_cat(path, "_struct_ref_seq.")}
        accs = ({a for a in refaccs if a in keep} | {man_acc}) & set(keep)
        if not accs:
            skipped.append((e, "khong tim duoc accession thuoc tap curate"))
            continue
        cmaps = maps_for(path, col, accs, ligchains[e])
        prot_of_chain = collections.defaultdict(list)
        for i in range(len(col["label_seq_id"])):
            if col["label_seq_id"][i] != ".":
                prot_of_chain[col["auth_asym_id"][i]].append(i)
        for (ch, seq, code), lig_i in sorted(cp.items()):
            for u in sorted(accs):
                cm = cmaps.get((u, ch))
                if cm is None:
                    continue
                cl, _ = near(col, lig_i, prot_of_chain[ch])
                cu = {cm[s] for s in cl if s in cm}
                atp_i = [i for i in prot_of_chain[ch]
                         if int(col["label_seq_id"][i]) in cm and cm[int(col["label_seq_id"][i])] in atp[u]]
                _, d_atp = near(col, lig_i, atp_i)
                st = stratum(cu, atp[u], d_atp)
                bj = max((jac(cu, p) for p in rd.get(u, [])), default=0.0)
                rows.append({"stratum": st, "lig_code": code, "n_heavy": best[code], "uniprot": u,
                             "gene": gene.get(u, ""), "entry": e, "chain": ch, "lig_seq": seq,
                             "n_contact_uniprot": len(cu),
                             "n_in_atp": len(cu & atp[u]),
                             "f_in_atp": round(len(cu & atp[u]) / len(cu), 3) if cu else "",
                             "d_atp": "" if d_atp is None else round(d_atp, 2),
                             "n_already_positive": len(cu & keep[u]),
                             "f_already_positive": round(len(cu & keep[u]) / len(cu), 3) if cu else "",
                             "best_jaccard_ref_distal": round(bj, 3),
                             "residues": ",".join(str(x) for x in sorted(cu))})
        if n % 200 == 199:
            print(f"{n + 1} / {len(ents)} entry, {len(rows)} ban sao", flush=True)

    order = {"T3 (>= 10 A)": 0, "T2 (5-10 A)": 1, "T1 (< 5 A)": 2,
             "khong do duoc (chuoi khong co residue pocket ATP)": 3,
             "T0 (chong lap pocket ATP)": 4, "khong tiep xuc protein": 5}
    rows.sort(key=lambda r: (order.get(r["stratum"], 9), -r["n_heavy"], r["lig_code"], r["entry"]))
    OUT.mkdir(parents=True, exist_ok=True)
    today = datetime.date.today().isoformat()
    ft = OUT / f"a3_newlig_site_{today}.tsv"
    with open(ft, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()) if rows else ["stratum"], delimiter="\t")
        w.writeheader(); w.writerows(rows)

    by = collections.Counter(r["stratum"] for r in rows)
    lines = [f"A3: ligand drug-like khong co nhan lop Kincore - trong hay ngoai khe ATP ({today})",
             f"nguon: {len(ents)} entry structures_mut/ cua tap curate 44 protein; pocket ATP tu {pf.name}",
             f"entry co it nhat mot ban sao dat R1 va khong co nhan lop: {n_hit_entry}",
             f"tong ban sao ligand xet: {len(rows)}", "", "Phan tang theo P3:"]
    for k in sorted(by, key=lambda k: order.get(k, 9)):
        nin = sum(1 for r in rows if r["stratum"] == k and r["n_already_positive"] == 0)
        lines.append(f"  {k}: {by[k]} ban sao, trong do {nin} KHONG co residue nao da la positive")

    for tag, sel in (("NGOAI khe ATP (T2 hoac T3)", lambda r: r["stratum"].startswith(("T2", "T3"))),
                     ("chuoi khong co residue pocket ATP (domain khac?)", lambda r: r["stratum"].startswith("khong do duoc"))):
        miss = [r for r in rows if sel(r) and r["n_already_positive"] == 0]
        cc = collections.Counter(r["lig_code"] for r in miss)
        lines += ["", f"{tag}, va KHONG residue nao da la positive = ung vien bi bo sot: "
                      f"{len(miss)} ban sao, {len(cc)} ma thanh phan"]
        for c, k in cc.most_common(40):
            sub = [r for r in miss if r["lig_code"] == c]
            hv = max(r["n_heavy"] for r in sub)
            gs = sorted({r["gene"] for r in sub})
            nc = max(r["n_contact_uniprot"] for r in sub)
            bj = max(r["best_jaccard_ref_distal"] for r in sub)
            lines.append(f"  {c}  {k} ban sao, {hv} nguyen tu nang, toi da {nc} residue tiep xuc, "
                         f"Jaccard cao nhat voi ref_distal {bj}, protein: {','.join(gs[:8])}")
    lines += ["", f"{len(skipped)} entry bo qua: {skipped[:5]}",
              "KHONG gan nhan gi o day: 985 positive cua giai doan A khong bi cham, dataset_v2/ khong bi ghi.",
              f"Bang: {ft.relative_to(ROOT).as_posix()}"]
    fs = OUT / f"a3_summary_{today}.txt"
    fs.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        selftest()
    else:
        lim = int(sys.argv[sys.argv.index("--limit") + 1]) if "--limit" in sys.argv else None
        main(lim)
