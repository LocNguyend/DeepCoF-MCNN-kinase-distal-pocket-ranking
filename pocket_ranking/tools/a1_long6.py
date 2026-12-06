"""GENERADO por long6_make.py desde a1_curate_label.py; no sua tay. Doi tap protein: long6_common.py."""
"""A1 (giai doan A buoc 1 cua pocket_ranking/01_revision_plan.md): nhan BA TRANG THAI cho
huong pocket ranking, thi hanh dung R1 den R7 cua pocket_ranking/02_rules_label_2026-12-01.md
(viet truoc khi chay, 2026-12-01).

  python -I -X utf8 pocket_ranking/tools/a1_curate_label.py [--selftest]

  R2 positive    : residue trong 4,0 A cua >=1 ligand Allosteric DRUG-LIKE (R1).
  R3 unknown-A   : residue trong 4,0 A cua ligand Allosteric KHONG drug-like, va khong phai positive.
  R4 unknown-B   : residue KHONG duoc map tu bat ky chuoi quan sat duoc nao trong cac entry co san.
  R5 negative    : con lai (duoc resolve, chua bao gio trong 4,0 A cua ligand Allosteric nao).
  R7 tap curate  : protein co >=1 positive theo R2.
  R9 unknown-C   : residue dang negative ma trong 4,0 A cua ligand DRUG-LIKE khong co nhan lop Kincore,
                   o ngoai khe ATP (tang khac T0 trong bang a3) — phu luc A8 cua 02_rules_label.

Khong dinh nghia lai gi: R1 (ham drug), cach doc file va cach map sang UniProt dung lai nguyen
preamble cua tools/c1_merge_typeIV58.py (ban than no exec preamble cua tools/b3_labels.py), cat
TRUOC dong "P = {}" nen khong chay phan ghi file cua c1 — dataset_v2/ khong bi sua.

positive va unknown-A doc tu dataset_v2/c1_ligand_positions_typeIV58.tsv (mot dong moi ban sao
ligand, co co drug_like va cac vi tri UniProt), nen khong can doc lai cau truc cho hai trang thai
nay; chi unknown-B (do phu cau truc) la phep tinh moi, va do la phan ton thoi gian (835 entry).

Do phu (R4): voi moi entry co trong dataset_v2/structures/ ma b3_ligand_contacts.tsv gan voi
protein (ca Type3 lan Allosteric, status ok), lay MOI chuoi polymer quan sat duoc cua entry do:
  - chuoi CO ligand row cua protein: xu ly y nhu c1 (alignment nguoi gui, neu identity < 0,9 thi
    Smith-Waterman du phong, duoi 0,9 nua thi bo),
  - chuoi KHAC (vi du doi tac trong phuc hop): chi nhan khi alignment nguoi gui map sang accession
    nay VA identity >= 0,9; KHONG chay Smith-Waterman du phong.
shortcut: khong SW cho chuoi khong co ligand row, vi SW cuc bo mot chuoi doi tac len chuoi kinase
co the trung 10 residue roi vuot nguong 0,9 va tao do phu gia; nang cap khi nao: neu can do phu
day hon thi doi sang so sanh ca chuoi co dinh danh UniProt trong _struct_ref_seq.
shortcut (da ghi o 02_rules_label): do phu chi tinh tren entry co san trong folder, nen unknown-B
la CHAN TREN cua vung thuc su chua resolve.

Du lieu ngoai (file cau truc): chi doc, khong bao gio chay hay import.
Ra: pocket_ranking/results/a1_label_states_<date>.tsv va a1_summary_<date>.txt
"""
import collections, csv, datetime, pathlib, sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from long6_common import MODE, N, patch_preamble   # ban sao long6: doi tap protein, xem long6_common.py
ROOT = HERE.parents[1]
OLD = ROOT / "tools"
DS = ROOT / "dataset_v2"
OUT = HERE.parent / "results_long6" / MODE
C1 = OLD / "c1_merge_typeIV58.py"

# ---- dung lai preamble cua c1 (ham + bang + rows + drug + seqs), cat truoc phan ghi file
_src = patch_preamble(C1.read_text(encoding="utf-8").split("\nP = {}")[0])
G = {"__file__": str(C1), "__name__": "c1_preamble", "__builtins__": __builtins__}
_argv, sys.argv = sys.argv, ["c1"]   # b3_labels.py doc sys.argv[1] lam RULE alt-loc; de trong = "occ", dung nhu nhan da cong bo
exec(compile(_src, str(C1), "exec"), G)
sys.argv = _argv
parse_atoms, read_cat, chain_map, sw_map, identity = (G[n] for n in ("parse_atoms", "read_cat", "chain_map", "sw_map", "identity"))
ONE, drug, seqs, NOUNI, KEEP58 = G["ONE"], G["drug"], G["seqs"], set(G["NOUNI"]), G["KEEP58"]
LIGROWS = G["rows"]          # cac dong ligand Allosteric, human, 58 protein, status ok, >=1 contact
assert len(KEEP58) == N and len(seqs) == N, (len(KEEP58), len(seqs))


def states(cov, pos_all, pos_drug, length, unk_c_cand=()):
    """R2 den R5 + R9 -> (positive, unknown-A, unknown-B, unknown-C, negative), nam tap roi nhau, hop lai = 1..length."""
    allres = set(range(1, length + 1))
    pos = set(pos_drug)
    unk_a = set(pos_all) - pos
    unk_b = allres - set(cov) - pos - unk_a          # residue co ligand thi da duoc nhin thay, khong the la unknown-B
    neg = allres - pos - unk_a - unk_b
    unk_c = neg & set(unk_c_cand)                    # R9: chi an vao negative, khong cham positive/unknown-A/unknown-B
    neg -= unk_c
    assert pos | unk_a | unk_b | unk_c | neg == allres
    assert not (pos & unk_a) and not (pos & unk_b) and not (unk_a & unk_b) and not (unk_c & (pos | unk_a | unk_b)) and not (neg & (pos | unk_a | unk_b | unk_c))
    return pos, unk_a, unk_b, unk_c, neg


def unknown_c():
    """R9 (phu luc A8 cua 02_rules_label): bang a3 -> {accession: vi tri UniProt} cua cac ban sao ligand
    drug-like khong co nhan lop Kincore, CHI cac tang khac T0 (T0 = ligand ngoi trong khe ATP, negative
    theo thiet ke cua nhan vi tri)."""
    f = max(OUT.glob("a3_newlig_site_*.tsv"), key=lambda p: p.name)
    cand, n_copy = collections.defaultdict(set), 0
    for r in csv.DictReader(open(f, encoding="utf-8"), delimiter="\t"):
        if r["stratum"].startswith("T0"):
            continue
        n_copy += 1
        cand[r["uniprot"]] |= {int(x) for x in r["residues"].split(",") if x}
    return dict(cand), f, n_copy


def usable_entries(maxres):
    """R10 (phu luc A9): id cua cac entry doc duoc do phan giai va <= maxres. maxres None = tat R10."""
    if maxres is None:
        return None
    f = max(OUT.glob("a4_quality_*.tsv"), key=lambda p: p.name)
    ok, tot = set(), 0
    for r in csv.DictReader(open(f, encoding="utf-8"), delimiter="\t"):
        tot += 1
        if r["resolution"] and float(r["resolution"]) <= maxres:
            ok.add(r["id"])
    return ok, f, tot


def ligand_positions(usable=None):
    """dataset_v2/c1_ligand_positions_typeIV58.tsv -> pos_all, pos_drug moi protein; entry va so dong drug-like.
    usable = tap entry dat R10 (None = khong loc, tai dung dung lan chay truoc R10)."""
    pos_all, pos_drug = collections.defaultdict(set), collections.defaultdict(set)
    ent_all, ent_drug, n_all, n_drug = set(), set(), 0, 0
    for r in csv.DictReader(open(DS / "c1_ligand_positions_typeIV.tsv", encoding="utf-8"), delimiter="\t"):
        if r["uniprot"] not in KEEP58:
            continue
        if usable is not None and r["pdb"] not in usable:        # R10: entry khong dat thi khong la bang chung chieu nao
            continue
        u, p = r["uniprot"], {int(x) for x in r["positions"].split(",") if x}
        pos_all[u] |= p
        ent_all.add(r["pdb"]); n_all += 1
        if r["drug_like"] == "1":
            pos_drug[u] |= p
            ent_drug.add(r["pdb"]); n_drug += 1
    return pos_all, pos_drug, dict(entries_all=len(ent_all), entries_drug=len(ent_drug), rows_all=n_all, rows_drug=n_drug)


def entry_paths(use_mut):
    """pdb id -> duong dan file. structures/ (835 entry da cong bo) luon dung; structures_mut/ chi khi use_mut.
    Entry co o ca hai folder thi lay ban o structures/."""
    p = {q.name.split(".")[0]: q for q in (DS / "structures").glob("*.cif.gz")}
    if use_mut:
        man = DS / "structures_mut_manifest.tsv"
        ok = {r["id"] for r in csv.DictReader(open(man, encoding="utf-8"), delimiter="\t") if r["status"] == "ok"} if man.exists() else set()
        for q in (DS / "structures_mut").glob("*.cif.gz"):
            i = q.name.split(".")[0]
            if i in ok and i not in p:
                p[i] = q
    return p


def coverage(use_mut=True, usable=None):
    """R4: moi protein -> cac vi tri UniProt duoc nhin thay o it nhat mot chuoi cua cac entry co san.

    Entry cua structures_mut/ (tai bang tools/b9_fetch_by_uniprot.py) CHI dung cho do phu: chung khong co
    trong bang Kincore nen khong co nhan lop ligand (Type3 / Allosteric), vi vay khong bao gio sinh positive
    moi — positive va unknown-A van chi den tu ligand_positions(). Xem phu luc cua 02_rules_label_2026-12-01.md.
    Accession cua moi entry lay tu hop cua b3_ligand_contacts.tsv va chinh _struct_ref_seq cua file."""
    ligchains = collections.defaultdict(set)                 # pdb -> {(chain, uniprot)} co ligand row
    prot_of = collections.defaultdict(set)                   # pdb -> {uniprot}
    for r in csv.DictReader(open(DS / "b3_ligand_contacts.tsv", encoding="utf-8"), delimiter="\t"):
        if r["status"].startswith("ok") and r["uniprot"] in KEEP58:
            prot_of[r["pdb"]].add(r["uniprot"])
    for r in LIGROWS:
        ligchains[r["pdb"]].add((r["chain"], r["uniprot"]))
    cov = collections.defaultdict(set)
    ents = collections.defaultdict(set)
    route = collections.Counter()
    paths = entry_paths(use_mut)
    if usable is not None:                                       # R10: entry khong dat thi khong dong gop do phu
        paths = {e: p for e, p in paths.items() if e in usable}
    todo = sorted(paths)
    n_used = 0
    for n, e in enumerate(todo):
        path = paths[e]
        refrows = read_cat(path, "_struct_ref_seq.")
        accs = prot_of[e] | ({r.get("pdbx_db_accession", "").split("-")[0] for r in refrows} & KEEP58)
        if not accs:
            continue
        n_used += 1
        col = parse_atoms(path)
        obs = collections.defaultdict(dict)                  # chuoi -> {label_seq_id: comp}
        for i in range(len(col["label_seq_id"])):
            if col["label_seq_id"][i] != ".":
                obs[col["auth_asym_id"][i]][int(col["label_seq_id"][i])] = col["label_comp_id"][i]
        for u in sorted(accs):
            for ch, res in sorted(obs.items()):
                lab = {s: (s, c) for s, c in res.items()}    # dang ma identity() cho
                if u in NOUNI:
                    cm, how = {s: s for s in res}, "structure"
                else:
                    cm = chain_map(refrows, ch, u)
                    idv = identity(cm, lab, u)
                    how = "deposited"
                    if idv is None or idv < 0.9:
                        if (ch, u) in ligchains[e]:          # chuoi co ligand row: du phong SW nhu c1
                            letters = {s: ONE.get(c, "X") for s, c in res.items()}
                            cm2 = dict(sw_map("".join(letters.get(s, "X") for s in range(1, max(letters) + 1)), seqs[u])) if letters else {}
                            id2 = identity(cm2, lab, u)
                            cm, how = (cm2, "alignment") if id2 is not None and id2 >= 0.9 else ({}, "dropped")
                        else:
                            cm, how = {}, "skipped (chuoi khong co ligand row, identity < 0,9)"
                route[how] += 1
                if not cm:
                    continue
                add = {cm[s] for s in res if s in cm and 0 < cm[s] <= len(seqs[u])}
                if add:
                    cov[u] |= add
                    ents[u].add(e)
        if n % 200 == 199:
            print(f"{n + 1} / {len(todo)} entry", flush=True)
    return cov, ents, route, n_used


def selftest():
    length = 10
    pos, a, b, c, neg = states(cov={1, 2, 3, 4, 5, 9}, pos_all={1, 2, 9}, pos_drug={1}, length=length)
    assert (pos, a, b, c, neg) == ({1}, {2, 9}, {6, 7, 8, 10}, set(), {3, 4, 5}), (pos, a, b, c, neg)
    pos, a, b, c, neg = states(cov=set(range(1, 11)), pos_all=set(), pos_drug=set(), length=length)
    assert not pos and not a and not b and not c and neg == set(range(1, 11))
    # R9 chi an vao negative: 1 da positive, 2 unknown-A, 7 unknown-B, 4 negative -> chi 4 thanh unknown-C
    pos, a, b, c, neg = states(cov={1, 2, 3, 4, 5, 9}, pos_all={1, 2, 9}, pos_drug={1}, length=length, unk_c_cand={1, 2, 4, 7})
    assert (pos, a, b, c, neg) == ({1}, {2, 9}, {6, 7, 8, 10}, {4}, {3, 5}), (pos, a, b, c, neg)
    cand, f_a3, n_copy = unknown_c()
    assert n_copy == 198, ("so ban sao khac T0 trong bang a3 da doi", n_copy)
    assert set(cand) <= KEEP58 and all(v for v in cand.values()), sorted(set(cand) - KEEP58)
    pos_all, pos_drug, cnt = ligand_positions()
    c1 = {r["uniprot"]: r for r in csv.DictReader(open(DS / "c1_protein_labels_typeIV58.tsv", encoding="utf-8"), delimiter="\t")}
    ids = lambda u, col: {int(i) for i in c1[u][col].split(",") if i}
    for u in c1:                                             # R2 va R3 phai khop bang nhan cua bai
        assert pos_all[u] == ids(u, "pos"), u
        assert pos_drug[u] == ids(u, "pos_drug"), u
    assert cnt["entries_drug"] == 403 and cnt["rows_drug"] == 659, cnt       # Table 1 cua manuscript
    assert cnt["entries_all"] == 445 and cnt["rows_all"] == 862, cnt
    assert sum(len(pos_drug[u]) for u in c1) == 985 and sum(len(pos_all[u]) for u in c1) == 1295
    assert len([u for u in c1 if pos_drug[u]]) == 44
    # R10: cua chat luong chi duoc bo entry, va bo entry thi nhan chi duoc giam
    assert usable_entries(None) is None
    ok3, _, n_q = usable_entries(3.0)
    ok25 = usable_entries(2.5)[0]
    assert len(ok3) == 4077 and n_q == 4444, (len(ok3), n_q)
    assert ok25 < ok3, "nguong chat hon phai la tap con that su"
    _, pd3, c3 = ligand_positions(ok3)
    assert sum(len(v) for v in pd3.values()) <= 985 and c3["rows_drug"] <= 659, (c3,)
    print("selftest ok: phan hoach nam trang thai (R9 chi an vao negative), 198 ban sao khac T0, "
          "R10 bo entry theo do phan giai (4.077/4.444 dat o 3,0 A), "
          "va R2/R3 khop Table 1 khi tat R10 (445/862/58/1.295 va 403/659/44/985)")


def main(use_mut=True, maxres=3.0):
    q = usable_entries(maxres)
    usable, f_q, n_q = q if q else (None, None, 0)
    pos_all, pos_drug, cnt = ligand_positions(usable)
    c1 = {r["uniprot"]: r for r in csv.DictReader(open(DS / "c1_protein_labels_typeIV.tsv", encoding="utf-8"), delimiter="\t") if r["uniprot"] in KEEP58}
    sp = {r["uniprot"]: r for r in csv.DictReader(open(DS / "c4_split_k5_human58.tsv", encoding="utf-8"), delimiter="\t")}
    sp = {u: sp.get(u, {"cluster_id": "-", "outer_fold": "-"}) for u in c1}   # los seis no estan en el split de los 58
    cand, f_a3, n_copy_a3 = unknown_c()
    cov, ents, route, n_ent = coverage(use_mut, usable)
    OUT.mkdir(parents=True, exist_ok=True)
    today = datetime.date.today().isoformat()
    tag = ("pdbfull" if use_mut else "kincore835") + ("" if usable is None else f"_res{maxres:g}")
    recs, tot = [], collections.Counter()
    for u in sorted(c1):
        L = int(c1[u]["length"])
        assert L == len(seqs[u])
        pos, a, b, c, neg = states(cov[u], pos_all[u], pos_drug[u], L, cand.get(u, ()))
        keep = bool(pos)                                     # R7
        recs.append(dict(uniprot=u, gene=c1[u]["gene"], length=L, cluster=sp[u]["cluster_id"], fold=sp[u]["outer_fold"],
                         in_curated=int(keep), n_entries_cov=len(ents[u]), n_cov=len(cov[u]), n_pos=len(pos), n_unknown_a=len(a),
                         n_unknown_b=len(b), n_unknown_c=len(c), n_neg=len(neg), pos=",".join(map(str, sorted(pos))),
                         unknown_a=",".join(map(str, sorted(a))), unknown_b=",".join(map(str, sorted(b))),
                         unknown_c=",".join(map(str, sorted(c)))))
        if keep:
            tot["proteins"] += 1; tot["residues"] += L; tot["pos"] += len(pos)
            tot["unk_a"] += len(a); tot["unk_b"] += len(b); tot["unk_c"] += len(c); tot["neg"] += len(neg); tot["cov"] += len(cov[u])
    # Entry them vao chi doi unknown-B thanh negative, khong duoc sinh positive moi (xem coverage()).
    # Khong co R10 thi nhan phai trung lan chay truoc; co R10 thi chi duoc giam, khong duoc moc len.
    if usable is None:
        assert MODE != "58" or (tot["pos"] == 985 and tot["proteins"] == 44), ("positive hoac so protein da doi", tot["pos"], tot["proteins"])
    else:
        assert MODE != "58" or (tot["pos"] <= 985 and tot["proteins"] <= 44), ("R10 chi duoc lam giam", tot["pos"], tot["proteins"])
    f_tsv = OUT / f"a1_label_states_{today}_{tag}.tsv"
    with open(f_tsv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(recs[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(recs)

    drop = [r["uniprot"] for r in recs if not r["in_curated"]]
    used = tot["pos"] + tot["neg"]
    clusters = len({r["cluster"] for r in recs if r["in_curated"]})
    L = [f"A1 nhan nam trang thai (R1-R10 cua pocket_ranking/02_rules_label_2026-12-01.md), {today}",
         f"nguon entry cho do phu: {'structures/ + structures_mut/ (toan bo entry PDB cua 44 accession)' if use_mut else 'chi structures/ (835 entry Kincore)'}",
         f"R10 chat luong: {'TAT (--no-quality), tai dung lan chay truoc R10' if usable is None else f'do phan giai <= {maxres:g} A, {len(usable)} / {n_q} entry dat ({f_q.name})'}",
         f"entry co it nhat mot accession cua 58 protein: {n_ent}; bang: {f_tsv.relative_to(ROOT).as_posix()}",
         "",
         "Table 1 moi (chi cac protein cua tap curate theo R7)",
         "",
         "| Nhan | Entry | Dong ligand | Protein | Positive | unknown-A | unknown-B | unknown-C | Negative | Residue dung duoc |",
         "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
         f"| Moi ligand{'' if usable is None else ' (sau R10)'} | {cnt['entries_all']} | {cnt['rows_all']} | {len(recs)} | "
         f"{sum(len(pos_all[u]) for u in c1)} | - | - | - | - | {sum(int(c1[u]['length']) for u in c1)} |",
         f"| Da curate (R2, chi drug-like) | {cnt['entries_drug']} | {cnt['rows_drug']} | {tot['proteins']} | {tot['pos']} | "
         f"{tot['unk_a']} | {tot['unk_b']} | {tot['unk_c']} | {tot['neg']} | {used} |",
         "",
         f"SO PROTEIN CON LAI sau R7: {tot['proteins']} / {len(recs)} (bo {len(drop)}: {', '.join(drop) if drop else '-'})",
         f"So cum chuoi cua tap curate: {clusters}",
         f"Residue cua tap curate: {tot['residues']}; duoc resolve o >=1 chuoi: {tot['cov']} ({tot['cov'] / tot['residues']:.1%})",
         f"Positive: {tot['pos']} ({tot['pos'] / used:.2%} cua residue dung duoc; {tot['pos'] / tot['residues']:.2%} cua toan chuoi)",
         f"unknown-A (co phan tu khong drug-like ngoi do): {tot['unk_a']}",
         f"unknown-B (chua resolve o entry co san): {tot['unk_b']}",
         f"unknown-C (R9: ligand drug-like khong co nhan lop, ngoai khe ATP): {tot['unk_c']} "
         f"(tu {n_copy_a3} ban sao khac T0 cua {f_a3.name})",
         f"Negative: {tot['neg']}",
         f"Bi loai khoi moi thuoc do theo R6: {tot['unk_a'] + tot['unk_b'] + tot['unk_c']} residue "
         f"({(tot['unk_a'] + tot['unk_b'] + tot['unk_c']) / tot['residues']:.1%})",
         "",
         "Duong map chuoi khi tinh do phu: " + "; ".join(f"{k} {v}" for k, v in sorted(route.items())),
         "",
         "Nhan hien tai cua bai (1.295 positive tren 58 protein) khong bi sua; dataset_v2/ khong bi ghi.",
         "unknown-B la chan tren: do phu chi tinh tren entry co san trong folder (xem shortcut cua 02_rules_label).",
         ]
    (OUT / f"a1_summary_{today}_{tag}.txt").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        selftest()
    else:
        mr = None if "--no-quality" in sys.argv else float(sys.argv[sys.argv.index("--maxres") + 1] if "--maxres" in sys.argv else 3.0)
        main(use_mut="--structures-only" not in sys.argv, maxres=mr)
