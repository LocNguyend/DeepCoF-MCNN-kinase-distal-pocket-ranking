"""GENERADO por long6_make.py desde b1_reference_pockets.py; no sua tay. Doi tap protein: long6_common.py."""
"""B1 (giai doan B cua pocket_ranking/01_revision_plan.md): reference pocket, ATP pocket va phan tang
theo khoang cach toi khe ATP. Thi hanh dung P1 den P3 cua pocket_ranking/04_rules_pocket_2026-12-01.md
(viet truoc khi chay, 2026-12-01).

  python -I -X utf8 pocket_ranking/tools/b1_reference_pockets.py [--selftest] [--only ACC] [--limit N]

  P1: gom ban sao ligand thanh tui bang single-linkage tren Jaccard cua tap residue UniProt, nguong 0,5
      (nguong cua b10 va cua §2.8, khong phai lua chon moi); bao them 0,3 va 0,6.
      Loai tui: atp / ref_distal / proximal / unknown_pocket / atp_site_other.
  P2: ATP pocket = tui giu nhieu ban sao nucleotide nhat; neu khong co nucleotide thi tui giu nhieu ban
      sao lop ATP cua Kincore nhat; neu khong co ca hai thi KHONG xac dinh (protein bi loai khoi bang Top-k).
  P3: d_min = khoang cach nho nhat giua nguyen tu nang cua tui va cua ATP pocket, do tren MOT cau truc
      dai dien; tang T0 (chong lap residue) / T1 (<5 A) / T2 (5-10 A) / T3 (>=10 A). Distal = T2 hoac T3.

Khong dinh nghia lai gi: parse_atoms, contacts (4,0 A, cung cach loc alt-loc), read_cat, chain_map, sw_map,
identity, ONE, seqs dung lai nguyen preamble cua tools/c1_merge_typeIV58.py (ban than no exec preamble cua
tools/b3_labels.py), cat TRUOC dong "P = {}" nen khong chay phan ghi file cua c1 — dataset_v2/ khong bi sua.

Nguon lop ligand la BANG KINCORE, khong phai b3_ligand_contacts.tsv: file do chi co lop Type3 va Allosteric,
khong co ligand nao o khe ATP, nen P2 khong tinh duoc tu no. Entry dung: moi entry trong bang Kincore co file
o structures/ hoac structures_mut/ (entry structures_mut co trong bang Kincore thi CO nhan lop ligand).

Hai phep tu kiem bat buoc (selftest):
  1. Voi moi ban sao lop Allosteric trong entry cua structures/, tap vi tri UniProt tinh o day phai TRUNG
     KHOP tung ban sao voi dataset_v2/c1_ligand_positions_typeIV58.tsv — chung minh doan map o day trung
     voi duong di cua c1.
  2. Khong entry nao cua structures_mut/ mang ligand lop Type3 hoac Allosteric (b2 da tai toan bo entry
     Kincore co hai lop do). Neu co thi nhan cua bai se doi, phai dung va bao.

Du lieu ngoai (file cau truc): chi doc, khong bao gio chay hay import.
Ra: pocket_ranking/results/b1_pockets_<date>.tsv, b1_copies_<date>.tsv, b1_summary_<date>.txt
"""
import collections, csv, datetime, pathlib, re, sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from long6_common import MODE, N, patch_preamble   # ban sao long6: doi tap protein, xem long6_common.py
ROOT = HERE.parents[1]
DS = ROOT / "dataset_v2"
OUT = HERE.parent / "results_long6" / MODE
C1 = ROOT / "tools" / "c1_merge_typeIV58.py"

_src = patch_preamble(C1.read_text(encoding="utf-8").split("\nP = {}")[0])
G = {"__file__": str(C1), "__name__": "c1_preamble", "__builtins__": __builtins__}
_argv, sys.argv = sys.argv, ["c1"]   # b3_labels.py doc sys.argv[1] lam RULE alt-loc; de trong = "occ", dung nhu nhan da cong bo
exec(compile(_src, str(C1), "exec"), G)
sys.argv = _argv
assert G["RULE"] == "occ", G["RULE"]
parse_atoms, contacts, read_cat = G["parse_atoms"], G["contacts"], G["read_cat"]
chain_map, sw_map, identity = G["chain_map"], G["sw_map"], G["identity"]
ONE, drug, seqs, NOUNI = G["ONE"], G["drug"], G["seqs"], set(G["NOUNI"])

ATPTY = {"Type1", "Type1.5_Back", "Type1.5_Front", "Type2", "ATPlike"}
DISTTY = {"Type3", "Allosteric"}
NUC = set("ATP ADP AMP ANP ACP AGS APC ATR ADX GTP GDP GNP GSP".split())
THR, THR_EXTRA = 0.5, (0.3, 0.6)
CONS, CONS_EXTRA = 0.25, (0.5, 0.75)   # A2: nguong dong thuan cua residue nen khe ATP; 0,25 la muc bao thu nhat
T_NEAR, T_FAR = 5.0, 10.0          # P3: T1 < 5 A <= T2 < 10 A <= T3
MAXDIST = 999.0                    # d_min khi khong do duoc tren cau truc dai dien


def curated(labels=None):
    """44 protein cua tap curate (giai doan A, R7). Mac dinh lay ban do phu day MOI NHAT theo ten
    (nen ban co R10 `_pdbfull_res3` duoc uu tien hon ban `_pdbfull` khong loc chat luong);
    truyen --labels <file> de chi dinh ro."""
    d = OUT
    f = pathlib.Path(labels) if labels else max(d.glob("a1_label_states_*_pdbfull*.tsv"), key=lambda p: p.name, default=None)
    assert f is not None and f.exists(), "khong co file nhan cua giai doan A"
    rows = list(csv.DictReader(open(f, encoding="utf-8"), delimiter="\t"))
    keep = {r["uniprot"]: r for r in rows if r["in_curated"] == "1"}
    cols = [c for c in ("unknown_a", "unknown_b", "unknown_c") if c in rows[0]]   # unknown_c chi co tu R9
    unk = {r["uniprot"]: {int(x) for c in cols for x in r[c].split(",") if x} for r in rows}
    return f, keep, unk


def kincore_copies(keep):
    """Bang Kincore -> [dict(uniprot, pdb, chain, code, resnum, ltype, gene)] + duong dan file moi entry."""
    out, paths = [], {}
    for fn in ("Human_Allgroups_Allspatials_Alldihedrals_All.tab",):
        for r in csv.DictReader(open(DS / "kincore_tables" / fn, encoding="utf-8"), delimiter="\t", quoting=csv.QUOTE_NONE):
            u = r["UniprotID"]
            if u not in keep:
                continue
            pdb, ch = r["pdbchain"][:4].upper(), r["pdbchain"][4:]
            if pdb not in paths:
                for d in ("structures", "structures_mut"):
                    if (DS / d / f"{pdb}.cif.gz").exists():
                        paths[pdb] = DS / d / f"{pdb}.cif.gz"
                        break
            if pdb not in paths:
                continue
            lg = [x for x in re.split(r"[,\s]+", r["Ligand"].strip()) if x]
            ty = [x for x in re.split(r"[,\s]+", r["Ligand_type"].strip()) if x]
            assert len(lg) == len(ty), (r["pdbchain"], lg, ty)
            for x, t in zip(lg, ty):
                if t not in ATPTY | DISTTY or ":" not in x:
                    continue
                # P1/P2: entry cua structures_mut khong duoc mang ligand Type3/Allosteric (xem docstring)
                assert not (t in DISTTY and paths[pdb].parent.name == "structures_mut"), (pdb, ch, x, t)
                out.append(dict(uniprot=u, pdb=pdb, chain=ch, code=x.split(":")[0], resnum=x.split(":")[1],
                                ltype=t, gene=r["GeneDomain"]))
    return out, paths


def map_chain(path, refrows, reslab, ch, u):
    """label_seq_id -> vi tri UniProt, y nguyen duong di cua c1 (nguoi gui, roi Smith-Waterman du phong)."""
    if u in NOUNI:
        return {s: s for s in range(1, 20000)}
    cm = chain_map(refrows, ch, u)
    idv = identity(cm, reslab, u)
    if idv is not None and idv >= 0.9:
        return cm
    letters = {s: ONE.get(c, "X") for s, c in reslab.values()}
    cm2 = dict(sw_map("".join(letters.get(s, "X") for s in range(1, max(letters) + 1)), seqs[u])) if letters else {}
    id2 = identity(cm2, reslab, u)
    return cm2 if id2 is not None and id2 >= 0.9 else {}


def positions_of_entry(path, cps):
    """-> {index cua cps: set(vi tri UniProt)} va {(chain, uniprot): so residue map duoc}."""
    col = parse_atoms(path)
    refrows = read_cat(path, "_struct_ref_seq.")
    reslabs, maps, sizes = {}, {}, {}
    pos = {}
    for i, c in cps:
        ch, u = c["chain"], c["uniprot"]
        if ch not in reslabs:
            d = {}
            for k in range(len(col["label_seq_id"])):
                if col["auth_asym_id"][k] == ch and col["label_seq_id"][k] != ".":
                    ins = col["pdbx_PDB_ins_code"][k]
                    d[col["auth_seq_id"][k] + ("" if ins in ("?", ".") else ins)] = (int(col["label_seq_id"][k]), col["label_comp_id"][k])
            reslabs[ch] = d
        if (ch, u) not in maps:
            cm = map_chain(path, refrows, reslabs[ch], ch, u)
            maps[(ch, u)] = cm
            sizes[(ch, u)] = len({cm[s] for s, _ in reslabs[ch].values() if s in cm and 0 < cm[s] <= len(seqs[u])})
        cm = maps[(ch, u)]
        prim, _all, nat, _same, _tag = contacts(col, ch, c["code"], c["resnum"])
        p = set()
        for res in prim:
            lab = reslabs[ch].get(res)
            q = cm.get(lab[0]) if lab else None
            if q is not None and 0 < q <= len(seqs[u]):
                p.add(q)
        pos[i] = (p, nat)
    return pos, sizes


def cluster(sets, thr):
    """Single-linkage tren Jaccard >= thr. Chi thu cac cap CO residue chung (Jaccard 0 thi khong the lien ket)."""
    n = len(sets)
    par = list(range(n))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x

    inv = collections.defaultdict(list)
    for i, s in enumerate(sets):
        for p in s:
            inv[p].append(i)
    for i in range(n):
        cand = set()
        for p in sets[i]:
            cand.update(inv[p])
        for j in cand:
            if j <= i:
                continue
            a, b = find(i), find(j)
            if a == b:                       # da cung thanh phan: single-linkage khong can thu nua
                continue
            si, sj = sets[i], sets[j]
            if len(si & sj) / len(si | sj) >= thr:
                par[a] = b
    out = collections.defaultdict(list)
    for i in range(n):
        out[find(i)].append(i)
    return sorted(out.values(), key=lambda g: (-len(g), g[0]))


def kind_of(types, codes, drugflag):
    """P1: loai cua mot tui tu lop ligand cua cac ban sao trong no (chua tinh ATP pocket, do la P2)."""
    if any(t == "Allosteric" and d for t, d in zip(types, drugflag)):
        return "ref_distal"
    if any(t == "Allosteric" for t in types):
        return "unknown_pocket"
    if any(t == "Type3" for t in types):
        return "proximal"
    return "atp_site_other"


def pick_atp(pockets):
    """P2, tat dinh: nhieu ban sao nucleotide nhat -> nhieu ban sao lop ATP nhat -> nhieu residue -> vi tri nho nhat."""
    for key in ("n_nuc", "n_atpty"):
        best = [p for p in pockets if p[key] > 0]
        if best:
            return max(best, key=lambda p: (p[key], len(p["res"]), -min(p["res"])))
    return None


def core_of(p, cps, pos, frac):
    """A2 cua phu luc: residue nen cua khe ATP = tiep xuc cua ban sao NUCLEOTIDE trong tui ATP, giu residue
    co mat o >= frac cac ban sao do; khong co nucleotide thi dung ban sao lop ATP cua Kincore trong tui do."""
    for sel in (lambda i: cps[i]["code"] in NUC, lambda i: cps[i]["ltype"] in ATPTY):
        mem = [i for i in p["members"] if sel(i)]
        if mem:
            cnt = collections.Counter()
            for i in mem:
                cnt.update(pos[i][0])
            return {q for q, k in cnt.items() if k >= frac * len(mem)}, len(mem)
    return set(p["res"]), 0


def stratum(res, core, dmin):
    """A3 cua phu luc: T0 f_ov >= 0,5 | T1 f_ov > 0 hoac d_min < 5 A | T2 d_min < 10 A | T3 con lai."""
    f = len(res & core) / len(res) if res else 0.0
    if f >= 0.5:
        return "T0", f
    if f > 0:
        return "T1", f
    if dmin >= MAXDIST:
        return "khong do duoc", f
    return ("T1" if dmin < T_NEAR else ("T2" if dmin < T_FAR else "T3")), f


def rep_coords(path, chain, u):
    """P3: toa do nguyen tu nang theo vi tri UniProt, tren mot chuoi cua cau truc dai dien."""
    col = parse_atoms(path)
    refrows = read_cat(path, "_struct_ref_seq.")
    d = {}
    for k in range(len(col["label_seq_id"])):
        if col["auth_asym_id"][k] == chain and col["label_seq_id"][k] != ".":
            ins = col["pdbx_PDB_ins_code"][k]
            d[col["auth_seq_id"][k] + ("" if ins in ("?", ".") else ins)] = (int(col["label_seq_id"][k]), col["label_comp_id"][k])
    cm = map_chain(path, refrows, d, chain, u)
    xyz = collections.defaultdict(list)
    for k in range(len(col["label_seq_id"])):
        if col["auth_asym_id"][k] != chain or col["label_seq_id"][k] == ".":
            continue
        q = cm.get(int(col["label_seq_id"][k]))
        if q is not None and 0 < q <= len(seqs[u]):
            xyz[q].append(col["xyz"][k])
    return xyz


def dmin_of(xyz, res_a, res_b):
    """-> (khoang cach nho nhat giua hai tap residue tren cau truc dai dien, so residue cua res_b do duoc)."""
    A = np.array([v for q in res_a for v in xyz.get(q, [])])
    B = np.array([v for q in res_b for v in xyz.get(q, [])])
    got = len([q for q in res_b if q in xyz])
    if len(A) == 0 or len(B) == 0:
        return MAXDIST, got
    return float(np.sqrt(((A[:, None, :] - B[None, :, :]) ** 2).sum(-1)).min()), got


def build(cps, paths, limit=0):
    """Doc tung entry mot lan -> pos[i] = (tap vi tri UniProt, so nguyen tu nang) va so residue map duoc moi chuoi."""
    by_entry = collections.defaultdict(list)
    for i, c in enumerate(cps):
        by_entry[c["pdb"]].append((i, c))
    ents = sorted(by_entry)
    if limit:
        ents = ents[:limit]
    pos, chain_size = {}, {}
    for n, e in enumerate(ents):
        p, s = positions_of_entry(paths[e], by_entry[e])
        pos.update(p)
        for k, v in s.items():
            chain_size[(e,) + k] = v
        if n % 200 == 199:
            print(f"{n + 1} / {len(ents)} entry", flush=True)
    return pos, chain_size, set(ents)


def is_drug(code, nat):
    """R1 cua 02_rules_label, qua ham drug cua c1 (khong dinh nghia lai nguong)."""
    return drug({"lig_atoms": str(nat), "lig_code": code})


def pockets_for(u, idx, cps, pos, thr):
    """Gom cac ban sao idx cua protein u thanh tui o nguong thr (P1)."""
    use = [i for i in idx if pos.get(i) and pos[i][0]]
    out = []
    for gi, grp in enumerate(cluster([pos[i][0] for i in use], thr), 1):
        mem = [use[k] for k in grp]
        types = [cps[i]["ltype"] for i in mem]
        codes = [cps[i]["code"] for i in mem]
        dl = [is_drug(cps[i]["code"], pos[i][1]) for i in mem]
        out.append(dict(id=f"{u}_p{gi}", uniprot=u, res=set().union(*(pos[i][0] for i in mem)), members=mem,
                        types=types, codes=codes, kind=kind_of(types, codes, dl),
                        n_nuc=sum(1 for c in codes if c in NUC),
                        n_atpty=sum(1 for t in types if t in ATPTY)))
    return out


def selftest():
    f, keep, unk = curated()
    assert len(keep) == 44, len(keep)
    # cluster: hai tap roi nhau khong gop; hai tap Jaccard 0,5 thi gop
    assert len(cluster([{1, 2, 3}, {4, 5, 6}], 0.5)) == 2
    assert len(cluster([{1, 2, 3, 4}, {1, 2, 3, 9}], 0.5)) == 1          # Jaccard 3/5 = 0,6
    assert len(cluster([{1, 2, 3, 4}, {4, 9, 8, 7}], 0.5)) == 2          # Jaccard 1/7
    assert len(cluster([{1, 2, 3, 4}, {3, 4, 5, 6}, {5, 6, 7, 8}], 0.33)) == 1   # single-linkage noi chuoi (2/6 moi cap)
    assert len(cluster([{1, 2, 3, 4}, {3, 4, 5, 6}, {5, 6, 7, 8}], 0.34)) == 3   # 2/6 < 0,34 thi khong cap nao noi
    # kind_of theo P1
    assert kind_of(["Allosteric"], ["STI"], [True]) == "ref_distal"
    assert kind_of(["Allosteric"], ["GOL"], [False]) == "unknown_pocket"
    assert kind_of(["Type3"], ["X"], [False]) == "proximal"
    assert kind_of(["Type1", "Type2"], ["ATP", "X"], [False, False]) == "atp_site_other"
    assert kind_of(["Allosteric", "Type1"], ["STI", "ATP"], [True, False]) == "ref_distal"
    # pick_atp: nucleotide thang truoc, roi lop ATP
    pk = [dict(id="a", res={1, 2}, n_nuc=0, n_atpty=9), dict(id="b", res={3, 4, 5}, n_nuc=2, n_atpty=2)]
    assert pick_atp(pk)["id"] == "b"
    assert pick_atp([dict(id="a", res={1}, n_nuc=0, n_atpty=3), dict(id="b", res={2}, n_nuc=0, n_atpty=1)])["id"] == "a"
    assert pick_atp([dict(id="a", res={1}, n_nuc=0, n_atpty=0)]) is None
    print(f"selftest ok: 44 protein tu {f.name}, single-linkage, P1 kind_of, P2 pick_atp")


def check_against_c1(cps, pos, paths):
    """Tu kiem 1: moi ban sao Allosteric trong entry cua structures/ phai cho DUNG tap vi tri cua c1."""
    ref = {}
    for r in csv.DictReader(open(DS / "c1_ligand_positions_typeIV.tsv", encoding="utf-8"), delimiter="\t"):
        ref[(r["uniprot"], r["pdb"], r["chain"], r["lig_code"], r["lig_resnum"])] = {int(x) for x in r["positions"].split(",") if x}
    same, diff, miss, bad = 0, 0, 0, []
    for i, c in enumerate(cps):
        if c["ltype"] != "Allosteric" or i not in pos or paths[c["pdb"]].parent.name != "structures":
            continue
        k = (c["uniprot"], c["pdb"], c["chain"], c["code"], c["resnum"])
        if k not in ref:
            miss += 1 if pos[i][0] else 0
        elif pos[i][0] == ref[k]:
            same += 1
        else:
            diff += 1
            bad.append((k, sorted(pos[i][0] ^ ref[k])[:8]))
    return same, diff, miss, len(ref), bad


def representative(u, cps, idx, chain_size):
    """P3: chuoi co nhieu residue map duoc nhat trong cac chuoi mang ligand lop ATP; neu khong co thi chuoi lon nhat."""
    for want in (ATPTY, ATPTY | DISTTY):
        c = [(chain_size.get((cps[i]["pdb"], cps[i]["chain"], u), 0), cps[i]["pdb"], cps[i]["chain"])
             for i in idx if cps[i]["ltype"] in want]
        c = [x for x in c if x[0] > 0]
        if c:
            return max(c)
    return None


def main(only=None, limit=0, labels=None):
    f_lab, keep, unk = curated(labels)
    # hau to theo file nhan, de ban chay tren nhan co R10 khong ghi de ban cu
    tag = re.sub(r"^a1_label_states_\d{4}-\d\d-\d\d_pdbfull", "", f_lab.stem)
    cps, paths = kincore_copies(keep)
    if only:
        cps = [c for c in cps if c["uniprot"] == only]
    print(f"{len(cps)} ban sao ligand (Kincore) cua {len({c['uniprot'] for c in cps})} protein trong "
          f"{len({c['pdb'] for c in cps})} entry co file; nhan giai doan A: {f_lab.name}")
    pos, chain_size, used = build(cps, paths, limit)

    same, diff, miss, nref, bad = check_against_c1(cps, pos, paths)
    assert diff == 0, ("vi tri khong khop c1", bad[:5])
    if not only and not limit:
        assert same >= (800 if MODE == "58" else 20), ("qua it ban sao Allosteric duoc so khop", same)

    by_u = collections.defaultdict(list)
    for i, c in enumerate(cps):
        if c["pdb"] in used:
            by_u[c["uniprot"]].append(i)

    prows, crows, notes = [], [], []
    stab, cons_tier = collections.Counter(), collections.Counter()
    for u in sorted(by_u):
        pk = pockets_for(u, by_u[u], cps, pos, THR)
        atp = pick_atp(pk)
        core, n_core_cp = (set(), 0)
        if atp is not None:
            atp["kind"] = "atp"
            core, n_core_cp = core_of(atp, cps, pos, CONS)
        rep = representative(u, cps, by_u[u], chain_size)
        xyz = rep_coords(paths[rep[1]], rep[2], u) if rep else {}
        for thr in THR_EXTRA:                                    # P1: bao them 0,3 va 0,6
            pk2 = pockets_for(u, by_u[u], cps, pos, thr)
            a2 = pick_atp(pk2)
            stab[f"thr{thr}_n_pockets"] += len(pk2)
            stab[f"thr{thr}_n_ref_distal"] += sum(1 for p in pk2 if p["kind"] == "ref_distal")
            stab[f"thr{thr}_atp_giong_nhau"] += int(atp is not None and a2 is not None and a2["res"] == atp["res"])
        for frac in CONS_EXTRA:                                  # A2: bao them 0,5 va 0,75
            if atp is None:
                continue
            c2 = core_of(atp, cps, pos, frac)[0]
            cons_tier[f"cons{frac}_n_core"] += len(c2)
            for p in pk:
                if p["kind"] != "ref_distal":
                    continue
                cons_tier[f"cons{frac}_" + stratum(p["res"], c2, dmin_of(xyz, c2, p["res"])[0])[0]] += 1
        for p in pk:
            d, got = dmin_of(xyz, core, p["res"]) if core else (MAXDIST, 0)
            tier, f_ov = stratum(p["res"], core, d)
            if p["kind"] == "atp":
                tier, f_ov = "ATP", 1.0
            prows.append(dict(uniprot=u, gene=cps[p["members"][0]]["gene"], pocket_id=p["id"], kind=p["kind"],
                              n_copies=len(p["members"]), n_res=len(p["res"]), n_unknown=len(p["res"] & unk[u]),
                              n_nuc=p["n_nuc"], n_atp_class=p["n_atpty"], n_atp_core=len(core),
                              n_core_copies=n_core_cp, n_shared_core=len(p["res"] & core), f_ov=f"{f_ov:.3f}",
                              d_min=f"{d:.2f}" if d < MAXDIST else "", stratum=tier,
                              n_res_measured=got, rep_entry=f"{rep[1]}:{rep[2]}" if rep else "",
                              codes=",".join(sorted(set(p["codes"]))[:12]), types=",".join(sorted(set(p["types"]))),
                              residues=",".join(map(str, sorted(p["res"])))))
            for i in p["members"]:
                crows.append(dict(uniprot=u, pdb=cps[i]["pdb"], chain=cps[i]["chain"], code=cps[i]["code"],
                                  resnum=cps[i]["resnum"], ltype=cps[i]["ltype"], n_atoms=pos[i][1],
                                  drug_like=int(is_drug(cps[i]["code"], pos[i][1])), pocket_id=p["id"],
                                  n_pos=len(pos[i][0]), positions=",".join(map(str, sorted(pos[i][0])))))
        if atp is None:
            notes.append(f"{u}: KHONG xac dinh duoc ATP pocket (P2 buoc 3) -> bi loai khoi bang Top-k")
        elif not rep:
            notes.append(f"{u}: khong co chuoi dai dien de do khoang cach (P3)")

    OUT.mkdir(parents=True, exist_ok=True)
    today = datetime.date.today().isoformat() + (f"_only{only}" if only else "") + (f"_limit{limit}" if limit else "")
    for name, rr in (("b1_pockets", prows), ("b1_copies", crows)):
        with open(OUT / f"{name}_{today}{tag}.tsv", "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rr[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(rr)

    kinds = collections.Counter(r["kind"] for r in prows)
    refd = [r for r in prows if r["kind"] == "ref_distal"]
    tiers = collections.Counter(r["stratum"] for r in refd)
    withref = {r["uniprot"] for r in refd}
    nref_per = collections.Counter(r["uniprot"] for r in refd)
    nonT0 = [r for r in refd if r["stratum"] in ("T1", "T2", "T3")]
    far = [r for r in refd if r["stratum"] in ("T2", "T3")]
    L = [f"B1 reference pocket, ATP pocket va phan tang (P1-P3 + phu luc A cua pocket_ranking/04_rules_pocket_2026-12-01.md), {today}",
         f"ban sao ligand: {len(crows)} vao tui, tu {len({r['pdb'] for r in crows})} entry; nhan giai doan A: {f_lab.name}",
         f"tu kiem 1 (vi tri Allosteric trung khop c1): {same} ban sao khop, {diff} lech, {miss} ban sao c1 khong co; "
         f"c1 co {nref} dong",
         "",
         f"Tui theo loai: " + ", ".join(f"{k} {v}" for k, v in kinds.most_common()),
         f"Protein co ATP pocket xac dinh: {sum(1 for r in prows if r['kind'] == 'atp')} / {len(by_u)}",
         f"Protein co >=1 ref_distal pocket: {len(withref)} / {len(by_u)}",
         f"Protein co >=2 ref_distal pocket: {sum(1 for v in nref_per.values() if v >= 2)}",
         "",
         "Phan tang cua ref_distal pocket (phu luc A3, do tren cau truc dai dien, nguong dong thuan 25%):",
         "",
         "| Tang | Nghia | So ref_distal pocket | So protein |",
         "|---|---|---:|---:|"] + [
         f"| {t} | {dict(T0='f_ov >= 0,5 — ve co ban la khe ATP', T1='f_ov > 0 hoac d_min < 5 A — ke khe ATP', T2='5 <= d_min < 10 A', T3='d_min >= 10 A').get(t, t)} "
         f"| {tiers[t]} | {len({r['uniprot'] for r in refd if r['stratum'] == t})} |" for t in ("T0", "T1", "T2", "T3", "khong do duoc") if tiers[t]] + [
         "",
         f"MAU SO CUA ENDPOINT CHINH (A4: ref_distal khong thuoc T0): {len(nonT0)} pocket tren "
         f"{len({r['uniprot'] for r in nonT0})} kinase. Rieng T2+T3: {len(far)} pocket tren "
         f"{len({r['uniprot'] for r in far})} kinase. Con so gop khong bao gio dung mot minh.",
         "",
         f"Do ben nguong gom tui (P1): o 0,5 co {len(prows)} tui / {kinds['ref_distal']} ref_distal; " +
         "; ".join(f"o {t} co {stab[f'thr{t}_n_pockets']} tui / {stab[f'thr{t}_n_ref_distal']} ref_distal, "
                   f"ATP pocket giong het o {stab[f'thr{t}_atp_giong_nhau']}/{len(by_u)} protein" for t in THR_EXTRA),
         f"Do ben nguong dong thuan khe ATP (A2): o 25% tong residue nen {sum(int(r['n_atp_core']) for r in prows if r['kind'] == 'atp')}, "
         f"phan tang ref_distal " + " ".join(f"{t}={tiers[t]}" for t in ("T0", "T1", "T2", "T3") if tiers[t]) + "; " +
         "; ".join(f"o {int(f * 100)}% tong residue nen {cons_tier[f'cons{f}_n_core']}, phan tang " +
                   " ".join(f"{t}={cons_tier[f'cons{f}_{t}']}" for t in ("T0", "T1", "T2", "T3") if cons_tier[f"cons{f}_{t}"])
                   for f in CONS_EXTRA),
         ""]
    for u in ("O14965",):                                        # doi chieu voi §2.8 da cong bo cho AURKA
        mine = [r for r in prows if r["uniprot"] == u]
        if mine:
            L.append(f"AURKA ({u}) de doi chieu voi §2.8 (ATP pocket 56 residue; tui dich 14 residue 166-206):")
            for r in sorted(mine, key=lambda r: -r["n_res"])[:6]:
                rs = [int(x) for x in r["residues"].split(",")]
                L.append(f"  {r['pocket_id']} {r['kind']}: {r['n_res']} residue ({min(rs)}-{max(rs)}), "
                         f"{r['n_copies']} ban sao, chung voi nen khe ATP {r['n_shared_core']} (f_ov {r['f_ov']}), "
                         f"d_min {r['d_min']}, tang {r['stratum']}, ma {r['codes'][:60]}")
            L.append("")
    L += notes + ["",
                  f"bang: pocket_ranking/results/b1_pockets_{today}{tag}.tsv va b1_copies_{today}{tag}.tsv",
                  "dataset_v2/ khong bi ghi. Entry cua structures_mut/ chi gop vao ATP pocket (assert da kiem: khong entry nao mang Type3/Allosteric).",
                  "Chua lam: buoc 2 cua giai doan A (doc tay publication) se chi THU HEP tap ref_distal."]
    (OUT / f"b1_summary_{today}{tag}.txt").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        selftest()
    else:
        a = sys.argv
        main(only=a[a.index("--only") + 1] if "--only" in a else None,
             limit=int(a[a.index("--limit") + 1]) if "--limit" in a else 0,
             labels=a[a.index("--labels") + 1] if "--labels" in a else None)
