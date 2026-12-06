"""X1 (2026-12-06): gom pocket va P2Rank tren cau truc thuc nghiem thay cho apo Boltz-2 (bac A). Quy tac: pocket_ranking/16_rules_experimental_structure_2026-12-06.md.
  LOCAL   python -I -X utf8 pocket_ranking/tools/x1_experimental_structure.py select
          -> pocket_ranking/results_experimental_structure/x1_audit_<ngay>.tsv (moi chain ung vien), x1_selected_<ngay>.tsv (moi kinase),
             x1_coords_<ngay>.tsv (nguyen tu nang cua chain chon, dem theo UniProt), x1_p2rank_in/<U>.pdb (dau vao P2Rank)
  SERVER  cd C:/jupyter/Luck/ATPbinding-botlz/boltz_e0 ; chay P2Rank (xem X6) -> external/p2rank_out_exp/<U>.pdb_{predictions,residues}.csv
          python -I -X utf8 pocket_ranking_in/x1_experimental_structure.py eval
          (can c1, d7, e2, d11, k12_label_scenarios trong pocket_ranking_in/, va pocket_ranking_in/x1/{x1_selected,x1_coords}_<ngay>.tsv)
          -> pocket_ranking_out/x1/x1_counts.tsv, x1_per_kinase.tsv, x1_report.md. Selftest tich hop: che do 'apo, du 43 kinase' phai dung lai
             tung dong H cua pocket_ranking_out/k12/k12_counts.tsv (X9).
--selftest: local, tren du lieu tong hop (anh xa vi tri, entity, ranh gioi 4,0 A, thu tu chon, ghi PDB, loc residue khong toa do)."""
import collections, csv, gzip, importlib.util, pathlib, statistics, sys

import numpy as np

ARGV = sys.argv
HERE = pathlib.Path(__file__).resolve().parent
DATE = "2026-12-06"
LEAK, MIN_HET, SAME_ID, SAME_N = 4.0, 6, 0.95, 20            # X3
MIN_COVER = 0.5                                              # X3.5 (bo sung 2026-12-06 sau audit, truoc moi diem)
KS, TIERS = (1, 3, 5, 10), ("T1", "T2", "T3")
OUTD = HERE.parent / "results_experimental_structure"
TAG = "_aurka" if "--aurka" in ARGV else ""                   # X11: chi AURKA, cau truc 4J8N tu RCSB


def unpack(t):
    out = set()
    for part in t.split(","):
        if "-" in part:
            a, b = part.split("-", 1)
            out |= set(range(int(a), int(b) + 1))
        elif part:
            out.add(int(part))
    return out


def tsv(path):
    return list(csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"))


# ------------------------------------------------------------------ phan thuan tuy (selftest duoc)
def same_entity(a, b):
    """X3.2: a, b = {label_seq_id: comp}; cung entity khi >= SAME_N vi tri chung va >= SAME_ID trung thanh phan."""
    ks = set(a) & set(b)
    return len(ks) >= SAME_N and sum(a[k] == b[k] for k in ks) / len(ks) >= SAME_ID


def min_dist(A, B):
    if len(A) == 0 or len(B) == 0:
        return float("inf")
    best = float("inf")
    for i in range(0, len(A), 512):
        d = ((A[i:i + 512, None, :] - B[None, :, :]) ** 2).sum(-1).min()
        best = min(best, float(d))
    return best ** 0.5


def leak_check(ref_xyz, het_groups, partner_atoms):
    """X3.2 -> (ma HET cham, chain doi tac cham). het_groups: [(code, xyz[n,3])], da loc >= MIN_HET; partner_atoms: {chain: xyz}."""
    het = sorted({c for c, x in het_groups if min_dist(ref_xyz, x) <= LEAK})
    par = sorted(ch for ch, x in partner_atoms.items() if min_dist(ref_xyz, x) <= LEAK)
    return het, par


def covered(n_res, n_ref):
    """X3.5: chain phai co toa do cho it nhat MIN_COVER so residue cua R(u); neu khong, 'khong cham ligand' dung trong khi pocket khong co trong cau truc."""
    return n_ref > 0 and n_res / n_ref >= MIN_COVER


def pick(cands):
    """X4: thu tu (1) nhieu vi tri co toa do, (2) it dong seq_dif, (3) do phan giai tot hon, (4) ma PDB nho hon. Chi xet chain hop le."""
    ok = [c for c in cands if c["eligible"]]
    return min(ok, key=lambda c: (-c["n_resolved"], c["n_dif"], c["resolution"], c["entry"])) if ok else None


def pdb_text(res_atoms):
    """X6: {pos: [(atom, comp, element, x, y, z)]} -> noi dung PDB chi co ATOM, chain A, so residue = vi tri UniProt."""
    out, n = [], 0
    for pos in sorted(res_atoms):
        for atom, comp, el, x, y, z in res_atoms[pos]:
            n += 1
            nm = atom if len(atom) >= 4 else " " + atom
            out.append(f"ATOM  {n % 100000:5d} {nm:<4s} {comp[:3]:>3s} A{pos:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {el[:2]:>2s}")
    out.append("END")
    return "\n".join(out) + "\n"


def coords_to_pdb(rows):
    """Dong x1_coords_aurka (co cot atom, comp, el) -> noi dung PDB y het pdb_text (de tao dau vao P2Rank tren server)."""
    d = collections.defaultdict(list)
    for r in rows:
        d[int(r["pos"])].append((r["atom"], r["comp"], r["el"], float(r["x"]), float(r["y"]), float(r["z"])))
    return pdb_text(d)


def with_coords(make, coords):
    """X5.2: bo residue khong co toa do khoi bang xep hang truoc khi lay hat giong."""
    return lambda sc, cd, nseed, link=8.0: make({q: v for q, v in sc.items() if q in cd}, cd, nseed, link)


# ------------------------------------------------------------------ LOCAL: audit va chon chain
def load_a1():
    spec = importlib.util.spec_from_file_location("a1", HERE / "a1_curate_label.py")
    a1 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(a1)
    return a1


def map_chain(a1, refrows, ch, u, res, has_ligrow):
    """Dung nhu a1.coverage: -> (cm, how)."""
    if u in a1.NOUNI:
        return {s: s for s in res}, "structure"
    lab = {s: (s, c) for s, c in res.items()}
    cm = a1.chain_map(refrows, ch, u)
    idv = a1.identity(cm, lab, u)
    if idv is not None and idv >= 0.9:
        return cm, "deposited"
    if has_ligrow:
        letters = {s: a1.ONE.get(c, "X") for s, c in res.items()}
        cm2 = dict(a1.sw_map("".join(letters.get(s, "X") for s in range(1, max(letters) + 1)), a1.seqs[u])) if letters else {}
        id2 = a1.identity(cm2, lab, u)
        if id2 is not None and id2 >= 0.9:
            return cm2, "alignment"
    return {}, "dropped"


def entry_candidates(a1, e, path, accs, ligchains, R, resol):
    """Moi (u, chain) cua mot entry -> dict ung vien (kem toa do cua chain, de chon xong thi ghi)."""
    refrows = a1.read_cat(path, "_struct_ref_seq.")
    difrows = a1.read_cat(path, "_struct_ref_seq_dif.")
    col = a1.parse_atoms(path)
    keep = np.array(col["keep"]["occ"])
    grp, comp, sid, asym, atom = (np.array(col[k]) for k in ("group_PDB", "label_comp_id", "label_seq_id", "auth_asym_id", "label_atom_id"))
    xyz, el = col["xyz"], np.array(col["type_symbol"])
    poly = sid != "."
    chains = sorted(set(asym[poly]))
    seq = {ch: {int(s): c for s, c in zip(sid[poly & (asym == ch)], comp[poly & (asym == ch)])} for ch in chains}
    # nhom HET (chi dung khi du lon va khong phai JUNK), moi alt loc
    het = []
    ih = np.where((grp == "HETATM") & ~poly & (comp != "HOH") & (comp != "DOD"))[0]
    byg = collections.defaultdict(list)
    for i in ih:
        byg[(asym[i], col["auth_seq_id"][i], comp[i])].append(i)
    for (a, n, c), idx in byg.items():
        if c not in a1.G["JUNK"] and len(idx) >= MIN_HET:
            het.append((c, xyz[idx]))
    out = []
    for u in sorted(accs):
        for ch in chains:
            cm, how = map_chain(a1, refrows, ch, u, seq[ch], (ch, u) in ligchains.get(e, ()))
            if not cm:
                continue
            m = poly & (asym == ch) & keep
            atoms = collections.defaultdict(list)
            for i in np.where(m)[0]:
                p = cm.get(int(sid[i]))
                if p is not None and 0 < p <= len(a1.seqs[u]):
                    atoms[p].append((atom[i], comp[i], el[i], *map(float, xyz[i])))
            if not atoms:
                continue
            rx = np.array([a[3:] for p in R[u] if p in atoms for a in atoms[p]])
            partner = {o: xyz[poly & (asym == o)] for o in chains if o != ch and not same_entity(seq[ch], seq[o])}
            lh, lp = leak_check(rx, het, partner)
            nd = sum(1 for r in difrows if r.get("pdbx_pdb_strand_id") == ch and r.get("pdbx_seq_db_accession_code", "").split("-")[0] == u)
            out.append(dict(uniprot=u, entry=e, chain=ch, how=how, resolution=resol[e], n_resolved=len(atoms), n_dif=nd,
                            n_ref_res=len([p for p in R[u] if p in atoms]), n_ref=len(R[u]), het=lh, partner=lp,
                            eligible=not lh and not lp and covered(len([p for p in R[u] if p in atoms]), len(R[u])), atoms=atoms))
    return out


def select():
    a1 = load_a1()
    R_ = HERE.parent / "results"
    c0 = tsv(R_ / "c0_inputs_2026-12-01_res3.tsv")
    R = collections.defaultdict(set)
    for r in c0:
        if r["kind"] == "ref" and r["extra"] in TIERS:
            R[r["uniprot"]] |= unpack(r["positions"])
    prot = sorted(R)
    assert len(prot) == 43, len(prot)
    gene = {r["uniprot"]: r["gene"] for r in tsv(HERE.parent / "results_label_scenarios" / "k12_genes_2026-12-05.tsv")}
    quality = max((R_).glob("a4_quality_*.tsv"), key=lambda p: p.name)
    resol = {r["id"]: float(r["resolution"]) for r in tsv(quality) if r["resolution"] and float(r["resolution"]) <= 3.0}
    paths = {e: p for e, p in a1.entry_paths(True).items() if e in resol}
    ligchains, prot_of = collections.defaultdict(set), collections.defaultdict(set)
    for r in tsv(a1.DS / "b3_ligand_contacts.tsv"):
        if r["status"].startswith("ok") and r["uniprot"] in R:
            prot_of[r["pdb"]].add(r["uniprot"])
    for r in a1.LIGROWS:
        ligchains[r["pdb"]].add((r["chain"], r["uniprot"]))
    cands, todo = collections.defaultdict(list), sorted(paths)
    for n, e in enumerate(todo):
        accs = (prot_of[e] | ({r.get("pdbx_db_accession", "").split("-")[0] for r in a1.read_cat(paths[e], "_struct_ref_seq.")})) & set(prot)
        if accs:
            for c in entry_candidates(a1, e, paths[e], accs, ligchains, R, resol):
                cands[c["uniprot"]].append(c)
        if n % 300 == 299:
            print(f"{n + 1} / {len(todo)} entry", flush=True)
    OUTD.mkdir(exist_ok=True)
    (OUTD / "x1_p2rank_in").mkdir(exist_ok=True)
    head = "uniprot gene entry chain how resolution n_resolved n_dif n_ref_res n_ref eligible leak_het leak_partner chosen".split()
    audit, sel, coords = ["\t".join(head)], ["\t".join("uniprot gene entry chain how resolution n_resolved n_dif n_ref_res n_ref n_eligible n_chains".split())], []
    chosen = {}
    for u in prot:
        ch = pick(cands[u])
        chosen[u] = ch
        for c in sorted(cands[u], key=lambda c: (c["entry"], c["chain"])):
            audit.append("\t".join(map(str, [u, gene.get(u, ""), c["entry"], c["chain"], c["how"], c["resolution"], c["n_resolved"], c["n_dif"], c["n_ref_res"],
                                             c["n_ref"], int(c["eligible"]), ",".join(c["het"]), ",".join(c["partner"]), int(c is ch)])))
        if ch is None:
            sel.append("\t".join(map(str, [u, gene.get(u, ""), "", "", "", "", "", "", "", len(R[u]), 0, len(cands[u])])))
            continue
        sel.append("\t".join(map(str, [u, gene.get(u, ""), ch["entry"], ch["chain"], ch["how"], ch["resolution"], ch["n_resolved"], ch["n_dif"], ch["n_ref_res"], ch["n_ref"],
                                       sum(1 for c in cands[u] if c["eligible"]), len(cands[u])])))
        for p in sorted(ch["atoms"]):
            for a in ch["atoms"][p]:
                coords.append(f"{u}\t{p}\t{a[3]:.3f}\t{a[4]:.3f}\t{a[5]:.3f}")
        (OUTD / "x1_p2rank_in" / f"{u}.pdb").write_text(pdb_text(ch["atoms"]), encoding="utf-8", newline="\n")
    for name, lines in ((f"x1_audit_{DATE}.tsv", audit), (f"x1_selected_{DATE}.tsv", sel), (f"x1_coords_{DATE}.tsv", ["uniprot\tpos\tx\ty\tz"] + coords)):
        (OUTD / name).write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    ok = [u for u in prot if chosen[u]]
    print(f"{len(ok)} / {len(prot)} kinase co chain hop le; khong co: {[gene.get(u, u) for u in prot if not chosen[u]]}")


def aurka():
    """X11: chi AURKA (O14965); cau truc 4J8N ('Aurora A Kinase Apo', khong co nhom non-polymer nao ngoai nuoc) tai tu RCSB vao results_experimental_structure/x1_aurka_4J8N.cif.gz."""
    a1 = load_a1()
    R = set()
    for r in tsv(HERE.parent / "results" / "c0_inputs_2026-12-01_res3.tsv"):
        if r["kind"] == "ref" and r["uniprot"] == "O14965" and r["extra"] in TIERS:
            R |= unpack(r["positions"])
    path = OUTD / "x1_aurka_4J8N.cif.gz"
    cs = entry_candidates(a1, "4J8N", path, {"O14965"}, {}, {"O14965": R}, {"4J8N": 3.135})
    ch = pick(cs)
    assert ch is not None and len(cs) == 4, [(c["chain"], c["eligible"], c["het"], c["partner"], c["n_ref_res"]) for c in cs]
    for c in cs:
        print(c["chain"], c["how"], "resolved", c["n_resolved"], "ref", c["n_ref_res"], "/", c["n_ref"], "dif", c["n_dif"], "eligible", c["eligible"], "chosen", c is ch)
    (OUTD / "x1_p2rank_in_aurka").mkdir(exist_ok=True)
    (OUTD / "x1_p2rank_in_aurka" / "O14965.pdb").write_text(pdb_text(ch["atoms"]), encoding="utf-8", newline="\n")
    T = "\t"
    co = [T.join(("uniprot", "pos", "x", "y", "z", "atom", "comp", "el"))] + [T.join(("O14965", str(p), f"{a[3]:.3f}", f"{a[4]:.3f}", f"{a[5]:.3f}", a[0], a[1], a[2])) for p in sorted(ch["atoms"]) for a in ch["atoms"][p]]
    se = [T.join("uniprot gene entry chain how resolution n_resolved n_dif n_ref_res n_ref n_eligible n_chains".split()),
          T.join(map(str, ["O14965", "AURKA", "4J8N", ch["chain"], ch["how"], ch["resolution"], ch["n_resolved"], ch["n_dif"], ch["n_ref_res"], ch["n_ref"], sum(c["eligible"] for c in cs), len(cs)]))]
    for name, lines in ((f"x1_coords_aurka_{DATE}.tsv", co), (f"x1_selected_aurka_{DATE}.tsv", se)):
        (OUTD / name).write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    print("chon chain", ch["chain"], "cua 4J8N;", len(co) - 1, "nguyen tu")


# ------------------------------------------------------------------ SERVER: danh gia
def server_mods():
    spec = importlib.util.spec_from_file_location("k12", HERE / "k12_label_scenarios.py")
    sys.argv = ["k12"] + ARGV[1:]
    k12 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(k12)
    sys.argv = ARGV
    d7, e2, d11 = k12.server_mods()
    return k12, d7, d11


def read_p2(c1, d, suffix):
    """Giong c1.read_p2rank nhung doc <U>.<suffix>_{residues,predictions}.csv trong thu muc d."""
    def f(u):
        rs = {}
        for r in csv.DictReader(open(d / f"{u}.{suffix}_residues.csv", encoding="utf-8", newline="")):
            k = {x.strip(): (v.strip() if v else "") for x, v in r.items()}
            rs[int(k["residue_label"])] = float(k["score"])
        out = []
        for r in csv.DictReader(open(d / f"{u}.{suffix}_predictions.csv", encoding="utf-8", newline="")):
            k = {x.strip(): (v.strip() if v else "") for x, v in r.items()}
            res = {int(x.split("_")[1]) for x in k["residue_ids"].split() if "_" in x}
            res = set(sorted(res, key=lambda q: -rs.get(q, 0.0))[:c1.CAP])
            out.append(dict(rank=int(k["rank"]), res=res, score=float(k["score"])))
        return sorted(out, key=lambda p: p["rank"])
    return f


def runs_x(k12, d7, d11, predset, dp, mode, ex, coords, keep):
    """mode: 'apo_all' (43 kinase, cau truc Boltz-2), 'apo_E' (chi kinase hop le), 'exp_E' (cau truc thuc nghiem, kinase hop le)."""
    c1 = d7.load_c1()
    if dp:
        d11.with_dp(c1)
    name, pdir, prefix = predset
    c1.PRED = c1.ROOT / "experiments" / pdir
    H = c1.IN / "k12" / f"k12_c0_inputs_H_{k12.DATE}.tsv"
    c1.newest = (lambda n0: lambda pat: H if pat.startswith("c0_inputs") else n0(pat))(c1.newest)
    c1.make_pockets = with_coords(c1.make_pockets, None)
    if mode != "apo_all":
        rr = c1.read_reference
        def restricted():
            refs, atp, unk, clu, length = rr()
            return tuple({u: v for u, v in d.items() if u in keep} for d in (refs, atp, unk, clu, length))
        c1.read_reference = restricted
    if mode == "exp_E":
        c1.read_apo = lambda u: coords[u]
        c1.read_p2rank = read_p2(c1, c1.ROOT / "external" / "p2rank_out_exp", "pdb")
    out = []
    for v, method, sp, seed, nm, res in d7.run_all(c1, d7.VARIANTS[:1], (("seq", prefix),)):
        if name != "pub" and method not in ("Q", "DC"):
            continue
        out.append((method, seed, nm, res))
    return c1, out


def read_exp(IN):
    sel = {r["uniprot"]: r for r in tsv(IN / f"x1_selected{TAG}_{DATE}.tsv")}
    coords = collections.defaultdict(lambda: collections.defaultdict(list))
    for r in tsv(IN / f"x1_coords{TAG}_{DATE}.tsv"):
        coords[r["uniprot"]][int(r["pos"])].append([float(r["x"]), float(r["y"]), float(r["z"])])
    coords = {u: {p: np.array(v) for p, v in d.items()} for u, d in coords.items()}
    return sel, coords


def rate(h):
    return sum(h.values()) / len(h) if h else float("nan")


def ms(v):
    return f"{v[0]:.3f}" if len(v) == 1 else f"{statistics.mean(v):.3f} ± {statistics.stdev(v):.3f}"


def evaluate():
    k12, d7, d11 = server_mods()
    c1 = d7.load_c1()
    IN, OUT = c1.IN / "x1", c1.OUTD / ("x1_aurka" if TAG else "x1")
    OUT.mkdir(parents=True, exist_ok=True)
    sel, coords = read_exp(IN)
    keep = {u for u, r in sel.items() if r["entry"]}
    gene = {u: r["gene"] for u, r in sel.items()}
    print(f"{len(keep)} / {len(sel)} kinase hop le", flush=True)
    allruns = []                                              # (mode, predset, way, method, seed, name, res)
    for mode in ("apo_all", "apo_E", "exp_E"):
        for ps in k12.PREDSETS:
            for way, dp in (("SL", False), ("DP", True)):
                _, got = runs_x(k12, d7, d11, ps, dp, mode, None, coords, keep)
                allruns += [(mode, ps[0], way, m, sd, nm.replace(" [", f" ({ps[0]}) [") if m in ("Q", "DC") else nm, res) for m, sd, nm, res in got]
                print(mode, ps[0], way, "xong", flush=True)
    # X9: apo, du 43 kinase = dung dong H cua k12_counts
    want = {tuple(r[k] for k in ("predset", "way", "method", "seed")): r for r in tsv(c1.OUTD / "k12" / "k12_counts.tsv") if r["scen"] == "H"}
    n = 0
    for mode, ps, way, m, sd, nm, res in allruns:
        if mode != "apo_all":
            continue
        w = want[(ps, way, m, sd)]
        got = [sum(res["hits"][k].values()) for k in KS]
        assert [int(w[f"h{k}"]) for k in KS] == got and int(w["kinases"]) == len(res["kinases"]) and int(w["cand"]) == sum(res["n_cand"]), (ps, way, m, sd, got)
        n += 1
    assert n == len(want), (n, len(want))
    print(f"selftest ok: apo, 43 kinase, dung lai {n} dong H cua k12_counts.tsv (Top-k va so ung vien)", flush=True)

    head = "mode predset way method seed kinases ref_T1 ref_T2 ref_T3 cand h1 h3 h5 h10 t1_3 t2_3 t3_3 t1_10 t2_10 t3_10 cov1 cov3 cov5 cov10 atp_found ci3".split()
    rows = ["\t".join(head)]
    pk = ["mode\tpredset\tway\tmethod\tseed\tuniprot\tgene\th1\th3\th5\th10"]
    for mode, ps, way, m, sd, nm, res in allruns:
        lo, hi = c1.boot_ci(res["hits"][3], res["clu"])
        rows.append("\t".join(map(str, [mode, ps, way, m, sd, len(res["kinases"])] + [res["tot_ref"][t] for t in TIERS] + [sum(res["n_cand"])] +
                                 [sum(res["hits"][k].values()) for k in KS] + [sum(res["hits_t"][t][k].values()) for k in (3, 10) for t in TIERS] +
                                 [res["cov"][k] for k in KS] + [sum(1 for a in res["atp_ranks"] if a), f"{lo:.3f}-{hi:.3f}"])))
        for u in res["kinases"]:
            pk.append("\t".join(map(str, [mode, ps, way, m, sd, u, gene.get(u, "")] + [res["hits"][k][u] for k in KS])))
    (OUT / "x1_counts.tsv").write_text("\n".join(rows) + "\n", encoding="utf-8", newline="\n")
    (OUT / "x1_per_kinase.tsv").write_text("\n".join(pk) + "\n", encoding="utf-8", newline="\n")

    grp = collections.defaultdict(list)
    for mode, ps, way, m, sd, nm, res in allruns:
        grp[(mode, way, nm.split(" [")[0])].append(res)
    names = list(dict.fromkeys(nm.split(" [")[0] for mode, ps, way, m, sd, nm, res in allruns))
    r0 = {mo: grp[(mo, "SL", names[0])][0] for mo in ("apo_all", "apo_E", "exp_E")}
    M = [f"# X1 — xep hang pocket tren cau truc thuc nghiem, bac A ({DATE})", "",
         "Sinh boi `pocket_ranking/tools/x1_experimental_structure.py eval` tren server. Quy tac: `16_rules_experimental_structure_2026-12-06.md`.",
         "apo, 43 = cau truc Boltz-2, du 43 kinase (bang da cong bo, dung lai dung dong H cua k12_counts); apo, E = cau truc Boltz-2 tren cac kinase co chain hop le; "
         "thuc nghiem, E = chain thuc nghiem da chon tren cung tap E.",
         "Mo hinh: trung binh ± do lech chuan mau qua ba seed; baseline: mot lan chay, khoang bootstrap cum 1000 lan seed 2026 o Top-3.",
         "(pub) = experiments/pred; (S1) = experiments/pred_single.", "",
         "## Mau so", "", "| Tap | Kinase | Reference T1 | T2 | T3 | Tong |", "|---|---:|---:|---:|---:|---:|"]
    lab = {"apo_all": "apo, 43", "apo_E": "apo, E", "exp_E": "thuc nghiem, E"}
    for mo in lab:
        tr = r0[mo]["tot_ref"]
        M.append(f"| {lab[mo]} | {len(r0[mo]['kinases'])} | {tr['T1']} | {tr['T2']} | {tr['T3']} | {sum(tr.values())} |")
    for way, wname in (("SL", "single linkage 8 A (quy tac chinh)"), ("DP", "density peaks 8 A (phu luc)")):
        M += ["", f"## Top-k gop — {wname}", "", "| Phuong phap | Cau truc | Top-1 | Top-3 | Top-5 | Top-10 | Ung vien/kinase |", "|---|---|---|---|---|---|---:|"]
        for nm in names:
            for mo in lab:
                rs = grp[(mo, way, nm)]
                cells = [ms([rate(r["hits"][k]) for r in rs]) for k in KS]
                if len(rs) == 1:
                    lo, hi = c1.boot_ci(rs[0]["hits"][3], rs[0]["clu"])
                    cells[1] += f" [{lo:.3f}–{hi:.3f}]"
                M.append(f"| {nm} | {lab[mo]} | " + " | ".join(cells) + f" | {statistics.mean(statistics.mean(r['n_cand']) for r in rs):.1f} |")
        for t in TIERS:
            M += ["", f"### Tang {t} — {wname}", "", "| Phuong phap | " + " | ".join(f"{lab[mo]} Top-3 | {lab[mo]} Top-10" for mo in lab) + " |", "|---|" + "---|" * (2 * len(lab))]
            for nm in names:
                cells = []
                for mo in lab:
                    rs = grp[(mo, way, nm)]
                    for k in (3, 10):
                        cells.append(ms([rate(r["hits_t"][t][k]) for r in rs]) if rs[0]["hits_t"][t][k] else "-")
                M.append(f"| {nm} | " + " | ".join(cells) + " |")
            M += ["", "Kinase trong tang: " + ", ".join(f"{lab[mo]} {len(r0[mo]['hits_t'][t][3])}" for mo in lab)]
        M += ["", f"### Do phu Top-3 / Top-10 — {wname}", "", "| Phuong phap | " + " | ".join(lab.values()) + " |", "|---|" + "---|" * len(lab)]
        for nm in names:
            M.append(f"| {nm} | " + " | ".join(
                f"{statistics.mean(r['cov'][3] for r in grp[(mo, way, nm)]):.1f} / {statistics.mean(r['cov'][10] for r in grp[(mo, way, nm)]):.1f} "
                f"(/{sum(r0[mo]['tot_ref'].values())})" for mo in lab) + " |")
    # bang tung kinase: apo, E -> thuc nghiem, E
    cols = (("P2", "pub", "P2Rank"), ("c0", "pub", "c0"), ("c1", "pub", "c1"), ("Q", "pub", "Probe (pub)"), ("DC", "pub", "DeepCoF (pub)"),
            ("Q", "S1", "Probe (S1)"), ("DC", "S1", "DeepCoF (S1)"))
    acc = collections.defaultdict(lambda: [0, 0, 0, 0])
    for mode, ps, way, m, sd, nm, res in allruns:
        if mode == "apo_all":
            continue
        for u in res["kinases"]:
            for i, k in enumerate(KS):
                acc[(way, u, mode, m, ps)][i] += res["hits"][k][u]
    for way, wname in (("SL", "single linkage 8 A"), ("DP", "density peaks 8 A")):
        M += ["", f"## Tung kinase — {wname} (bon chu so = so lan trung o Top-1, 3, 5, 10; dang 'apo → thuc nghiem')", "",
              "| Kinase | Chain | Ref | " + " | ".join(c[2] for c in cols) + " |", "|---|---|---|" + "---|" * len(cols)]
        for u in sorted(keep, key=lambda x: gene[x]):
            cell = lambda mo, m, ps: "".join(map(str, acc[(way, u, mo, m, ps)]))
            M.append(f"| {gene[u]} ({u}) | {sel[u]['entry']}:{sel[u]['chain']} | {sel[u]['n_ref']} | " +
                     " | ".join(f"{cell('apo_E', m, ps)} → {cell('exp_E', m, ps)}" for m, ps, _ in cols) + " |")
    if TAG:                                                    # X11: danh sach ung vien cua AURKA, mot seed (2026) cho moi mo hinh
        H = c1.IN / "k12" / f"k12_c0_inputs_H_{k12.DATE}.tsv"
        M += ["", "## AURKA — reference pocket (T1-T3, reference H)", "", "| Id | Tang | Residue |", "|---|---|---|"]
        M += [f"| {r['key']} | {r['extra']} | {r['positions']} |" for r in tsv(H) if r["kind"] == "ref" and r["uniprot"] == "O14965"]
        for way in ("SL", "DP"):
            for mode in ("apo_E", "exp_E"):
                for mo, ps, w, m, sd, nm, res in allruns:
                    if mo != mode or w != way or sd not in ("-", "2026"):
                        continue
                    rows_u = [r for r in res["rows"] if r["uniprot"] == "O14965"]
                    M += ["", f"### AURKA — {nm} — {lab[mode]} — {way}", "", "| Hang | Hang goc | Residue (n) | Diem | Khop reference | Jaccard |", "|---|---|---|---|---|---|"]
                    for r in rows_u:
                        if r["rank"] == "ATP" or int(r["rank"]) <= 10:
                            M.append(f"| {r['rank']} | {r['rank_raw']} | {r['residues'] or '-'} ({r['n_res']}) | {r['score'] or '-'} | {r['matched_ref'] or '-'} | {r['jaccard'] or '-'} |")
    (OUT / "x1_report.md").write_text("\n".join(M) + "\n", encoding="utf-8", newline="\n")
    print("\n".join(M[:40]))


# ------------------------------------------------------------------ selftest
def selftest():
    a = {i: "ALA" for i in range(1, 31)}
    b = dict(a); b[3] = "GLY"
    assert same_entity(a, b) and not same_entity(a, {i: "GLY" for i in range(1, 31)}) and not same_entity(a, {i: "ALA" for i in range(1, 10)})
    ref = np.array([[0.0, 0, 0], [1.0, 0, 0]])
    assert min_dist(ref, np.array([[4.0, 0, 0]])) == 3.0 and min_dist(ref, np.zeros((0, 3))) == float("inf")
    het = [("ATP", np.array([[5.0, 0, 0]])), ("XYZ", np.array([[1.0, 3.9, 0]])), ("FAR", np.array([[0.0, 9, 0]]))]
    assert leak_check(ref, het, {"B": np.array([[0.0, 5.0, 0]]), "C": np.array([[1.0, 4.0, 0]])}) == (["ATP", "XYZ"], ["C"])      # ATP o dung 4,0 A: tinh (<=); FAR 9 A: khong
    mk = lambda e, n, nd, rs, ok: dict(entry=e, n_resolved=n, n_dif=nd, resolution=rs, eligible=ok)
    cs = [mk("2AAA", 200, 0, 2.0, True), mk("1BBB", 250, 5, 2.5, True), mk("1CCC", 300, 0, 1.0, False), mk("1DDD", 250, 2, 2.5, True), mk("1EEE", 250, 2, 2.5, True)]
    assert covered(5, 10) and not covered(4, 10) and not covered(0, 0)
    assert pick(cs)["entry"] == "1DDD" and pick([mk("1X", 9, 0, 1.0, False)]) is None and pick([]) is None
    txt = pdb_text({7: [("CA", "ALA", "C", 1.0, 2.0, 3.0)], 5: [("N", "GLY", "N", 4.0, 5.0, 6.0), ("CA", "GLY", "C", 7.0, 8.0, 9.0)]}).splitlines()
    assert txt[0][17:20] == "GLY" and txt[0][21:26] == "A   5" and txt[2][22:26] == "   7" and txt[-1] == "END" and txt[0][30:38] == "   4.000", txt[0]
    assert all(len(l) >= 78 for l in txt[:-1])
    rows = [dict(pos="5", atom="N", comp="GLY", el="N", x="4.0", y="5.0", z="6.0"), dict(pos="7", atom="CA", comp="ALA", el="C", x="1.0", y="2.0", z="3.0")]
    assert coords_to_pdb(rows) == pdb_text({5: [("N", "GLY", "N", 4.0, 5.0, 6.0)], 7: [("CA", "ALA", "C", 1.0, 2.0, 3.0)]})
    mp = with_coords(lambda sc, cd, nseed, link=8.0: sorted(sc, key=lambda q: -sc[q])[:nseed], None)
    assert mp({1: 0.9, 2: 0.8, 3: 0.7}, {2: 0, 3: 0}, 2) == [2, 3]                     # residue 1 khong toa do: khong lam hat giong
    print("selftest ok: entity, ranh gioi 4,0 A, thu tu chon, ghi PDB, loc residue khong toa do")


if __name__ == "__main__":
    if "--selftest" in ARGV:
        selftest()
    elif "select" in ARGV:
        select()
    elif "aurka" in ARGV:
        aurka()
    elif "pdb" in ARGV:                                       # server: tao PDB cho P2Rank tu file toa do
        d = pathlib.Path(ARGV[ARGV.index("pdb") + 1])
        (d / "O14965.pdb").write_text(coords_to_pdb(tsv(d / f"x1_coords_aurka_{DATE}.tsv")), encoding="utf-8", newline="\n")
    elif "eval" in ARGV:
        evaluate()
    else:
        print(__doc__)
