"""K12 (2026-12-05): xep hang pocket duoi hai cach doc nhan unknown. Quy tac ghi truoc: pocket_ranking/14_rules_label_scenarios_2026-12-05.md.
  H  : hien hanh (A, B, C bo khoi moi phep tinh, P6)        K1: A, C duong; B am        K2: A, B, C duong
  H0 : phan tach cua S5.5 - reference cua H nhung khong bo unknown khoi Jaccard

Hai buoc, mot file:
  LOCAL  python -I -X utf8 pocket_ranking/tools/k12_label_scenarios.py build
         -> pocket_ranking/results_label_scenarios/k12_c0_inputs_{H,H0,K1,K2}_<ngay>.tsv (cung dinh dang c0_inputs cua c1),
            k12_genes_<ngay>.tsv, k12_refs_<ngay>.md. Dung lai cluster, kind_of, stratum, dmin_of, rep_coords cua b1_reference_pockets.py;
            tap residue ban sao Kincore lay tu b1_copies_2026-12-01_res3.tsv, ban sao unknown-C tu a3_newlig_site_2026-12-01.tsv.
  SERVER cd C:/jupyter/Luck/ATPbinding-botlz/boltz_e0
         python -I -X utf8 pocket_ranking_in/k12_label_scenarios.py eval   (can c1, d7, e2, d11 va cac file k12_* trong pocket_ranking_in/k12/)
         -> pocket_ranking_out/k12/k12_counts.tsv, k12_per_kinase.tsv, k12_report.md. Chi thay c1.read_reference (mau cua d9) va,
            voi density peaks, c1.make_pockets (mau cua d11); bien the V0 cua d7.run_all.
--selftest: local: pack/unpack, luat kind cua K, va duong dung lai o che do H cho DUNG 119 reference pocket (residue va tang) cua c0_inputs_2026-12-01_res3.tsv.
            server: file H qua d7.run_all dung lai tung dong bang chinh c1_main_table (pred va pred_single) va dong density peaks cua e2_density_peaks.
"""
import collections, csv, importlib.util, pathlib, statistics, sys

ARGV = sys.argv
HERE = pathlib.Path(__file__).resolve().parent
DATE = "2026-12-05"
SCEN = ("H", "H0", "K1", "K2")
KS = (1, 3, 5, 10)
TIERS = ("T1", "T2", "T3")
PREDSETS = (("pub", "pred", ""), ("S1", "pred_single", "S1-"))      # (ten, thu muc experiments/, tien to arm)
TRAINED = (("K1", "pred_k12", "K1-"), ("K2", "pred_k12", "K2-"))     # buoc 2 (S10): `eval trained` -> pocket_ranking_out/k12_trained/


def pack(ps):
    s, out, i = sorted(set(ps)), [], 0
    while i < len(s):
        j = i
        while j + 1 < len(s) and s[j + 1] == s[j] + 1:
            j += 1
        out.append(str(s[i]) if i == j else f"{s[i]}-{s[j]}")
        i = j + 1
    return ",".join(out)


def unpack(t):
    out = set()
    for part in t.split(","):
        if "-" in part:
            a, b = part.split("-", 1)
            out |= set(range(int(a), int(b) + 1))
        elif part:
            out.add(int(part))
    return out


def kind_k(types, codes, drugflag, kind_of):
    """K1/K2: ban sao Allosteric khong drug-like (nguon A) va ban sao C tinh nhu ban sao duong."""
    if any(t in ("Allosteric", "C") for t in types):
        return "ref_distal"
    return kind_of(types, codes, drugflag)


def tsv(path):
    return list(csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"))


# ------------------------------------------------------------------ LOCAL: dung reference theo kich ban
def load_b1():
    spec = importlib.util.spec_from_file_location("b1", HERE / "b1_reference_pockets.py")
    b1 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(b1)
    return b1


def build_refs(b1, scen, copies, cfiles, atp_old, core, rep, xyz_of):
    """-> {u: [dict(res, stratum, kind)]} cho mot kich ban. scen 'H' chi dung ban sao Kincore va luat kind_of goc."""
    out = {}
    for u in sorted(copies):
        cps = list(copies[u]) + (list(cfiles.get(u, [])) if scen != "H" else [])
        groups = b1.cluster([c["res"] for c in cps], b1.THR)
        xyz = xyz_of(u)
        pk = []
        for g in groups:
            mem = [cps[i] for i in g]
            types, codes, dl = [c["ltype"] for c in mem], [c["code"] for c in mem], [c["drug"] for c in mem]
            res = set().union(*(c["res"] for c in mem))
            if any(c["pocket"] == atp_old[u] for c in mem):
                assert all(c["pocket"] != atp_old[u] for g2 in groups if g2 is not g for c in (cps[i] for i in g2)), u
                continue                                   # ATP pocket: khong la reference (S2)
            kind = b1.kind_of(types, codes, dl) if scen == "H" else kind_k(types, codes, dl, b1.kind_of)
            if kind != "ref_distal":
                continue
            d = b1.dmin_of(xyz, core[u], res)[0] if core[u] else b1.MAXDIST
            pk.append(dict(res=res, stratum=b1.stratum(res, core[u], d)[0], n_c=sum(1 for t in types if t == "C"),
                           n_a=sum(1 for t, x in zip(types, dl) if t == "Allosteric" and not x)))
        out[u] = pk
    return out


def build():
    b1 = load_b1()
    R = HERE.parent / "results"
    OUT = HERE.parent / "results_label_scenarios"
    OUT.mkdir(exist_ok=True)
    c0 = tsv(R / "c0_inputs_2026-12-01_res3.tsv")
    prot = sorted({r["uniprot"] for r in c0})
    core = {r["uniprot"]: unpack(r["positions"]) for r in c0 if r["kind"] == "atp"}
    unk_rows = {r["uniprot"]: r for r in c0 if r["kind"] == "unk"}
    pockets = tsv(R / "b1_pockets_2026-12-01_res3.tsv")
    atp_old = {r["uniprot"]: r["pocket_id"] for r in pockets if r["kind"] == "atp"}
    rep = {r["uniprot"]: r["rep_entry"] for r in pockets}
    gene = {r["uniprot"]: r["gene"] for r in pockets}
    copies = collections.defaultdict(list)
    for r in tsv(R / "b1_copies_2026-12-01_res3.tsv"):
        copies[r["uniprot"]].append(dict(res={int(x) for x in r["positions"].split(",") if x}, ltype=r["ltype"], code=r["code"],
                                         drug=r["drug_like"] == "1", pocket=r["pocket_id"]))
    cfiles = collections.defaultdict(list)
    n_c_copies = 0
    for r in tsv(R / "a3_newlig_site_2026-12-01.tsv"):
        res = {int(x) for x in r["residues"].split(",") if x}
        if r["uniprot"] in core and not r["stratum"].startswith("T0") and res:
            cfiles[r["uniprot"]].append(dict(res=res, ltype="C", code=r["lig_code"], drug=True, pocket=""))
            n_c_copies += 1
    assert set(copies) == set(prot) == set(atp_old), "tap protein lech"
    cache = {}

    def xyz_of(u):
        if u not in cache:
            pdb, ch = rep[u].split(":")
            path = next(p for p in (b1.DS / d / f"{pdb}.cif.gz" for d in ("structures", "structures_mut")) if p.exists())
            cache[u] = b1.rep_coords(path, ch, u)
        return cache[u]

    refs = {s: build_refs(b1, "H" if s in ("H", "H0") else "K", copies, cfiles, atp_old, core, rep, xyz_of) for s in ("H", "K1")}
    refs["H0"], refs["K2"] = refs["H"], refs["K1"]            # S2: B khong sinh reference; K2 = K1 o phia reference

    # kiem bat buoc S2: H dung lai dung 119 reference cua c0_inputs (tap residue va tang)
    want = collections.Counter((r["uniprot"], frozenset(unpack(r["positions"])), r["extra"]) for r in c0 if r["kind"] == "ref")
    got = collections.Counter((u, frozenset(p["res"]), p["stratum"]) for u, v in refs["H"].items() for p in v)
    assert got == want, ("H khong dung lai c0_inputs", list((got - want).items())[:3], list((want - got).items())[:3])

    # so residue (S1), 44 protein va protein ngoai 44
    a1 = tsv(R / "a1_label_states_2026-12-01_pdbfull_res3.tsv")
    S = lambda s: {int(x) for x in s.split(",") if x}
    cnt = collections.Counter()
    outside = collections.Counter()
    for r in a1:
        a, b, c = S(r["unknown_a"]), S(r["unknown_b"]), S(r["unknown_c"])
        if r["in_curated"] == "1":
            cnt.update(pos=int(r["n_pos"]), neg=int(r["n_neg"]), A=len(a), B=len(b), C=len(c))
        else:
            outside["K1"] += int(bool(a or c))
            outside["K2"] += int(bool(a or b or c))
    assert (cnt["pos"], cnt["neg"], cnt["A"], cnt["B"], cnt["C"]) == (984, 17699, 221, 6555, 214), cnt
    lab = {"H": (984, 17699), "H0": (984, 17699), "K1": (984 + 221 + 214, 17699 + 6555), "K2": (984 + 221 + 6555 + 214, 17699)}

    for s in SCEN:
        rows = ["kind\tuniprot\tkey\textra\tpositions"]
        for u in prot:
            for i, p in enumerate(sorted(refs[s][u], key=lambda p: (min(p["res"]), len(p["res"]))), 1):
                rows.append(f"ref\t{u}\t{u}_{s}r{i}\t{p['stratum']}\t{pack(p['res'])}")
        rows += [f"atp\t{u}\t{atp_old[u]}\t0.25\t{pack(core[u])}" for u in prot]
        rows += [f"unk\t{u}\t{unk_rows[u]['key']}\t{unk_rows[u]['extra']}\t{unk_rows[u]['positions'] if s == 'H' else ''}" for u in prot]
        (OUT / f"k12_c0_inputs_{s}_{DATE}.tsv").write_text("\n".join(rows) + "\n", encoding="utf-8", newline="\n")
    (OUT / f"k12_genes_{DATE}.tsv").write_text("uniprot\tgene\n" + "".join(f"{u}\t{gene[u]}\n" for u in prot), encoding="utf-8", newline="\n")

    hset = {(u, frozenset(p["res"])) for u, v in refs["H"].items() for p in v}
    M = [f"# K12 — reference pocket theo cach doc nhan ({DATE})", "",
         "Sinh boi `pocket_ranking/tools/k12_label_scenarios.py build`. Quy tac: `14_rules_label_scenarios_2026-12-05.md`.",
         f"Ban sao unknown-C (a3, tang khac T0) cua 44 protein: {n_c_copies}, tren {len(cfiles)} protein.", "",
         "| Kich ban | Duong / am (44 protein) | Reference (moi tang) | T0 | T1 | T2 | T3 | khong do duoc | Mau so: kinase / pocket (T1-T3) | Reference moi so voi H | Protein ngoai 44 se co duong |",
         "|---|---|---:|---:|---:|---:|---:|---:|---|---:|---:|"]
    for s in SCEN:
        allp = [(u, p) for u, v in refs[s].items() for p in v]
        t = collections.Counter(p["stratum"] for _, p in allp)
        use = [(u, p) for u, p in allp if p["stratum"] in TIERS]
        new = sum(1 for u, p in use if (u, frozenset(p["res"])) not in hset)
        M.append(f"| {s} | {lab[s][0]} / {lab[s][1]} | {len(allp)} | {t['T0']} | {t['T1']} | {t['T2']} | {t['T3']} | {t['khong do duoc']} | "
                 f"{len({u for u, _ in use})} / {len(use)} | {new} | {outside.get(s, 0)} |")
    k1 = [(u, p) for u, v in refs["K1"].items() for p in v if p["stratum"] in TIERS]
    M += ["", f"Trong {len(k1)} reference (T1-T3) cua K1: {sum(1 for _, p in k1 if p['n_c'])} co ban sao C, "
          f"{sum(1 for _, p in k1 if p['n_a'])} co ban sao Allosteric khong drug-like (nguon A), "
          f"{sum(1 for u, p in k1 if (u, frozenset(p['res'])) in hset)} giong het mot reference cua H.",
          "H0 dung reference cua H nhung khong bo unknown khoi Jaccard (phan tach S5.5). K2 = K1 o phia reference (S2: B khong co tiep xuc ligand)."]
    (OUT / f"k12_refs_{DATE}.md").write_text("\n".join(M) + "\n", encoding="utf-8", newline="\n")
    print("\n".join(M))


# ------------------------------------------------------------------ SERVER: cham diem
def load(name, argv):
    spec = importlib.util.spec_from_file_location(name, HERE / f"{name}.py")
    m = importlib.util.module_from_spec(spec)
    sys.path.insert(0, str(HERE))
    old, sys.argv = sys.argv, argv
    try:
        spec.loader.exec_module(m)
    finally:
        sys.argv = old
    return m


def server_mods():
    rootarg = ["--root", ARGV[ARGV.index("--root") + 1]] if "--root" in ARGV else []
    d11 = load("d11_density_domain", ["d11"] + rootarg)       # nap luon d7 va e2 nhu d11
    return d11.d7, d11.e2, d11


def runs(d7, d11, scen_file, predset, dp):
    """-> list (method, seed, name, res) cua bien the V0 cho mot kich ban, mot bo diem, mot cach gom."""
    c1 = d7.load_c1()
    if dp:
        d11.with_dp(c1)
    name, pdir, prefix = predset
    c1.PRED = c1.ROOT / "experiments" / pdir
    newest0 = c1.newest
    c1.newest = lambda pat: scen_file if pat.startswith("c0_inputs") else newest0(pat)
    split = (("seq", prefix),)
    out = []
    for v, method, sp, seed, nm, res in d7.run_all(c1, d7.VARIANTS[:1], split):
        if name != "pub" and method not in ("Q", "DC"):
            continue                                            # baseline khong phu thuoc bo diem
        out.append((method, seed, nm, res))
    return c1, out


def server_selftest():
    d7, e2, d11 = server_mods()
    c1 = d7.load_c1()
    H = c1.IN / "k12" / f"k12_c0_inputs_H_{DATE}.tsv"
    date = c1.newest("c0_inputs_*.tsv").stem.replace("c0_inputs_", "")
    for ps, table in ((PREDSETS[0], c1.OUTD / f"c1_main_table_{date}.md"), (PREDSETS[1], c1.OUTD / "s1_single" / f"c1_main_table_{date}.md")):
        want = {}
        for line in table.read_text(encoding="utf-8").splitlines():
            c = [x.strip() for x in line.strip().strip("|").split("|")]
            if line.startswith("| ") and len(c) == 6 and "[" in c[1]:
                want.setdefault(c[0], c[1:5])
        _, got = runs(d7, d11, H, ps, False)
        for m, sd, nm, res in got:
            assert want[nm] == [c1.fmt(res, k) for k in KS], (ps[0], nm)
        print(f"selftest {ps[0]}: {len(got)} dong single linkage cua {table.name} dung lai tu file H")
    want = {}
    for line in (c1.OUTD / f"e2_density_peaks_{date}.md").read_text(encoding="utf-8").splitlines():
        c = [x.strip() for x in line.strip().strip("|").split("|")]
        if line.startswith("| ") and len(c) == 8 and c[1] == "H density peaks":
            want[c[0]] = c[2:6]
    _, got = runs(d7, d11, H, PREDSETS[0], True)
    n = 0
    for m, sd, nm, res in got:
        if nm in want:
            assert want[nm] == [c1.fmt(res, k) for k in KS], nm; n += 1
    assert n == 8, n
    print(f"selftest ok: density peaks {n} dong cua e2_density_peaks_{date}.md dung lai tu file H")


def ms(v):
    return f"{v[0]:.3f}" if len(v) == 1 else f"{statistics.mean(v):.3f} ± {statistics.stdev(v):.3f}"


def evaluate():
    d7, e2, d11 = server_mods()
    c1 = d7.load_c1()
    trained = "trained" in ARGV
    pss = PREDSETS + TRAINED if trained else PREDSETS
    IN, OUT = c1.IN / "k12", c1.OUTD / ("k12_trained" if trained else "k12")
    OUT.mkdir(parents=True, exist_ok=True)
    gene = {r["uniprot"]: r["gene"] for r in tsv(IN / f"k12_genes_{DATE}.tsv")}
    allruns = []                                               # (scen, predset, way, method, seed, name, res)
    for s in SCEN:
        f = IN / f"k12_c0_inputs_{s}_{DATE}.tsv"
        for ps in pss:
            for way, dp in (("SL", False), ("DP", True)):
                _, got = runs(d7, d11, f, ps, dp)
                allruns += [(s, ps[0], way, m, sd, nm.replace(" [", f" ({ps[0]}) [") if m in ("Q", "DC") else nm, res) for m, sd, nm, res in got]
                print(s, ps[0], way, "xong", flush=True)
    # so dem tho
    head = "scen predset way method seed kinases ref_T1 ref_T2 ref_T3 cand h1 h3 h5 h10 t1_3 t2_3 t3_3 t1_10 t2_10 t3_10 cov1 cov3 cov5 cov10 atp_found ci3".split()
    rows = ["\t".join(head)]
    pk_rows = ["scen\tpredset\tway\tmethod\tseed\tuniprot\tgene\tn_ref\tref_tiers\th1\th3\th5\th10"]
    for s, ps, way, m, sd, nm, res in allruns:
        lo, hi = c1.boot_ci(res["hits"][3], res["clu"])
        rows.append("\t".join(map(str, [s, ps, way, m, sd, len(res["kinases"])] + [res["tot_ref"][t] for t in TIERS] +
                                  [sum(res["n_cand"])] + [sum(res["hits"][k].values()) for k in KS] +
                                  [sum(res["hits_t"][t][k].values()) for k in (3, 10) for t in TIERS] +
                                  [res["cov"][k] for k in KS] + [sum(1 for a in res["atp_ranks"] if a), f"{lo:.3f}-{hi:.3f}"])))
    (OUT / "k12_counts.tsv").write_text("\n".join(rows) + "\n", encoding="utf-8", newline="\n")

    # bang tung kinase: tang cua reference doc tu file kich ban
    tiers = {}
    for s in SCEN:
        t = collections.defaultdict(list)
        for r in tsv(IN / f"k12_c0_inputs_{s}_{DATE}.tsv"):
            if r["kind"] == "ref" and r["extra"] in TIERS:
                t[r["uniprot"]].append(r["extra"])
        tiers[s] = t
    for s, ps, way, m, sd, nm, res in allruns:
        for u in res["kinases"]:
            pk_rows.append("\t".join(map(str, [s, ps, way, m, sd, u, gene.get(u, ""), len(tiers[s][u]), "".join(x[1] for x in sorted(tiers[s][u]))] +
                                         [res["hits"][k][u] for k in KS])))
    (OUT / "k12_per_kinase.tsv").write_text("\n".join(pk_rows) + "\n", encoding="utf-8", newline="\n")

    # bao cao markdown
    grp = collections.defaultdict(list)
    for s, ps, way, m, sd, nm, res in allruns:
        grp[(s, way, nm.split(" [")[0])].append(res)
    names = list(dict.fromkeys(nm.split(" [")[0] for s, ps, way, m, sd, nm, res in allruns))
    rate = lambda h: sum(h.values()) / len(h) if h else float("nan")
    M = [f"# K12 — xep hang pocket duoi ba cach doc nhan unknown ({DATE})", "",
         "Sinh boi `pocket_ranking/tools/k12_label_scenarios.py eval` tren server. Quy tac: `14_rules_label_scenarios_2026-12-05.md`.",
         "H hien hanh; H0 = reference cua H, khong bo unknown khoi Jaccard; K1 A,C duong, B am; K2 A,B,C duong.",
         "Mo hinh: trung binh ± do lech chuan mau qua ba seed; baseline: mot lan chay, khoang bootstrap cum 1000 lan seed 2026 o Top-3.",
         "(pub) = experiments/pred (diem da cong bo, nhan nam trang thai cu); (S1) = experiments/pred_single (nhan duy nhat, bai hien tai)."] + (
        ["(K1)/(K2) = experiments/pred_k12: huan luyen lai tren nhan K1/K2 (S10), cung split va cau hinh voi S1."] if trained else []) + [""]
    r0 = {s: grp[(s, "SL", names[0])][0] for s in SCEN}
    M += ["## Mau so", "", "| Kich ban | Kinase | Reference T1 | T2 | T3 | Tong |", "|---|---:|---:|---:|---:|---:|"]
    for s in SCEN:
        tr = r0[s]["tot_ref"]
        M.append(f"| {s} | {len(r0[s]['kinases'])} | {tr['T1']} | {tr['T2']} | {tr['T3']} | {sum(tr.values())} |")
    for way, wname in (("SL", "single linkage 8 A (quy tac chinh)"), ("DP", "density peaks 8 A (phu luc)")):
        M += ["", f"## Top-k gop — {wname}", "", "| Phuong phap | Kich ban | Top-1 | Top-3 | Top-5 | Top-10 | Ung vien/kinase |", "|---|---|---|---|---|---|---:|"]
        for nm in names:
            for s in SCEN:
                rs = grp[(s, way, nm)]
                cells = [ms([rate(r["hits"][k]) for r in rs]) for k in KS]
                if len(rs) == 1:
                    lo, hi = c1.boot_ci(rs[0]["hits"][3], rs[0]["clu"])
                    cells[1] += f" [{lo:.3f}–{hi:.3f}]"
                M.append(f"| {nm} | {s} | " + " | ".join(cells) + f" | {statistics.mean(statistics.mean(r['n_cand']) for r in rs):.1f} |")
        for t in TIERS:
            M += ["", f"### Tang {t} — {wname}", "", "| Phuong phap | " + " | ".join(f"{s} Top-3 | {s} Top-10" for s in SCEN) + " |",
                  "|---|" + "---|" * (2 * len(SCEN))]
            for nm in names:
                cells = []
                for s in SCEN:
                    rs = grp[(s, way, nm)]
                    for k in (3, 10):
                        cells.append(ms([rate(r["hits_t"][t][k]) for r in rs]) if rs[0]["hits_t"][t][k] else "-")
                M.append(f"| {nm} | " + " | ".join(cells) + " |")
            M.append("")
            M.append("Kinase trong tang: " + ", ".join(f"{s} {len(r0[s]['hits_t'][t][3])}" for s in SCEN))
        M += ["", f"### Do phu Top-3 / Top-10 — {wname}", "", "| Phuong phap | " + " | ".join(SCEN) + " |", "|---|" + "---|" * len(SCEN)]
        for nm in names:
            M.append(f"| {nm} | " + " | ".join(
                f"{statistics.mean(r['cov'][3] for r in grp[(s, way, nm)]):.1f} / {statistics.mean(r['cov'][10] for r in grp[(s, way, nm)]):.1f} "
                f"(/{sum(r0[s]['tot_ref'].values())})" for s in SCEN) + " |")
    (OUT / "k12_report.md").write_text("\n".join(M) + "\n", encoding="utf-8", newline="\n")
    print("\n".join(M[:60]))


# ------------------------------------------------------------------ selftest
def selftest():
    for v in ([3, 1, 2, 9, 10], [], [5], list(range(1, 50)) + [100]):
        assert unpack(pack(v)) == set(v), v
    base = lambda types, codes, dl: "goc"
    assert kind_k(["Allosteric"], ["GOL"], [False], base) == "ref_distal"     # nguon A thanh reference
    assert kind_k(["C"], ["X"], [True], base) == "ref_distal"                 # nguon C thanh reference
    assert kind_k(["Type3"], ["X"], [False], base) == "goc"                   # con lai giu luat goc
    if (HERE.parent / "results" / "b1_copies_2026-12-01_res3.tsv").exists():
        build()                                                               # assert ben trong: H dung lai 119 reference cua c0_inputs
        print("selftest ok (local): pack/unpack, kind_k, H dung lai dung 119 reference (residue va tang) cua c0_inputs_2026-12-01_res3.tsv")
    else:
        server_selftest()


if __name__ == "__main__":
    if "--selftest" in ARGV:
        selftest()
    elif "build" in ARGV:
        build()
    elif "eval" in ARGV:
        evaluate()
    else:
        print(__doc__)
