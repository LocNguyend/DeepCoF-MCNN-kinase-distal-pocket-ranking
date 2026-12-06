"""Is a Kincore Type3 / Allosteric ligand really outside the ATP site?  And what do the temporal tiers look like with NO ligand filter?

  python -I -X utf8 b7_atp_overlap.py

Part A (overlap). Kincore decides by two distances (third_party/Kincore-standalone2/modules/classify_ligands.py): Allosteric = at least 6.5 A from the
hinge backbone AND from the side chain of the helix-C Glu+4; Type3 = at least 6 A from the hinge and at least 3 back-pocket contacts. A ligand at the
far end of the ATP site (phosphate end, Mg ions) can pass that test. Check: in every chain that carries BOTH an ATP-site ligand (Kincore Type1, Type1.5,
Type2, ATPlike) and a Type3/Allosteric ligand, take the residues within 4.0 A of the ATP-site ligand(s) and see how many residues of the
Type3/Allosteric ligand are among them. Same 4.0 A rule and numbering as b3_labels.py (its parse_atoms and contacts are reused).
Part B (tiers). Same tiers as b3_filter_recount.py (known / pocket / new, cutoff 2023-06-01) but for the label "residue touches any Type3 or
Allosteric ligand", the classes merged and separate, under three ligand rules: V0 no filter, V1 no filter minus the ligand rows that share at least
one residue with an ATP-site ligand (only rows in chains that have one), V2 drug-like (L2 filter).
Writes dataset_v2/b7_atp_overlap_rows.tsv and dataset_v2/b7_atp_overlap_<date>.txt.
shortcut: the ATP-site residues are known only for chains that hold an ATP-site ligand; chains without one are not checked (counted as 'not checkable').
"""
import collections, csv, datetime, pathlib, re, statistics, sys

HERE = pathlib.Path(__file__).resolve().parent
exec((HERE / "b3_labels.py").read_text(encoding="utf-8").split("# ---- chains and ligands")[0])   # parse_atoms, contacts, V2, KCLS, gzip, np ...

ATP = {"Type1", "Type1.5_Back", "Type1.5_Front", "Type2", "ATPlike"}
C1 = "2023-06-01"
JUNK = set("MG ZN CA MN NA K CL CD CO NI FE FE2 CU SO4 PO4 GOL EDO PEG PGE 1PE DMS ACT FMT BME EPE MES TRS IMD NO3 SCN IOD BR PG4 PGO P6G MPD BOG LDA".split())
CHEM = {r["code"]: r["class"] for r in csv.DictReader(open(V2 / "chemcomp_classes.tsv", encoding="utf-8", newline=""), delimiter="\t")}


def cat(code, nat):
    if code in JUNK:
        return "ion or short-list additive"
    if nat < 10:
        return "small, under 10 atoms"
    if nat > 50:
        return "large, over 50 atoms"
    return {"additive": "additive (PEG family etc.)", "natural": "natural (ADP, cGMP, ...)", "other": "drug-like, 10 to 50 atoms"}[CHEM.get(code, "other")]


# ---------------- part A
chains = {}
for fn in ("Human_Allgroups_Allspatials_Alldihedrals_All.tab", "Nonhuman_Allgroups_Allspatials_Alldihedrals_All.tab"):
    for r in csv.DictReader(open(V2 / "kincore_tables" / fn, encoding="utf-8"), delimiter="\t", quoting=csv.QUOTE_NONE):
        lg = [x for x in re.split(r"[,\s]+", r["Ligand"].strip()) if x]
        ty = [x for x in re.split(r"[,\s]+", r["Ligand_type"].strip()) if x]
        if not ({"Type3", "Allosteric"} & set(ty)) or not (ATP & set(ty)):
            continue
        assert len(lg) == len(ty), (r["pdbchain"], lg, ty)
        chains[r["pdbchain"]] = (r["pdbchain"][:4].upper(), r["pdbchain"][4:], [(x.split(":")[0], x.split(":")[1], t) for x, t in zip(lg, ty)])
print(f"{len(chains)} chains with both an ATP-site ligand and a Type3/Allosteric ligand", flush=True)

ov, cache, n_noatp = [], {}, 0
for pid, (p, ch, ligs) in sorted(chains.items(), key=lambda kv: kv[1][0]):
    if p not in cache:
        cache = {p: parse_atoms(V2 / "structures" / f"{p}.cif.gz")}
    got = []
    for code, resnum, ty in ligs:
        res, _, nat, same, status = contacts(cache[p], ch, code, resnum)
        if status.startswith("ok") and res:
            got.append((code, resnum, ty, set(res), nat))
    atp = set().union(*[g[3] for g in got if g[2] in ATP])
    if not atp:
        n_noatp += 1
        continue
    for code, resnum, ty, res, nat in got:
        if ty in KCLS:
            ov.append(dict(pdb=p, chain=ch, code=code, resnum=resnum, ltype=ty, category=cat(code, nat), n_contact=len(res), n_shared=len(res & atp), atp_size=len(atp)))
with open(V2 / "b7_atp_overlap_rows.tsv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(ov[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(ov)

L = [f"B7 part A: {len(ov)} Type3/Allosteric ligand rows in chains that also hold an ATP-site ligand ({n_noatp} such chains had no readable ATP-site contacts); "
     f"overlap = residues shared with the ATP-site ligand(s), 4.0 A, {datetime.date.today().isoformat()}"]
L.append(f"{'class':5s} {'ligand category':32s} {'rows':>5s} {'share >=1 residue':>18s} {'share >=50%':>12s} {'median shared fraction':>23s}")
for k, ty in (("III", "Type3"), ("IV", "Allosteric")):
    for c in ("drug-like, 10 to 50 atoms", "additive (PEG family etc.)", "natural (ADP, cGMP, ...)", "ion or short-list additive", "small, under 10 atoms", "large, over 50 atoms"):
        s = [o for o in ov if o["ltype"] == ty and o["category"] == c]
        if s:
            fr = [o["n_shared"] / o["n_contact"] for o in s]
            L.append(f"{k:5s} {c:32s} {len(s):5d} {sum(1 for x in fr if x > 0):5d} ({sum(1 for x in fr if x > 0) / len(s):4.0%})  {sum(1 for x in fr if x >= .5):5d} ({sum(1 for x in fr if x >= .5) / len(s):4.0%})  {statistics.median(fr):10.2f}")
top = collections.Counter(o["code"] for o in ov if o["n_shared"] / o["n_contact"] >= .5)
L.append("codes most often sharing at least half of their residues with the ATP site: " + ", ".join(f"{c} {n}" for c, n in top.most_common(12)))

# ---------------- part B
FIRST = re.compile(r"^1\s+'Structure model'\s+\d+\s+\d+\s+(\d{4}-\d{2}-\d{2})", re.M)
KV = re.compile(r"^_pdbx_audit_revision_history\.revision_date\s+(\d{4}-\d{2}-\d{2})", re.M)
rows = [r for r in csv.DictReader(open(V2 / "b3_ligand_contacts.tsv", encoding="utf-8"), delimiter="\t") if r["status"].startswith("ok") and int(r["n_contact"]) >= 1]
date = {}
for e in {r["pdb"] for r in rows}:
    t = gzip.open(V2 / "structures" / f"{e}.cif.gz", "rt", encoding="utf-8", errors="replace").read()
    date[e] = (FIRST.search(t) or KV.search(t)).group(1)
by_prot = collections.defaultdict(list)
for r in csv.DictReader(open(sorted(V2.glob("b1_kinase_entries_*.tsv"))[0], encoding="utf-8"), delimiter="\t"):
    for u in r["uniprot_ids"].split(";"):
        if u:
            by_prot[u].append(r["release_date"])
for r in rows:
    by_prot[r["uniprot"]].append(date[r["pdb"]])
shared = {(o["pdb"], o["chain"], o["code"], o["resnum"]): o["n_shared"] for o in ov}
VARS = (("V0 no ligand filter", lambda r: True),
        ("V1 no filter, rows sharing a residue with an ATP-site ligand dropped", lambda r: shared.get((r["pdb"], r["chain"], r["lig_code"], r["lig_resnum"]), 0) == 0),
        ("V2 drug-like only (10 to 50 atoms, no ion, no additive)", lambda r: 10 <= int(r["lig_atoms"]) <= 50 and r["lig_code"] not in JUNK and CHEM.get(r["lig_code"], "other") != "additive"))
L.append("\nB7 part B: temporal tiers (cutoff " + C1 + "); known = protein had the class before the cutoff; pocket = protein had other entries before, the class only after; new = no entry before")
for vname, keep in VARS:
    L.append(f"\n== {vname}")
    for klabel, types in (("III or IV merged", {"Type3", "Allosteric"}), ("Type III", {"Type3"}), ("Type IV", {"Allosteric"})):
        ch = {}
        for r in rows:
            if r["ligand_type"] in types and keep(r):
                ch[(r["pdb"], r["chain"])] = (r["uniprot"], r["gene"], date[r["pdb"]])
        pre = {u for u, g, d in ch.values() if d <= C1}
        post = {u: g for u, g, d in ch.values() if d > C1}
        known = sorted(u for u in post if u in pre)
        pocket = sorted(u for u in post if u not in pre and any(d <= C1 for d in by_prot[u]))
        new = sorted(u for u in post if u not in pre and not any(d <= C1 for d in by_prot[u]))
        L.append(f"[{klabel}] chains {len(ch)}, proteins {len({v[0] for v in ch.values()})}; proteins with a chain after the cutoff {len(post)}: known {len(known)}, POCKET {len(pocket)}, new {len(new)}")
        L.append("     pocket: " + ", ".join(sorted(post[u] for u in pocket)))
        L.append("     new:    " + ", ".join(sorted(post[u] for u in new)))
txt = "\n".join(L)
(V2 / f"b7_atp_overlap_{datetime.date.today().isoformat()}.txt").write_text(txt + "\n", encoding="utf-8")
print(txt)
