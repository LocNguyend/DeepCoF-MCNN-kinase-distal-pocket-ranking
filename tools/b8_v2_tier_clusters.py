"""Temporal tiers for the drug-like label (V2) with approximate 30% clusters, for the classes merged and separate.

  python -I -X utf8 b8_v2_tier_clusters.py

V2 = a Kincore Type3 / Allosteric ligand with 10 to 50 heavy atoms, not in the ion/additive short list, not a crystallisation additive (b3_chem.py class
'additive'), touching at least one residue within 4.0 A (the L2 level of b3_filter_recount.py). Natural ligands (cGMP, glutathione, IHP, nucleotides) are KEPT.
Tiers (cutoff 2023-06-01, as in b3_filter_recount.py): pocket = protein with other entries before the cutoff but no kept ligand of the class before, and one after;
known = the class already before the cutoff; new = no entry at all before. Clusters: the strict and loose rules of b5_clusters.py (own aligner, single linkage,
a LOWER bound of the cluster count; the protein count is the upper bound). Writes dataset_v2/b8_v2_tier_clusters_<date>.txt.
shortcut: release date from the B1 list when the entry is there, else read from the structure file; clusters are not MMseqs2.
"""
import collections, csv, datetime, gzip, pathlib, re, sys, time

HERE = pathlib.Path(__file__).resolve().parent
exec((HERE / "b5_clusters.py").read_text(encoding="utf-8").split("SUF = sys.argv")[0])   # sw, fetch, V2, np, json ...

C1 = "2023-06-01"
JUNK = set("MG ZN CA MN NA K CL CD CO NI FE FE2 CU SO4 PO4 GOL EDO PEG PGE 1PE DMS ACT FMT BME EPE MES TRS IMD NO3 SCN IOD BR PG4 PGO P6G MPD BOG LDA".split())
CHEM = {r["code"]: r["class"] for r in csv.DictReader(open(V2 / "chemcomp_classes.tsv", encoding="utf-8", newline=""), delimiter="\t")}
FIRST = re.compile(r"^1\s+'Structure model'\s+\d+\s+\d+\s+(\d{4}-\d{2}-\d{2})", re.M)
KV = re.compile(r"^_pdbx_audit_revision_history\.revision_date\s+(\d{4}-\d{2}-\d{2})", re.M)

LEVEL = sys.argv[1] if len(sys.argv) > 1 else "V0"      # V0 = no ligand filter (the user's choice), V2 = drug-like (L2)
assert LEVEL in ("V0", "V2")
rows = [r for r in csv.DictReader(open(V2 / "b3_ligand_contacts.tsv", encoding="utf-8"), delimiter="\t")
        if r["status"].startswith("ok") and int(r["n_contact"]) >= 1
        and (LEVEL == "V0" or (10 <= int(r["lig_atoms"]) <= 50 and r["lig_code"] not in JUNK and CHEM.get(r["lig_code"], "other") != "additive"))]
b1date, by_prot = {}, collections.defaultdict(list)
for r in csv.DictReader(open(sorted(V2.glob("b1_kinase_entries_*.tsv"))[0], encoding="utf-8"), delimiter="\t"):
    b1date[r["pdb_id"]] = r["release_date"]
    for u in r["uniprot_ids"].split(";"):
        if u:
            by_prot[u].append(r["release_date"])


def date_of(e):
    if e in b1date:
        return b1date[e]
    t = gzip.open(V2 / "structures" / f"{e}.cif.gz", "rt", encoding="utf-8", errors="replace").read()
    return (FIRST.search(t) or KV.search(t)).group(1)


date = {e: date_of(e) for e in {r["pdb"] for r in rows}}
for r in rows:
    by_prot[r["uniprot"]].append(date[r["pdb"]])

tiers = {}
for klabel, types in (("III or IV merged", {"Type3", "Allosteric"}), ("Type III", {"Type3"}), ("Type IV", {"Allosteric"})):
    ch = {(r["pdb"], r["chain"]): (r["uniprot"], r["gene"], date[r["pdb"]]) for r in rows if r["ligand_type"] in types}
    pre = {u for u, g, d in ch.values() if d <= C1}
    post = {u: g for u, g, d in ch.values() if d > C1}
    tiers[klabel] = dict(pocket=sorted(u for u in post if u not in pre and any(d <= C1 for d in by_prot[u])),
                         known=sorted(u for u in post if u in pre),
                         new=sorted(u for u in post if u not in pre and not any(d <= C1 for d in by_prot[u])), gene=post)

accs = sorted({u for t in tiers.values() for k in ("pocket", "known", "new") for u in t[k]})
seqs = fetch(accs)
for u in sorted(set(accs) - {a for a, s in seqs.items() if s}):          # empty or deleted UniProt entry: sequence of the structure itself
    pdb = next(r["pdb"] for r in rows if r["uniprot"] == u)
    t = gzip.open(V2 / "structures" / f"{pdb}.cif.gz", "rt", encoding="utf-8", errors="replace").read()
    seqs[u] = re.sub(r"\s", "", re.search(r"_entity_poly\.pdbx_seq_one_letter_code_can\s*\n;(.*?)\n;", t, re.S).group(1))
assert all(seqs.get(a) for a in accs)
with open(HERE.parent / "sources" / "search_log.tsv", "a", encoding="utf-8") as f:
    f.write(f"{datetime.date.today().isoformat()}\tuniprot\tB8-v2-tiers\tFASTA for {len(accs)} accessions of the V2 tiers\t{len(accs)}\t{len(seqs)}\n")
pair = {}
for x in range(len(accs)):
    for y in range(x + 1, len(accs)):
        pair[(accs[x], accs[y])] = sw(seqs[accs[x]], seqs[accs[y]]) + (len(seqs[accs[x]]), len(seqs[accs[y]]))


def nclusters(members, rule):
    m = sorted(members)
    par = list(range(len(m)))
    def f(i):
        while par[i] != i:
            par[i] = par[par[i]]; i = par[i]
        return i
    for x in range(len(m)):
        for y in range(x + 1, len(m)):
            idn, cols, lx, ly = pair[(m[x], m[y])]
            if idn >= 0.30 and (cols >= 0.8 * lx and cols >= 0.8 * ly if rule == "strict" else cols >= 150):
                par[f(x)] = f(y)
    return len({f(i) for i in range(len(m))})


out = [f"{LEVEL} temporal tiers, cutoff {C1}; approximate 30% clusters (lower bounds, not MMseqs2); {datetime.date.today().isoformat()}; {len(rows)} ligand rows kept"]
for k, t in tiers.items():
    out.append(f"\n[{k}]")
    for name, members in (("pocket (new pocket on a known kinase)", t["pocket"]), ("known (class seen before the cutoff)", t["known"]), ("new kinase", t["new"]),
                          ("pocket + known", t["pocket"] + t["known"]), ("all three", t["pocket"] + t["known"] + t["new"])):
        out.append(f"  {name:40s} proteins {len(members):3d}  clusters strict {nclusters(members, 'strict'):3d}  loose {nclusters(members, 'loose'):3d}"
                   + (f"   {', '.join(sorted(t['gene'][u] for u in members))}" if len(members) <= 12 else ""))
txt = "\n".join(out)
(V2 / f"b8_tier_clusters_{LEVEL}_{datetime.date.today().isoformat()}.txt").write_text(txt + "\n", encoding="utf-8")
print(txt)
