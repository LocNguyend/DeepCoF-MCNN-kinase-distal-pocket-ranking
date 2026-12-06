"""B5 preview and B4 preview from the two Kincore tables (human Type3 and Allosteric chains).

  python -I -X utf8 b5_preview_counts.py

Inputs (all local): dataset_v2/kincore_tables/*.tab (untrusted external data, read as columns only),
dataset_v2/b1_kinase_entries_*.tsv (release dates, UniProt), the OLD dataset (only as the answer key for B4).
Windows: Boltz-2 cutoff 2023-06-01; end of the old training data 2024-04-03 (kept only as a reporting boundary).
shortcut: proteins are counted by UniProt accession, so independent 30%-identity clusters are fewer than printed
(paralogs such as AKT1/2/3 collapse); the 10-protein rule of 05 section 9 is NOT decidable from these counts.
shortcut: the ion/additive filter is a short explicit list, not the full B3 rule (drug-like, 10 to 50 heavy atoms).
"""
import collections, csv, datetime, glob, json, pathlib, re, sys

HERE = pathlib.Path(__file__).resolve().parent
V2 = HERE.parent / "dataset_v2"
ROOT = HERE.parents[1]
C1, C2 = "2023-06-01", "2024-04-03"
JUNK = set("MG ZN CA MN NA K CL CD CO NI FE FE2 CU SO4 PO4 GOL EDO PEG PGE 1PE DMS ACT FMT BME EPE MES TRS IMD NO3 SCN IOD BR PG4 PGO P6G MPD BOG LDA HOH UNX".split())
MODE = sys.argv[1] if len(sys.argv) > 1 else "exclusive"   # "All": human All table; "AllNH": human + non-human All tables (chains with at least one ligand of the class, mixed chains included)
ALLF = ["Human_Allgroups_Allspatials_Alldihedrals_All.tab"] + (["Nonhuman_Allgroups_Allspatials_Alldihedrals_All.tab"] if MODE == "AllNH" else [])
TABLES = {"III": ("Type3", "Human_Allgroups_Allspatials_Alldihedrals_Type3.tab"),
          "IV": ("Allosteric", "Human_Allgroups_Allspatials_Alldihedrals_Allosteric.tab")}
if MODE in ("All", "AllNH"):
    TABLES = {k: (v[0], ALLF) for k, v in TABLES.items()}
OLDCLS = {"III": "Kinase_Type_III", "IV": "Kinase_Type_ALLO"}

b1 = {}
for r in csv.DictReader(open(next(iter(sorted(glob.glob(str(V2 / "b1_kinase_entries_*.tsv"))))), encoding="utf-8"), delimiter="\t"):
    b1[r["pdb_id"]] = (r["release_date"], set(filter(None, r["uniprot_ids"].split(";"))))
by_prot = collections.defaultdict(list)           # UniProt -> release dates of ALL B1 entries (any ligand)
for d, ups in b1.values():
    for u in ups:
        by_prot[u].append(d)

L = []
chains = {}                                       # klass -> list of dict
TIERS = {}                                        # klass -> tier -> [(UniProt accession, gene)] for the proteins with a chain after the cutoff
for k, (ltype, fn) in TABLES.items():
    rows = [r for f in (fn if isinstance(fn, list) else [fn]) for r in csv.DictReader(open(V2 / "kincore_tables" / f, encoding="utf-8"), delimiter="	", quoting=csv.QUOTE_NONE)]
    out = []
    for r in rows:
        codes = [x.split(":")[0] for x in re.split(r"[,\s]+", r["Ligand"].strip()) if x]   # Kincore separates ligands by commas
        types = [x for x in re.split(r"[,\s]+", r["Ligand_type"].strip()) if x]
        mine = [c for c, t in zip(codes, types) if t == ltype] if len(codes) == len(types) else codes
        out.append(dict(pdb=r["pdbchain"][:4].upper(), chain=r["pdbchain"], up=r["UniprotID"], gene=r["GeneDomain"], grp=r["Group"],
                        lig=mine, all_types=types, state=r["Spatial_label"] + "/" + r["Chelix_label"]))
    if MODE in ("All", "AllNH"):
        out = [c for c in out if c["lig"]]
        L.append(f"  [All mode] chains with a {ltype} ligand: {len(out)}; of these also carrying a ligand of another type (mixed): {sum(1 for c in out if any(t != ltype for t in c['all_types']))}")
    chains[k] = out
    L.append(f"[{k}] Kincore table {fn}: rows {len(rows)}, entries {len({c['pdb'] for c in out})}, UniProt {len({c['up'] for c in out})}, genes {len({c['gene'] for c in out})}")
    L.append("  ligand codes of this type, top 12: " + ", ".join(f"{c} {n}" for c, n in collections.Counter(x for c in out for x in c["lig"]).most_common(12)))
    clean = [c for c in out if any(x not in JUNK for x in c["lig"])]
    L.append(f"  chains with at least one ligand not in the short ion/additive list: {len(clean)} of {len(out)}; entries {len({c['pdb'] for c in clean})}; UniProt {len({c['up'] for c in clean})}")
    L.append(f"  chains by kinase group: " + ", ".join(f"{g} {n}" for g, n in collections.Counter(c['grp'] for c in clean).most_common()))
    nob1 = {c["pdb"] for c in clean if c["pdb"] not in b1}
    L.append(f"  entries of these chains missing from the B1 universe: {len(nob1)} {sorted(nob1)[:8]}")
    L.append("  filtered chains by release window (entries / chains / UniProt):")
    for name, lo, hi in (("<= " + C1, "0000", C1), (f"{C1} to {C2}", C1, C2), ("> " + C2, C2, "9999")):
        sel = [c for c in clean if c["pdb"] in b1 and lo < b1[c["pdb"]][0] <= hi]
        if name.startswith("<="):
            sel = [c for c in clean if c["pdb"] in b1 and b1[c["pdb"]][0] <= C1]
        L.append(f"    {name:26s} entries {len({c['pdb'] for c in sel}):4d}  chains {len(sel):4d}  UniProt {len({c['up'] for c in sel}):3d}")
    # protein-level tiers for post-cutoff proteins (proxy: UniProt accession, class known from the table itself)
    pre_cls = {c["up"] for c in clean if c["pdb"] in b1 and b1[c["pdb"]][0] <= C1}
    post = {}
    for c in clean:
        if c["pdb"] in b1 and b1[c["pdb"]][0] > C1:
            post.setdefault(c["up"], c)
    known = [u for u in post if u in pre_cls]
    pocket = [u for u in post if u not in pre_cls and any(d <= C1 for d in by_prot.get(u, []))]
    new = [u for u in post if u not in pre_cls and not any(d <= C1 for d in by_prot.get(u, []))]
    TIERS[k] = {n: sorted((u, post[u]["gene"]) for u in us) for n, us in (("known", known), ("pocket", pocket), ("new", new))}
    L.append(f"  proteins with a filtered {k} chain after {C1}: {len(post)}; same class already before (T-known proxy) {len(known)}; "
             f"protein has earlier entries of any kind but not this class (T-pocket proxy) {len(pocket)}; no earlier entry at all (T-protein proxy) {len(new)}")
    L.append("    T-pocket proxy proteins: " + ", ".join(sorted(post[u]["gene"] for u in pocket)))
    L.append("    T-protein proxy proteins: " + ", ".join(sorted(post[u]["gene"] for u in new)))
    L.append("    T-known proxy proteins: " + ", ".join(sorted(post[u]["gene"] for u in known)))

# ---- B4 preview: agreement with the OLD labels, human chains only (uniprot ends with _HUMAN)
old = [json.loads(l) for l in open(ROOT / "datasets/phase3_clusterB_alphac/phase3_dataset.jsonl", encoding="utf-8")]
L.append("\nB4 preview: old labels (human chains) against the Kincore tables, chain by chain")
for k in ("III", "IV"):
    o = {r["id"] for r in old if OLDCLS[k] in r["labelled_classes"] and (MODE == "AllNH" or r["uniprot"].endswith("_HUMAN"))}
    t = {c["chain"] for c in chains[k]}
    both = o & t
    L.append(f"  {k}: old human chains {len(o)}; Kincore table chains {len(t)}; in both {len(both)}; old only {len(o - t)}; table only {len(t - o)}")
    oo = sorted(o - t)[:6]
    L.append(f"    old-only examples {oo}; table-only examples {sorted(t - o)[:6]}")
    late = [x for x in t - o if x[:4].upper() in b1 and b1[x[:4].upper()][0] > C2]
    L.append(f"    table-only chains released after {C2} (cannot be in the old data): {len(late)}; table-only released on or before it: {len(t - o) - len(late)}")
txt = "\n".join(L)
if MODE in ("All", "AllNH"):
    (V2 / f"b5_tiers_{MODE.lower()}.json").write_text(json.dumps(TIERS, indent=1), encoding="utf-8")
(V2 / (f"b5_preview_{datetime.date.today().isoformat()}.txt" if MODE == "exclusive" else f"b5_preview_{MODE.lower()}_{datetime.date.today().isoformat()}.txt")).write_text(txt + "\n", encoding="utf-8")
print(txt)
