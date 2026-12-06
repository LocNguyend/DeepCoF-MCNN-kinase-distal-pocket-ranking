"""Apply the ligand filter to the per-ligand labels and recount windows and tiers (before and after the filter).

  python -I -X utf8 b3_filter_recount.py

Filter (decision of 05 section 9, default of section 4): a ligand row is kept when it was located, has 10 to 50 heavy atoms,
its component code is not in the short ion/additive list, and it touches at least one residue.
A chain belongs to a class (III = Type3, IV = Allosteric) if at least one KEPT ligand of that class is in it.
Release date = first revision date read from the downloaded mmCIF itself (checked against the B1 list where both exist).
Tiers (by protein, UniProt accession), for proteins with a kept chain released after the Boltz-2 cutoff 2023-06-01:
  known   the protein already had a kept chain of this class on or before the cutoff
  pocket  no kept chain of this class before, but the protein has other PDB entries on or before the cutoff   (the primary tier)
  new     no entry of the protein at all on or before the cutoff
Writes dataset_v2/b5_tiers_filtered.json (for  b5_clusters.py filtered ) and dataset_v2/b3_filter_recount_<date>.txt.
shortcut: tiers are by protein and ligand class, not by pocket; clusters come from b5_clusters.py (approximation, not MMseqs2).
"""
import collections, csv, datetime, gzip, json, pathlib, re, sys

HERE = pathlib.Path(__file__).resolve().parent
V2 = HERE.parent / "dataset_v2"
C1, C2 = "2023-06-01", "2024-04-03"
JUNK = set("MG ZN CA MN NA K CL CD CO NI FE FE2 CU SO4 PO4 GOL EDO PEG PGE 1PE DMS ACT FMT BME EPE MES TRS IMD NO3 SCN IOD BR PG4 PGO P6G MPD BOG LDA".split())
CLS = {"Type3": "III", "Allosteric": "IV"}
LEVEL = sys.argv[1] if len(sys.argv) > 1 else "L1"            # L1 heavy-atom filter; L2 also drops additives; L3 also drops natural ligands (b3_chem.py classes)
CHEM = {r["code"]: r for r in csv.DictReader(open(V2 / "chemcomp_classes.tsv", encoding="utf-8"), delimiter="	")} if LEVEL != "L1" else {}
DROP = {"L1": set(), "L2": {"additive"}, "L3": {"additive", "natural"}}[LEVEL]
FIRST = re.compile(r"^1\s+'Structure model'\s+\d+\s+\d+\s+(\d{4}-\d{2}-\d{2})", re.M)
KV = re.compile(r"^_pdbx_audit_revision_history\.revision_date\s+(\d{4}-\d{2}-\d{2})", re.M)

rows = [r for r in csv.DictReader(open(V2 / "b3_ligand_contacts.tsv", encoding="utf-8"), delimiter="\t") if r["status"].startswith("ok")]
b1 = {}
b1path = sorted(V2.glob("b1_kinase_entries_*.tsv"))[0]
for r in csv.DictReader(open(b1path, encoding="utf-8"), delimiter="\t"):
    b1[r["pdb_id"]] = (r["release_date"], {u for u in r["uniprot_ids"].split(";") if u})
date = {}
for e in {r["pdb"] for r in rows}:
    t = gzip.open(V2 / "structures" / f"{e}.cif.gz", "rt", encoding="utf-8", errors="replace").read()      # in the full files the revision history comes after the atoms
    m = FIRST.search(t) or KV.search(t)
    date[e] = m.group(1)
mism = [e for e in date if e in b1 and b1[e][0] != date[e]]
assert not mism, f"release date differs between the structure file and the B1 list for {mism[:5]}"
by_prot = collections.defaultdict(list)                      # accession -> release dates of every entry known to B1 or to our structures
for d, ups in b1.values():
    for u in ups:
        by_prot[u].append(d)
for r in rows:
    by_prot[r["uniprot"]].append(date[r["pdb"]])

L = [f"ligand filter and recount, cutoffs {C1} (Boltz-2) and {C2} (end of the old training data); {len(rows)} located ligand rows"]
tiers_out = {}


def analyze(label, keep):
    kept = [r for r in rows if keep(r)]
    L.append(f"\n===== {label}: {len(kept)} ligand rows kept of {len(rows)} =====")
    for k in ("III", "IV"):
        ty = [t for t, c in CLS.items() if c == k][0]
        ch = {}
        for r in kept:
            if r["ligand_type"] == ty:
                ch[(r["pdb"], r["chain"])] = (r["pdb"], r["chain"], r["uniprot"], r["gene"], date[r["pdb"]])
        c = list(ch.values())
        L.append(f"[{k}] chains {len(c)}, entries {len({x[0] for x in c})}, proteins {len({x[2] for x in c})}")
        for name, lo, hi in ((f"<= {C1}", "0000", C1), (f"{C1} to {C2}", C1, C2), (f"> {C2}", C2, "9999")):
            s = [x for x in c if lo < x[4] <= hi] if not name.startswith("<=") else [x for x in c if x[4] <= C1]
            L.append(f"    {name:26s} entries {len({x[0] for x in s}):4d}  chains {len(s):4d}  proteins {len({x[2] for x in s}):3d}")
        post = {}
        for x in c:
            if x[4] > C1:
                post.setdefault(x[2], x[3])
        pre = {x[2] for x in c if x[4] <= C1}
        known = sorted(u for u in post if u in pre)
        pocket = sorted(u for u in post if u not in pre and any(d <= C1 for d in by_prot[u]))
        new = sorted(u for u in post if u not in pre and not any(d <= C1 for d in by_prot[u]))
        L.append(f"    proteins with a kept chain after {C1}: {len(post)}; known {len(known)}; POCKET (primary tier) {len(pocket)}; new {len(new)}")
        L.append("      pocket: " + ", ".join(sorted(post[u] for u in pocket)))
        L.append("      new:    " + ", ".join(sorted(post[u] for u in new)))
        L.append("      known:  " + ", ".join(sorted(post[u] for u in known)))
        if label.startswith("AFTER"):
            L.append("      ligands that keep each primary-tier protein in the tier (kept, after the cutoff):")
            for u in pocket:
                lg = collections.Counter((r["lig_code"], (CHEM.get(r["lig_code"], {}).get("name", "") or "")[:34]) for r in kept
                                         if r["uniprot"] == u and r["ligand_type"] == ty and date[r["pdb"]] > C1)
                L.append(f"        {post[u]:8s} " + "; ".join(f"{cd} {nm}" for (cd, nm), _ in lg.most_common(4)))
        if label.startswith("AFTER"):
            tiers_out[k] = {n: [[u, post[u]] for u in us] for n, us in (("known", known), ("pocket", pocket), ("new", new))}
    return kept


analyze("BEFORE the filter (every located ligand)", lambda r: True)
analyze("AFTER the filter (10 to 50 heavy atoms, not in the ion/additive list, at least one contact residue)",
        lambda r: 10 <= int(r["lig_atoms"]) <= 50 and r["lig_code"] not in JUNK and int(r["n_contact"]) >= 1
        and CHEM.get(r["lig_code"], {}).get("class", "other") not in DROP)
(V2 / f"b5_tiers_{'filtered' if LEVEL == 'L1' else LEVEL.lower()}.json").write_text(json.dumps(tiers_out, indent=1), encoding="utf-8")
txt = "\n".join(L)
(V2 / (f"b3_filter_recount_{datetime.date.today().isoformat()}.txt" if LEVEL == "L1" else f"b3_filter_recount_{LEVEL}_{datetime.date.today().isoformat()}.txt")).write_text(txt + "\n", encoding="utf-8")
print(txt)
