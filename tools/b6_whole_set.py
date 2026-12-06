"""Whole-set counts for a leave-group-out evaluation: proteins and approximate 30% clusters over EVERY kept protein of a class,
whatever the release date of its structures (b5_clusters.py and b3_filter_recount.py only counted the post-2023-06-01 tiers).

  python -I -X utf8 b6_whole_set.py

Kept ligand = same filter as b3_filter_recount.py at level L2 (also drops additives) and L3 (also drops natural ligands).
A protein belongs to a class when at least one kept ligand of that class touches one of its chains.
Reuses sw / fetch of b5_clusters.py (same BLOSUM62 aligner, same strict and loose coverage rules, single linkage).
Writes dataset_v2/b6_whole_set_<date>.txt.
shortcut: not MMseqs2 (see b5_clusters.py); single linkage gives a LOWER bound of the cluster count under each rule.
"""
import collections, csv, datetime, pathlib, sys, time

HERE = pathlib.Path(__file__).resolve().parent
exec((HERE / "b5_clusters.py").read_text(encoding="utf-8").split("SUF = sys.argv")[0])   # sw, fetch, V2, np, json, urllib ...

JUNK = set("MG ZN CA MN NA K CL CD CO NI FE FE2 CU SO4 PO4 GOL EDO PEG PGE 1PE DMS ACT FMT BME EPE MES TRS IMD NO3 SCN IOD BR PG4 PGO P6G MPD BOG LDA".split())
CLS = {"Type3": "III", "Allosteric": "IV"}
DROP = {"L2": {"additive"}, "L3": {"additive", "natural"}}
CHEM = {r["code"]: r["class"] for r in csv.DictReader(open(V2 / "chemcomp_classes.tsv", encoding="utf-8", newline=""), delimiter="\t")}
rows = [r for r in csv.DictReader(open(V2 / "b3_ligand_contacts.tsv", encoding="utf-8"), delimiter="\t") if r["status"].startswith("ok")]
assert all(r["uniprot"] for r in rows), "ligand row without a UniProt accession"

prot, chains = {}, {}
for lv, drop in DROP.items():
    for r in rows:
        if (10 <= int(r["lig_atoms"]) <= 50 and r["lig_code"] not in JUNK and int(r["n_contact"]) >= 1
                and CHEM.get(r["lig_code"], "other") not in drop and r["ligand_type"] in CLS):
            k = CLS[r["ligand_type"]]
            prot.setdefault((lv, k), set()).add(r["uniprot"])
            chains.setdefault((lv, k), set()).add((r["pdb"], r["chain"]))
assert all(prot[("L3", k)] <= prot[("L2", k)] for k in CLS.values())

accs = sorted(prot[("L2", "III")] | prot[("L2", "IV")])
seqs = fetch(accs)
with open(HERE.parent / "sources" / "search_log.tsv", "a", encoding="utf-8") as f:
    f.write(f"{datetime.date.today().isoformat()}\tuniprot\tB6-whole-set\tFASTA for {len(accs)} accessions of every kept protein\t{len(accs)}\t{len(seqs)}\n")
import gzip, re
for u in sorted(set(accs) - {a for a, s in seqs.items() if s}):          # entry empty or deleted in UniProt: use the sequence of the structure itself
    pdb = next(r["pdb"] for r in rows if r["uniprot"] == u)
    t = gzip.open(V2 / "structures" / f"{pdb}.cif.gz", "rt", encoding="utf-8", errors="replace").read()
    m = re.search(r"_entity_poly\.pdbx_seq_one_letter_code_can\s*\n;(.*?)\n;", t, re.S)
    seqs[u] = re.sub(r"\s", "", m.group(1))
    print(f"{u}: no sequence in UniProt, took {len(seqs[u])} residues from {pdb}")
assert all(seqs.get(a) for a in accs), [a for a in accs if not seqs.get(a)]
t0 = time.time()
pair = {}
for x in range(len(accs)):
    for y in range(x + 1, len(accs)):
        pair[(accs[x], accs[y])] = sw(seqs[accs[x]], seqs[accs[y]]) + (len(seqs[accs[x]]), len(seqs[accs[y]]))
print(f"{len(pair)} pairs aligned in {time.time() - t0:.0f} s", flush=True)


def sizes(members, rule):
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
    return sorted(collections.Counter(f(i) for i in range(len(m))).values(), reverse=True)


out = [f"whole-set counts (every kept protein, any release date); approximate 30% clusters, not MMseqs2; {datetime.date.today().isoformat()}"]
for lv in DROP:
    for k, members, nch in (("III", prot[(lv, "III")], len(chains[(lv, "III")])), ("IV", prot[(lv, "IV")], len(chains[(lv, "IV")])),
                            ("III or IV", prot[(lv, "III")] | prot[(lv, "IV")], len(chains[(lv, "III")] | chains[(lv, "IV")]))):
        s, l = sizes(members, "strict"), sizes(members, "loose")
        out.append(f"{lv}  Type {k:9s} chains {nch:4d}  proteins {len(members):3d}  clusters strict {len(s):3d} (largest {s[:5]}, singletons {s.count(1)})"
                   f"  loose {len(l):3d} (largest {l[:5]}, singletons {l.count(1)})")
    out.append(f"{lv}  proteins in both III and IV: {len(prot[(lv, 'III')] & prot[(lv, 'IV')])}")
txt = "\n".join(out)
(V2 / f"b6_whole_set_{datetime.date.today().isoformat()}.txt").write_text(txt + "\n", encoding="utf-8")
print(txt)
