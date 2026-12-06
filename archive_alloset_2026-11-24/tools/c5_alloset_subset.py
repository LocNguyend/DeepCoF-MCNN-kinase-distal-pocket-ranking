"""C5: which of the 117 proteins have a Type3/Allosteric complex in AlloSet.
Input : AlloSet label CSV union_binders_241120_nudupchain_mdformat.csv (read by byte-range from the Zenodo zip on 2026-11-24,
        609385 bytes; path given as argument), dataset_v2/b3_ligand_contacts.tsv, dataset_v2/c4_split_k5.tsv.
Output: dataset_v2/c5_alloset_subset.tsv (one row per protein that has at least one matched AlloSet Type3/Allosteric row).
Match : an AlloSet row (PDB id, chain, ligand code) with LigandType Type3 or Allosteric is matched to our ligand row with the same key.
Run   : python -I -X utf8 c5_alloset_subset.py PATH_TO_union_binders.csv
shortcut: protein-level subset only; residue labels of the subset are all labels of those proteins (not only the matched ligands)."""
import csv, os, sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
DS = os.path.join(HERE, "..", "dataset_v2")
A = [r for r in csv.DictReader(open(sys.argv[1], encoding="utf-8")) if r["LigandType"] in ("Type3", "Allosteric")]
ours = {(r["pdb"].upper(), r["chain"], r["lig_code"]): r
        for r in csv.DictReader(open(os.path.join(DS, "b3_ligand_contacts.tsv"), encoding="utf-8"), delimiter="\t")}
fold = {r["uniprot"]: r for r in csv.DictReader(open(os.path.join(DS, "c4_split_k5.tsv"), encoding="utf-8"), delimiter="\t")}
per = defaultdict(lambda: {"entries": set(), "Type3": 0, "Allosteric": 0})
unmatched = 0
for a in A:
    o = ours.get((a["pdb"].upper(), a["chain"], a["LIG"]))
    if o is None:
        unmatched += 1
        continue
    p = per[o["uniprot"]]
    p["entries"].add(a["pdb"].upper()); p[a["LigandType"]] += 1
assert unmatched == 0, f"{unmatched} AlloSet rows without a matching ligand row in our data"
with open(os.path.join(DS, "c5_alloset_subset.tsv"), "w", encoding="utf-8", newline="") as o:
    w = csv.writer(o, delimiter="\t")
    w.writerow(["uniprot", "gene", "outer_fold", "n_entries", "n_rows_type3", "n_rows_allosteric", "pdb_entries"])
    for u in sorted(per, key=lambda x: (fold[x]["outer_fold"], x)):
        p = per[u]
        w.writerow([u, fold[u]["gene"], fold[u]["outer_fold"], len(p["entries"]), p["Type3"], p["Allosteric"], ";".join(sorted(p["entries"]))])
print("AlloSet Type3/Allosteric rows", len(A), "proteins", len(per), "entries", len({e for p in per.values() for e in p["entries"]}))
