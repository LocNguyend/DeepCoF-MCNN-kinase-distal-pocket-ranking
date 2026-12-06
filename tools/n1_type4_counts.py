"""N1: counts for the Type IV (Kincore "Allosteric") dataset, one counts file for 14_dataset_design.md.

  python -I -X utf8 n1_type4_counts.py

Reads  dataset_v2/c1_protein_labels_typeIV58.tsv (positives by protein, UniProt numbering), c4_clusters_human58.tsv (cluster of each protein),
       c4_split_k5_human58.tsv (fold roles), b3_ligand_contacts.tsv + chemcomp_classes.tsv + b1_kinase_entries_*.tsv (ligand rows, drug-like flag, release dates).
Writes dataset_v2/n1_type4_counts58_<date>.txt and n1_roles58_f<k>.tsv (for dataset_audit.py split).
No threshold is applied: the user waived the stop rule on 2026-11-25. No before/after-date split either: the user removed the Boltz-2 cutoff tier on 2026-11-25.
Drug-like = same rule as c1_merge_by_protein.py (10 to 50 heavy atoms, not in JUNK, not additive).
"""
import collections, csv, datetime, pathlib

HERE = pathlib.Path(__file__).resolve().parent
V2 = HERE.parent / "dataset_v2"
JUNK = set("MG ZN CA MN NA K CL CD CO NI FE FE2 CU SO4 PO4 GOL EDO PEG PGE 1PE DMS ACT FMT BME EPE MES TRS IMD NO3 SCN IOD BR PG4 PGO P6G MPD BOG LDA".split())
tsv = lambda p: list(csv.DictReader(open(p, encoding="utf-8", newline=""), delimiter="\t"))

lab = {r["uniprot"]: r for r in tsv(V2 / "c1_protein_labels_typeIV58.tsv")}
clu = {l[0]: l[2] for l in csv.reader(open(V2 / "c4_clusters_human58.tsv", encoding="utf-8"), delimiter="\t") if l[0] in lab}
assert set(clu) == set(lab), "every protein needs a cluster"
split = {r["uniprot"]: r for r in tsv(V2 / "c4_split_k5_human58.tsv") if r["uniprot"] in lab}
S = lambda s: {int(i) for i in s.split(",") if i}
anyd = {u: S(r["pos"]) for u, r in lab.items()}
length = {u: int(r["length"]) for u, r in lab.items()}

L = [f"N1 counts, Type IV only label, 58 proteins (the 68 minus the 10 longest, decision 2026-11-26), {datetime.date.today().isoformat()}; no threshold applied (stop rule waived by the user 2026-11-25)"]


def row(name, units):
    units = list(units)
    L.append(f"{name:58s} proteins {len(units):3d}  clusters {len({clu[u] for u in units}):3d}")


tot_res, tot_pos = sum(length.values()), sum(len(v) for v in anyd.values())
L.append(f"residues {tot_res}; positive residues (any date) {tot_pos}; positive rate {tot_pos / tot_res:.4f}")
row("in the table", lab)
row("with >=1 positive residue, any date", [u for u in lab if anyd[u]])

# ligand rows at protein level: drug-like flag
CHEM = {r["code"]: r["class"] for r in tsv(V2 / "chemcomp_classes.tsv")}
rows = [r for r in tsv(V2 / "b3_ligand_contacts.tsv") if r["ligand_type"] == "Allosteric" and r["status"].startswith("ok") and int(r["n_contact"]) >= 1 and r["uniprot"] in lab]
drug = lambda r: 10 <= int(r["lig_atoms"]) <= 50 and r["lig_code"] not in JUNK and CHEM.get(r["lig_code"], "other") != "additive"
L.append(f"Type IV ligand rows {len(rows)}; drug-like {sum(drug(r) for r in rows)}; distinct ligand codes {len({r['lig_code'] for r in rows})}")
row("with >=1 drug-like Type IV ligand, any date", {r["uniprot"] for r in rows if drug(r)})
dd = {u: S(r["pos_drug"]) for u, r in lab.items()}
row("with >=1 positive residue from a drug-like ligand (T1)", [u for u in lab if dd[u]])
L.append(f"positive residues from drug-like ligands only (T1): {sum(map(len, dd.values()))} of {tot_pos}")
row("whose every Type IV ligand is not drug-like", set(lab) - {r["uniprot"] for r in rows if drug(r)})

# species: the table keeps only proteins of the Kincore Human table (c1_merge_typeIV.py); checked here
HUM = {r["UniprotID"] for r in csv.DictReader(open(V2 / "kincore_tables" / "Human_Allgroups_Allspatials_Alldihedrals_All.tab", encoding="utf-8", newline=""), delimiter="\t", quoting=csv.QUOTE_NONE)}
assert set(lab) <= HUM, "table must hold human proteins only"
L.append(f"species: all {len(lab)} proteins are in the Kincore Human table (human only; UniProt organism of the earlier 104-protein table was checked by hand on 2026-11-25: 68 Homo sapiens; 58 of them kept 2026-11-26)")

# folds
L.append("fold (test part): proteins, clusters, positive residues, residues, positive rate; validation proteins")
for f in range(5):
    te = [u for u in lab if split[u][f"role_f{f}"] == "test"]
    va = [u for u in lab if split[u][f"role_f{f}"] == "validation"]
    p, n = sum(len(anyd[u]) for u in te), sum(length[u] for u in te)
    L.append(f"  fold {f}: {len(te):3d} proteins, {len({clu[u] for u in te}):3d} clusters, {p:4d} / {n:6d} = {p / n:.3f}; validation {len(va)}")
    with open(V2 / f"n1_roles58_f{f}.tsv", "w", encoding="utf-8", newline="") as o:
        w = csv.writer(o, delimiter="\t"); w.writerow(["unit", "role", "cluster"])
        for u in sorted(lab):
            w.writerow([u, split[u][f"role_f{f}"], clu[u]])
sizes = collections.Counter(clu.values())
L.append(f"cluster sizes (proteins): largest {sizes.most_common(1)[0][1]} ({sizes.most_common(1)[0][0]}), singletons {sum(1 for v in sizes.values() if v == 1)}, clusters {len(sizes)}")
big = sizes.most_common(1)[0][0]
L.append(f"largest cluster share of positives: {sum(len(anyd[u]) for u in lab if clu[u] == big) / tot_pos:.3f}")

txt = "\n".join(L)
(V2 / f"n1_type4_counts58_{datetime.date.today().isoformat()}.txt").write_text(txt + "\n", encoding="utf-8")
print(txt)
