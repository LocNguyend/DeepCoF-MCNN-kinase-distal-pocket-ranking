"""Counts behind the Methods of manuscript.md for the Type IV (Kincore 'Allosteric'), human-only label table. No network, no writes except the counts file.

  python -I -X utf8 methods_counts_typeIV.py

Reads dataset_v2/c1_protein_labels_typeIV58.tsv, c1_protein_labels.tsv (lengths of the 117 proteins, only for the memory estimate), c4_clusters_full30.tsv,
c4_split_k5.tsv, b3_ligand_contacts.tsv, chemcomp_classes.tsv, kincore_tables/Human_..._All.tab, c1_validation_typeIV58_*.txt.
Writes manuscript/checks/methods_counts_typeIV58_<date>.txt (the one file that every number of the Methods is copied from).
"""
import collections, csv, datetime, pathlib, re

HERE = pathlib.Path(__file__).resolve().parent
V2 = HERE.parents[1] / "dataset_v2"
tsv = lambda p, **k: list(csv.DictReader(open(p, encoding="utf-8", newline=""), delimiter="\t", **k))
JUNK = set("MG ZN CA MN NA K CL CD CO NI FE FE2 CU SO4 PO4 GOL EDO PEG PGE 1PE DMS ACT FMT BME EPE MES TRS IMD NO3 SCN IOD BR PG4 PGO P6G MPD BOG LDA".split())
CHEM = {r["code"]: r["class"] for r in tsv(V2 / "chemcomp_classes.tsv")}
drug = lambda r: 10 <= int(r["lig_atoms"]) <= 50 and r["lig_code"] not in JUNK and CHEM.get(r["lig_code"], "other") != "additive"
S = lambda s: {int(i) for i in s.split(",") if i}

lab = {r["uniprot"]: r for r in tsv(V2 / "c1_protein_labels_typeIV58.tsv")}
HUM = {r["UniprotID"] for r in tsv(V2 / "kincore_tables" / "Human_Allgroups_Allspatials_Alldihedrals_All.tab", quoting=csv.QUOTE_NONE)}
assert set(lab) <= HUM
length = {u: int(r["length"]) for u, r in lab.items()}
pos = {u: S(r["pos"]) for u, r in lab.items()}
posd = {u: S(r["pos_drug"]) for u, r in lab.items()}
clu = {l[0]: l[2] for l in csv.reader(open(V2 / "c4_clusters_human58.tsv", encoding="utf-8"), delimiter="\t") if l[0] in lab}
split = {r["uniprot"]: r for r in tsv(V2 / "c4_split_k5_human58.tsv") if r["uniprot"] in lab}
assert set(clu) == set(lab) == set(split)

L = [f"Counts behind the Methods (Type IV label, human proteins only, the 58 kept 2026-11-26), {datetime.date.today().isoformat()}; script manuscript/checks/methods_counts_typeIV.py (58 table)"]
allrows = [r for r in tsv(V2 / "b3_ligand_contacts.tsv") if r["ligand_type"] == "Allosteric" and r["uniprot"] in lab]
ok = [r for r in allrows if r["status"].startswith("ok") and int(r["n_contact"]) >= 1]
nf = [r for r in allrows if r["status"] == "ligand not found"]
zero = [r for r in allrows if r["status"].startswith("ok") and int(r["n_contact"]) == 0]
L.append(f"1. Allosteric ligand rows of the human proteins {len(allrows)} in {len({r['pdb'] for r in allrows})} entries; with at least one contact residue {len(ok)} rows in {len({r['pdb'] for r in ok})} entries;"
         f" ligand not found {len(nf)} rows in {len({r['pdb'] for r in nf})} entries; found with no residue within 4.0 A {len(zero)} rows in {len({r['pdb'] for r in zero})} entries")
entries_without = {r["pdb"] for r in allrows} - {r["pdb"] for r in ok}
L.append(f"   entries with no contact row: {len(entries_without)} {sorted(entries_without)}")
dr = [r for r in ok if drug(r)]
L.append(f"2. Table 1 (contact rows): all ligands: entries {len({r['pdb'] for r in ok})}, ligand rows {len(ok)}, proteins {len({r['uniprot'] for r in ok})}, positive residues {sum(map(len, pos.values()))}")
L.append(f"   drug-like ligands (10 to 50 heavy atoms, not an ion or additive): entries {len({r['pdb'] for r in dr})}, ligand rows {len(dr)}, proteins {len({r['uniprot'] for r in dr})}, positive residues {sum(map(len, posd.values()))}")
oth = [r for r in ok if not drug(r)]
L.append(f"   other ligands: entries {len({r['pdb'] for r in oth})}, ligand rows {len(oth)}, proteins with such a row {len({r['uniprot'] for r in oth})}; residues positive only through other ligands {sum(len(pos[u] - posd[u]) for u in lab)}; distinct ligand codes {len({r['lig_code'] for r in ok})}")
vf = sorted(V2.glob("c1_validation_typeIV58_*.txt"))[-1]
v = vf.read_text(encoding="utf-8")
L.append(f"3. From {vf.name}:")
for ln in v.splitlines()[1:6]:
    L.append("   " + ln)
tot_res, tot_pos = sum(length.values()), sum(map(len, pos.values()))
L.append(f"4. Proteins {len(lab)}, residues {tot_res}, positive residues {tot_pos} ({tot_pos / tot_res:.4f}); proteins longer than 1022 residues {sum(1 for x in length.values() if x > 1022)}; longest {max(length.values())}; shortest {min(length.values())}")
sizes = collections.Counter(clu.values())
big = sizes.most_common(1)[0][0]
L.append(f"5. Clusters (full rule 0.30 identity, 0.8 coverage; hits of the MMseqs2 search of 117 sequences kept when both proteins are among these {len(lab)}; single linkage; tools/c4_split_human58.py): {len(sizes)} clusters, {sum(1 for x in sizes.values() if x == 1)} hold one protein; "
         f"largest {big} holds {sizes[big]} proteins and {sum(len(pos[u]) for u in lab if clu[u] == big)} ({sum(len(pos[u]) for u in lab if clu[u] == big) / tot_pos:.1%}) positives")
old = {r["uniprot"]: int(r["length"]) for r in tsv(V2 / "c1_protein_labels.tsv")}
L.append("6. Folds (tools/c4_split_human58.py, made on these proteins): fold, clusters, proteins, residues, positives, rate, validation proteins, training proteins (test part)")
for f in range(5):
    te = [u for u in lab if split[u][f"role_f{f}"] == "test"]
    va = [u for u in lab if split[u][f"role_f{f}"] == "validation"]
    tr = [u for u in lab if split[u][f"role_f{f}"] == "train"]
    assert len(te) + len(va) + len(tr) == len(lab)
    assert not ({clu[u] for u in te} & {clu[u] for u in va}) and not ({clu[u] for u in te} & {clu[u] for u in tr}) and not ({clu[u] for u in va} & {clu[u] for u in tr})
    p, n = sum(len(pos[u]) for u in te), sum(length[u] for u in te)
    L.append(f"   fold {f}: {len({clu[u] for u in te})} clusters, {len(te)} proteins, {n} residues, {p} positives, rate {p / n:.3f}, validation {len(va)}, training {len(tr)}")
L.append("   no cluster lies in two parts (test, validation, training) in any of the five folds: checked")
# memory of the pair representation: sum N^2 * 128 values; bytes per value from the earlier 117-protein figure (about 33 GB)
for b in (2, 4):
    L.append(f"7. pair representation, {b} bytes per value: 117 proteins {sum(n * n for n in old.values()) * 128 * b / 2**30:.1f} GiB; {len(lab)} human proteins {sum(n * n for n in length.values()) * 128 * b / 2**30:.1f} GiB")
txt = "\n".join(L)
(HERE / f"methods_counts_typeIV58_{datetime.date.today().isoformat()}.txt").write_text(txt + "\n", encoding="utf-8")
print(txt)
