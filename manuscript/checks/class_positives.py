"""Scratch: positive residues per Kincore class (Type3, Allosteric), same mapping as tools/c1_merge_by_protein.py, nothing is written to the project.
Check: the union over both classes must equal the positives of dataset_v2/c1_protein_labels.tsv."""
import csv, collections, gzip, pathlib, sys
TOOLS = pathlib.Path(r"D:/locnd/computaional-biology-2026/Final/kinase-project/boltz_direction/tools")
src = (TOOLS / "c1_merge_by_protein.py").read_text(encoding="utf-8").split("\n")
head = "\n".join(src[:106])
__file__ = str(TOOLS / "c1_merge_by_protein.py")
exec(head)
c1 = {r["uniprot"]: r for r in csv.DictReader(open(V2 / "c1_protein_labels.tsv", encoding="utf-8"), delimiter="\t")}
seqs = {u: r["sequence"] for u, r in c1.items()}
NOUNI = {u for u, r in c1.items() if r["seq_source"] == "structure"}
rows = [r for r in csv.DictReader(open(V2 / "b3_ligand_contacts.tsv", encoding="utf-8"), delimiter="\t") if r["status"].startswith("ok") and int(r["n_contact"]) >= 1]
by_entry = collections.defaultdict(list)
for r in rows:
    by_entry[r["pdb"]].append(r)
pos = {"Type3": collections.defaultdict(set), "Allosteric": collections.defaultdict(set)}
mapcache = {}
for n, (e, rs) in enumerate(sorted(by_entry.items())):
    path = V2 / "structures" / f"{e}.cif.gz"
    col, refrows = parse_atoms(path), read_cat(path, "_struct_ref_seq.")
    reslab = {}
    for r in rs:
        ch, u = r["chain"], r["uniprot"]
        if ch not in reslab:
            d = {}
            for i in range(len(col["label_seq_id"])):
                if col["auth_asym_id"][i] == ch and col["label_seq_id"][i] != ".":
                    ins = col["pdbx_PDB_ins_code"][i]
                    d[col["auth_seq_id"][i] + ("" if ins in ("?", ".") else ins)] = (int(col["label_seq_id"][i]), col["label_comp_id"][i])
            reslab[ch] = d
        if (e, ch, u) not in mapcache:
            if u in NOUNI:
                cm, how = {s: s for s in range(1, 20000)}, "structure"
            else:
                cm, how = chain_map(refrows, ch, u), "deposited"
            idv = identity(cm, reslab[ch], u)
            if how == "deposited" and (idv is None or idv < 0.9):
                letters = {s: ONE.get(c, "X") for s, c in reslab[ch].values()}
                cm2 = dict(sw_map("".join(letters.get(s, "X") for s in range(1, max(letters) + 1)), seqs[u])) if letters else {}
                id2 = identity(cm2, reslab[ch], u)
                if id2 is not None and id2 >= 0.9:
                    cm = cm2
                else:
                    cm = {}
            mapcache[(e, ch, u)] = cm
        cm = mapcache[(e, ch, u)]
        for res in r["contacts"].split(","):
            lab = reslab[ch].get(res)
            p = cm.get(lab[0]) if lab else None
            if p is None or not 0 < p <= len(seqs[u]):
                continue
            pos[r["ligand_type"]][u].add(p)
    if n % 200 == 199:
        print(n + 1, "of", len(by_entry), flush=True)
ok = True
tot = {}
for u, r in c1.items():
    lab = {int(i) for i in (r["pos_pre"] + "," + r["pos_post"]).split(",") if i}
    uni = pos["Type3"][u] | pos["Allosteric"][u]
    if uni != lab:
        ok = False; print("MISMATCH", u, len(uni), len(lab))
print("union equals the label table for every protein:", ok)
t3 = sum(len(v) for v in pos["Type3"].values()); al = sum(len(v) for v in pos["Allosteric"].values())
both = sum(len(pos["Type3"][u] & pos["Allosteric"][u]) for u in c1)
print("positive residues: Type3", t3, "Allosteric", al, "in both", both, "union", t3 + al - both)
print("proteins with >=1 Type3 positive:", sum(1 for u in c1 if pos["Type3"][u]), "Allosteric:", sum(1 for u in c1 if pos["Allosteric"][u]))
print("proteins with positives only from Type3:", sum(1 for u in c1 if pos["Type3"][u] and not pos["Allosteric"][u]), "only Allosteric:", sum(1 for u in c1 if pos["Allosteric"][u] and not pos["Type3"][u]))
