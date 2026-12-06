"""B3: residue labels per ligand (heavy atom of the residue within 4.0 A of a heavy atom of the ligand), step 4 of 05 section 4.

  python -I -X utf8 b3_labels.py

For every (entry, chain) of the Kincore All tables (human and non-human) that carries a Type3 or Allosteric ligand:
  - the ligands of that type come from the table columns Ligand ("CODE:resnum,...") and Ligand_type (same order);
    Kincore adds 60000 to the residue number of many non-polymer residues, so the number is tried as given and then minus 60000,
  - ligand atoms = HETATM atoms with that component code and author residue number (the copy in the same chain),
  - protein atoms = polymer atoms (label_seq_id set) of the chain, first model, hydrogens dropped,
  - alternative locations: the PRIMARY rule (argument "first", "occ" or "res"; see parse_atoms) keeps atoms without an alt location and,
    for the others, the first alt location of the entry, the highest-occupancy one per atom, or the first one of each residue;
    the default is "occ", the rule that best reproduces the old labels (see b3_validation). The column contacts_all keeps every alt location.
  - a residue is positive when any of its kept atoms is within 4.0 A of any kept ligand atom; residue numbers are auth_seq_id.
Writes dataset_v2/b3_ligand_contacts.tsv (one row per chain and ligand) and dataset_v2/b3_validation_<date>.txt:
the chain-level union per class against the OLD labels (the old dataset is used only as the answer key, decision 1 of 05 section 9).
Structure files are external data: only read, never executed. Standard library plus numpy.
shortcut: no ligand filter here (ions and additives are kept and flagged by heavy-atom count); the drug-like filter is decided after this check.
"""
import collections, csv, datetime, gzip, json, pathlib, re, statistics, sys
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
V2 = HERE.parent / "dataset_v2"
ROOT = HERE.parents[1]
R2 = 4.0 ** 2
TOK = re.compile(r"\"[^\"]*\"|'[^']*'(?=\s|$)|\S+")
KCLS = {"Type3": "III", "Allosteric": "IV"}
NEED = ["occupancy", "label_alt_id", "group_PDB", "type_symbol", "label_atom_id", "label_comp_id", "label_seq_id", "Cartn_x", "Cartn_y", "Cartn_z",
        "auth_seq_id", "auth_asym_id", "pdbx_PDB_model_num", "pdbx_PDB_ins_code"]


def parse_atoms(path):
    """-> dict of columns of the first model, hydrogens removed."""
    names, rows, state = [], [], 0
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if state == 0:
                if line.startswith("_atom_site."):
                    names.append(line.strip()[len("_atom_site."):].split()[0]); state = 1
            elif state == 1:
                if line.startswith("_atom_site."):
                    names.append(line.strip()[len("_atom_site."):].split()[0])
                else:
                    state = 2
            if state == 2:
                if line.startswith(("#", "loop_", "_")):
                    break
                t = [x[1:-1] if len(x) > 1 and x[0] in "\"'" and x[-1] == x[0] else x for x in TOK.findall(line)]
                assert len(t) == len(names), f"{path.name}: {len(t)} tokens for {len(names)} columns"
                rows.append(t)
    ix = {n: names.index(n) for n in NEED}
    keep = [r for r in rows if r[ix["pdbx_PDB_model_num"]] == "1" and r[ix["type_symbol"]] not in ("H", "D")]
    col = {n: [r[ix[n]] for r in keep] for n in NEED}
    col["xyz"] = np.array([[float(r[ix["Cartn_x"]]), float(r[ix["Cartn_y"]]), float(r[ix["Cartn_z"]])] for r in keep])
    alt, occ = col["label_alt_id"], [float(x) if x not in (".", "?") else 1.0 for x in col["occupancy"]]
    plain = lambda x: x in (".", "?")
    first = sorted({x for x in alt if not plain(x)})[:1]
    best, resfirst = {}, {}
    for i in range(len(alt)):
        if plain(alt[i]):
            continue
        ak = (col["auth_asym_id"][i], col["auth_seq_id"][i], col["pdbx_PDB_ins_code"][i], col["label_comp_id"][i], col["label_atom_id"][i])
        if ak not in best or occ[i] > best[ak][0]:
            best[ak] = (occ[i], alt[i])
        resfirst.setdefault(ak[:4], alt[i])
    col["keep"] = {
        "first": [plain(x) or (bool(first) and x == first[0]) for x in alt],                                  # first alt location of the entry
        "occ": [plain(alt[i]) or alt[i] == best[(col["auth_asym_id"][i], col["auth_seq_id"][i], col["pdbx_PDB_ins_code"][i], col["label_comp_id"][i], col["label_atom_id"][i])][1] for i in range(len(alt))],  # highest occupancy per atom
        "res": [plain(alt[i]) or alt[i] == resfirst[(col["auth_asym_id"][i], col["auth_seq_id"][i], col["pdbx_PDB_ins_code"][i], col["label_comp_id"][i])] for i in range(len(alt))],  # first alt location of each residue
    }
    return col


RULE = sys.argv[1] if len(sys.argv) > 1 else "occ"   # "occ" reproduces the old labels best (621 of 621 Type IV chains identical)


def contacts(col, chain, code, resnum):
    """-> (primary residues, all-alt-loc residues, ligand heavy atoms (primary), ligand in the same chain, status).
    Residues are strings: author number plus insertion code if any."""
    g, c, s, a, alt = col["group_PDB"], col["label_comp_id"], col["auth_seq_id"], col["auth_asym_id"], col["label_alt_id"]

    def find(rn):
        return [i for i in range(len(g)) if g[i] == "HETATM" and col["label_seq_id"][i] == "." and c[i] == code and s[i] == rn]
    lig, tag = find(resnum), "ok"
    if not lig and resnum.lstrip("-").isdigit() and int(resnum) >= 60000:
        lig, tag = find(str(int(resnum) - 60000)), "ok-offset60000"
    same = [i for i in lig if a[i] == chain]
    use = same or lig
    if not use:
        return [], [], 0, False, "ligand not found"
    prot = np.array([i for i in range(len(g)) if a[i] == chain and col["label_seq_id"][i] != "."])
    if len(prot) == 0:
        return [], [], len(use), bool(same), "chain has no polymer atoms"
    mask = col["keep"][RULE]
    prim = lambda i: mask[i]
    out = []
    for flt in (prim, lambda i: True):
        pi, li = [i for i in prot if flt(i)], [i for i in use if flt(i)]
        if not pi or not li:
            out.append([]); continue
        close = ((col["xyz"][pi][:, None, :] - col["xyz"][li][None, :, :]) ** 2).sum(-1).min(1) <= R2
        res = {(s[i], col["pdbx_PDB_ins_code"][i]) for i, cl in zip(pi, close) if cl}
        out.append(sorted((f"{n}{'' if ins in ('?', '.') else ins}" for n, ins in res), key=lambda x: (int(re.match(r"-?\d+", x).group()), x)))
    return out[0], out[1], len([i for i in use if prim(i)]), bool(same), tag


# ---- chains and ligands from the Kincore All tables
chains = {}
for fn in ("Human_Allgroups_Allspatials_Alldihedrals_All.tab", "Nonhuman_Allgroups_Allspatials_Alldihedrals_All.tab"):
    for r in csv.DictReader(open(V2 / "kincore_tables" / fn, encoding="utf-8"), delimiter="\t", quoting=csv.QUOTE_NONE):
        lg = [x for x in re.split(r"[,\s]+", r["Ligand"].strip()) if x]
        ty = [x for x in re.split(r"[,\s]+", r["Ligand_type"].strip()) if x]
        if not ({"Type3", "Allosteric"} & set(ty)):
            continue
        assert len(lg) == len(ty), (r["pdbchain"], lg, ty)
        chains[r["pdbchain"]] = dict(pdb=r["pdbchain"][:4].upper(), chain=r["pdbchain"][4:], up=r["UniprotID"], gene=r["GeneDomain"],
                                     ligs=[(x.split(":")[0], x.split(":")[1], t) for x, t in zip(lg, ty) if t in KCLS])
print(f"{len(chains)} chains with a Type3 or Allosteric ligand in {len({c['pdb'] for c in chains.values()})} entries")

out, cache = [], {}
for pid, c in sorted(chains.items()):
    p = c["pdb"]
    if p not in cache:
        cache = {p: parse_atoms(V2 / "structures" / f"{p}.cif.gz")}
    for code, resnum, ty in c["ligs"]:
        res, res_all, nat, same, status = contacts(cache[p], c["chain"], code, resnum)
        out.append(dict(pdb=p, chain=c["chain"], uniprot=c["up"], gene=c["gene"], ligand_type=ty, lig_code=code, lig_resnum=resnum,
                        lig_atoms=nat, same_chain=same, n_contact=len(res), contacts=",".join(res),
                        n_contact_all=len(res_all), contacts_all=",".join(res_all), status=status))
with open(V2 / "b3_ligand_contacts.tsv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(out)

L = [f"B3 per-ligand contacts (4.0 A heavy-atom, alt-location rule {RULE}): {len(out)} ligand rows in {len(chains)} chains",
     "status counts: " + str(dict(collections.Counter(o["status"] for o in out))),
     "ligand copy found in the same chain: " + str(dict(collections.Counter(o["same_chain"] for o in out if o["status"].startswith("ok")))),
     "ligand heavy atoms (percentiles 0,10,50,90,100): " + ", ".join(str(int(np.percentile([o['lig_atoms'] for o in out if o['lig_atoms']], q))) for q in (0, 10, 50, 90, 100)),
     f"ligands with 1 to 3 heavy atoms (ions or fragments): {sum(1 for o in out if 0 < o['lig_atoms'] <= 3)}",
     f"ligand rows where the all-alt-loc rule adds residues: {sum(1 for o in out if o['n_contact_all'] > o['n_contact'])} of {sum(1 for o in out if o['status'].startswith('ok'))}"]

# ---- validation against the OLD labels (chain-level union per class)
OLDNAME = {"III": "Kinase_Type_III", "IV": "Kinase_Type_ALLO"}
row = {"III": 3, "IV": 4}
old = {}
for l in open(ROOT / "datasets/phase3_clusterB_alphac/phase3_dataset.jsonl", encoding="utf-8"):
    r = json.loads(l)
    for k, ri in row.items():
        if OLDNAME[k] in r["labelled_classes"]:                  # a class without a ligand in this chain is masked (-1), not negative
            old[(r["id"], k)] = {n for n, v in zip(r["residue_numbers"], r["labels"][ri]) if v == 1}


def compare(field, title):
    new = collections.defaultdict(set)
    for o in out:
        if o["status"].startswith("ok"):
            new[(o["pdb"] + o["chain"], KCLS[o["ligand_type"]])] |= {int(re.match(r"-?\d+", x).group()) for x in o[field].split(",") if x}
    L.append(f"\nvalidation, {title}: chain-level union against the old labels (same chain id, same class)")
    bad = []
    for k in ("III", "IV"):
        keys = [x for x in old if x[1] == k]
        both = [x for x in keys if x in new]
        jac = [len(old[x] & new[x]) / len(old[x] | new[x]) if (old[x] | new[x]) else 1.0 for x in both]
        exact = [x for x in both if old[x] == new[x]]
        L.append(f"  {k}: old chains {len(keys)}; with a new label {len(both)}; identical residue sets {len(exact)} ({len(exact) / max(1, len(both)):.1%}); "
                 f"Jaccard mean {statistics.mean(jac):.4f}, median {statistics.median(jac):.3f}, min {min(jac):.3f}")
        L.append(f"     new superset of old {sum(1 for x in both if old[x] < new[x])}; new subset of old {sum(1 for x in both if new[x] < old[x])}; "
                 f"other differences {sum(1 for x in both if old[x] != new[x] and not (old[x] < new[x] or new[x] < old[x]))}; "
                 f"new chains with no old label {sum(1 for x in new if x[1] == k and x not in old)}")
        bad += [(1 - j, x) for j, x in zip(jac, both) if j < 1]
    bad.sort(reverse=True)
    for _, x in bad[:6]:
        L.append(f"    {x[0]} {x[1]}: old {len(old[x])}, new {len(new[x])}, only old {sorted(old[x] - new[x])[:8]}, only new {sorted(new[x] - old[x])[:8]}")
    return new


new = compare("contacts", f"PRIMARY rule (alt-location rule {RULE})")
compare("contacts_all", "sensitivity rule (every alt location)")
ex = ("3DV3A", "III")
L.append(f"\nMEK1 example 3DV3A class III (primary rule): old {len(old.get(ex, []))} residues, new {len(new.get(ex, []))} residues, identical {old.get(ex) == new.get(ex)}")
txt = "\n".join(L)
(V2 / f"b3_validation_{datetime.date.today().isoformat()}.txt").write_text(txt + "\n", encoding="utf-8")
print(txt)
