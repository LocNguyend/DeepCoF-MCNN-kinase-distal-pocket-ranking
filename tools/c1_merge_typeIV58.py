# COPY of c1_merge_typeIV.py for the 58 proteins kept after the author stopped the Boltz Q run (2026-11-26). Same merge, rows restricted to the 58 proteins of c4_split_k5_human58.tsv; the UniProt sequences are read from the 68-protein table (no network, same sequences); outputs carry the suffix 58; the 68 files are untouched.
"""C1: merge the per-ligand labels by protein, in UniProt numbering (step 7 of 06_cach_lam_dataset.md).

  python -I -X utf8 c1_merge_by_protein.py

Label (decision row 12 of 05): a residue is positive when it is within 4.0 A of ANY ligand that Kincore calls Type3 or Allosteric (any chemistry,
the two classes merged); ligand rows = dataset_v2/b3_ligand_contacts.tsv with status ok and at least one contact residue (1,471 rows).
Numbering: every contact residue is an author residue number of one chain; it is turned into the label_seq_id of that chain and then into the UniProt
position with the alignment the depositors wrote in the file itself (_struct_ref_seq: seq_align_beg/end -> db_align_beg/end, only the row whose
accession is the protein's accession and whose strand is the chain, ungapped segments only).
Check for every chain: the residue type of the structure must equal the UniProt residue at the mapped position (a wrong offset gives about 6% identity).
When the depositors' mapping gives an identity under 0.9 (gapped alignment, wrong offset, accession not listed) the chain is aligned to the UniProt
sequence with a local alignment (BLOSUM62, linear gap -6, the aligner of b5_clusters.py); if that is still under 0.9 the chain is DROPPED (its contacts count
as unmapped). Every route is counted in the validation file.
One row per protein (UniProt accession): pos = positives from all structures of any date, pos_drug = positives from drug-like ligands only (10 to 50 heavy atoms,
not an ion or additive), n_entries, n_pos, n_pos_drug. Human proteins only (Kincore Human table). No before/after-date columns and no tier: the user removed the Boltz-2 cutoff split on 2026-11-25.
Writes dataset_v2/c1_protein_labels_typeIV.tsv and dataset_v2/c1_validation_typeIV_<date>.txt. External structure files are only read.
shortcut: a protein with no UniProt sequence (empty entry A9UJZ9) keeps the numbering and the sequence of the structure; proteins without any
ligand of the two classes are not in the table (they are not in the 835 structures), see the validation file.
"""
import collections, csv, datetime, gzip, pathlib, re, statistics, sys

HERE = pathlib.Path(__file__).resolve().parent
exec((HERE / "b3_labels.py").read_text(encoding="utf-8").split("# ---- chains and ligands")[0])   # parse_atoms, TOK, V2, np ...
exec((HERE / "b5_clusters.py").read_text(encoding="utf-8").split("SUF = sys.argv")[0])             # fetch, LUT, M21, G

JUNK = set("MG ZN CA MN NA K CL CD CO NI FE FE2 CU SO4 PO4 GOL EDO PEG PGE 1PE DMS ACT FMT BME EPE MES TRS IMD NO3 SCN IOD BR PG4 PGO P6G MPD BOG LDA".split())
CHEM = {r["code"]: r["class"] for r in csv.DictReader(open(V2 / "chemcomp_classes.tsv", encoding="utf-8", newline=""), delimiter="\t")}
ONE = dict(ALA="A", ARG="R", ASN="N", ASP="D", CYS="C", GLN="Q", GLU="E", GLY="G", HIS="H", ILE="I", LEU="L", LYS="K", MET="M", PHE="F", PRO="P", SER="S",
           THR="T", TRP="W", TYR="Y", VAL="V", MSE="M", SEP="S", TPO="T", PTR="Y", CSO="C", KCX="K", CME="C", CSD="C", OCS="C")


def read_cat(path, prefix):
    """rows (dicts) of one mmCIF category, loop or key-value form; only short fields are expected (no semicolon text)."""
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        lines = f.read().split("\n")
    idx = next((i for i, l in enumerate(lines) if l.startswith(prefix)), None)
    if idx is None:
        return []
    unq = lambda x: x[1:-1] if len(x) > 1 and x[0] in "\"'" and x[-1] == x[0] else x
    if lines[idx - 1].strip() == "loop_":
        names, i = [], idx
        while lines[i].startswith(prefix):
            names.append(lines[i].split()[0][len(prefix):]); i += 1
        rows, buf = [], []
        while i < len(lines) and not lines[i].startswith(("#", "loop_", "_")):
            buf += [unq(x) for x in TOK.findall(lines[i])]
            while len(buf) >= len(names):
                rows.append(dict(zip(names, buf[:len(names)]))); buf = buf[len(names):]
            i += 1
        return rows
    row, i = {}, idx
    while i < len(lines) and lines[i].startswith(prefix):
        t = TOK.findall(lines[i]); row[t[0][len(prefix):]] = unq(t[1]) if len(t) > 1 else ""; i += 1
    return [row]


def chain_map(refrows, ch, u):
    """label_seq_id -> UniProt position, from the depositors' alignment (ungapped segments only)."""
    m = {}
    for r in refrows:
        if r.get("pdbx_strand_id") == ch and r.get("pdbx_db_accession", "").split("-")[0] == u:
            try:
                sb, se, db, de = (int(r[k]) for k in ("seq_align_beg", "seq_align_end", "db_align_beg", "db_align_end"))
            except ValueError:
                continue
            if se - sb == de - db:
                m.update({s: db + s - sb for s in range(sb, se + 1)})
    return m


def sw_map(a, b):
    """local alignment of a (chain sequence, position = label_seq_id, X where unobserved) to b (UniProt); -> [(position in a, position in b)]."""
    ia, ib = LUT[np.frombuffer(a.encode(), np.uint8)], LUT[np.frombuffer(b.encode(), np.uint8)]
    S = M21[ia][:, ib]
    la, lb = len(a), len(b)
    H = np.zeros((la + 1, lb + 1), np.int32)
    idx = np.arange(lb + 1, dtype=np.int32)
    for i in range(1, la + 1):
        T = np.concatenate(([0], np.maximum(0, np.maximum(H[i - 1, :-1] + S[i - 1], H[i - 1, 1:] + G))))
        H[i] = np.maximum(G * idx + np.maximum.accumulate(T - G * idx), 0)
    i, j = np.unravel_index(int(H.argmax()), H.shape)
    pairs = []
    while i > 0 and j > 0 and H[i, j] > 0:
        if H[i, j] == H[i - 1, j - 1] + S[i - 1, j - 1]:
            pairs.append((int(i), int(j))); i -= 1; j -= 1
        elif H[i, j] == H[i - 1, j] + G:
            i -= 1
        elif H[i, j] == H[i, j - 1] + G:
            j -= 1
        else:
            break
    return pairs


_t = "MKKFFDSRREQGSKVLYAHSEDLRGMAVRQTDWLPNCAEHIGY" * 3
assert dict(sw_map("XXXXX" + _t, "GG" + _t)) == {i + 6: i + 3 for i in range(len(_t))}, "sw_map self-check"   # offset of -3, X placeholders in front


def identity(cm, lab, u):
    hit = [seqs[u][cm[s] - 1] == ONE[c] for s, c in lab.values() if s in cm and c in ONE and 0 < cm[s] <= len(seqs[u])]
    return sum(hit) / len(hit) if len(hit) >= 10 else None


# human proteins only (user decision 2026-11-25): a protein is human when its UniProt accession is in the Kincore Human table; the Nonhuman table is ignored
KEEP58 = {r["uniprot"] for r in csv.DictReader(open(V2 / "c4_split_k5_human58.tsv", encoding="utf-8"), delimiter="	")}
T68 = {r["uniprot"]: r for r in csv.DictReader(open(V2 / "c1_protein_labels_typeIV.tsv", encoding="utf-8"), delimiter="	")}
assert len(KEEP58) == 58 and KEEP58 <= set(T68)
HUM = {r["UniprotID"] for r in csv.DictReader(open(V2 / "kincore_tables" / "Human_Allgroups_Allspatials_Alldihedrals_All.tab", encoding="utf-8", newline=""), delimiter="\t", quoting=csv.QUOTE_NONE)}
rows = [r for r in csv.DictReader(open(V2 / "b3_ligand_contacts.tsv", encoding="utf-8"), delimiter="\t")
        if r["status"].startswith("ok") and int(r["n_contact"]) >= 1 and r["ligand_type"] != "Type3" and r["uniprot"] in HUM and r["uniprot"] in KEEP58]   # Type IV (Kincore Allosteric) only, human only
drug = lambda r: 10 <= int(r["lig_atoms"]) <= 50 and r["lig_code"] not in JUNK and CHEM.get(r["lig_code"], "other") != "additive"
accs = sorted({r["uniprot"] for r in rows})
seqs = {a: T68[a]["sequence"] for a in accs}   # same sequences as the 68 table (UniProt, or the structure for the entry without one)
NOUNI = sorted(a for a in accs if T68[a]["seq_source"] == "structure")           # empty or deleted entry in UniProt: numbering and sequence of the structure
P = {}
ligrows = {}   # (uniprot, entry, chain, ligand code, ligand residue number) -> positions of that ligand in UniProt numbering (answer key per ligand)
ident, mek, mapcache = [], set(), {}
by_entry = collections.defaultdict(list)
for r in rows:
    by_entry[r["pdb"]].append(r)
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
                    cm, idv, how = cm2, id2, "alignment"
                else:
                    cm, how = {}, "dropped"
            mapcache[(e, ch, u)] = cm
            ident.append((e, ch, u, idv, how))
        cm = mapcache[(e, ch, u)]
        p = P.setdefault(u, dict(genes=collections.Counter(), pos={}, pos_drug={}, entries=set(), n=0, unmapped=0))
        p["genes"][r["gene"]] += 1
        p["entries"].add(e)
        lig = ligrows.setdefault((u, e, ch, r["lig_code"], r["lig_resnum"]), dict(atoms=int(r["lig_atoms"]), drug=drug(r), pos=set(), n=0))
        for res in r["contacts"].split(","):
            p["n"] += 1
            lig["n"] += 1
            lab = reslab[ch].get(res)
            pos = cm.get(lab[0]) if lab else None
            if pos is None or not 0 < pos <= len(seqs[u]):
                p["unmapped"] += 1
                continue
            lig["pos"].add(pos)
            p["pos"].setdefault(pos, set()).add(e)
            if drug(r):
                p["pos_drug"].setdefault(pos, set()).add(e)
    if n % 100 == 99:
        print(f"{n + 1} of {len(by_entry)} entries", flush=True)

recs = []
for u, p in sorted(P.items()):
    pos, pdrug = sorted(p["pos"]), sorted(p["pos_drug"])
    recs.append(dict(uniprot=u, gene=p["genes"].most_common(1)[0][0], length=len(seqs[u]), seq_source="structure" if u in NOUNI else "uniprot",
                     n_entries=len(p["entries"]), n_pos=len(pos), n_pos_drug=len(pdrug), pos=",".join(map(str, pos)), pos_drug=",".join(map(str, pdrug)),
                     sequence=seqs[u]))
with open(V2 / "c1_protein_labels_typeIV58.tsv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(recs[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(recs)
with open(V2 / "c1_ligand_positions_typeIV58.tsv", "w", newline="", encoding="utf-8") as f:   # one row per ligand copy; the union of the positions of a protein is its label
    w = csv.writer(f, delimiter="\t"); w.writerow(["uniprot", "pdb", "chain", "lig_code", "lig_resnum", "lig_atoms", "drug_like", "n_pos", "positions"])
    for (u, e, ch, code, rn), v in sorted(ligrows.items()):
        w.writerow([u, e, ch, code, rn, v["atoms"], int(v["drug"]), len(v["pos"]), ",".join(map(str, sorted(v["pos"])))])

tot = sum(p["n"] for p in P.values()); unm = sum(p["unmapped"] for p in P.values())
iv = [x[3] for x in ident if x[3] is not None]
route = collections.Counter(x[4] for x in ident)
dropped = [x for x in ident if x[4] == "dropped"]
L = [f"C1 merge by protein, label Type IV only (Kincore Allosteric ligand), 58 proteins, {datetime.date.today().isoformat()}",
     f"ligand rows {len(rows)} in {len(by_entry)} entries; proteins {len(recs)}; table: dataset_v2/c1_protein_labels_typeIV58.tsv",
     f"contact residues (counted per ligand row) {tot}; mapped to a UniProt position {tot - unm}; not mapped {unm} ({unm / tot:.2%})",
     f"chains {len(ident)}; route of the mapping: {dict(route)}",
     f"identity of the structure with UniProt at the mapped position (chains that kept a mapping): median {statistics.median(iv):.3f}, at least 0.95: {sum(1 for x in iv if x >= .95)}, 0.9 to 0.95: {sum(1 for x in iv if .9 <= x < .95)}",
     f"chains DROPPED (contacts unmapped): {len(dropped)}: " + ", ".join(f"{a}{b}({c})" for a, b, c, v, h in dropped[:30]),
     f"proteins without a UniProt sequence (numbering and sequence of the structure): {NOUNI}",
     "proteins that lost more than a fifth of their contacts: " + ", ".join(f"{x['gene']}({u}) {P[u]['unmapped']}/{P[u]['n']}" for x in recs for u in [x['uniprot']] if P[u]['unmapped'] > 0.2 * P[u]['n']),
     f"positive residues {sum(x['n_pos'] for x in recs)}; drug-like {sum(x['n_pos_drug'] for x in recs)}; residues in the table {sum(x['length'] for x in recs)}"]
for g in ("SRC", "AKT2", "KIT"):
    for x in recs:
        if x["gene"] == g:
            L.append(f"{g} {x['uniprot']}: length {x['length']}, entries {x['n_entries']}, positives {x['n_pos']} (drug-like {x['n_pos_drug']}): {x['pos']}")
txt = "\n".join(L)
(V2 / f"c1_validation_typeIV58_{datetime.date.today().isoformat()}.txt").write_text(txt + "\n", encoding="utf-8")
print(txt)

# check: the 58 table equals the 68 table restricted to the 58 proteins (positions, counts, sequence)
for x in recs:
    t = T68[x["uniprot"]]
    assert all(str(x[k]) == t[k] for k in ("length", "n_entries", "n_pos", "n_pos_drug", "pos", "pos_drug", "sequence")), x["uniprot"]
assert {x["uniprot"] for x in recs} == KEEP58
print("check ok: the 58 table equals the 68 table restricted to the 58 proteins")
