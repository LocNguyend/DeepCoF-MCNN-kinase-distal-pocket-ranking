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
One row per protein (UniProt accession): positives from structures released on or before the Boltz-2 cutoff 2023-06-01 (pos_pre, what a model may
learn from), after it (pos_post, the test answer), after it from drug-like ligands only (pos_post_drug: 10 to 50 heavy atoms, not an ion or additive;
for the split report proposed in 05 section 17), and pos_post_new = pos_post minus pos_pre. Tier as in b8_v2_tier_clusters.py.
Writes dataset_v2/c1_protein_labels.tsv and dataset_v2/c1_validation_<date>.txt. External structure files are only read.
shortcut: a protein with no UniProt sequence (empty entry A9UJZ9) keeps the numbering and the sequence of the structure; proteins without any
ligand of the two classes are not in the table (they are not in the 835 structures), see the validation file.
"""
import collections, csv, datetime, gzip, pathlib, re, statistics, sys

HERE = pathlib.Path(__file__).resolve().parent
exec((HERE / "b3_labels.py").read_text(encoding="utf-8").split("# ---- chains and ligands")[0])   # parse_atoms, TOK, V2, np ...
exec((HERE / "b5_clusters.py").read_text(encoding="utf-8").split("SUF = sys.argv")[0])             # fetch, LUT, M21, G

C1 = "2023-06-01"
JUNK = set("MG ZN CA MN NA K CL CD CO NI FE FE2 CU SO4 PO4 GOL EDO PEG PGE 1PE DMS ACT FMT BME EPE MES TRS IMD NO3 SCN IOD BR PG4 PGO P6G MPD BOG LDA".split())
CHEM = {r["code"]: r["class"] for r in csv.DictReader(open(V2 / "chemcomp_classes.tsv", encoding="utf-8", newline=""), delimiter="\t")}
ONE = dict(ALA="A", ARG="R", ASN="N", ASP="D", CYS="C", GLN="Q", GLU="E", GLY="G", HIS="H", ILE="I", LEU="L", LYS="K", MET="M", PHE="F", PRO="P", SER="S",
           THR="T", TRP="W", TYR="Y", VAL="V", MSE="M", SEP="S", TPO="T", PTR="Y", CSO="C", KCX="K", CME="C", CSD="C", OCS="C")
FIRST = re.compile(r"^1\s+'Structure model'\s+\d+\s+\d+\s+(\d{4}-\d{2}-\d{2})", re.M)
KV = re.compile(r"^_pdbx_audit_revision_history\.revision_date\s+(\d{4}-\d{2}-\d{2})", re.M)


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


rows = [r for r in csv.DictReader(open(V2 / "b3_ligand_contacts.tsv", encoding="utf-8"), delimiter="\t") if r["status"].startswith("ok") and int(r["n_contact"]) >= 1]
drug = lambda r: 10 <= int(r["lig_atoms"]) <= 50 and r["lig_code"] not in JUNK and CHEM.get(r["lig_code"], "other") != "additive"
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

accs = sorted({r["uniprot"] for r in rows})
seqs = fetch(accs)
NOUNI = sorted(set(accs) - {a for a, s in seqs.items() if s})           # empty or deleted entry in UniProt: numbering and sequence of the structure
for u in NOUNI:
    e = next(r["pdb"] for r in rows if r["uniprot"] == u)
    t = gzip.open(V2 / "structures" / f"{e}.cif.gz", "rt", encoding="utf-8", errors="replace").read()
    seqs[u] = re.sub(r"\s", "", re.search(r"_entity_poly\.pdbx_seq_one_letter_code_can\s*\n;(.*?)\n;", t, re.S).group(1))
with open(HERE.parent / "sources" / "search_log.tsv", "a", encoding="utf-8") as f:
    f.write(f"{datetime.date.today().isoformat()}\tuniprot\tC1-merge\tFASTA for {len(accs)} accessions of the merged table\t{len(accs)}\t{len(seqs)}\n")

P = {}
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
        p = P.setdefault(u, dict(genes=collections.Counter(), pre={}, post={}, post_drug={}, e_pre=set(), e_post=set(), n=0, unmapped=0))
        p["genes"][r["gene"]] += 1
        post = date[e] > C1
        (p["e_post"] if post else p["e_pre"]).add(e)
        for res in r["contacts"].split(","):
            p["n"] += 1
            lab = reslab[ch].get(res)
            pos = cm.get(lab[0]) if lab else None
            if pos is None or not 0 < pos <= len(seqs[u]):
                p["unmapped"] += 1
                continue
            (p["post"] if post else p["pre"]).setdefault(pos, set()).add(e)
            if post and drug(r):
                p["post_drug"].setdefault(pos, set()).add(e)
            if e == "3DV3" and ch == "A" and r["ligand_type"] == "Type3":
                mek.add(pos)
    if n % 100 == 99:
        print(f"{n + 1} of {len(by_entry)} entries", flush=True)

recs = []
for u, p in sorted(P.items()):
    pre, post, pdrug = sorted(p["pre"]), sorted(p["post"]), sorted(p["post_drug"])
    if not p["e_post"]:
        tier = "pre_only"
    elif p["e_pre"]:
        tier = "known"
    elif any(d <= C1 for d in by_prot[u]):
        tier = "pocket"
    else:
        tier = "new"
    recs.append(dict(uniprot=u, gene=p["genes"].most_common(1)[0][0], length=len(seqs[u]), seq_source="structure" if u in NOUNI else "uniprot", tier=tier,
                     n_entries_pre=len(p["e_pre"]), n_entries_post=len(p["e_post"]), n_pos_pre=len(pre), n_pos_post=len(post), n_pos_post_drug=len(pdrug),
                     n_pos_post_new=len(set(post) - set(pre)), pos_pre=",".join(map(str, pre)), pos_post=",".join(map(str, post)),
                     pos_post_drug=",".join(map(str, pdrug)), pos_post_new=",".join(map(str, sorted(set(post) - set(pre)))), sequence=seqs[u]))
with open(V2 / "c1_protein_labels.tsv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(recs[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(recs)

tot = sum(p["n"] for p in P.values()); unm = sum(p["unmapped"] for p in P.values())
iv = [x[3] for x in ident if x[3] is not None]
route = collections.Counter(x[4] for x in ident)
dropped = [x for x in ident if x[4] == "dropped"]
L = [f"C1 merge by protein, label V0 (any Kincore Type3/Allosteric ligand), {datetime.date.today().isoformat()}",
     f"ligand rows {len(rows)} in {len(by_entry)} entries; proteins {len(recs)}; table: dataset_v2/c1_protein_labels.tsv",
     f"contact residues (counted per ligand row) {tot}; mapped to a UniProt position {tot - unm}; not mapped {unm} ({unm / tot:.2%})",
     f"chains {len(ident)}; route of the mapping: {dict(route)}",
     f"identity of the structure with UniProt at the mapped position (chains that kept a mapping): median {statistics.median(iv):.3f}, at least 0.95: {sum(1 for x in iv if x >= .95)}, 0.9 to 0.95: {sum(1 for x in iv if .9 <= x < .95)}",
     f"chains DROPPED (contacts unmapped): {len(dropped)}: " + ", ".join(f"{a}{b}({c})" for a, b, c, v, h in dropped[:30]),
     f"proteins without a UniProt sequence (numbering and sequence of the structure): {NOUNI}",
     "proteins that lost more than a fifth of their contacts: " + ", ".join(f"{x['gene']}({u}) {P[u]['unmapped']}/{P[u]['n']}" for x in recs for u in [x['uniprot']] if P[u]['unmapped'] > 0.2 * P[u]['n']),
     "tiers (proteins): " + str(dict(collections.Counter(x["tier"] for x in recs))) + "   (b8 V0 merged: pocket 15, known 18, new 6)"]
exp = [80, 97, 115, 118, 127, 141, 143, 189, 208, 209, 210, 211, 212, 215, 216, 219]
L.append(f"MEK1 3DV3 chain A, Type3 ligand rows in UniProt numbering: {sorted(mek)}  == the 16 residues of the old example: {sorted(mek) == exp}")
for t in ("pocket", "known", "new", "pre_only"):
    s = [x for x in recs if x["tier"] == t]
    if s:
        L.append(f"tier {t:8s} proteins {len(s):3d}  median positives before the cutoff {statistics.median(x['n_pos_pre'] for x in s):5.1f}  after {statistics.median(x['n_pos_post'] for x in s):5.1f}  "
                 f"after, drug-like only {statistics.median(x['n_pos_post_drug'] for x in s):5.1f}  after and new vs before {statistics.median(x['n_pos_post_new'] for x in s):5.1f}  median length {statistics.median(x['length'] for x in s):.0f}")
for g in ("SRC", "AKT2", "KIT"):
    for x in recs:
        if x["gene"] == g:
            L.append(f"{g} {x['uniprot']} tier {x['tier']}: length {x['length']}, positives before {x['n_pos_pre']}, after {x['n_pos_post']} (drug-like {x['n_pos_post_drug']}): after = {x['pos_post']}")
txt = "\n".join(L)
(V2 / f"c1_validation_{datetime.date.today().isoformat()}.txt").write_text(txt + "\n", encoding="utf-8")
print(txt)
