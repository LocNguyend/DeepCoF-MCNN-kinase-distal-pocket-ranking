"""B10: tren MOT kinase, tui ligand co giu nguyen bo residue khi protein o cac
DANG DOT BIEN khac nhau hay khong, va residue bi dot bien co NAM TRONG tui cua
tung thuoc hay khong? (phep thu cua Loc, 2026-11-26)

  python -I -X utf8 b10_pocket_by_mutant.py P00519 [min_atoms] [nguong_gom_tui]

Doc moi file .cif.gz cua protein do trong dataset_v2/structures/ va
structures_mut/ (B9 tai ve), roi voi tung cau truc:
  - so residue: label_seq_id -> vi tri UniProt bang alignment nguoi gui ghi
    trong chinh file (_struct_ref_seq), cung cach voi c1_merge_typeIV.py, VA
    kiem identity: loai residue cua cau truc phai khop residue UniProt o vi tri
    da map; chuoi duoi 0,9 bi bo (chuoi UniProt lay tu
    c1_protein_labels_typeIV.tsv, bang 68 protein, co ca EGFR).
  - dot bien: _entity.pdbx_mutation cua cac entity polymer ('WT' neu trong),
    da CHUAN HOA sang so UniProt: 'T334I' (isoform 1b) va 'T315I' (isoform 1a)
    la cung mot dot bien va duoc gop lai. Chuoi khong phan tich duoc (vi du
    'YES', mot entry ABL1 that su ghi nhu vay) thanh '?'.
    KHONG dung cot Chain_mut cua Kincore: cot do ghi 'None' cho 5MO4 du PDB ghi
    'T334I D382N' (kiem 2026-11-26).
  - ligand: moi ban sao HETATM >= min_atoms nguyen tu nang, CO label_seq_id
    rong (tuc khong phai mot phan cua chuoi polymer), nen amino acid bien doi
    nhu PTR, SEP, TPO khong bi tinh la thuoc; contact = residue cua CUNG chuoi
    co nguyen tu nang trong 4,0 A.

Bao ba thu:
  1. Gom ban sao ligand thanh TUI bang single-linkage tren do chong residue
     (Jaccard >= THR, mac dinh 0,5; xem ghi chu o THR va 17_ muc 5c).
  2. Phep so CO DOI CHUNG: cung mot ma ligand o >=2 dang dot bien (Jaccard theo
     tui lan ca khac biet giua cac ligand khac nhau nen khong dung mot minh).
  3. Dot bien NAM TRONG tui hay khong: thuoc do phan biet duoc ca khang voi ca
     khong khang, trong khi do chong residue thi khong (do 2026-11-26 tren ABL1:
     nilotinib giu 25/25 residue giua WT va T315I du T315I pha hieu luc cua no).

Du lieu ngoai: chi doc, khong bao gio chay hay import.
shortcut: chi dung alignment nguoi gui ghi; chuoi khong co _struct_ref_seq cho
accession nay, hoac truot identity, bi bo (c1 con co duong Smith-Waterman du
phong, o day chua can).
"""
import csv, gzip, pathlib, re, sys
from collections import defaultdict

HERE = pathlib.Path(__file__).resolve().parent
V2 = HERE.parent / "dataset_v2"
DIRS = [V2 / "structures", V2 / "structures_mut"]
LABELS = V2 / "c1_protein_labels_typeIV.tsv"
TOK = re.compile(r"\"[^\"]*\"|'[^']*'(?=\s|$)|\S+")
MUTRE = re.compile(r"\b([ACDEFGHIKLMNPQRSTVWY])(\d+)([ACDEFGHIKLMNPQRSTVWY])\b")
ACC = sys.argv[1].upper() if len(sys.argv) > 1 else "P00519"
MINAT = int(sys.argv[2]) if len(sys.argv) > 2 else 15
# Nguong gom tui. 0,5 tu 2026-11-27, truoc do 0,3: o 0,3 hai tui KE NHAU bi gop
# lam mot (MEK1: 200/201 ban sao vao mot tui, ATP lan voi cac chat uc che MEK
# allosteric da duyet). 0,5 va 0,6 cho ket qua y het nhau tren ca 5 kinase da do,
# va khong doi ABL1, TYK2, EGFR hay AKT1; tren 0,7 thi moi thu vo vun. Doi nguong
# KHONG doi nhan nao: nhan la phep hop nen khong phu thuoc cach gom (17_ muc 5d).
THR = float(sys.argv[3]) if len(sys.argv) > 3 else 0.5
AA3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
       "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
       "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
       "TYR": "Y", "VAL": "V", "MSE": "M", "SEP": "S", "TPO": "T", "PTR": "Y",
       "CSO": "C", "CME": "C", "KCX": "K", "MLY": "K"}


def unquote(t):
    return t[1:-1] if len(t) > 1 and t[0] in "\"'" and t[-1] == t[0] else t


def read_loop(path, prefix):
    """Doc khoi mmCIF co tien to cho truoc -> list dict (ho tro ca dang khong loop)."""
    cols, vals, state, multi, buf = [], [], 0, False, []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line, s = raw.rstrip("\n"), raw.strip()
            if multi:
                if s.startswith(";"):
                    vals.append("\n".join(buf)); buf, multi = [], False
                else:
                    buf.append(line)
                continue
            if s.startswith(prefix):
                cols.append(s[len(prefix):].split()[0])
                rest = s.split(None, 1)
                if len(rest) > 1:
                    vals.extend(unquote(t) for t in TOK.findall(rest[1]))
                state = 1
                continue
            if state == 1:
                if s == "#" or s.startswith(("loop_", "_", "data_")):
                    break
                if s.startswith(";"):
                    multi, buf = True, [line[1:]]
                    continue
                if s:
                    vals.extend(unquote(t) for t in TOK.findall(s))
    if not cols or len(vals) % len(cols):
        return []
    return [dict(zip(cols, vals[i:i + len(cols)])) for i in range(0, len(vals), len(cols))]


def uniprot_sequence(acc):
    with open(LABELS, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["uniprot"].upper() == acc:
                return r["sequence"]
    return None


def chain_maps(path, acc):
    """chain -> {label_seq_id: vi tri UniProt}, tu alignment nguoi gui ghi."""
    out = defaultdict(dict)
    for r in read_loop(path, "_struct_ref_seq."):
        if r.get("pdbx_db_accession", "").upper() != acc:
            continue
        try:
            sb, se = int(r["seq_align_beg"]), int(r["seq_align_end"])
            db, de = int(r["db_align_beg"]), int(r["db_align_end"])
        except (KeyError, ValueError):
            continue
        if se - sb != de - db:          # doan co gap: bo
            continue
        for ch in r.get("pdbx_strand_id", "").split(","):
            out[ch.strip()].update({s: db + (s - sb) for s in range(sb, se + 1)})
    return out


def atoms(path):
    """-> list (group, comp, chain, auth_seq, label_seq, x, y, z) cua model 1, bo H."""
    names, rows, state = [], [], 0
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("_atom_site."):
                names.append(line.strip()[len("_atom_site."):].split()[0]); state = 1
                continue
            if state == 1:
                if line.startswith(("#", "loop_", "_")):
                    break
                t = [unquote(x) for x in TOK.findall(line)]
                if len(t) == len(names):
                    rows.append(t)
    ix = {n: i for i, n in enumerate(names)}
    need = ("group_PDB", "label_comp_id", "auth_asym_id", "auth_seq_id",
            "label_seq_id", "Cartn_x", "Cartn_y", "Cartn_z", "type_symbol")
    if any(n not in ix for n in need):
        return []
    mdl = ix.get("pdbx_PDB_model_num")
    out = []
    for r in rows:
        if mdl is not None and r[mdl] != "1":
            continue
        if r[ix["type_symbol"]] in ("H", "D"):
            continue
        out.append((r[ix["group_PDB"]], r[ix["label_comp_id"]], r[ix["auth_asym_id"]],
                    r[ix["auth_seq_id"]], r[ix["label_seq_id"]],
                    float(r[ix["Cartn_x"]]), float(r[ix["Cartn_y"]]), float(r[ix["Cartn_z"]])))
    return out


def identity(rows, cmap, seq):
    """Ti le residue cua chuoi khop residue UniProt o vi tri da map."""
    seen, ok, tot = set(), 0, 0
    for g, comp, _, _, lseq, *_ in rows:
        if g != "ATOM" or lseq in seen:
            continue
        try:
            ls = int(lseq)
        except ValueError:
            continue
        up = cmap.get(ls)
        if up is None or not (1 <= up <= len(seq)):
            continue
        seen.add(lseq); tot += 1
        ok += AA3.get(comp, "?") == seq[up - 1]
    return (ok / tot if tot else 0.0), tot


def normalise_mutations(raw, auth2up, seq):
    """'T334I D382N' (so tac gia) -> {'T315I','D363N'} (so UniProt)."""
    out, unresolved = set(), []
    for wt, pos, mu in MUTRE.findall(raw):
        p = int(pos)
        for cand in (auth2up.get(p), p):
            if cand and 1 <= cand <= len(seq) and seq[cand - 1] == wt:
                out.add(f"{wt}{cand}{mu}")
                break
        else:
            unresolved.append(f"{wt}{pos}{mu}")
    return out, unresolved


def contacts(lig, prot, cmap, cut=4.0):
    c2, hit = cut * cut, set()
    for _, _, _, _, lseq, x, y, z in prot:
        try:
            up = cmap[int(lseq)]
        except (ValueError, KeyError):
            continue
        if up in hit:
            continue
        for *_, a, b, c in lig:
            if (a - x) ** 2 + (b - y) ** 2 + (c - z) ** 2 <= c2:
                hit.add(up); break
    return hit


def jaccard(a, b):
    return len(a & b) / len(a | b) if (a or b) else 1.0


def selftest():
    assert jaccard({1, 2, 3}, {2, 3, 4}) == 0.5
    assert unquote("'T334I D382N'") == "T334I D382N"
    seq = "A" * 400
    s = seq[:314] + "T" + seq[315:]                       # T o vi tri UniProt 315
    got, un = normalise_mutations("T334I", {334: 315}, s)
    assert got == {"T315I"} and not un, (got, un)
    assert normalise_mutations("YES", {}, s) == (set(), [])
    rows = [("ATOM", "THR", "A", "334", "1", 0, 0, 0)]
    assert identity(rows, {1: 315}, s) == (1.0, 1)
    assert identity(rows, {1: 316}, s)[0] == 0.0
    print("selftest ok\n")


def main():
    selftest()
    seq = uniprot_sequence(ACC)
    if not seq:
        sys.exit(f"khong tim thay chuoi UniProt cua {ACC} trong {LABELS.name}")
    print(f"{ACC}: chuoi UniProt {len(seq)} residue")

    files = sorted({p.name: p for d in DIRS if d.exists()
                    for p in d.glob("*.cif.gz")}.values(), key=lambda p: p.name)
    copies, forms, dropped, unres = [], {}, 0, set()
    for p in files:
        cmaps = chain_maps(p, ACC)
        if not cmaps:
            continue
        at = atoms(p)
        if not at:
            continue
        pdb = p.name.split(".")[0].upper()
        raw = read_loop(p, "_entity.")
        mstr = " ".join(r.get("pdbx_mutation", "?") for r in raw
                        if r.get("type") == "polymer"
                        and r.get("pdbx_mutation") not in ("?", ".", ""))
        bych = defaultdict(list)
        for a in at:
            bych[a[2]].append(a)
        kept = False
        for ch, rows in bych.items():
            if ch not in cmaps:
                continue
            idv, n = identity(rows, cmaps[ch], seq)
            if n < 30 or idv < 0.9:
                dropped += 1
                continue
            kept = True
            auth2up = {}
            for g, _, _, aseq, lseq, *_ in rows:
                if g == "ATOM":
                    try:
                        auth2up[int(aseq)] = cmaps[ch][int(lseq)]
                    except (ValueError, KeyError):
                        pass
            muts, bad = normalise_mutations(mstr, auth2up, seq)
            unres.update(bad)
            form = "+".join(sorted(muts)) if muts else ("?" if mstr else "WT")
            forms[pdb] = form
            prot = [r for r in rows if r[0] == "ATOM"]
            ligs = defaultdict(list)
            for r in rows:
                if r[0] == "HETATM" and r[4] in (".", "?"):   # khong thuoc polymer
                    ligs[(r[1], r[3])].append(r)
            for (code, _), la in ligs.items():
                if len(la) < MINAT:
                    continue
                pos = contacts(la, prot, cmaps[ch], )
                if pos:
                    copies.append({"pdb": pdb, "chain": ch, "code": code,
                                   "form": form, "muts": muts, "pos": pos})
        if not kept:
            continue
    nm = sum(1 for v in forms.values() if v not in ("WT", "?"))
    print(f"{len(files)} file, {len(forms)} cau truc dung duoc, {dropped} chuoi bi bo "
          f"(khong map duoc hoac identity < 0,9)")
    print(f"{len(copies)} ban sao ligand >= {MINAT} nguyen tu; "
          f"{nm} cau truc co dot bien, {len(forms) - nm} WT hoac khong ro")
    if unres:
        print(f"dot bien khong chuyen duoc sang so UniProt: {sorted(unres)[:8]}")
    print()

    parent = list(range(len(copies)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]; i = parent[i]
        return i

    for i in range(len(copies)):
        for j in range(i + 1, len(copies)):
            if jaccard(copies[i]["pos"], copies[j]["pos"]) >= THR:
                parent[find(i)] = find(j)
    groups = defaultdict(list)
    for i in range(len(copies)):
        groups[find(i)].append(copies[i])
    order = sorted(groups.values(), key=len, reverse=True)

    print(f"{'tui':4s} {'copy':>5s} {'ligand':>7s} {'dang':>5s} {'loi':>4s} {'hop':>4s} "
          f"{'Jmin':>5s}  dai residue")
    for n, g in enumerate(order, 1):
        by = defaultdict(set)
        for c in g:
            by[c["form"]] |= c["pos"]
        sets = list(by.values())
        js = [jaccard(sets[i], sets[j])
              for i in range(len(sets)) for j in range(i + 1, len(sets))] or [1.0]
        allp = set.union(*sets)
        print(f"{n:<4d} {len(g):>5d} {len({c['code'] for c in g}):>7d} {len(by):>5d} "
              f"{len(set.intersection(*sets)):>4d} {len(allp):>4d} {min(js):>5.2f}  "
              f"{min(allp)}-{max(allp)}")

    print("\n=== cung MOT ma ligand, >=2 dang dot bien (phep so co doi chung) ===")
    print(f"{'tui':4s} {'ligand':7s} {'dang':5s} {'loi':4s} {'hop':4s} {'Jmin':5s}  cac dang")
    rows2 = []
    for n, g in enumerate(order, 1):
        bycode = defaultdict(lambda: defaultdict(set))
        for c in g:
            bycode[c["code"]][c["form"]] |= c["pos"]
        for code, bym in bycode.items():
            if len(bym) < 2:
                continue
            s = list(bym.values())
            js = [jaccard(s[i], s[j]) for i in range(len(s)) for j in range(i + 1, len(s))]
            rows2.append((min(js), n, code, len(bym), len(set.intersection(*s)),
                          len(set.union(*s)), list(bym)))
    for jmin, n, code, nf, core, uni, names in sorted(rows2, key=lambda t: -t[0]):
        print(f"{n:<4d} {code:7s} {nf:5d} {core:4d} {uni:4d} {jmin:5.2f}  "
              + "; ".join(x[:22] for x in names))
    if not rows2:
        print("  (khong co ma ligand nao xuat hien o >=2 dang dot bien)")

    print("\n=== residue bi dot bien co NAM TRONG tui cua thuoc khong ===")
    print(f"{'tui':4s} {'ligand':7s} {'dot bien':14s} {'trong tui':10s} cau truc")
    seen = {}
    for n, g in enumerate(order, 1):
        for c in g:
            for m in sorted(c["muts"]):
                p = int(MUTRE.match(m).group(2))
                key = (n, c["code"], m)
                inside = p in c["pos"]
                if key not in seen or inside:
                    seen[key] = (inside, c["pdb"])
    for (n, code, m), (inside, pdb) in sorted(seen.items(), key=lambda kv: (kv[0][0], kv[0][1])):
        print(f"{n:<4d} {code:7s} {m:14s} {'TRONG' if inside else 'ngoai':10s} {pdb}")
    if not seen:
        print("  (khong co cau truc nao vua co dot bien vua co ligand)")


if __name__ == "__main__":
    main()
