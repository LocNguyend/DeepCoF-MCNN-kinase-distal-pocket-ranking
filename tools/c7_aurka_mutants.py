"""C7: count the structural mutants of AURKA (O14965) in the PDB files of the project and write the full-length mutant sequences that are run through the model.
Reuses the functions of b10_pocket_by_mutant.py (same chain mapping, same normalisation of 'T334I' style strings to UniProt numbers). No model, no label.
For every structure of AURKA that b10 keeps (identity >= 0.9 with the UniProt sequence on >= 30 residues) it records the raw mutation string of the entry (_entity.pdbx_mutation),
the mutations in UniProt numbering, and the stretch of UniProt residues the construct covers.
Output (dataset_v2/): c7_aurka_structures_<date>.tsv (one row per entry), c7_aurka_mutant_sequences_<date>.tsv (one row per distinct mutation form that can be written on the
UniProt sequence: id, form, number of entries, sequence), c7_aurka_summary_<date>.txt.
Run: python -I -X utf8 tools/c7_aurka_mutants.py      (needs dataset_v2/structures*, about a minute)"""
import datetime, importlib.util, pathlib, re, sys
from collections import Counter, defaultdict

HERE = pathlib.Path(__file__).resolve().parent
V2 = HERE.parent / "dataset_v2"
ACC = "O14965"
DATE = datetime.date.today().isoformat()
keep = sys.argv[:]
sys.argv = ["b10", ACC]  # b10 reads its arguments at import
spec = importlib.util.spec_from_file_location("b10", HERE / "b10_pocket_by_mutant.py")
b10 = importlib.util.module_from_spec(spec); spec.loader.exec_module(b10)
sys.argv = keep


def apply_form(seq, muts):
    """muts: iterable of 'T288A' strings in UniProt numbering -> sequence with the substitutions; every wild-type letter is checked."""
    s = list(seq)
    for m in muts:
        wt, pos, mu = m[0], int(m[1:-1]), m[-1]
        assert s[pos - 1] == wt, (m, s[pos - 1])
        s[pos - 1] = mu
    return "".join(s)


def selftest():
    assert apply_form("ABCDE", ["B2X", "D4Y"]) == "AXCYE"
    try:
        apply_form("ABCDE", ["C2X"]); raise SystemExit("a wrong wild-type letter must fail")
    except AssertionError:
        pass
    print("selftest ok")


def main():
    selftest()
    seq = b10.uniprot_sequence(ACC)
    files = sorted({p.name: p for d in b10.DIRS if d.exists() for p in d.glob("*.cif.gz")}.values(), key=lambda p: p.name)
    rows, dropped = [], 0
    for p in files:
        cmaps = b10.chain_maps(p, ACC)
        if not cmaps:
            continue
        at = b10.atoms(p)
        if not at:
            continue
        pdb = p.name.split(".")[0].upper()
        raw = b10.read_loop(p, "_entity.")
        mstr = " ".join(r.get("pdbx_mutation", "?") for r in raw if r.get("type") == "polymer" and r.get("pdbx_mutation") not in ("?", ".", ""))
        bych = defaultdict(list)
        for a in at:
            bych[a[2]].append(a)
        for ch, crow in bych.items():
            if ch not in cmaps:
                continue
            idv, n = b10.identity(crow, cmaps[ch], seq)
            if n < 30 or idv < 0.9:
                dropped += 1
                continue
            auth2up, ups = {}, set()
            for g, _, _, aseq, lseq, *_ in crow:
                if g == "ATOM":
                    try:
                        auth2up[int(aseq)] = cmaps[ch][int(lseq)]; ups.add(cmaps[ch][int(lseq)])
                    except (ValueError, KeyError):
                        pass
            muts, bad = b10.normalise_mutations(mstr, auth2up, seq)
            form = "+".join(sorted(muts, key=lambda m: int(m[1:-1]))) if muts else ("?" if mstr else "WT")
            rows.append(dict(pdb=pdb, chain=ch, residues=len(ups), first=min(ups) if ups else 0, last=max(ups) if ups else 0, raw=mstr or ".", form=form, unresolved=",".join(bad) or "."))
            break  # one row per entry: the first chain that passes
    n_entries = len(rows)
    forms = Counter(r["form"] for r in rows)
    mutated = [r for r in rows if r["form"] not in ("WT", "?")]
    singles = Counter(m for r in mutated for m in r["form"].split("+"))
    with open(V2 / f"c7_aurka_structures_{DATE}.tsv", "w", encoding="utf-8", newline="") as o:
        o.write("pdb\tchain\tresidues_in_file\tfirst_uniprot\tlast_uniprot\traw_pdbx_mutation\tform_uniprot\tunresolved\n")
        for r in sorted(rows, key=lambda r: r["pdb"]):
            o.write("\t".join(str(r[k]) for k in ("pdb", "chain", "residues", "first", "last", "raw", "form", "unresolved")) + "\n")
    order = sorted((f for f in forms if f not in ("WT", "?")), key=lambda f: (f.count("+"), f))
    with open(V2 / f"c7_aurka_mutant_sequences_{DATE}.tsv", "w", encoding="utf-8", newline="") as o:
        o.write("id\tform\tentries\tsequence\n")
        for f in order:
            o.write(f"{ACC}_{f.replace('+', '_')}\t{f}\t{forms[f]}\t{apply_form(seq, f.split('+'))}\n")
    unres = Counter(m for r in rows for m in r["unresolved"].split(",") if m != ".")
    lines = [f"AURKA ({ACC}) structural mutants, {DATE}, tools/c7_aurka_mutants.py (b10 chain mapping, identity >= 0.9 on >= 30 residues)",
             f"structure files read: {len(files)}; entries of AURKA kept: {n_entries}; chains dropped for low identity: {dropped}",
             f"entries without a mutation field (WT): {forms['WT']}; entries with a mutation field that gives no mutation in UniProt numbering ('?'): {forms['?']}; entries with at least one resolved mutation: {len(mutated)}",
             f"distinct mutation forms (resolved): {len(order)}; distinct single substitutions: {len(singles)}",
             f"mutations written in the entry but not mappable to the UniProt sequence (not run): {dict(unres) or 'none'}", "",
             "form (UniProt numbering) | entries"] + [f"{f} | {forms[f]}" for f in order] + ["", "single substitutions | entries carrying it"] + [f"{m} | {c}" for m, c in sorted(singles.items(), key=lambda kv: int(kv[0][1:-1]))]
    (V2 / f"c7_aurka_summary_{DATE}.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
