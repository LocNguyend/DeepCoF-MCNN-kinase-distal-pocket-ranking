"""Independence check of the chosen fragments against the ligands behind the labels (10_methodology_3d_fragments.md).
For every fragment: highest Tanimoto (Morgan radius 2, 2048 bits) to any label ligand, and how many label ligands contain the fragment as a substructure.
Label ligands = distinct lig_code of Type3/Allosteric rows in b3_ligand_contacts.tsv; structures read from the Boltz-2 CCD folder (MOLS_DIR/<CODE>.pkl, RDKit Mol).
Run (server, boltz_venv python with rdkit): python frag_independence.py LIGAND_TSV MOLS_DIR [OUT_TXT]
Reports numbers only; the threshold is the user's decision.
shortcut: ligands without a pickle in MOLS_DIR are listed as missing, not looked up elsewhere."""
import os, pickle, sys

FRAGS = {"F1_indole": "c1ccc2[nH]ccc2c1", "F2_benzamide": "NC(=O)c1ccccc1", "F3_4-methylpiperidine": "CC1CCNCC1"}


def main(tsv, mols_dir, out=None):
    from rdkit import Chem, DataStructs
    from rdkit.Chem import AllChem
    codes = set()
    with open(tsv, encoding="utf-8") as f:
        h = f.readline().rstrip("\n").split("\t")
        it, ic = h.index("ligand_type"), h.index("lig_code")
        for line in f:
            p = line.rstrip("\n").split("\t")
            if p[it] in ("Type3", "Allosteric"): codes.add(p[ic])
    mols, missing = {}, []
    for c in sorted(codes):
        fn = os.path.join(mols_dir, c + ".pkl")
        if not os.path.exists(fn): missing.append(c); continue
        m = pickle.load(open(fn, "rb"))
        m = Chem.RemoveHs(m, sanitize=False)
        try: Chem.SanitizeMol(m)
        except Exception: missing.append(c + "(sanitize)"); continue
        mols[c] = m
    lines = [f"label ligand codes {len(codes)}; structures read {len(mols)}; missing {len(missing)}: {' '.join(missing[:40])}"]
    for name, smi in FRAGS.items():
        fm = Chem.MolFromSmiles(smi)
        fp = AllChem.GetMorganFingerprintAsBitVect(fm, 2, 2048)
        best = max(((DataStructs.TanimotoSimilarity(fp, AllChem.GetMorganFingerprintAsBitVect(m, 2, 2048)), c) for c, m in mols.items()))
        contain = [c for c, m in mols.items() if m.HasSubstructMatch(fm)]
        lines.append(f"{name} {smi}: heavy atoms {fm.GetNumHeavyAtoms()}; max Tanimoto {best[0]:.3f} (ligand {best[1]}); "
                     f"contained in {len(contain)} of {len(mols)} label ligands; first {' '.join(contain[:15])}")
    print("\n".join(lines))
    if out: open(out, "w", encoding="utf-8").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    if len(sys.argv) < 3: sys.exit(__doc__)
    main(*sys.argv[1:4])
