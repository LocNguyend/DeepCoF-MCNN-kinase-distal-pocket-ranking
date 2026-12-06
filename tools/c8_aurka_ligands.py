"""C8: the ligands that sit in pocket 2 of AURKA (the target of the case study) and, for comparison, the ligands of the ATP cleft (pocket 1), from the structures of the project.
Pockets come from the same step as c5 and c6 (single-linkage on residue overlap, Jaccard >= 0.5, all structures of the protein). For every ligand code: entries, number of copies,
heavy atoms, name and formula (dataset_v2/chemcomp_classes.tsv), the residues of the pocket it touches. No model, no label.
Run: python -I -X utf8 tools/c8_aurka_ligands.py      -> dataset_v2/c8_aurka_ligands_<date>.tsv and a printed summary"""
import csv, datetime, pathlib, sys
from collections import defaultdict

HERE = pathlib.Path(__file__).resolve().parent
V2 = HERE.parent / "dataset_v2"
ACC = "O14965"
keep = sys.argv[:]
sys.argv = ["c5", ACC]
sys.path.insert(0, str(HERE))
import c5_split_label_by_pocket as c5  # noqa: E402
sys.argv = keep


def main():
    gs = c5.cluster(c5.copies_of(ACC))
    ai = c5.atp_index(gs)
    names = {r["code"]: r for r in csv.DictReader(open(V2 / "chemcomp_classes.tsv", encoding="utf-8"), delimiter="\t")}
    form_of = {r["pdb"]: r["form_uniprot"] for r in csv.DictReader(open(sorted(V2.glob("c7_aurka_structures_*.tsv"))[-1], encoding="utf-8"), delimiter="	")}  # from tools/c7_aurka_mutants.py
    atoms = {}
    for r in csv.DictReader(open(V2 / "c1_ligand_positions_typeIV58.tsv", encoding="utf-8"), delimiter="\t"):
        atoms[r["lig_code"]] = int(r["lig_atoms"])
    rows = []
    for gi, g in enumerate(gs):
        if gi not in (1, ai):
            continue
        by = defaultdict(list)
        for c in g:
            by[c["code"]].append(c)
        for code, cs in by.items():
            rows.append({"pocket": gi + 1, "code": code, "name": names.get(code, {}).get("name", "?"), "formula": names.get(code, {}).get("formula", "?"), "atoms": atoms.get(code, ""),
                         "copies": len(cs), "entries": ",".join(sorted({c["pdb"] for c in cs})), "forms": ",".join(sorted({form_of.get(c["pdb"], "?") for c in cs})),
                         "residues_touched": len(set().union(*(c["pos"] for c in cs)))})
    rows.sort(key=lambda r: (r["pocket"] != 2, -r["copies"], r["code"]))
    out = V2 / f"c8_aurka_ligands_{datetime.date.today().isoformat()}.tsv"
    with open(out, "w", encoding="utf-8", newline="") as o:
        w = csv.DictWriter(o, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
    for r in rows:
        if r["pocket"] == 2:
            print(f"{r['code']:>4s} atoms {str(r['atoms']):>3s} copies {r['copies']:>2d} entries {r['entries'][:60]:<60s} res {r['residues_touched']:>2d} {r['formula'][:24]:<24s} {r['name'][:50]}")
    print("pocket-1 ligand codes:", sum(1 for r in rows if r["pocket"] == 1), "; atp pocket index", ai + 1, "; written", out.name)


if __name__ == "__main__":
    main()
