"""External model 2: P2Rank 2.5.1 (profile alphafold) run as it is on the Boltz-2 apo structures of the 58 proteins (experiments/apo/structures/<U>.cif, the structure of group G); no training here.
This script turns the residue tables of P2Rank (external/p2rank_out/<U>.cif_residues.csv; columns chain, residue_label, residue_name, score, zscore, probability, pocket) into prediction files of the project:
experiments/pred/ext_P2Rank.tsv (score = the column probability) and experiments/pred/ext_P2Rank_score.tsv (score = the column score), format uniprot, position, score, where position is residue_label,
which is the position in the UniProt sequence because the apo structures hold the full sequence from residue 1. Every protein must give one row per residue and positions 1..N, or the script stops.
Run: python -I -X utf8 tools/ext_p2rank_to_pred.py        (on the server, after: prank.bat predict -c alphafold external/apo58.ds -o external/p2rank_out)"""
import csv, os, sys

ROOT = "C:/jupyter/Luck/ATPbinding-botlz/boltz_e0"
LABELS = ROOT + "/dataset_v2/c1_protein_labels_typeIV58.tsv"
OUTDIR = ROOT + "/experiments/pred"
PRANK = ROOT + "/external/p2rank_out"


def read_table(path):
    rows = []
    for r in csv.reader(open(path, encoding="utf-8")):
        rows.append([x.strip() for x in r])
    head, body = rows[0], rows[1:]
    return head, [dict(zip(head, r)) for r in body if r]


def main():
    length = {r["uniprot"]: int(r["length"]) for r in csv.DictReader(open(LABELS, encoding="utf-8"), delimiter="\t")}
    out = {"probability": [], "score": []}
    for u, n in length.items():
        head, rows = read_table(f"{PRANK}/{u}.cif_residues.csv")
        assert {"chain", "residue_label", "score", "probability"} <= set(head), head
        assert all(r["chain"] == "A" for r in rows), (u, "more than one chain")
        pos = [int(r["residue_label"]) for r in rows]
        assert pos == list(range(1, n + 1)), (u, len(pos), n)
        for col in out:
            out[col] += [(u, p, r[col]) for p, r in zip(pos, rows)]
    for col, name in (("probability", "ext_P2Rank.tsv"), ("score", "ext_P2Rank_score.tsv")):
        with open(f"{OUTDIR}/{name}", "w", encoding="utf-8", newline="") as o:
            w = csv.writer(o, delimiter="\t"); w.writerow(["uniprot", "position", "score"]); w.writerows(out[col])
        print(name, len(out[col]), "rows")


if __name__ == "__main__":
    main()
