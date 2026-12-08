"""X10 (2026-12-08): co-folding of seven ligands with AURKA read against every reference pocket outside the ATP pocket (Loc, 2026-12-08: the share in the second pocket alone is too narrow).
Added after the first reading of the co-folding (experiments/results/aurka_cofold_report_2026-11-28.txt); it does not change the rule declared there (share in the second pocket, pocket 2, >= 0.5 in >= 2 of 3 samples).
Input: results_s1/x10_cofold_contacts_2026-12-08.tsv = for each of the 42 samples (7 ligands x c0/c1 x 3 samples of Boltz-2 seed 2026) the residues of AURKA with a heavy atom within 4.0 A of a heavy atom of the ligand,
read on the server from case_aurka/cofold/work/out/boltz_results_in/predictions/<lig>_<cond>/<lig>_<cond>_model_<k>.cif (protein = chain A, ligand = chain C; hydrogens ignored).
Reference pockets of AURKA = O14965_p2 to p7 (kind ref_distal) of results/b1_pockets_2026-12-01_res3.tsv, the six reference pockets of the pocket analysis (Figure 3); ATP pocket = the 56 residues of tools/cofold_ligands.py.
For every sample: share in pocket 2 (fracT), in the ATP pocket without pocket 2 (fracA, 53 residues), in each of pockets 2 to 7, in the union of pockets 2 to 7 (fracU), in pockets 3 to 7 without the residues they share with pocket 2 (p3to7).
  python -X utf8 tools/x10_cofold_any_pocket.py --selftest   (fracT and fracA must give the report of 2026-11-28 to 0.011; the Placed column of the report must follow from fracT)
  python -X utf8 tools/x10_cofold_any_pocket.py              (writes results_s1/x10_cofold_shares_2026-12-08.tsv)"""
import pathlib, re, sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
BASE = ROOT.parent
ATP = {137, 138, 139, 140, 141, 142, 143, 144, 145, 146, 147, 160, 162, 163, 164, 169, 174, 177, 178, 181, 182, 185, 194, 195, 196, 208, 210, 211, 212, 213, 214, 215, 216, 217, 219, 220, 221,
       223, 224, 256, 258, 260, 261, 263, 273, 274, 275, 276, 277, 278, 279, 280, 281, 282, 290, 291}
LIGS = ["5DN", "T4O", "JRW", "A6H", "A5W", "VX6", "IBP"]


def pockets():
    out = {}
    for l in (ROOT / "results" / "b1_pockets_2026-12-01_res3.tsv").read_text(encoding="utf-8").splitlines()[1:]:
        c = l.split("\t")
        if c[2].startswith("O14965_p") and c[3] == "ref_distal":
            out[int(c[2][8:])] = set(map(int, c[-1].split(",")))
    assert sorted(out) == [2, 3, 4, 5, 6, 7], sorted(out)
    return out


def shares(contacts, P):
    n = len(contacts); f = lambda s: len(contacts & s) / n
    U = set().union(*P.values())
    V = set().union(*(P[k] for k in range(3, 8))) - P[2]   # pockets 3 to 7 without the residues they share with pocket 2
    return [f(P[2]), f(ATP - P[2]), f(U)] + [f(P[k]) for k in range(2, 8)] + [f(V)]


def rule(v): return sum(x >= 0.5 for x in v) >= 2


def load():
    rows = {}
    for l in (ROOT / "results_s1" / "x10_cofold_contacts_2026-12-08.tsv").read_text(encoding="utf-8").splitlines()[1:]:
        lg, c, m, n, r = l.split("\t"); rows[(lg, c, int(m))] = set(map(int, r.split(",")))
    assert len(rows) == 42 and {k[0] for k in rows} == set(LIGS)
    return rows


def report():
    rep = {}
    for l in (BASE / "experiments" / "results" / "aurka_cofold_report_2026-11-28.txt").read_text(encoding="utf-8").splitlines():
        m = re.match(r"^(\w{3})\s+(?:positive|negative(?: \([^)]*\))?)\s+(c[01])\s+([\d., ]+?)\s{2,}([\d., ]+?)\s{2,}([\d., ]+?)\s{2,}(YES|no)\s*$", l)
        if m: rep[(m[1], m[2])] = ([float(x) for x in m[3].split(",")], [float(x) for x in m[4].split(",")], m[6] == "YES")
    assert len(rep) == 14
    return rep


def main(test):
    P, rows, rep = pockets(), load(), report()
    assert len(P[2]) == 14 and len(ATP - P[2]) == 53 and len(ATP) == 56
    out = ["lig\tcond\tsample\tfracT\tfracA\tfracU\tp2\tp3\tp4\tp5\tp6\tp7\tp3to7"]
    for lg in LIGS:
        for c in ("c0", "c1"):
            S = [shares(rows[(lg, c, m)], P) for m in range(3)]
            ft, fa, pl = rep[(lg, c)]
            for m in range(3):
                assert abs(S[m][0] - ft[m]) < 0.011 and abs(S[m][1] - fa[m]) < 0.011, (lg, c, m, S[m][:2], ft[m], fa[m])
                out.append("\t".join([lg, c, str(m)] + [f"{x:.4f}" for x in S[m]]))
            assert rule([s[0] for s in S]) == pl, (lg, c)
    if test:
        print("selftest ok: 42 samples give fracT and fracA of the report of 2026-11-28 to 0.011 and the Placed column of the 14 rows")
    else:
        (ROOT / "results_s1" / "x10_cofold_shares_2026-12-08.tsv").write_text("\n".join(out) + "\n", encoding="utf-8", newline="\n"); print("written", len(out) - 1, "rows")


if __name__ == "__main__":
    main("--selftest" in sys.argv)
