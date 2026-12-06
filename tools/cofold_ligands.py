"""Co-folding test of seven ligands on AURKA (O14965), the plausibility test declared in 17_mutation_pocket_test.md section 5i. Runs on the server with the python of boltz_venv.
Is Boltz-2 placing a ligand into pocket 2 (the target of the case study)? It is NOT independent evidence (Boltz-2 is the variable under study and makes the S, G and Q features of the main model); it is a
check of geometric plausibility that only means something with negatives, so two are included.
Ligands (approved by the author on 2026-11-28): positives 5DN, T4O (CAM2602), JRW, A6H, A5W, from four campaigns of the crystal structures in pocket 2; negatives VX6 (tozasertib, ATP cleft of AURKA)
and IBP (ibuprofen, a decoy of the size of A6H, never reported on AURKA as far as the author knows, not verified). SMILES of the CCD (RCSB), ibuprofen written without stereochemistry.
Inputs: AURKA full UniProt sequence, msa: empty, seed 2026, 3 diffusion samples (as for group Q), two conditions per ligand: c0 = protein + ligand, c1 = protein + ADP (chain B) + ligand (chain C);
14 inputs in ONE 'boltz predict' call. No pocket and no contact constraint.
Reading (declared before the run, a default of the AI that the author has not changed): for every sample, the residues with a heavy atom within 4.0 A of a heavy atom of the ligand (the threshold of the labels);
fracT = share of them among the 14 residues of pocket 2, fracA = share among the residues of the ATP cleft set that are not in pocket 2 (56 minus the 3 shared). A ligand is 'placed in pocket 2' when fracT >= 0.5
in at least 2 of the 3 samples of condition c0. Samples are never chosen by confidence; ipTM and ligand ipTM are only reported. No test: five positives and two negatives are described, not compared.
Run : <boltz_venv python> cofold_ligands.py [--wait-for case_aurka/boltz_run.log] [--dry]      (waits until that log has a line 'done' = the GPU is free)
      python cofold_ligands.py --selftest
Output: case_aurka/cofold/summary.tsv (one row per ligand, condition, sample), case_aurka/cofold/report.txt; the structures stay under case_aurka/cofold/work."""
import argparse, glob, json, os, sys, time

ROOT = "C:/jupyter/Luck/ATPbinding-botlz/boltz_e0"
CASE = ROOT + "/case_aurka"
OUT = CASE + "/cofold"
TOOLS = ROOT + "/tools"
ACC = "O14965"
LIG = {  # code: (role, SMILES)
    "5DN": ("positive", "c1cc(cc(c1)Br)c2cc(c3cccc(c3n2)F)C(=O)O"),
    "T4O": ("positive", "Cc1c(cc(c2c1[nH]cc2)c3ccc(c(c3)Oc4ccccn4)Cl)C(=O)NS(=O)(=O)N(C)C"),
    "JRW": ("positive", "Cc1ccc2c(c1)CNC3(CC2(N(C3=O)C4CCC4)O)C(C)C"),
    "A6H": ("positive", "c1cc(c(c(c1)Cl)Oc2ccc(cn2)N)Cl"),
    "A5W": ("positive", "COc1ccccc1C2CCN(CC2)C(=O)C3CCC3"),
    "VX6": ("negative (ATP cleft)", "Cc1cc(n[nH]1)Nc2cc(nc(n2)Sc3ccc(cc3)NC(=O)C4CC4)N5CCN(CC5)C"),
    "IBP": ("negative (decoy)", "CC(C)Cc1ccc(cc1)C(C)C(=O)O"),
}
CONDS = ("c0", "c1")
TARGET = {166, 169, 170, 175, 178, 179, 182, 183, 199, 200, 201, 202, 203, 206}
ATP = {137, 138, 139, 140, 141, 142, 143, 144, 145, 146, 147, 160, 162, 163, 164, 169, 174, 177, 178, 181, 182, 185, 194, 195, 196, 208, 210, 211, 212, 213, 214, 215, 216, 217, 219, 220, 221,
       223, 224, 256, 258, 260, 261, 263, 273, 274, 275, 276, 277, 278, 279, 280, 281, 282, 290, 291}
ATP_ONLY = ATP - TARGET


def fractions(contacts):
    n = len(contacts)
    return (len(contacts & TARGET) / n, len(contacts & ATP_ONLY) / n) if n else (0.0, 0.0)


def placed(rows):
    """rows: (fracT, fracA) of the samples of one ligand and condition -> True when fracT >= 0.5 in at least 2 of 3 samples."""
    return sum(1 for t, _ in rows if t >= 0.5) >= 2


def selftest():
    assert fractions({166, 169, 170, 200}) == (1.0, 0.0)          # all in pocket 2 (169 is shared, counted for pocket 2 only)
    assert fractions({137, 138, 166, 300}) == (0.25, 0.5)
    assert fractions(set()) == (0.0, 0.0)
    assert placed([(0.6, 0), (0.5, 0), (0.1, 0.9)]) and not placed([(0.6, 0), (0.4, 0), (0.1, 0.9)])
    assert len(TARGET) == 14 and len(ATP) == 56 and len(TARGET & ATP) == 3 and len(ATP_ONLY) == 53
    assert len(LIG) == 7 and sum(1 for r, _ in LIG.values() if r == "positive") == 5
    print("selftest ok")


def main(wait_for, dry):
    import csv
    sys.path.insert(0, TOOLS)
    import numpy as np
    import frag_contacts as fc
    import q_run
    if wait_for:
        path = wait_for if os.path.isabs(wait_for) or ":" in wait_for else os.path.join(ROOT, wait_for)
        while True:
            txt = open(path, encoding="utf-8", errors="replace").read() if os.path.exists(path) else ""
            if any(l.strip() == "done" for l in txt.splitlines()): break
            if "Traceback" in txt or "FAILED" in txt: sys.exit("the feature run did not finish cleanly; see " + path)
            time.sleep(60)
    seq = next(r["sequence"] for r in csv.DictReader(open(ROOT + "/dataset_v2/c1_protein_labels_typeIV58.tsv", encoding="utf-8"), delimiter="\t") if r["uniprot"] == ACC)
    work = OUT + "/work"; os.makedirs(work + "/in", exist_ok=True)
    keys = [(c, k) for c in LIG for k in CONDS]
    for c, k in keys:
        open(f"{work}/in/{c}_{k}.yaml", "w", encoding="utf-8").write(q_run.yaml_text(seq, LIG[c][1], k))
    print(len(keys), "inputs, protein", len(seq), "residues", flush=True)
    if dry: return
    rc, sec, peak = q_run.run_boltz(work + "/in", work + "/out", OUT + "/boltz.log", 240 * 60)
    print("boltz return code", rc, "seconds", sec, "peak MiB", peak, flush=True)
    rows = []
    for c, k in keys:
        files = sorted(glob.glob(f"{work}/out/**/{c}_{k}_model_*.cif", recursive=True))
        for fn in files:
            ch = fc.read_chains(fn)
            assert "A" in ch and "C" in ch, (fn, list(ch))
            ridx, prot = ch["A"]
            cont = fc.near_residues(ridx, prot, ch["C"][1])
            ft, fa = fractions(cont)
            cj = glob.glob(os.path.dirname(fn) + f"/confidence_{c}_{k}_model_*.json")
            model = os.path.basename(fn).split("_model_")[1].split(".")[0]
            conf = json.load(open([x for x in cj if x.endswith(f"_model_{model}.json")][0])) if cj else {}
            rows.append(dict(ligand=c, role=LIG[c][0], condition=k, sample=model, residues=len(cont), in_pocket2=len(cont & TARGET), in_atp_only=len(cont & ATP_ONLY), fracT=round(ft, 3), fracA=round(fa, 3),
                             iptm=conf.get("iptm", ""), ligand_iptm=conf.get("ligand_iptm", ""), confidence=conf.get("confidence_score", "")))
    assert len(rows) == len(keys) * 3, (len(rows), "samples found; expected", len(keys) * 3)
    with open(OUT + "/summary.tsv", "w", encoding="utf-8", newline="") as o:
        w = csv.DictWriter(o, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
    L = [f"Co-folding of 7 ligands on AURKA ({ACC}, {len(seq)} residues), Boltz-2, msa empty, seed 2026, 3 samples; contact = heavy atoms within 4.0 A; pocket 2 = 14 residues, ATP-only = 53 residues",
         "rule (declared): placed in pocket 2 when fracT >= 0.5 in >= 2 of 3 samples of condition c0", ""]
    L += [f"{'ligand':<5s} {'role':<22s} {'cond':<4s} {'fracT per sample':<22s} {'fracA per sample':<22s} {'ipTM per sample':<24s} placed"]
    for c, k in keys:
        rr = [r for r in rows if r["ligand"] == c and r["condition"] == k]
        st = ", ".join("%.2f" % r["fracT"] for r in rr)
        sa = ", ".join("%.2f" % r["fracA"] for r in rr)
        si = ", ".join(str(r["iptm"])[:5] for r in rr)
        L += [f"{c:<5s} {LIG[c][0]:<22s} {k:<4s} {st:<22s} {sa:<22s} {si:<24s} {'YES' if placed([(r['fracT'], r['fracA']) for r in rr]) else 'no'}"]
    L += ["", f"boltz seconds {sec}, peak GPU MiB {peak}"]
    open(OUT + "/report.txt", "w", encoding="utf-8").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true"); ap.add_argument("--wait-for", default=""); ap.add_argument("--dry", action="store_true")
    a = ap.parse_args()
    selftest() if a.selftest else main(a.wait_for, a.dry)
