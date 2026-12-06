"""Group G features (manuscript C075): geometry of the apo structure that Boltz-2 predicts (tools/s_run.py), five numbers per residue, float32, no label is read.
  1 plddt   predicted confidence of the residue, as written by Boltz-2 (0 to 1)
  2 nbr     number of other residues whose C-beta (C-alpha for Gly) lies within 10 A of its own C-beta, divided by 40
  3 rsa     relative solvent accessibility: Shrake-Rupley solvent-accessible area of the residue (probe 1.4 A, 400 points, radii C 1.70, N 1.55, O 1.52, S 1.80) divided by the
            maximum area of its amino acid (Tien et al. 2013, theoretical set; values from general knowledge, not re-checked in this project), clipped to 0..1
  4 d_atp   distance from its C-beta to the centre of the ATP-pocket anchors found from the SEQUENCE (not from any ligand): the Gly-rich loop (G.G..G), the Lys of the VAIK motif
            and the Asp of DFG; divided by 50. Anchors that are not found are left out; a protein with no anchor gets no file (flag: G missing)
  5 pos     position i / N in the chain
Input : experiments/apo/structures/<U>.cif, experiments/apo/plddt/<U>.npz, dataset_v2/c1_protein_labels_typeIV58.tsv (columns uniprot and sequence only)
Output: experiments/features/g/<U>.npy and experiments/features/g/g_features_check.txt (anchors found per protein)
Run   : <boltz_venv python> g_features.py [ROOT] [--only P24941,...]    (reads the cif with gemmi, a boltz dependency; CPU only)
        python g_features.py --selftest                                      (numpy only)
shortcut: anchors come from three motifs searched in order: a DFG-like D(F/L/Y/M/W)G with a catalytic loop D-(L/I/V/M/F/Y)-(K/R/A/C)-x-x-N 8 to 30 residues before it; then the Lys of
          (V/I/L/M/Y/F/C)-A-x-K 100 to 140 residues before that Asp; then the Gly-rich loop G-x-(G/S/A)-x-x-(G/A/S/C/V) ending about 17 residues before the Lys. A kinase with another layout
          (pseudokinase) is left with fewer anchors or none, and the centre then uses the anchors that exist; the hinge is not used because it is hard to find from sequence."""
import csv, math, os, re, sys
import numpy as np

MAX_ASA = dict(A=129.0, R=274.0, N=195.0, D=193.0, C=167.0, Q=225.0, E=223.0, G=104.0, H=224.0, I=197.0, L=201.0, K=236.0, M=224.0, F=240.0, P=159.0, S=155.0, T=172.0, W=285.0, Y=263.0, V=174.0)
THREE = dict(ALA="A", ARG="R", ASN="N", ASP="D", CYS="C", GLN="Q", GLU="E", GLY="G", HIS="H", ILE="I", LEU="L", LYS="K", MET="M", PHE="F", PRO="P", SER="S", THR="T", TRP="W", TYR="Y", VAL="V")
RADIUS = dict(C=1.70, N=1.55, O=1.52, S=1.80)
PROBE, NPTS = 1.4, 400


def sphere_points(n):
    i = np.arange(n) + 0.5
    phi, theta = np.arccos(1 - 2 * i / n), math.pi * (1 + 5 ** 0.5) * i  # golden spiral
    return np.stack([np.cos(theta) * np.sin(phi), np.sin(theta) * np.sin(phi), np.cos(phi)], axis=1)


def sasa_atoms(xyz, rad, probe=PROBE, npts=NPTS):
    pts, R = sphere_points(npts), rad + probe
    out = np.zeros(len(xyz))
    for i in range(len(xyz)):
        d = np.linalg.norm(xyz - xyz[i], axis=1)
        nb = np.where((d < R + R[i]) & (np.arange(len(xyz)) != i))[0]
        p = xyz[i] + R[i] * pts
        free = np.ones(npts, bool) if not len(nb) else (np.linalg.norm(p[:, None, :] - xyz[nb][None, :, :], axis=2) >= R[nb][None, :]).all(axis=1)
        out[i] = 4 * math.pi * R[i] ** 2 * free.mean()
    return out


def find_anchors(seq):
    """1-based residue numbers of the anchors found from the sequence alone."""
    out = {}
    for m in re.finditer(r"D[FLYMW]G", seq):  # DFG-like motif with the catalytic loop D-(L/I/V)-(K/R/A)-x-x-N 8 to 30 residues before it
        if re.search(r"D[LIVMFY][KRAC]..N", seq[max(0, m.start() - 30):max(0, m.start() - 8) + 6]):
            out["asp"] = m.start() + 1
            break
    if "asp" not in out: return out
    d0 = out["asp"] - 1
    lo = max(0, d0 - 140)
    ks = [m for m in re.finditer(r"(?=([VILMYFC]A.K))", seq[lo:max(0, d0 - 95)])]  # the Lys is 100 to 130 residues before the Asp
    if ks:
        out["lys"] = lo + min(ks, key=lambda m: abs(lo + m.start() + 3 - (d0 - 115))).start() + 4
        l0 = out["lys"] - 1
        gs = list(re.finditer(r"(?=(G[A-Z][GSA][A-Z]{2}[GASCV]))", seq[max(0, l0 - 42):max(0, l0 - 10)]))  # the loop ends about 17 residues before the Lys
        if gs:
            g = max(0, l0 - 42) + min(gs, key=lambda m: abs(m.start() + 6 - 24)).start()
            out["gly1"], out["gly2"], out["gly3"] = g + 1, g + 3, g + 6
    return out


def features(seq, plddt, res_xyz, cb, heavy):
    """res_xyz: list of (K_r, 3) atom arrays per residue, elements: list of arrays of element letters, cb: (N, 3) C-beta (C-alpha for Gly), heavy: elements per residue."""
    n = len(seq)
    xyz = np.concatenate(res_xyz)
    rad = np.array([RADIUS.get(e, 1.8) for el in heavy for e in el])
    idx = np.concatenate([[i] * len(a) for i, a in enumerate(res_xyz)])
    sa = sasa_atoms(xyz, rad)
    rsa = np.clip(np.bincount(idx, weights=sa, minlength=n) / np.array([MAX_ASA[a] for a in seq]), 0, 1)
    dcb = np.linalg.norm(cb[:, None, :] - cb[None, :, :], axis=2)
    nbr = ((dcb < 10.0).sum(axis=1) - 1) / 40.0
    anchors = find_anchors(seq)
    if anchors:
        centre = cb[[a - 1 for a in anchors.values()]].mean(axis=0)
        d_atp = np.linalg.norm(cb - centre, axis=1) / 50.0
    else:
        d_atp = None
    g = None if d_atp is None else np.stack([plddt, nbr, rsa, d_atp, np.arange(1, n + 1) / n], axis=1).astype(np.float32)
    return g, anchors


def read_cif(path, seq):
    import gemmi
    ch = gemmi.read_structure(path)[0]["A"]
    assert len(ch) == len(seq), f"{len(ch)} residues in the structure, {len(seq)} in the sequence"
    res_xyz, heavy, cb = [], [], []
    for r, a in zip(ch, seq):
        assert THREE.get(r.name) == a, (r.seqid.num, r.name, a)
        atoms = [x for x in r if x.element.name != "H"]
        res_xyz.append(np.array([[x.pos.x, x.pos.y, x.pos.z] for x in atoms])); heavy.append([x.element.name for x in atoms])
        pick = [x for x in atoms if x.name == ("CA" if r.name == "GLY" else "CB")]
        assert len(pick) == 1, (r.seqid.num, r.name)
        cb.append([pick[0].pos.x, pick[0].pos.y, pick[0].pos.z])
    return res_xyz, np.array(cb), heavy


def main(root, only):
    rows = list(csv.DictReader(open(os.path.join(root, "dataset_v2", "c1_protein_labels_typeIV58.tsv"), encoding="utf-8"), delimiter="\t"))
    seqs = {r["uniprot"]: r["sequence"] for r in rows}  # only these two columns are read
    out = os.path.join(root, "experiments", "features", "g"); os.makedirs(out, exist_ok=True)
    lines = []
    for u in (only or sorted(seqs, key=lambda x: (len(seqs[x]), x))):
        cif, pl = os.path.join(root, "experiments", "apo", "structures", u + ".cif"), os.path.join(root, "experiments", "apo", "plddt", u + ".npz")
        if not (os.path.exists(cif) and os.path.exists(pl)):
            lines.append(f"{u}\tno apo structure yet"); continue
        seq = seqs[u]
        res_xyz, cb, heavy = read_cif(cif, seq)
        g, anchors = features(seq, np.load(pl)["plddt"].astype(np.float32).ravel(), res_xyz, cb, heavy)
        if g is None:
            lines.append(f"{u}\t{len(seq)}\tNO ANCHOR: flag G missing"); continue
        assert g.shape == (len(seq), 5) and np.isfinite(g).all()
        np.save(os.path.join(out, u + ".npy"), g)
        lines.append(f"{u}\t{len(seq)}\tanchors {anchors}\tmean {g.mean(axis=0).round(3).tolist()}")
    txt = "\n".join(lines) + "\n"
    open(os.path.join(out, "g_features_check.txt"), "w", encoding="utf-8").write(txt)
    print(txt)


def selftest():
    one = sasa_atoms(np.zeros((1, 3)), np.array([1.7]))
    assert abs(one[0] - 4 * math.pi * 3.1 ** 2) < 1e-6
    R1, R2, d = 1.7 + PROBE, 1.52 + PROBE, 2.5  # two overlapping spheres: analytic cap
    two = sasa_atoms(np.array([[0, 0, 0], [d, 0, 0]], float), np.array([1.7, 1.52]), npts=4000)
    h1 = R1 - (d * d + R1 * R1 - R2 * R2) / (2 * d)
    assert abs(two[0] - (4 * math.pi * R1 ** 2 - 2 * math.pi * R1 * h1)) / two[0] < 0.01, two
    here = os.path.dirname(os.path.abspath(__file__))
    seqs = {r["uniprot"]: r["sequence"] for r in csv.DictReader(open(os.path.join(here, "..", "dataset_v2", "c1_protein_labels_typeIV58.tsv"), encoding="utf-8"), delimiter="\t")}
    a = find_anchors(seqs["P24941"])
    assert (a["gly1"], a["gly3"], a["lys"], a["asp"]) == (11, 16, 33, 145), a  # CDK2: G11 E12 G13 T14 Y15 G16, K33, D145 of DFG
    assert find_anchors("M" + "A" * 300) == {}
    rng = np.random.RandomState(0)
    for seq, expect_file in ((seqs["P24941"], True), ("".join(rng.choice(list("ACDEFGHIKLMNPQRSTVWY"), 40)), False)):  # real sequence with anchors; random sequence without
        n = len(seq)
        xyz = [rng.normal(size=(5, 3)) * 3 + 4 * np.array([i % 30, i // 30, 0]) for i in range(n)]
        g, anchors = features(seq, rng.rand(n).astype(np.float32), xyz, np.array([x[0] for x in xyz]), [["C", "N", "O", "C", "S"]] * n)
        assert (g is not None) == expect_file, anchors
        if g is not None: assert g.shape == (n, 5) and np.isfinite(g).all() and g[-1, 4] == 1.0 and g[:, 2].min() >= 0 and g[:, 2].max() <= 1
    print("selftest ok")


if __name__ == "__main__":
    if sys.argv[1:] == ["--selftest"]:
        selftest()
    else:
        import argparse
        ap = argparse.ArgumentParser()
        ap.add_argument("root", nargs="?", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
        ap.add_argument("--only", default="")
        a = ap.parse_args()
        main(a.root, [u for u in a.only.split(",") if u])
