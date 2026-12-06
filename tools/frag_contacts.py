"""Contact features of the fragment condition (10_methodology_3d_fragments.md, step 5.2): for every residue of the protein, the fraction of the Boltz-2
samples in which a heavy atom of the residue lies within 4.0 A of a heavy atom of the fragment, the same for ADP when present, plus sanity numbers.
Input : folder with the *_model_N.cif files written by 'boltz predict' for ONE input; chain ids as in the YAML: protein A, ADP B (condition c1 only), fragment C.
Output: optional TSV per residue (residue, f_fragment, f_adp; f_adp is NA without ADP) and a printed summary.
Run   : <boltz_venv python> frag_contacts.py PREDICTIONS_DIR [OUT_TSV]
        python frag_contacts.py --selftest      (numpy only)
Needs gemmi (a boltz dependency) for the real run. Nothing here uses a label.
shortcut: residue number = seqid number in chain A (equals the UniProt position when the whole UniProt sequence was given to Boltz); chain ids A/B/C fixed;
          fragment-ADP distance is only reported, not used to drop samples - decide the QC rule after seeing real numbers."""
import glob, os, sys
import numpy as np

CUT = 4.0


def near_residues(res_index, prot_xyz, other_xyz, cut=CUT):
    """Set of residue numbers having a protein heavy atom within cut of any atom in other_xyz."""
    d = np.linalg.norm(prot_xyz[:, None, :] - other_xyz[None, :, :], axis=2)
    return set(np.unique(res_index[(d <= cut).any(axis=1)]).tolist())


def selftest():
    prot = np.array([[0, 0, 0], [1.5, 0, 0], [10, 0, 0], [11.5, 0, 0], [30, 0, 0]], dtype=float)
    res = np.array([1, 1, 2, 2, 3])
    frags = [np.array([[0, 3.0, 0]]), np.array([[10, 3.9, 0]]), np.array([[0, 4.1, 0]])]
    sets = [near_residues(res, prot, f) for f in frags]
    assert sets[0] == {1} and sets[1] == {2} and sets[2] == set(), sets  # 4.1 A is not a contact
    f = {r: sum(r in s for s in sets) / 3 for r in (1, 2, 3)}
    assert abs(f[1] - 1 / 3) < 1e-9 and abs(f[2] - 1 / 3) < 1e-9 and f[3] == 0
    print("selftest ok")


def read_chains(path):
    import gemmi
    model = gemmi.read_structure(path)[0]
    out = {}
    for ch in model:
        rows = [(r.seqid.num, a.pos.x, a.pos.y, a.pos.z) for r in ch for a in r if a.element.name != "H"]
        out[ch.name] = (np.array([r[0] for r in rows]), np.array([r[1:] for r in rows], dtype=float))
    return out


def contacts(pdir):
    """Returns (n_samples, touch_frag, touch_adp or None, per_sample_rows, n_protein_residues_seen).
    touch_*: residue -> number of samples with a contact. per_sample_rows: (file, n_res_frag, n_res_adp, min_dist_fragment_ADP or None)."""
    files = sorted(glob.glob(os.path.join(pdir, "**", "*_model_*.cif"), recursive=True))
    assert files, "no *_model_*.cif under " + pdir
    tf, ta, rows, nres, has_adp = {}, {}, [], 0, None
    for fn in files:
        ch = read_chains(fn)
        for need in "AC":
            assert need in ch, f"chain {need} missing in {fn}: {list(ch)}"
        if has_adp is None: has_adp = "B" in ch
        assert ("B" in ch) == has_adp, "samples disagree about the ADP chain in " + pdir
        ridx, prot = ch["A"]
        nres = max(nres, int(ridx.max()))
        sf = near_residues(ridx, prot, ch["C"][1])
        for r in sf: tf[r] = tf.get(r, 0) + 1
        sa, d_fa = set(), None
        if has_adp:
            sa = near_residues(ridx, prot, ch["B"][1])
            for r in sa: ta[r] = ta.get(r, 0) + 1
            d_fa = round(float(np.linalg.norm(ch["C"][1][:, None, :] - ch["B"][1][None, :, :], axis=2).min()), 2)
        rows.append((os.path.basename(fn), len(sf), len(sa), d_fa))
    return len(files), tf, (ta if has_adp else None), rows, nres


def write_tsv(path, n, tf, ta, nres):
    with open(path, "w", encoding="utf-8", newline="") as o:
        o.write("residue\tf_fragment\tf_adp\n")
        for r in range(1, nres + 1):
            o.write(f"{r}\t{tf.get(r, 0) / n:.3f}\t{('%.3f' % (ta.get(r, 0) / n)) if ta is not None else 'NA'}\n")


def main(pdir, out_tsv=None):
    n, tf, ta, rows, nres = contacts(pdir)
    if out_tsv: write_tsv(out_tsv, n, tf, ta, nres)
    print("samples", n)
    print("file | residues touching fragment | residues touching ADP | min fragment-ADP distance (A)")
    for r in rows: print(r)
    print("residues touched by the fragment in >=1 sample:", len(tf), "of", nres)
    print("residues touched by the fragment in >=half of samples:", sum(1 for v in tf.values() if v / n >= 0.5))
    if ta is not None: print("samples with fragment within 4 A of ADP:", sum(1 for r in rows if r[3] <= CUT), "of", n)


if __name__ == "__main__":
    if sys.argv[1:] == ["--selftest"]:
        selftest()
    elif len(sys.argv) >= 2:
        main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)
    else:
        sys.exit(__doc__)
