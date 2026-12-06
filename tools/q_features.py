"""Group Q features (manuscript C077): from the contact tables of tools/q_run.py to four numbers per residue.
For each protein, condition c0 (fragment alone) and c1 (with ADP), the frequency f_fragment of the three fragments F1, F2, F3 is summarised by its mean and its maximum over
the three fragments: q = [c0 mean, c0 max, c1 mean, c1 max], shape (N, 4), float32. No label is read.
Input : experiments/q/contacts/<U>_<F>_<c>.tsv (residue, f_fragment, f_adp), experiments/q/q_qc.tsv (the LATEST row of every key must be ok), dataset_v2/c1_protein_labels_typeIV58.tsv (lengths).
Output: experiments/features/q/<U>.npy and experiments/features/q/q_features_check.txt
Run   : python -I -X utf8 q_features.py [ROOT]      (default: the folder above tools/; on the server use C:/jupyter/Luck/ATPbinding-botlz/boltz_e0)
        python -I -X utf8 q_features.py --selftest
Stops at the first protein with a missing table, a wrong number of rows, a value that is not a multiple of 1/3, or a key whose latest QC row is not ok."""
import csv, os, sys, tempfile
import numpy as np

FRAGS, CONDS = ("F1", "F2", "F3"), ("c0", "c1")


def read_f(path, n):
    rows = list(csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"))
    assert len(rows) == n and [int(r["residue"]) for r in rows] == list(range(1, n + 1)), f"{path}: {len(rows)} rows for {n} residues"
    f = np.array([float(r["f_fragment"]) for r in rows], dtype=np.float32)  # 'NA' would raise here: f_fragment is never NA
    assert np.abs(f * 3 - np.round(f * 3)).max() < 2e-3, f"{path}: not a multiple of 1/3"  # three samples, three decimals in the table
    return f


def build(u, n, cdir):
    cols = []
    for c in CONDS:
        f = np.stack([read_f(os.path.join(cdir, f"{u}_{fr}_{c}.tsv"), n) for fr in FRAGS])  # (3, N)
        cols += [f.mean(axis=0), f.max(axis=0)]
    return np.stack(cols, axis=1).astype(np.float32)  # (N, 4)


def latest_ok(qc_path):
    last = {}
    for r in csv.DictReader(open(qc_path, encoding="utf-8"), delimiter="\t"):
        last[r["key"]] = r["status"]
    return last


def main(root):
    rows = list(csv.DictReader(open(os.path.join(root, "dataset_v2", "c1_protein_labels_typeIV58.tsv"), encoding="utf-8"), delimiter="\t"))
    length = {r["uniprot"]: int(r["length"]) for r in rows}
    assert len(length) == 58
    cdir, out = os.path.join(root, "experiments", "q", "contacts"), os.path.join(root, "experiments", "features", "q")
    status = latest_ok(os.path.join(root, "experiments", "q", "q_qc.tsv"))
    os.makedirs(out, exist_ok=True)
    lines = []
    for u in sorted(length):
        bad = [f"{u}_{fr}_{c}" for fr in FRAGS for c in CONDS if status.get(f"{u}_{fr}_{c}") != "ok"]
        assert not bad, f"latest QC row is not ok for {bad}"
        q = build(u, length[u], cdir)
        np.save(os.path.join(out, u + ".npy"), q)
        lines.append(f"{u}\t{length[u]}\tmeans {q.mean(axis=0).round(4).tolist()}\tresidues with any c0/c1 contact {int((q[:, 0] > 0).sum())}/{int((q[:, 2] > 0).sum())}")
    txt = f"{len(length)} proteins, {sum(length.values())} residues, q shape (N, 4) = [c0 mean, c0 max, c1 mean, c1 max]\n" + "\n".join(lines) + "\n"
    open(os.path.join(out, "q_features_check.txt"), "w", encoding="utf-8").write(txt)
    print(txt[:400], "...")


def selftest():
    with tempfile.TemporaryDirectory() as d:
        n = 4
        vals = {("F1", "c0"): [0, 1 / 3, 0, 1], ("F2", "c0"): [0, 2 / 3, 0, 0], ("F3", "c0"): [0, 0, 1 / 3, 0],
                ("F1", "c1"): [1, 1, 1, 1], ("F2", "c1"): [0, 0, 0, 0], ("F3", "c1"): [0, 0, 0, 0]}
        for (fr, c), v in vals.items():
            with open(os.path.join(d, f"U_{fr}_{c}.tsv"), "w", encoding="utf-8") as o:
                o.write("residue\tf_fragment\tf_adp\n")
                for i, x in enumerate(v, 1):
                    o.write(f"{i}\t{x:.3f}\t{('0.000' if c == 'c1' else 'NA')}\n")
        q = build("U", n, d)
        assert q.shape == (n, 4) and q.dtype == np.float32
        assert np.allclose(q[:, 0], [0, 0.3333, 0.1111, 0.3333], atol=2e-3) and np.allclose(q[:, 1], [0, 0.6667, 0.3333, 1], atol=2e-3)  # c0 mean, c0 max
        assert np.allclose(q[:, 2], 1 / 3, atol=1e-3) and np.allclose(q[:, 3], 1)  # c1 mean, c1 max
        try:
            build("U", n + 1, d); raise SystemExit("a wrong length must fail")
        except AssertionError:
            pass
        with open(os.path.join(d, "U_F1_c0.tsv"), "w", encoding="utf-8") as o:
            o.write("residue\tf_fragment\tf_adp\n1\t0.500\tNA\n2\t0\tNA\n3\t0\tNA\n4\t0\tNA\n")
        try:
            build("U", n, d); raise SystemExit("0.5 is not a multiple of 1/3 and must fail")
        except AssertionError:
            pass
    print("selftest ok")


if __name__ == "__main__":
    if sys.argv[1:] == ["--selftest"]:
        selftest()
    else:
        main(sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
