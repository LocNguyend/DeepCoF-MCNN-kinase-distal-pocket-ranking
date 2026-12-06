"""M4 part (i) of manuscript/review_q2/review_report.md, and the control the manuscript declared in C092 and C394: shuffled copies of the Boltz-2 feature
folders, so that a protein's group features are the stored features of another protein. The marginal distribution of the group is kept and the
protein-specific information is destroyed, which separates "the group carries information about this protein" from "the group adds inputs and parameters".

The rule is fixed here, before the runs:
  * the permutation is a derangement (no protein keeps its own file) of the proteins that HAVE the group, drawn with numpy RandomState(2026) by rejection;
  * a protein without the group's file stays without it, so the missing-feature flags of the trainer (have = 0) are exactly the ones of the real run;
  * row i of a recipient of length N takes row (i mod M) of its donor of length M, so every number written is a stored Boltz-2 number of the donor;
  * nothing else is touched: the ESM-2 embeddings, the labels, the folds and the seeds stay as they are.

Writes experiments/features/q_shuf/<uniprot>.npy, g_shuf/<uniprot>.npy, s_shuf/<uniprot>.npz (same names and shapes as the real folders) and prints the mapping.

Run: python -I -X utf8 tools/m4_shuffle_features.py [--selftest]      from the folder that holds tools/ and experiments/
"""
import csv, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))
FEAT = os.path.join(ROOT, "experiments", "features")
SEED = 2026
GROUPS = {"q": ".npy", "g": ".npy", "s": ".npz"}   # folder name -> file suffix; s holds the two arrays s and zeta


def lengths(path=None):
    path = path or os.path.join(ROOT, "dataset_v2", "c1_protein_labels_typeIV58.tsv")
    return {r["uniprot"]: int(r["length"]) for r in csv.DictReader(open(path, encoding="utf-8"), delimiter="\t")}


def derange(names, rng):
    """A permutation with no fixed point, by rejection; names is sorted first so the result depends only on the set and the seed."""
    names = sorted(names)
    assert len(names) > 1, names
    while True:
        p = rng.permutation(len(names))
        if all(i != j for i, j in enumerate(p)):
            return {names[i]: names[int(p[i])] for i in range(len(names))}


def resample(a, n):
    """Rows of the donor array a, wrapped around, to the length n of the recipient."""
    return np.asarray(a)[np.arange(n) % len(a)]


def shuffle_group(g, length, src=None, dst=None, seed=SEED):
    """Writes the shuffled copy of one group folder and returns {recipient: donor}."""
    suf = GROUPS[g]
    src = src or os.path.join(FEAT, g)
    dst = dst or os.path.join(FEAT, g + "_shuf")
    have = sorted(u for u in length if os.path.exists(os.path.join(src, u + suf)))
    assert have, f"no file in {src}"
    m = derange(have, np.random.RandomState(seed))
    os.makedirs(dst, exist_ok=True)
    for u, d in m.items():
        p = os.path.join(src, d + suf)
        if suf == ".npz":
            z = np.load(p)
            np.savez(os.path.join(dst, u + suf), s=resample(z["s"], length[u]), zeta=resample(z["zeta"], length[u]))
        else:
            np.save(os.path.join(dst, u + suf), resample(np.load(p), length[u]))
    return m


def selftest():
    import shutil, tempfile
    rng = np.random.RandomState(0)
    tmp = tempfile.mkdtemp()
    try:
        length = {f"P{i:03d}": 10 + 3 * i for i in range(6)}
        for g, suf in GROUPS.items():
            src, dst = os.path.join(tmp, g), os.path.join(tmp, g + "_shuf")
            os.makedirs(src)
            w = {"q": 4, "g": 5, "s": 384}[g]
            arrays = {}
            for u, n in length.items():
                if u == "P005":
                    continue              # one protein without the group: it must stay without it
                a = rng.normal(size=(n, w)).astype(np.float32)
                arrays[u] = a
                np.savez(os.path.join(src, u + suf), s=a, zeta=a + 1) if suf == ".npz" else np.save(os.path.join(src, u + suf), a)
            m = shuffle_group(g, length, src, dst)
            assert set(m) == set(arrays) and all(u != d for u, d in m.items()), m
            assert not os.path.exists(os.path.join(dst, "P005" + suf)), "a protein without the group must not receive one"
            for u, d in m.items():
                b = np.load(os.path.join(dst, u + suf))
                b = b["s"] if suf == ".npz" else b
                assert b.shape == (length[u], w), (u, b.shape)
                assert np.allclose(b, resample(arrays[d], length[u])), u
                assert not np.allclose(b[: min(len(b), len(arrays[u]))], arrays[u][: min(len(b), len(arrays[u]))]), u
        # the mapping is the same on a second draw with the same seed and the same set
        assert derange(list(length), np.random.RandomState(SEED)) == derange(sorted(length), np.random.RandomState(SEED))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print("m4_shuffle_features selftest ok")


def main():
    length = lengths()
    assert len(length) == 58, len(length)
    for g in GROUPS:
        m = shuffle_group(g, length)
        print(f"group {g}: {len(m)} of {len(length)} proteins have the group; derangement (recipient <- donor), seed {SEED}")
        for u in sorted(m):
            print(f"  {u} <- {m[u]} (rows {length[u]} <- {length[m[u]]})")
        print()


if __name__ == "__main__":
    selftest() if sys.argv[1:] == ["--selftest"] else main()
