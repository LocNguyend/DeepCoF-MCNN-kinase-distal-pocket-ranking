"""x2: AURKA mutant forms scored with group G from the crystal structure 4J8N (rules: 18_rules_aurka_mutants_experimental_structure_2026-12-06.md).
Group G of the extra sequences is rebuilt as in tools/g_features.py but from the 4J8N coordinates (residues 125-390; the 137 residues without coordinates keep the Boltz-2 wild-type values of
columns 2-4); wild-type coordinates for every form. Condition A keeps column 1 (pLDDT) of each form, condition B puts one constant there, C0 is the unchanged G (control).
All three live in one extra dir, case_x2/ (ids: <id> = C0, <id>__A, <id>__B), so one 'case' run per seed scores all of them. Nothing in case_aurka/ or in the existing pred_single files is written.

Server, from the project root (CPU for build/report, the trainer uses the GPU for about one minute per seed):
  python -I -X utf8 pocket_ranking_in/x2_aurka_mutants_experimental.py --selftest
  python -I -X utf8 pocket_ranking_in/x2_aurka_mutants_experimental.py build
  for s in 2026 2027 2028: python -I -X utf8 tools/s1_train_single_label.py case --extra-dir case_x2 --arm-tag -x2 --groups SGQ --seed <s>
  python -I -X utf8 pocket_ranking_in/x2_aurka_mutants_experimental.py report        -> case_x2/x2_report.txt
  --check-boltz (with --selftest) rebuilds the stored G of the wild type from its Boltz-2 cif, with g_features.features and with the function of this file (rules Y4.1)."""
import csv, hashlib, importlib.util, os, shutil, sys
import numpy as np

ROOT = os.environ.get("X2_ROOT", "C:/jupyter/Luck/ATPbinding-botlz/boltz_e0")
TOOLS = os.path.join(ROOT, "tools")
ACC, WT = "O14965", "O14965_WT"
SKIP = ("O14965_D274N", "O14965_D274N_C290A_C393A")  # no G feature (Asp274 of the DFG motif replaced), as in the published run
SUBST = {287: "D"}  # 4J8N chain A is the T287D form: the only residue that differs from the wild-type sequence (found when the first build stopped, before any score; rules Y3.5)
COORDS_SHA = "b2776dea6120c6b61bdfaefcd0db31177b143d7a4cdba7ec30b8a20addfd7a9e"
SUF = {"C0": "", "A": "__A", "B": "__B"}
TAG = "-x2"
sys.path.insert(0, TOOLS)
import g_features as gf  # numpy only at import


def sha(path): return hashlib.sha256(open(path, "rb").read()).hexdigest()


def read_coords(path):
    got = sha(path); assert got == COORDS_SHA, got
    by = {}
    for r in csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"):
        by.setdefault(int(r["pos"]), []).append(r)
    return by


def crystal_g(seq, by, stored, anchors=None, subst=None):
    """G of the rows listed in 'by' ({position: [atom rows]}), same formulas as gf.features but over those residues only; the other rows of 'stored' (n, 5) are kept.
    Returns (g, anchors). Neighbours and RSA see only the residues in 'by'.
    subst = {position: letter}: the only places where the structure may differ from seq (4J8N has Asp at 287, T287D); the letter of the structure is then used for the RSA divisor."""
    n = len(seq); pos = sorted(by); subst = subst or {}
    let = lambda p: subst.get(p, seq[p - 1])
    assert pos[0] >= 1 and pos[-1] <= n and stored.shape == (n, 5)
    res_xyz, heavy, cb = [], [], []
    for p in pos:
        rows = by[p]
        assert {gf.THREE[r["comp"]] for r in rows} == {let(p)}, (p, let(p))
        res_xyz.append(np.array([[float(r[c]) for c in "xyz"] for r in rows])); heavy.append([r["el"] for r in rows])
        pick = [r for r in rows if r["atom"] == ("CA" if let(p) == "G" else "CB")]
        assert len(pick) == 1, p
        cb.append([float(pick[0][c]) for c in "xyz"])
    cb = np.array(cb)
    xyz = np.concatenate(res_xyz)
    rad = np.array([gf.RADIUS.get(e, 1.8) for el in heavy for e in el])
    idx = np.concatenate([[i] * len(a) for i, a in enumerate(res_xyz)])
    rsa = np.clip(np.bincount(idx, weights=gf.sasa_atoms(xyz, rad), minlength=len(pos)) / np.array([gf.MAX_ASA[let(p)] for p in pos]), 0, 1)
    nbr = ((np.linalg.norm(cb[:, None, :] - cb[None, :, :], axis=2) < 10.0).sum(axis=1) - 1) / 40.0
    anchors = gf.find_anchors(seq) if anchors is None else anchors
    assert anchors and all(a in by for a in anchors.values()), anchors  # every anchor must have coordinates
    centre = cb[[pos.index(a) for a in anchors.values()]].mean(axis=0)
    g = stored.astype(np.float64).copy(); ii = np.array(pos) - 1
    g[ii, 1], g[ii, 2], g[ii, 3] = nbr, rsa, np.linalg.norm(cb - centre, axis=1) / 50.0
    return g.astype(np.float32), anchors


def read_forms(case_dir):
    rows = list(csv.DictReader(open(os.path.join(case_dir, "mutants.tsv"), encoding="utf-8"), delimiter="\t"))
    return [r for r in rows if r["id"] not in SKIP]


def build(coords_path=None):
    src, dst = os.path.join(ROOT, "case_aurka"), os.path.join(ROOT, "case_x2")
    assert not os.path.exists(dst), f"{dst} exists; nothing is overwritten"
    coords_path = coords_path or os.path.join(ROOT, "pocket_ranking_in", "x1", "x1_coords_aurka_2026-12-06.tsv")
    by = read_coords(coords_path)
    forms = read_forms(src); assert len(forms) == 17 and forms[0]["id"] == WT, [r["id"] for r in forms][:2]
    seq = forms[0]["sequence"]; fe = os.path.join(src, "experiments", "features")
    stored = {r["id"]: np.load(os.path.join(fe, "g", r["id"] + ".npy")) for r in forms}
    anchors0 = gf.find_anchors(seq); assert anchors0
    for r in forms: assert gf.find_anchors(r["sequence"]) == anchors0 and len(r["sequence"]) == len(seq) == 403, r["id"]  # rules Y4.3
    g_cry, _ = crystal_g(seq, by, stored[WT], anchors0, SUBST)
    const = np.float32(stored[WT][:, 0].mean())
    out_rows = []
    for c, suf in SUF.items():
        for r in forms:
            i, g = r["id"] + suf, None
            if c == "C0": g = stored[r["id"]]
            else:
                g = g_cry.copy(); g[:, 0] = stored[r["id"]][:, 0] if c == "A" else const
            assert g.shape == (403, 5) and np.isfinite(g).all() and g.dtype == np.float32
            for grp, ext in (("esm2_650m", "npy"), ("q", "npy"), ("s", "npz")):
                os.makedirs(os.path.join(dst, "experiments", "features", grp), exist_ok=True)
                shutil.copyfile(os.path.join(fe, grp, f"{r['id']}.{ext}"), os.path.join(dst, "experiments", "features", grp, f"{i}.{ext}"))
            os.makedirs(os.path.join(dst, "experiments", "features", "g"), exist_ok=True)
            np.save(os.path.join(dst, "experiments", "features", "g", i + ".npy"), g)
            out_rows.append((i, r["form"] + ("" if c == "C0" else f" [{c}]"), r["sequence"]))
    with open(os.path.join(dst, "mutants.tsv"), "w", encoding="utf-8", newline="") as o:
        w = csv.writer(o, delimiter="\t", lineterminator="\n"); w.writerow(["id", "form", "sequence"]); w.writerows(out_rows)
    g1 = np.load(os.path.join(dst, "experiments", "features", "g", WT + "__A.npy"))
    note = [f"coords sha256 {COORDS_SHA}", f"residues with coordinates {len(by)} ({min(by)}-{max(by)}); without {403 - len(by)}", f"anchors {anchors0}", f"constant of condition B (mean of column 1 of the Boltz-2 wild type) {float(const):.6f}",
            f"ids {len(out_rows)} (17 forms x 3 conditions)", "WT G mean, Boltz-2 " + str(stored[WT].mean(axis=0).round(3).tolist()), "WT G mean, condition A " + str(g1.mean(axis=0).round(3).tolist()),
            f"rows changed by A against the stored WT: {int((np.abs(g1 - stored[WT]).max(axis=1) > 0).sum())}"]
    open(os.path.join(dst, "x2_build.txt"), "w", encoding="utf-8").write("\n".join(note) + "\n"); print("\n".join(note))


def mod(name, path):
    spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


def report():
    s1c = mod("s1c", os.path.join(TOOLS, "s1_case_single_label.py"))
    T, cs = s1c.T, s1c.cs
    c6, SEEDS = cs.c6, cs.SEEDS
    ps = os.path.join(T.EXP, "pred_single")
    keep, _, n = s1c.kept()
    forms = {r["id"]: r["form"] for r in read_forms(os.path.join(ROOT, "case_aurka"))}
    L = [f"x2: AURKA forms with G from 4J8N; scored residues {len(keep)} of {n}; of them {sum(1 for p in keep if p < 125 or p > 390)} have no coordinates in 4J8N (G kept from Boltz-2 for those)", ""]
    ex, oof, same, diff, pub = {}, {}, {}, {}, {}
    for s in SEEDS:
        a, b = os.path.join(ps, s1c.arm(s, False) + TAG), os.path.join(ps, s1c.arm(s, False))
        same[s] = sha(a + ".tsv") == sha(b + ".tsv")
        ra, rb = cs.read_rows(a + ".tsv", {ACC})[ACC], cs.read_rows(b + ".tsv", {ACC})[ACC]
        diff[s] = max(abs(ra[p] - rb[p]) for p in ra)
        ex[s] = cs.read_rows(a + "_extra.tsv"); assert set(ex[s]) == {i + x for i in forms for x in SUF.values()}, s
        pub[s] = cs.read_rows(os.path.join(ps, s1c.arm(s, True) + "_extra.tsv")); assert set(pub[s]) == set(forms)
    worst = max(abs(ex[s][i][p] - pub[s][i][p]) for s in SEEDS for i in forms for p in pub[s][i])
    ok_ctrl = all(same.values()) and worst <= 1e-6
    L += [f"CONTROL (rules Y4.2): OOF file of the new run identical to the main run: {', '.join(f'{s}: {same[s]}' for s in SEEDS)}; max |score difference| of C0 against the published extra scores, 17 forms x 3 seeds: {worst:.2e} -> " + ("REPRODUCED" if ok_ctrl else "NOT REPRODUCED: results of A and B are void"), ""]
    res = {}
    for c, suf in SUF.items():
        o = {s: s1c.restrict(ex[s][WT + suf], keep) for s in SEEDS}
        e = {s: {i: s1c.restrict(ex[s][i + suf], keep) for i in forms} for s in SEEDS}
        L += [f"===== condition {c}: reference = wild type of the same condition (its line 'CONTROL 2' below is then trivially 0) =====", s1c.report(keep, n, o, e, forms, same, diff)]
        cells = []
        for s in SEEDS:
            muts = {i: v for i, v in e[s].items() if i != WT}
            for k, nm, mm, ns, ms, ok in c6.part_c(o[s], muts, {str(q): o[q] for q in SEEDS if q != s}): cells.append((s, k, mm, ms, ok))
        res[c] = (o, cells)
    L += ["===== summary (rules Y5): median J(mut, WT) = M against median J(seed, WT) = S; pass when M >= S ====="]
    L += [f"{'seed':>5s} {'k':>3s} " + " ".join(f"{c + ' M':>8s} {c + ' S':>8s} {'':>5s}" for c in SUF)]
    for j, (s, k, *_r) in enumerate(res["C0"][1]):
        L += [f"{s:>5d} {k:>3d} " + " ".join(f"{res[c][1][j][2]:>8.3f} {res[c][1][j][3]:>8.3f} {'PASS' if res[c][1][j][4] else 'FAIL':>5s}" for c in SUF)]
    L += [f"cells passed: " + ", ".join(f"{c}: {sum(1 for x in res[c][1] if x[4])}/{len(res[c][1])}" for c in SUF), ""]
    L += ["Shift of the wild type when G changes: Jaccard of the top-k of WT under the condition against WT under C0, same seed"]
    for c in ("A", "B"):
        for s in SEEDS: L += [f"  {c} seed {s}: " + ", ".join(f"k={k}: {c6.jaccard(c6.topk(res[c][0][s], k), c6.topk(res['C0'][0][s], k)):.3f}" for k in cs.KS)]
    t = "\n".join(L) + "\n"
    open(os.path.join(ROOT, "case_x2", "x2_report.txt"), "w", encoding="utf-8", newline="").write(t); print(t)


def selftest(check_boltz=False):
    rng = np.random.RandomState(1)
    seq = "".join(rng.choice(list("ACDEFGHIKLMNPQRSTVWY"), 60))
    anchors = {"asp": 30, "lys": 14, "gly1": 3}
    n = len(seq)
    names = {v: k for k, v in gf.THREE.items()}
    by, res_xyz, heavy, cb = {}, [], [], []
    for p in range(1, n + 1):
        rows = []
        base = np.array([3.5 * (p % 12), 3.5 * (p // 12), 0.0]) + rng.normal(size=3) * 0.3
        for an, el in (("N", "N"), ("CA", "C"), ("C", "C"), ("O", "O")) + ((("CB", "C"),) if seq[p - 1] != "G" else ()):
            xyz = base + rng.normal(size=3) * 1.2
            rows.append(dict(pos=str(p), x=f"{xyz[0]:.3f}", y=f"{xyz[1]:.3f}", z=f"{xyz[2]:.3f}", atom=an, comp=names[seq[p - 1]], el=el))
        by[p] = rows
        res_xyz.append(np.array([[float(r[c]) for c in "xyz"] for r in rows])); heavy.append([r["el"] for r in rows])
        cb.append([float(r[c]) for r in rows if r["atom"] == ("CA" if seq[p - 1] == "G" else "CB") for c in "xyz"])
    stored = np.stack([rng.rand(n), rng.rand(n), rng.rand(n), rng.rand(n), np.arange(1, n + 1) / n], axis=1).astype(np.float32)
    # all residues resolved: equals gf.features with the same anchors (features finds anchors itself, so compare the three columns by hand)
    full, _ = crystal_g(seq, by, stored, anchors)
    cbm = np.array(cb)
    nbr = ((np.linalg.norm(cbm[:, None] - cbm[None], axis=2) < 10).sum(1) - 1) / 40.0
    assert np.allclose(full[:, 1], nbr, atol=1e-6) and np.allclose(full[:, 0], stored[:, 0]) and np.allclose(full[:, 4], stored[:, 4])
    assert full[:, 2].min() >= 0 and full[:, 2].max() <= 1 and np.allclose(full[:, 3], np.linalg.norm(cbm - cbm[[a - 1 for a in anchors.values()]].mean(0), axis=1) / 50, atol=1e-6)
    # part of the residues resolved: the others keep the stored rows, columns 1 and 5 never change
    part = {p: r for p, r in by.items() if 2 <= p <= 50}
    g2, _ = crystal_g(seq, part, stored, anchors)
    out = np.array([p for p in range(1, n + 1) if p not in part]) - 1
    assert np.array_equal(g2[out], stored[out]) and np.allclose(g2[:, 0], stored[:, 0]) and np.allclose(g2[:, 4], stored[:, 4]) and not np.allclose(g2[1:50, 1:4], stored[1:50, 1:4])
    try: crystal_g(seq, {p: r for p, r in by.items() if p != 14}, stored, anchors); raise SystemExit("an unresolved anchor must stop the build")
    except AssertionError: pass
    one = dict(by); one[20] = [dict(r, comp=names["W"]) for r in by[20]]
    try: crystal_g(seq, one, stored, anchors); raise SystemExit("a different residue without a declared substitution must stop the build")
    except AssertionError: pass
    g3, _ = crystal_g(seq, one, stored, anchors, {20: "W"}); assert g3.shape == (n, 5) and np.isfinite(g3).all()
    bad = {p: [dict(r, comp="TRP") for r in rows] for p, rows in by.items()}
    try: crystal_g(seq, bad, stored, anchors); raise SystemExit("a residue name that differs from the sequence must stop the build")
    except AssertionError: pass
    print("selftest ok (synthetic)")
    if check_boltz:
        src = os.path.join(ROOT, "case_aurka")
        cif = os.path.join(src, "experiments", "apo", "structures", WT + ".cif")  # Boltz-2 cif: 19 columns per ATOM line (no gemmi on this server)
        wseq = read_forms(src)[0]["sequence"]; assert read_forms(src)[0]["id"] == WT
        st = np.load(os.path.join(src, "experiments", "features", "g", WT + ".npy"))
        by = {}
        for ln in open(cif, encoding="utf-8"):
            f = ln.split()
            if len(f) == 19 and f[0] == "ATOM" and f[9] == "A" and f[2] != "H": by.setdefault(int(f[6]), []).append(dict(pos=f[6], x=f[10], y=f[11], z=f[12], atom=f[3], comp=f[5], el=f[2]))
        assert sorted(by) == list(range(1, len(wseq) + 1))
        res_xyz = [np.array([[float(r[c]) for c in "xyz"] for r in by[p]]) for p in sorted(by)]; heavy = [[r["el"] for r in by[p]] for p in sorted(by)]
        cb = np.array([[float(r[c]) for c in "xyz"] for p in sorted(by) for r in by[p] if r["atom"] == ("CA" if wseq[p - 1] == "G" else "CB")]); assert len(cb) == len(wseq)
        g1, a1 = gf.features(wseq, np.load(os.path.join(src, "experiments", "apo", "plddt", WT + ".npz"))["plddt"].astype(np.float32).ravel(), res_xyz, cb, heavy)
        assert np.allclose(g1, st, atol=1e-5), np.abs(g1 - st).max(axis=0)
        g2, _ = crystal_g(wseq, by, st, a1)
        assert np.allclose(g2, st, atol=1e-5), np.abs(g2 - st).max(axis=0)  # the function of this file reproduces the stored G when all residues have coordinates
        print("check-boltz ok: the stored WT G is rebuilt by g_features and by crystal_g (rules Y4.1)")


if __name__ == "__main__":
    a = sys.argv[1:]
    if "--selftest" in a: selftest("--check-boltz" in a)
    elif a[:1] == ["build"]: build(a[1] if len(a) > 1 else None)
    elif a[:1] == ["report"]: report()
    else: print(__doc__)
