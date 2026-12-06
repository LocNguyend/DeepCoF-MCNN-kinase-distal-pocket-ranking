"""S1: P2Rank va LBS-pLM (cong bo, khong huan luyen o day) cham tren 44 protein cua nhan duy nhat, va tap con khong co trong danh sach cua LBS-pLM, viet 2026-12-04,
theo tools/ext_lbsplm_clean_subset.py. Cung ham do voi s1_score_single_label.py (macro AUPR theo cum, theo protein, micro AUPR, AUROC; residue unknown bi loai).
Doc experiments/pred/ext_LBS-pLM.tsv, ext_P2Rank.tsv (do tools/ext_lbsplm_predict.py, ext_p2rank_to_pred.py ghi, khong doi) va experiments/pred_single/S1-*.tsv.
Tap con: protein cua 44 khong co trong ba danh sach cua kho LBS-pLM (so sanh theo ma UniProt, truong dau moi dong): can duoi cua muc trung lap; protein cung ho van o lai.
Khong cot theo fold (tap con co the bo trong mot fold). Muc ngau nhien tren chinh tap con: trung binh 200 lan, seed 2026.

  python -I -X utf8 s1_external_single_label.py [--out FILE]        (chay tu thu muc tools/ cua goc du an tren server)
  python -I -X utf8 s1_external_single_label.py --selftest"""
import argparse, importlib.util, os, random, statistics, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))


def mod(name, f):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, f)); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


T, SC = mod("s1t", "s1_train_single_label.py"), mod("s1s", "s1_score_single_label.py")
LISTS = {"filtered train": "filtered-LIGYSIS/train.txt", "filtered validation": "filtered-LIGYSIS/validation.txt", "unfiltered train": "unfiltered-LIGYSIS/train.txt"}
COLS = [SC.COLS[0], SC.COLS[1], SC.COLS[2], SC.COLS[4]]
DRAWS, SEED = SC.DRAWS, SC.SEED


def accessions(path): return {l.split(";", 1)[0] for l in open(path, encoding="utf-8") if ";" in l}


def restrict(lab, ids):
    ids = set(ids)
    return tuple({u: d[u] for u in d if u in ids} for d in lab)


def cells4(rm, lab, pred):
    length, pos, keep, cluster, fold = lab
    units = sorted(keep)
    per = {u: rm.avg_precision(*SC.flat([u], pos, keep, pred)) for u in units}
    by = {}
    for u in units: by.setdefault(cluster[u], []).append(per[u])
    y, s = SC.flat(units, pos, keep, pred)
    return [sum(sum(v) / len(v) for v in by.values()) / len(by), sum(per.values()) / len(per), rm.avg_precision(y, s), rm.auroc(y, s)]


def random4(rm, lab, draws=DRAWS):
    length = lab[0]; rnd = random.Random(SEED); acc = None
    for _ in range(draws):
        v = cells4(rm, lab, {u: [rnd.random() for _ in range(length[u])] for u in sorted(length)})
        acc = v if acc is None else [a + b for a, b in zip(acc, v)]
    return [x / draws for x in acc]


def table(rm, lab, own, ext, title):
    """own: [(name, [pred, pred, pred])], ext: [(name, pred)] -> dong markdown."""
    L = [title, "", "| model | runs | " + " | ".join(COLS) + " |", "|---|---|" + "---|" * len(COLS)]
    for name, preds in own:
        runs = [cells4(rm, lab, p) for p in preds]
        L.append(f"| {name} | {len(runs)} seeds | " + " | ".join(f"{statistics.mean(r[i] for r in runs):.4f} ± {statistics.stdev(r[i] for r in runs):.4f}" for i in range(4)) + " |")
    for name, p in ext:
        L.append(f"| {name} | 1 | " + " | ".join(f"{v:.4f}" for v in cells4(rm, lab, p)) + " |")
    L.append(f"| random scores | {DRAWS} draws | " + " | ".join(f"{v:.4f}" for v in random4(rm, lab)) + " |")
    return L


def selftest():
    rm = SC.mod("rm", os.path.join(HERE, "report_metrics.py")); lab = SC.labels(T); length, pos, keep, cluster, fold = lab
    perfect = {u: [1.0 if (i + 1) in pos[u] else 0.0 for i in range(length[u])] for u in length}
    assert all(abs(v - 1) < 1e-9 for v in cells4(rm, lab, perfect))
    five = SC.cells(rm, lab, perfect); assert abs(five[4] - 1) < 1e-9
    sub = restrict(lab, sorted(length)[:7]); assert len(sub[0]) == len(sub[2]) == 7 and all(abs(v - 1) < 1e-9 for v in cells4(rm, sub, perfect))
    inv = {u: [1 - x for x in perfect[u]] for u in length}; assert cells4(rm, lab, inv)[3] < 1e-9
    r = random4(rm, lab, draws=5); assert abs(r[2] - 984 / 18683) < 0.01 and abs(r[3] - 0.5) < 0.03, r
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        p = os.path.join(td, "l.txt"); open(p, "w", encoding="utf-8").write("P12345;A;B\nQ99999;C\nno separator\n")
        assert accessions(p) == {"P12345", "Q99999"}
    t = table(rm, lab, [("x", [perfect] * 3)], [("e", perfect)], "t")
    assert "| x | 3 seeds | 1.0000 ± 0.0000 | 1.0000 ± 0.0000 | 1.0000 ± 0.0000 | 1.0000 ± 0.0000 |" in t[4] and t[5].startswith("| e | 1 | 1.0000")
    print("selftest ok: diem hoan hao = 1 tren 44 protein va tap con, diem dao nguoc AUROC 0, muc ngau nhien, doc danh sach LBS-pLM, dong bang")


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--out"); ap.add_argument("--selftest", action="store_true"); a = ap.parse_args()
    if a.selftest: return selftest()
    rm = SC.mod("rm", os.path.join(HERE, "report_metrics.py")); lab = SC.labels(T); length = lab[0]
    pd, ed = os.path.join(T.EXP, "pred_single"), os.path.join(T.EXP, "pred")
    own = [(name, [rm.load_pred(os.path.join(pd, T.arm_name(net, g, s) + ".tsv"), length) for s in T.SEEDS]) for (net, g), name in
           {("mlp", ""): "ESM2+MLP", ("mcnn", ""): "ESM2+MCNN", ("mcnn", "S"): "ESM2+Pairformer+MCNN", ("mcnn", "G"): "ESM2+Geometry+MCNN", ("mcnn", "Q"): "ESM2+Probe+MCNN", ("mcnn", "SGQ"): "DeepCoF-MCNN"}.items()]
    ext = [(name, rm.load_pred(os.path.join(ed, stem + ".tsv"), length)) for name, stem in (("LBS-pLM (published)", "ext_LBS-pLM"), ("P2Rank (published, probability)", "ext_P2Rank"))]
    nP, nK = sum(len(v) for v in lab[1].values()), sum(len(v) for v in lab[2].values())
    L = table(rm, lab, own, ext, f"Own models and published models on the single-label test set: {len(length)} proteins, {nK} scored residues, {nP} positives; unknown residues left out; own models out of fold")
    lists = {k: accessions(os.path.join(ROOT, "external", "LBS-pLM", "data", v)) for k, v in LISTS.items()}
    inn = {k: sorted(u for u in length if u in s) for k, s in lists.items()}
    union = set().union(*inn.values()); ids = sorted(u for u in length if u not in union)
    sub = restrict(lab, ids)
    sP, sK = sum(len(v) for v in sub[1].values()), sum(len(v) for v in sub[2].values())
    L += ["", "Overlap by UniProt accession (first field of a line) with the lists of the LBS-pLM repository: " + "; ".join(f"{k}: {len(v)}" for k, v in inn.items()) + f"; union {len(union)} of {len(length)}; subset {len(ids)} proteins.",
          "A relative of a listed protein (a paralog, another kinase of the same family) is not removed, so the subset is a lower bound of the overlap.",
          f"Subset: {len(ids)} proteins in {len({lab[3][u] for u in ids})} clusters, {sK} scored residues, {sP} positives (rate {sP / sK:.4f}); folds {sorted({lab[4][u] for u in ids})}.",
          "Proteins: " + ", ".join(f"{u} (fold {lab[4][u]}, {len(lab[1][u])} positives)" for u in ids), ""]
    L += table(rm, sub, own, ext, "Same models on the subset")
    L += ["", "The subset is small, so the scores move with a few proteins; no interval and no test."]
    txt = "\n".join(L) + "\n"
    if a.out: open(a.out, "w", encoding="utf-8", newline="").write(txt)
    print(txt)


if __name__ == "__main__":
    main()
