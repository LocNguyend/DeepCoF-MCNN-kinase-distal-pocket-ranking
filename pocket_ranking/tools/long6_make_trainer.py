"""Sinh e0_train_typeIV_h6.py tu e0_train_typeIV_h.py (ban sinh ra cac file du doan da cong bo) cho M2 va M3 cua
pocket_ranking/11_rules_independent_test_long_2026-12-02.md. Khong sua file goc. Moi thay the phai khop dung so lan, neu khong thi dung.
Them: tuy chon --extra-all-folds. Moi chuoi extra duoc cham boi model cua CA NAM fold (khong chi fold chua protein cha); diem = trung binh sigmoid
cua nam model; diem tung fold ghi o experiments/pred/<arm>_extra_folds.tsv. Khong co tuy chon thi hanh vi y het ban goc.
Chay: python long6_make_trainer.py SRC DST   (viet 2026-12-04)"""
import pathlib, sys

E1_OLD = '''        if extra and extra["parent"] in te:
            extra["scores"] = {k: 1.0 / (1.0 + np.exp(-v)) for k, v in predict(list(extra["units"])).items()}
'''
E1_NEW = '''        if extra and extra.get("all_folds"):   # h6: diem = trung binh sigmoid cua cac model cua tat ca cac fold da chay (M2)
            pf = {k: 1.0 / (1.0 + np.exp(-v)) for k, v in predict(list(extra["units"])).items()}
            extra.setdefault("per_fold", {})[f] = pf
            extra["scores"] = {k: np.mean([extra["per_fold"][g][k] for g in extra["per_fold"]], axis=0) for k in pf}
        elif extra and extra["parent"] in te:
            extra["scores"] = {k: 1.0 / (1.0 + np.exp(-v)) for k, v in predict(list(extra["units"])).items()}
'''
E2_OLD = '''    u0 = sorted(length)[0]; part = {u: g for u, g in gq.items() if u != u0}
'''
E2_NEW = '''    ex2 = {"parent": ex["parent"], "all_folds": True, "units": ex["units"]}   # h6: ca nam fold cham don vi extra
    run(noise, "extra-all", False, dev, max_epochs=30, patience=5, quiet=True, net="mcnn", groups="Q", gfeat=gq, p_off=0.2, extra=ex2)
    pf = ex2["per_fold"]
    assert sorted(pf) == [0, 1, 2, 3, 4] and np.allclose(ex2["scores"]["copy"], np.mean([pf[g]["copy"] for g in range(5)], axis=0), atol=1e-6), "all-folds score must be the mean of the five folds"
    assert sum(np.allclose(pf[g]["copy"], sx[ex["parent"]], atol=1e-6) for g in range(5)) == 1, "exactly the fold of the parent must give the score of the parent in the test part"
    assert np.allclose(ex["scores"]["copy"], sx[ex["parent"]], atol=1e-6), "default mode must be unchanged"
    u0 = sorted(length)[0]; part = {u: g for u, g in gq.items() if u != u0}
'''
E3_OLD = '''    a = ap.parse_args()
'''
E3_NEW = '''    ap.add_argument("--extra-all-folds", action="store_true", help="h6: score the extra sequences with the mean of the models of all five folds (not only the fold of --extra-parent); needs --extra-dir")
    a = ap.parse_args()
    assert not a.extra_all_folds or a.extra_dir, "--extra-all-folds needs --extra-dir"
'''
E4_OLD = '''        extra = {"parent": a.extra_parent, "units": {}}
'''
E4_NEW = '''        extra = {"parent": a.extra_parent, "units": {}, "all_folds": a.extra_all_folds}
'''
E5_OLD = '''    if extra: write_extra(extra["scores"], a.arm, a.extra_parent); print("written", a.arm + "_extra", len(extra["scores"]), "extra sequences")
'''
E5_NEW = E5_OLD + '''    if extra and extra.get("all_folds"):
        with open(os.path.join(EXP, "pred", f"{a.arm}_extra_folds.tsv"), "w", encoding="utf-8", newline="") as o:
            w = csv.writer(o, delimiter="\\t"); w.writerow(["uniprot", "fold", "position", "score"])
            for g, d in sorted(extra["per_fold"].items()):
                for k in sorted(d):
                    for i, s in enumerate(d[k], 1): w.writerow([k, g, i, f"{float(s):.8f}"])
        print("written", a.arm + "_extra_folds")
'''
EDITS = [(E1_OLD, E1_NEW), (E2_OLD, E2_NEW), (E3_OLD, E3_NEW), (E4_OLD, E4_NEW), (E5_OLD, E5_NEW)]


def make(t):
    for old, new in EDITS:
        assert t.count(old) == 1, (t.count(old), old[:60])
        t = t.replace(old, new)
    return t


def selftest():
    s = "".join(o for o, _ in EDITS)
    assert make(s).count("all_folds") >= 6 and "elif extra and extra[\"parent\"] in te" in make(s)
    try:
        make("x"); raise SystemExit("phai dung khi khong khop")
    except AssertionError:
        pass
    print("selftest ok")


if __name__ == "__main__":
    if sys.argv[1:] == ["--selftest"]:
        selftest()
    else:
        src, dst = sys.argv[1:3]
        t = pathlib.Path(src).read_bytes().decode("utf-8").replace("\r\n", "\n")   # la salida siempre usa LF
        pathlib.Path(dst).write_bytes(('"""GENERADO por long6_make_trainer.py desde %s; no sua tay."""\n' % pathlib.Path(src).name + make(t)).encode("utf-8"))
        print("written", dst)
