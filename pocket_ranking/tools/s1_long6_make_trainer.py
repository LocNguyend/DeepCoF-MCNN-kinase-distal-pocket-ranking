"""Sinh s1_train_single_label_h6.py tu s1_train_single_label.py cho tap test doc lap sau protein dai (nhan don), viet 2026-12-04.
Khong sua file goc. Them tuy chon --extra-all-folds cho che do `case`: moi chuoi extra duoc cham boi model cua CA NAM fold (khong chi fold chua protein cha);
diem = trung binh sigmoid cua nam model; diem tung fold ghi o experiments/pred_single/<arm>_extra_folds.tsv. Khong co tuy chon thi hanh vi y het ban goc.
Moi thay the phai khop dung mot lan, neu khong thi dung.
  python s1_long6_make_trainer.py SRC DST     sinh file
  python s1_long6_make_trainer.py --selftest  kiem cac thay the tren chuoi mau va tren file goc neu co canh day"""
import pathlib, sys

E1_OLD = '''        if extra and extra["parent"] in te:
            extra["scores"] = {k: 1.0 / (1.0 + np.exp(-v)) for k, v in predict(list(extra["units"])).items()}
'''
E1_NEW = '''        if extra and extra.get("all_folds"):   # h6: diem = trung binh sigmoid cua model cua tat ca cac fold da chay
            pf = {k: 1.0 / (1.0 + np.exp(-v)) for k, v in predict(list(extra["units"])).items()}
            extra.setdefault("per_fold", {})[f] = pf
            extra["scores"] = {k: np.mean([extra["per_fold"][g][k] for g in extra["per_fold"]], axis=0) for k in pf}
        elif extra and extra["parent"] in te:
            extra["scores"] = {k: 1.0 / (1.0 + np.exp(-v)) for k, v in predict(list(extra["units"])).items()}
'''
E2_OLD = '''        extra["scores"] = {}
'''
E2_NEW = '''        extra["scores"] = {}
        extra["per_fold"] = {}
'''
E3_OLD = '''    a = ap.parse_args()
'''
E3_NEW = '''    ap.add_argument("--extra-all-folds", action="store_true", help="h6: cham chuoi extra bang trung binh model cua ca nam fold; can --extra-dir")
    a = ap.parse_args()
    assert not a.extra_all_folds or a.extra_dir, "--extra-all-folds can --extra-dir"
    ALL_FOLDS = a.extra_all_folds
'''
E4_OLD = '''        extra = load_extra(extra_dir, parent, j["groups"], skip) if extra_dir else None
'''
E4_NEW = E4_OLD + '''        if extra: extra["all_folds"] = bool(globals().get("ALL_FOLDS"))
'''
E5_OLD = '''        if extra: write_extra(extra["scores"], arm, parent)
'''
E5_NEW = E5_OLD + '''        if extra and extra.get("all_folds"):
            with open(os.path.join(EXP, "pred_single", f"{arm}_extra_folds.tsv"), "w", encoding="utf-8", newline="") as o:
                w = csv.writer(o, delimiter="\\t", lineterminator="\\n"); w.writerow(["uniprot", "fold", "position", "score"])
                for g, d in sorted(extra["per_fold"].items()):
                    for k in sorted(d):
                        for i, s in enumerate(d[k], 1): w.writerow([k, g, i, f"{float(s):.8f}"])
'''
E6_OLD = '''    assert np.allclose(ex["scores"]["copy"], sx[u3], atol=1e-6), "chuoi extra la ban sao cua protein phai co diem cua protein o phan test"
'''
E6_NEW = E6_OLD + '''    ex2 = {"parent": u3, "all_folds": True, "units": ex["units"]}   # h6: ca nam fold cham don vi extra
    run(B, tab, feats, "x2", False, net="mcnn", groups="Q", gfeat=gq3, p_off=0.2, extra=ex2, **kw)
    pf = ex2["per_fold"]
    assert sorted(pf) == [0, 1, 2, 3, 4] and np.allclose(ex2["scores"]["copy"], np.mean([pf[g]["copy"] for g in range(5)], axis=0), atol=1e-6), "diem all-folds phai la trung binh nam fold"
    assert sum(np.allclose(pf[g]["copy"], sx[u3], atol=1e-6) for g in range(5)) == 1, "dung mot fold (fold cua protein cha) phai cho diem cua protein cha o phan test"
    assert np.allclose(ex["scores"]["copy"], sx[u3], atol=1e-6), "che do mac dinh phai khong doi"
'''
EDITS = [(E1_OLD, E1_NEW), (E2_OLD, E2_NEW), (E3_OLD, E3_NEW), (E4_OLD, E4_NEW), (E5_OLD, E5_NEW), (E6_OLD, E6_NEW)]


def make(t):
    for old, new in EDITS:
        assert t.count(old) == 1, (t.count(old), old[:60])
        t = t.replace(old, new)
    return t


def selftest():
    s = "".join(o for o, _ in EDITS)
    m = make(s)
    assert m.count("all_folds") >= 4 and 'elif extra and extra["parent"] in te' in m and "ALL_FOLDS = a.extra_all_folds" in m
    try:
        make("x")
        raise SystemExit("phai dung khi khong khop")
    except AssertionError:
        pass
    src = pathlib.Path(__file__).resolve().parent / "s1_train_single_label.py"
    if src.exists():
        t = src.read_bytes().decode("utf-8").replace("\r\n", "\n")
        g = make(t)
        compile(g, "s1_train_single_label_h6.py", "exec")   # phai la Python hop le
        assert g.count("all_folds") >= 4
    print("selftest ok")


if __name__ == "__main__":
    if sys.argv[1:] == ["--selftest"]:
        selftest()
    else:
        src, dst = sys.argv[1:3]
        t = pathlib.Path(src).read_bytes().decode("utf-8").replace("\r\n", "\n")
        pathlib.Path(dst).write_bytes(('"""GENERADO por s1_long6_make_trainer.py desde %s; no sua tay."""\n' % pathlib.Path(src).name + make(t)).encode("utf-8"))
        print("written", dst)
