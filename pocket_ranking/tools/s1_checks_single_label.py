"""S1: cac phep kiem pocket da khai bao (d6, d7, d9, d10, d11) chay lai tren cac du doan huan luyen bang nhan duy nhat, viet 2026-12-04.

CHAY TREN SERVER (CPU), canh c1_pocket_ranking.py, d6/d7/d9/d10/d11, e2_density_peaks.py (pocket_ranking_in/):
  cd C:/jupyter/Luck/ATPbinding-botlz/boltz_e0
  python -I -X utf8 pocket_ranking_in/s1_checks_single_label.py d6|d7|d9|d10|d11 [--root <duong dan>]      -> pocket_ranking_out/s1_single/...
  python -I -X utf8 pocket_ranking_in/s1_checks_single_label.py --selftest                                      chay lai tung phep kiem cua ban goc o cau hinh cu, phai dung lai file da cong bo

Khong dinh nghia lai logic pocket nao: nap tung script goc, doi dung ba thu - thu muc diem (experiments/pred_single), ten arm (S1- cho split theo chuoi, S1D- cho split theo domain,
thay cho "" / "gpuref-" / "clean-") va thu muc ra (pocket_ranking_out/s1_single/). Quy tac pocket, mau so 43 kinase / 114 reference pocket va tham so cua tung phep kiem khong doi.
e1_link6_unknown.py khong chay lai: ban cong bo cua no la ban chay truoc P6 cua c1 (d10_link6.py thay phan 6 A, c1 nay da thi hanh P6) va bai khong dung no.
Khong con cot "ref" (huan luyen lai tren split cu): nay split theo chuoi chinh la lan huan luyen goc. P2Rank va probe-only khong phu thuoc huan luyen nen giu nguyen."""
import contextlib, importlib.util, io, pathlib, sys

ARGV = sys.argv
ROOT = pathlib.Path(ARGV[ARGV.index("--root") + 1] if "--root" in ARGV else "C:/jupyter/Luck/ATPbinding-botlz/boltz_e0")
HERE = pathlib.Path(__file__).resolve().parent
ROOTARG = ["--root", str(ROOT)]
SPLITS_S1 = (("seq", "S1-"), ("dom", "S1D-"))
TAG = "s1_single"


def load(name, argv=None):
    spec = importlib.util.spec_from_file_location(name, HERE / f"{name}.py")
    m = importlib.util.module_from_spec(spec)
    sys.path.insert(0, str(HERE))
    old, sys.argv = sys.argv, argv or [name] + ROOTARG
    try:
        spec.loader.exec_module(m)
    finally:
        sys.argv = old
    return m


def to_s1(mod):
    """Doi load_c1 cua mot script goc: diem tu pred_single, ra o OUTD/s1_single. Tra ve mod."""
    orig = mod.load_c1

    def load_c1():
        c1 = orig()
        c1.PRED = ROOT / "experiments" / "pred_single"
        c1.OUTD = c1.OUTD / TAG
        return c1
    mod.load_c1 = load_c1
    return mod


def check_files(c1_mod):
    c1 = c1_mod.load_c1() if hasattr(c1_mod, "load_c1") else c1_mod
    for prefix in ("S1-", "S1D-"):
        for files in c1.MODELS.values():
            for a in files:
                assert (ROOT / "experiments" / "pred_single" / f"{prefix}{a}.tsv").exists(), f"thieu {prefix}{a}.tsv"


def run_d6():
    d6 = to_s1(load("d6_measure_sensitivity")); d6.SPLITS = SPLITS_S1
    d6.main()


def run_d7():
    d7 = to_s1(load("d7_declared_checks")); d7.SPLITS = SPLITS_S1
    d7.main()


def run_d10():
    d10 = load("d10_link6", ["d10"] + ROOTARG); to_s1(d10.d7); d10.d7.SPLITS = SPLITS_S1
    d10.main()


def run_d11():
    d11 = load("d11_density_domain", ["d11"] + ROOTARG); to_s1(d11.d7); d11.d7.SPLITS = SPLITS_S1
    c1, got = d11.run(d11.d7.SPLITS, True)
    rows = ["\t".join(d11.d7.HEAD)]
    for v, method, split, seed, name, res in got:
        assert len(res["kinases"]) == 43 and sum(res["tot_ref"].values()) == 114
        rows.append("\t".join(map(str, ["H0", method, split, seed] + d11.d7.counts(c1, res, False))))
    out = c1.OUTD / "d11"
    out.mkdir(parents=True, exist_ok=True)
    (out / "d11_counts.tsv").write_text("\n".join(rows) + "\n", encoding="utf-8", newline="\n")
    print("\n".join(rows))


def run_d9():
    d9 = to_s1(load("d9_unknown_ac", ["d9"] + ROOTARG))
    c1 = d9.load_c1()
    d9.MODELS0 = dict(c1.MODELS)
    orig = c1.read_reference()
    A, C = d9.read_ac(c1)
    L = []
    for mode in ("U1", "U2"):
        for prefix, tag in (("S1-", ""), ("S1D-", "_dom")):
            table, pockets = d9.run(c1, orig, mode, prefix, f"d9_{mode}{tag}")
            L.append(f"{mode}{tag}: {table}")
            if not tag:
                rows = list(d9.csv.DictReader(open(pockets, encoding="utf-8"), delimiter="\t"))
                per = {}
                for r in rows:
                    if r["rank"] == "ATP":
                        continue
                    res = {int(x) for x in r["residues"].split(",") if x}
                    s = per.setdefault(r["method"], [0, 0])
                    s[0] += 1
                    s[1] += int(bool(res & (A[r["uniprot"]] | C[r["uniprot"]])))
                L += [f"  {m}: {a} pockets, {b} with A or C residues" for m, (a, b) in per.items() if "[" not in m or "s2026" in m or m.startswith("P2")]
    (c1.OUTD / "d9_summary.txt").write_text("\n".join(L) + "\n", encoding="utf-8", newline="\n")
    print("\n".join(L))


def selftest():
    """Moi script goc o cau hinh cu phai dung lai file da cong bo; phan doi o day chi la ten arm, thu muc diem va thu muc ra."""
    for name in ("d6_measure_sensitivity", "d7_declared_checks", "d9_unknown_ac", "d10_link6", "d11_density_domain"):
        m = load(name, [name] + ROOTARG)
        with contextlib.redirect_stdout(io.StringIO()):
            m.selftest()
        print(f"selftest goc ok: {name}")
    # phan cua wrapper: mapping ten arm, mot arm S1- va S1D- cho moi model trong MODELS
    c1b = to_s1(load("d7_declared_checks")).load_c1()
    assert c1b.PRED == ROOT / "experiments" / "pred_single" and c1b.OUTD.name == TAG
    check_files(c1b)
    print("selftest ok: 5 script goc dung lai file da cong bo; wrapper doi dung thu muc diem / thu muc ra; du file diem S1- va S1D-")


RUN = {"d6": run_d6, "d7": run_d7, "d9": run_d9, "d10": run_d10, "d11": run_d11}

if __name__ == "__main__":
    if "--selftest" in ARGV:
        selftest()
    else:
        what = [a for a in ARGV[1:] if a in RUN]
        assert len(what) == 1, __doc__
        RUN[what[0]]()
