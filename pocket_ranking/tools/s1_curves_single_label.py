"""S1: duong ROC va precision-recall cua cac du doan huan luyen bang nhan duy nhat, viet 2026-12-04, theo curves_five_state_2026-12-02.py.
Cung cach dung, cung luoi FPR/recall, cung tap residue (44 protein, 18.683 residue, 984 duong; nhan a5_label_compact_2026-12-01.tsv chinh la nhan duy nhat, residue unknown bi loai),
trung binh duong cong cua ba seed; chi doi file diem: experiments/pred_single/S1-*.tsv thay cho experiments/pred/*.tsv. LBS-pLM va P2Rank giu nguyen (experiments/pred/ext_*.tsv).

Chay tren server (CPU, vai giay), tu pocket_ranking_in/ hoac pocket_ranking_out/ canh curves_five_state_2026-12-02.py va a5_residue_metrics.py:
  python -I -X utf8 s1_curves_single_label.py --root <goc> --labels <a5_label_compact_2026-12-01.tsv> --out <s1_curves_single_label.json>
  python -I -X utf8 s1_curves_single_label.py --selftest [--root <goc> --labels <...> --published <curves_five_state_2026-12-02.json>]
--selftest: ham cong cua ban goc; neu co --root, --labels, --published thi chay lai ban goc o cau hinh cu va phai ra dung JSON da cong bo (giong tung byte)."""
import importlib.util, os, sys

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
spec = importlib.util.spec_from_file_location("cf", os.path.join(HERE, "curves_five_state_2026-12-02.py")); cf = importlib.util.module_from_spec(spec); spec.loader.exec_module(cf)
ORIG_FILES, ORIG_MODELS = cf.files, list(cf.MODELS)
S1_MODELS = [("DeepCoF-MCNN", "S1-ESM2-MCNN+SGQ-p0.3", 3), ("ESM2+Probe+MCNN", "S1-ESM2-MCNN+Q-p0.3", 3), ("LBS-pLM", "ext_LBS-pLM", 1), ("P2Rank", "ext_P2Rank", 1)]


def files_s1(root, stem, n):
    d = os.path.join(root, "experiments", "pred_single" if stem.startswith("S1-") else "pred")
    return [os.path.join(d, stem + ("" if s == 2026 else f"-s{s}") + ".tsv") for s in cf.SEEDS] if n == 3 else [os.path.join(d, stem + ".tsv")]


def use_s1():
    cf.files, cf.MODELS[:] = files_s1, S1_MODELS


def arg(name): return sys.argv[sys.argv.index(name) + 1] if name in sys.argv else None


def selftest():
    cf.selftest()
    assert files_s1("R", "S1-x", 3)[1] == os.path.join("R", "experiments", "pred_single", "S1-x-s2027.tsv") and files_s1("R", "ext_P2Rank", 1) == [os.path.join("R", "experiments", "pred", "ext_P2Rank.tsv")]
    assert [m[0] for m in S1_MODELS] == [m[0] for m in ORIG_MODELS] and [m[2] for m in S1_MODELS] == [m[2] for m in ORIG_MODELS]
    if arg("--root") and arg("--labels") and arg("--published"):
        import tempfile, io, contextlib
        out = os.path.join(tempfile.mkdtemp(), "orig.json")
        old, sys.argv = sys.argv, ["cf", "--root", arg("--root"), "--labels", arg("--labels"), "--out", out]
        with contextlib.redirect_stdout(io.StringIO()):
            cf.main()
        sys.argv = old
        assert open(out, "rb").read() == open(arg("--published"), "rb").read(), "ban goc o cau hinh cu khong dung lai JSON da cong bo"
        print("selftest ok: ban goc dung lai giong tung byte JSON da cong bo")
    print("selftest ok: files_s1 va danh sach model cung hinh voi ban goc")


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        selftest()
    else:
        use_s1(); cf.main()
