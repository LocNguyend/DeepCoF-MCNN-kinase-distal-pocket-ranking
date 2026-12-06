"""S1: bang density peaks (e2_density_peaks.py) tren cac du doan huan luyen bang nhan duy nhat, viet 2026-12-04, theo mau s1_pocket_single_label.py.

CHAY TREN SERVER GPU, canh c1_pocket_ranking.py va e2_density_peaks.py (pocket_ranking_in/):
  cd C:/jupyter/Luck/ATPbinding-botlz/boltz_e0
  python -I -X utf8 pocket_ranking_in/s1_density_single_label.py [--root <duong dan>]
  python -I -X utf8 pocket_ranking_in/s1_density_single_label.py --selftest

Khong dinh nghia lai gi: nap c1, doi ten arm (tien to S1-), thu muc diem (experiments/pred_single) va thu muc ra (pocket_ranking_out/s1_single/), roi goi e2.main().
--selftest: voi tien to rong va thu muc pred, phai dung lai GIONG TUNG BYTE e2_density_peaks_<date>.md da cong bo; roi kiem du file diem S1-."""
import contextlib, io, pathlib, sys

ARGV = sys.argv
ROOT = pathlib.Path(ARGV[ARGV.index("--root") + 1] if "--root" in ARGV else "C:/jupyter/Luck/ATPbinding-botlz/boltz_e0")
HERE = pathlib.Path(__file__).resolve().parent
sys.argv = ["c1", "--root", str(ROOT)]          # c1 doc --root luc import
sys.path.insert(0, str(HERE))
import c1_pocket_ranking as c1
import e2_density_peaks as e2

MODELS0, PRED0, OUTD0 = dict(c1.MODELS), c1.PRED, c1.OUTD


def run(prefix, pred_dir, tag):
    c1.MODELS = {k: [prefix + a for a in v] for k, v in MODELS0.items()}
    c1.PRED = ROOT / "experiments" / pred_dir
    for files in c1.MODELS.values():
        for a in files:
            assert (c1.PRED / f"{a}.tsv").exists(), f"thieu file diem {c1.PRED / (a + '.tsv')}"
    c1.OUTD = OUTD0 / tag
    with contextlib.redirect_stdout(io.StringIO()):
        e2.main()
    date = c1.newest("c0_inputs_*.tsv").stem.replace("c0_inputs_", "")
    return c1.OUTD / f"e2_density_peaks_{date}.md", OUTD0 / f"e2_density_peaks_{date}.md"


def selftest():
    new, old = run("", "pred", "s1_selftest_dp")
    assert new != old and new.read_bytes() == old.read_bytes(), (new, old)
    for files in {k: [("S1-" + a) for a in v] for k, v in MODELS0.items()}.values():
        for a in files:
            assert (ROOT / "experiments" / "pred_single" / f"{a}.tsv").exists(), a
    print(f"selftest ok: dung lai giong tung byte {old.name} tu cac file diem da cong bo; du 6 file diem S1-")


if __name__ == "__main__":
    if "--selftest" in ARGV:
        selftest()
    else:
        new, _ = run("S1-", "pred_single", "s1_single")
        print(new.read_text(encoding="utf-8"))
