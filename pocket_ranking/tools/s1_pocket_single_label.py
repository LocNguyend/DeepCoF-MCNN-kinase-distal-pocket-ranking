"""S1: bang pocket (Top-k hit rate) tren cac du doan huan luyen bang nhan duy nhat, viet 2026-12-04, theo mau d5_pocket_on_split.py.

CHAY TREN SERVER GPU, canh c1_pocket_ranking.py (can pocket_ranking_in/c0_inputs_*.tsv, experiments/apo, experiments/q, external/p2rank_out):
  cd C:/jupyter/Luck/ATPbinding-botlz/boltz_e0
  python -I -X utf8 pocket_ranking_in/s1_pocket_single_label.py [--root <duong dan>]
  python -I -X utf8 pocket_ranking_in/s1_pocket_single_label.py --selftest

Khong dinh nghia lai gi: import c1_pocket_ranking.py, chi doi ba thu - ten arm trong c1.MODELS (tien to S1-, dung ten arm cua s1_train_single_label.py),
thu muc diem (experiments/pred_single) va thu muc ra (pocket_ranking_out/s1_single/, khong de file da co). P2Rank va probe-only khong phu thuoc huan luyen nen
giu nguyen. Quy tac pocket (Q1-Q5, P4-P6) khong doi, mau so 43 kinase / 114 reference pocket do c0_inputs quyet dinh.
--selftest: voi tien to rong va thu muc pred, phai dung lai GIONG TUNG BYTE bang chinh da cong bo; roi kiem moi file diem S1- co mat."""
import contextlib, importlib.util, io, pathlib, sys

ARGV = sys.argv
ROOT = pathlib.Path(ARGV[ARGV.index("--root") + 1] if "--root" in ARGV else "C:/jupyter/Luck/ATPbinding-botlz/boltz_e0")
HERE = pathlib.Path(__file__).resolve().parent


def load_c1(prefix, pred_dir, tag):
    spec = importlib.util.spec_from_file_location("c1", HERE / "c1_pocket_ranking.py")
    c1 = importlib.util.module_from_spec(spec)
    sys.argv = ["c1", "--root", str(ROOT)]          # c1 doc --root luc import
    spec.loader.exec_module(c1)
    c1.MODELS = {k: [prefix + a for a in v] for k, v in c1.MODELS.items()}
    c1.PRED = ROOT / "experiments" / pred_dir
    for files in c1.MODELS.values():
        for a in files:
            assert (c1.PRED / f"{a}.tsv").exists(), f"thieu file diem {c1.PRED / (a + '.tsv')}"
    c1.OUTD = c1.OUTD / tag
    return c1


def run(prefix, pred_dir, tag):
    c1 = load_c1(prefix, pred_dir, tag)
    published = c1.OUTD.parent
    with contextlib.redirect_stdout(io.StringIO()):
        c1.main()
    date = c1.newest("c0_inputs_*.tsv").stem.replace("c0_inputs_", "")
    return c1.OUTD / f"c1_main_table_{date}.md", published / f"c1_main_table_{date}.md"


def selftest():
    new, old = run("", "pred", "s1_selftest")
    assert new != old and new.read_bytes() == old.read_bytes(), (new, old)
    load_c1("S1-", "pred_single", "s1_single")
    print(f"selftest ok: dung lai giong tung byte {old.name} tu cac file diem da cong bo; du 6 file diem S1- cho hai model")


def main():
    new, _ = run("S1-", "pred_single", "s1_single")
    print(new.read_text(encoding="utf-8"))


if __name__ == "__main__":
    selftest() if "--selftest" in ARGV else main()
