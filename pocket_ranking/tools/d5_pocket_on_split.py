"""D5: chay lai giai doan C tren cac arm huan luyen lai (clean- / gpuref-) cua d4_retrain_clean.py.

CHAY TREN SERVER GPU, canh c1:
  cd C:/jupyter/Luck/ATPbinding-botlz/boltz_e0
  python -I -X utf8 pocket_ranking_in/d5_pocket_on_split.py --prefix clean-
  python -I -X utf8 pocket_ranking_in/d5_pocket_on_split.py --selftest

Khong dinh nghia lai gi: import c1_pocket_ranking.py, chi doi dung hai thu - ten file diem trong
c1.MODELS (them tien to) va thu muc ra (pocket_ranking_out/d5_<tien to>/, nen khong de file da co).
--selftest: tien to rong, tuc dung cac file da cong bo, phai dung lai GIONG TUNG BYTE bang chinh
c1_main_table_<date>.md dang nam o pocket_ranking_out/.
"""
import contextlib, importlib.util, io, pathlib, sys

ARGV = sys.argv
ROOT = pathlib.Path(ARGV[ARGV.index("--root") + 1] if "--root" in ARGV else "C:/jupyter/Luck/ATPbinding-botlz/boltz_e0")
HERE = pathlib.Path(__file__).resolve().parent


def run(prefix):
    spec = importlib.util.spec_from_file_location("c1", HERE / "c1_pocket_ranking.py")
    c1 = importlib.util.module_from_spec(spec)
    sys.argv = ["c1", "--root", str(ROOT)]          # c1 doc --root luc import
    spec.loader.exec_module(c1)
    published = c1.OUTD
    c1.MODELS = {k: [prefix + a for a in v] for k, v in c1.MODELS.items()}
    c1.OUTD = published / ("d5_" + (prefix.rstrip("-") or "selftest"))
    with contextlib.redirect_stdout(io.StringIO()):
        c1.main()
    date = c1.newest("c0_inputs_*.tsv").stem.replace("c0_inputs_", "")
    return c1.OUTD / f"c1_main_table_{date}.md", published / f"c1_main_table_{date}.md"


def selftest():
    new, old = run("")
    assert new != old and new.read_bytes() == old.read_bytes(), (new, old)
    print(f"selftest ok: dung lai giong tung byte {old.name} tu cac file diem da cong bo")


def main():
    prefix = ARGV[ARGV.index("--prefix") + 1]
    assert prefix in ("clean-", "gpuref-"), prefix
    new, _ = run(prefix)
    print(new.read_text(encoding="utf-8"))


if __name__ == "__main__":
    selftest() if "--selftest" in ARGV else main()
