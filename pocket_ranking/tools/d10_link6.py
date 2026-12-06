"""D10: lien ket 6 A voi c1 da thi hanh P6 (phan G2 cua phu luc G; ban chay truoc P6 cua e1 khong dung duoc).

CHAY TREN SERVER, chi dung CPU, canh c1 va d7:
  cd C:/jupyter/Luck/ATPbinding-botlz/boltz_e0
  python -I -X utf8 pocket_ranking_in/d10_link6.py [--selftest]

Dung lai run_all va counts cua d7_declared_checks.py; chi bao c1.make_pockets bang functools.partial(link=...).
Doi dung mot thu so voi quy tac chinh: link 8,0 -> 6,0. Ra: pocket_ranking_out/d10/d10_counts.tsv (cung cot voi d7_counts).
--selftest: link 8,0 phai dung lai tung dong V0 cua pocket_ranking_out/d7/d7_counts.tsv.
"""
import functools, importlib.util, pathlib, sys

ARGV = sys.argv
HERE = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("d7", HERE / "d7_declared_checks.py")
d7 = importlib.util.module_from_spec(spec)
sys.argv = ["d7"]
spec.loader.exec_module(d7)
sys.argv = ARGV


def rows(link, name):
    c1 = d7.load_c1()
    c1.make_pockets = functools.partial(c1.make_pockets, link=link)
    out = []
    for v, method, split, seed, nm, res in d7.run_all(c1, [(name, 60, 0.25, "max")], d7.SPLITS):
        out.append("\t".join(map(str, [v, method, split, seed] + d7.counts(c1, res, seed == "-"))))
    return c1, out


def selftest():
    c1, got = rows(8.0, "V0")
    want = [l for l in (c1.OUTD / "d7" / "d7_counts.tsv").read_text(encoding="utf-8").splitlines()[1:] if l.startswith("V0\t")]
    assert got == want, (len(got), len(want), [g for g in got if g not in want][:2])
    print(f"selftest ok: link 8,0 dung lai {len(got)} dong V0 cua d7_counts.tsv (kem khoang bootstrap)")


def main():
    c1, got = rows(6.0, "V6")
    out = c1.OUTD / "d10"
    out.mkdir(parents=True, exist_ok=True)
    (out / "d10_counts.tsv").write_text("\n".join(["\t".join(d7.HEAD)] + got) + "\n", encoding="utf-8", newline="\n")
    print("\n".join(got))


if __name__ == "__main__":
    selftest() if "--selftest" in ARGV else main()
