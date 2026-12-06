"""D11: density peaks (phu luc H) tren split theo domain. Quy tac viet truoc: pocket_ranking/10_rules_density_peaks_domain_2026-12-02.md.

CHAY TREN SERVER, chi dung CPU, canh c1, d7 va e2:
  cd C:/jupyter/Luck/ATPbinding-botlz/boltz_e0
  python -I -X utf8 pocket_ranking_in/d11_density_domain.py [--selftest]

Khong dinh nghia lai gi: run_all va counts cua d7_declared_checks.py, make_pockets_dp cua e2_density_peaks.py; chi thay c1.make_pockets
bang make_pockets_dp (doi dung mot thu: cach gom pocket). Ra: pocket_ranking_out/d11/d11_counts.tsv (cung cot voi d7_counts, variant H0)
--selftest: (1) density peaks tren split seq dung lai tung dong H density peaks cua e2_density_peaks_<date>.md;
            (2) single linkage tren split dom dung lai tung dong V0 split dom cua d7/d7_counts.tsv (kem khoang bootstrap).
"""
import importlib.util, pathlib, statistics, sys

ARGV = sys.argv
HERE = pathlib.Path(__file__).resolve().parent


def load(name, argv):
    spec = importlib.util.spec_from_file_location(name, HERE / f"{name}.py")
    m = importlib.util.module_from_spec(spec)
    sys.path.insert(0, str(HERE))
    old, sys.argv = sys.argv, argv
    try:
        spec.loader.exec_module(m)
    finally:
        sys.argv = old
    return m


ROOTARG = ["--root", ARGV[ARGV.index("--root") + 1]] if "--root" in ARGV else []
d7 = load("d7_declared_checks", ["d7"] + ROOTARG)
e2 = load("e2_density_peaks", ["e2"] + ROOTARG)
V0 = [("V0", 60, 0.25, "max")]


def with_dp(c1):
    c1.make_pockets = lambda sc, coords, nseed, link=c1.LINK: e2.make_pockets_dp(sc, coords, nseed, link)[0]
    return c1


def run(splits, dp):
    c1 = d7.load_c1()
    if dp:
        with_dp(c1)
    return c1, [r for r in d7.run_all(c1, V0, splits) if r[1] in ("Q", "DC")]


def selftest():
    # (1) density peaks, split seq, contra e2_density_peaks_<date>.md
    c1, got = run(d7.SPLITS[:1], True)
    date = c1.newest("c0_inputs_*.tsv").stem.replace("c0_inputs_", "")
    want = {}
    for line in (c1.OUTD / f"e2_density_peaks_{date}.md").read_text(encoding="utf-8").splitlines():
        c = [x.strip() for x in line.strip().strip("|").split("|")]
        if line.startswith("| ") and len(c) == 8 and c[1] == "H density peaks" and "[s" in c[0] and "Probe-only" not in c[0]:
            want[c[0]] = c[2:7]
    assert len(want) == 6 and len(got) == 6, (len(want), len(got))
    for v, method, split, seed, name, res in got:
        have = [c1.fmt(res, k) for k in c1.KS] + [f"{statistics.mean(res['n_cand']):.1f}"]
        assert want[name] == have, (name, have, want[name])
    # (2) single linkage, split dom, contra d7_counts.tsv
    c1, got2 = run(d7.SPLITS[2:], False)
    ref = [l for l in (c1.OUTD / "d7" / "d7_counts.tsv").read_text(encoding="utf-8").splitlines()[1:] if l.startswith("V0\t") and "\tdom\t" in l]
    mine = ["\t".join(map(str, [v, m, s, sd] + d7.counts(c1, res, False))) for v, m, s, sd, nm, res in got2]
    assert mine == ref and len(ref) == 6, (len(mine), len(ref), [x for x in mine if x not in ref][:2])
    print("selftest ok: density peaks seq dung lai 6 dong cua e2_density_peaks_%s.md; single linkage dom dung lai 6 dong V0 cua d7_counts.tsv" % date)


def main():
    c1, got = run(d7.SPLITS[:1] + d7.SPLITS[2:], True)
    rows = ["\t".join(d7.HEAD)]
    for v, method, split, seed, name, res in got:
        assert len(res["kinases"]) == 43 and sum(res["tot_ref"].values()) == 114
        rows.append("\t".join(map(str, ["H0", method, split, seed] + d7.counts(c1, res, False))))
    out = c1.OUTD / "d11"
    out.mkdir(parents=True, exist_ok=True)
    (out / "d11_counts.tsv").write_text("\n".join(rows) + "\n", encoding="utf-8", newline="\n")
    print("\n".join(rows))


if __name__ == "__main__":
    selftest() if "--selftest" in ARGV else main()
