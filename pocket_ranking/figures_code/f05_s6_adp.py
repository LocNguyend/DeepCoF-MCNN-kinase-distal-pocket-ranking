"""Figure S6: share of the footprint of the ADP that lies in the ATP core, in the 132 probe runs of the condition with ADP (Table S2), from results/d8_q_runs_2026-12-01.tsv.
Histogram with bins of 0.1; the thresholds 0.3, 0.5 and 0.7 and the median are drawn as lines.  --selftest: the counts at the three thresholds and the median equal
results/d8_summary_2026-12-01.txt and Table S2 of supplementary.md.
  python -X utf8 figures_code/f05_s6_adp.py --selftest
  python -X utf8 figures_code/f05_s6_adp.py
"""
import argparse, csv, pathlib, statistics, sys
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import f05_common as K  # noqa: E402
from f05_common import Fig, INK, GREY, PR  # noqa: E402

RUNS = PR / "results" / "d8_q_runs_2026-12-01.tsv"
SUMM = PR / "results" / "d8_summary_2026-12-01.txt"
SUPP = K.ROOT / "manuscript" / "supplementary.md"
W, H = 1400, 820
C_HI, C_LO = "#0072B2", "#E69F00"


def load():
    rows = [r for r in csv.DictReader(open(RUNS, encoding="utf-8"), delimiter="\t")]
    return [float(r["share"]) for r in rows if r["ok"] == "1"]


def build():
    sh = load(); f = Fig()
    X0, X1, Y0, Y1 = 150, 1340, 130, 600
    bins = [0] * 10
    for v in sh: bins[min(int(v * 10), 9)] += 1
    ymax = 80; sx = lambda v: X0 + v * (X1 - X0); sy = lambda c: Y1 - c / ymax * (Y1 - Y0)
    for t in range(0, ymax + 1, 20):
        f.line(X0, sy(t), X1, sy(t), "#d9dee5", 1.5); f.text(X0 - 14, sy(t) + 7, str(t), 20, False, "end", INK)
    f.line(X0, Y0, X0, Y1, INK, 2); f.line(X0, Y1, X1, Y1, INK, 2)
    f.text(46, (Y0 + Y1) / 2 + 60, "runs", 20, False, "middle", INK, rot=-90)
    bw = (X1 - X0) / 10
    for i, c in enumerate(bins):
        col = C_HI if i >= 5 else C_LO
        if c: f.rect(X0 + i * bw + 5, sy(c), bw - 10, Y1 - sy(c), fill=col, stroke="#ffffff", sw=1.5, rx=3)
        f.text(X0 + i * bw + bw / 2, sy(c) - 10, str(c), 20, True, "middle", INK)
        f.line(X0 + i * bw, Y1, X0 + i * bw, Y1 + 8, INK, 2); f.text(X0 + i * bw, Y1 + 34, "%.1f" % (i / 10), 20, False, "middle", INK)
    f.line(X1, Y1, X1, Y1 + 8, INK, 2); f.text(X1, Y1 + 34, "1.0", 20, False, "middle", INK)
    f.text((X0 + X1) / 2, Y1 + 72, "share of the footprint of the ADP that lies in the ATP core", 20, False, "middle", INK, maxw=900)
    med = statistics.median(sh)
    for t, lab in ((0.3, "0.3"), (0.5, "0.5"), (0.7, "0.7")):
        f.line(sx(t), Y0 - 6, sx(t), Y1, GREY, 2, dash="8 6")
        n = sum(v >= t for v in sh); f.text(sx(t), Y0 - 16, "≥ %s: %d of %d" % (lab, n, len(sh)), 20, False, "middle", INK, maxw=200)
    f.line(sx(med), Y0 - 6, sx(med), Y1, INK, 3)
    f.text(sx(med) - 10, Y0 - 16, "median %.2f" % med, 20, True, "end", INK, maxw=200)
    f.rect(X0, 718, 22, 22, fill=C_HI, rx=3); f.text(X0 + 34, 737, "ADP mostly in the ATP core (share ≥ 0.5)", 20, False, "start", INK, maxw=480)
    f.rect(X0 + 560, 718, 22, 22, fill=C_LO, rx=3); f.text(X0 + 594, 737, "share below 0.5", 20, False, "start", INK, maxw=300)
    return f, sh, bins, med


def check():
    f, sh, bins, med = build()
    s = SUMM.read_text(encoding="utf-8"); first = s.split("[43 kinases")[0]
    assert len(sh) == 132 and sum(bins) == 132
    for t, n in ((0.5, 124), (0.3, 126), (0.7, 108)):
        assert sum(v >= t for v in sh) == n, (t, sum(v >= t for v in sh)); assert "share >= %s: %d of 132" % (t, n) in first
    assert "median share %.3f" % med in first, med
    sup = SUPP.read_text(encoding="utf-8"); assert "| Probe runs, 44 proteins | 132 | 124 | 126 | 108 |" in sup
    txt = K.finish(f, W, H, "x", None, False)
    return f, txt, sh


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true"); ap.add_argument("--force", action="store_true"); a = ap.parse_args()
    f, txt, sh = check()
    if a.selftest: print("selftest OK: 132 runs, counts at 0.3, 0.5, 0.7 and the median equal d8_summary and Table S2, %d text items, smallest font %d px" % (len(f.sizes), min(f.sizes))); return
    prov = dict(figure="S6, ADP in the ATP core in the probe runs", script=pathlib.Path(__file__).name, inputs={"d8_q_runs_2026-12-01.tsv": dict(path=K.rel(RUNS), sha256=K.sha(RUNS)), "d8_summary_2026-12-01.txt": dict(path=K.rel(SUMM), sha256=K.sha(SUMM)), "supplementary.md (read only)": dict(path=K.rel(SUPP), sha256=K.sha(SUPP))},
                notes=["one run is one protein and one fragment (44 proteins, 3 fragments); the bars count runs, not proteins", "no value is typed in the script"])
    K.write(txt, W, H, "s6_adp_atp_core", prov, a.force)


if __name__ == "__main__":
    main()
