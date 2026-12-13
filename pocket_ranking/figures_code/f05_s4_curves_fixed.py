"""Figure S4 (2026-12-13): ROC (A) and precision-recall (B) curves on the scored residues of the 7 test kinases, six models of Table 4 and two published
methods.  Model curves are five-seed averages on a fixed grid, taken as they are from the file.  Colours as in manuscript/checks/s1_make_figure1.py.
Inputs: results_fixed/f1_curves_test_2026-12-13.tsv and f1_curves_test_summary_2026-12-13.tsv.
Output: figures_out/s4_curves_test_fixed.{svg,pdf,png} and _provenance.json.
  python -X utf8 figures_code/f05_s4_curves_fixed.py [--selftest] [--force]
"""
import argparse, csv, pathlib, sys
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import f05_common as K  # noqa: E402
from f05_common import Fig, INK, GREY, PR  # noqa: E402

CURVES = PR / "results_fixed" / "f1_curves_test_2026-12-13.tsv"
SUMMARY = PR / "results_fixed" / "f1_curves_test_summary_2026-12-13.tsv"
W, H = 1400, 980
BASE = 133 / 2829                       # share of positive residues of the 7 test kinases
# order of drawing: DeepCoF-MCNN last so that it lies on top
STYLE = (("P2Rank (published, probability)", "P2Rank (published)", "#6a3d9a", "14 7", 3), ("LBS-pLM (published)", "LBS-pLM (published)", "#0072b2", "14 7", 3),
         ("ESM2+MLP", "ESM2+MLP", "#7f7f7f", None, 3), ("ESM2+MCNN", "ESM2+MCNN", "#56b4e9", None, 3),
         ("ESM2+Geometry+MCNN", "ESM2+Geometry+MCNN", "#e69f00", None, 3), ("ESM2+Pairformer+MCNN", "ESM2+Pairformer+MCNN", "#009e73", None, 3),
         ("ESM2+Probe+MCNN", "ESM2+Probe+MCNN", "#cc79a7", None, 3), ("DeepCoF-MCNN", "DeepCoF-MCNN", "#d55e00", None, 5.5))


def load():
    pts = {}
    for r in csv.DictReader(open(CURVES, encoding="utf-8"), delimiter="\t"):
        pts.setdefault((r["model"], r["curve"]), []).append((float(r["x"]), float(r["y"])))
    area = {r["model"]: (float(r["auroc_mean"]), float(r["ap_mean"])) for r in csv.DictReader(open(SUMMARY, encoding="utf-8"), delimiter="\t")}
    return pts, area


def build():
    pts, area = load(); f = Fig()
    side, top = 540, 70
    for letter, kind, x0, xl, yl, title in (("A", "roc", 110, "False positive rate", "True positive rate", "ROC"),
                                            ("B", "pr", 790, "Recall", "Precision", "Precision–recall")):
        sx = lambda v: x0 + v * side
        sy = lambda v: top + (1 - v) * side
        f.text(x0 - 90, 40, letter, 30, True, "start", INK); f.text(x0 + side / 2, 40, title, 24, True, "middle", INK, maxw=side)
        for t in (0, 0.2, 0.4, 0.6, 0.8, 1.0):
            f.line(x0, sy(t), x0 + side, sy(t), "#e3e3e3", 1.5); f.line(sx(t), top, sx(t), top + side, "#e3e3e3", 1.5)
            f.text(x0 - 12, sy(t) + 7, "%.1f" % t, 20, False, "end", INK)
            f.text(sx(t), top + side + 30, "%.1f" % t, 20, False, "middle", INK)
        f.line(x0, top + side, x0 + side, top + side, INK, 2); f.line(x0, top, x0, top + side, INK, 2)
        f.text(x0 + side / 2, top + side + 66, xl, 22, False, "middle", INK, maxw=side)
        f.add('<text x="%s" y="%s" font-size="22" text-anchor="middle" fill="%s" transform="rotate(-90 %s %s)">%s</text>' % (x0 - 66, top + side / 2, INK, x0 - 66, top + side / 2, yl))
        if kind == "roc": f.line(sx(0), sy(0), sx(1), sy(1), INK, 2, dash="3 6")
        else: f.line(sx(0), sy(BASE), sx(1), sy(BASE), INK, 2, dash="3 6")
        for key, _, col, dash, sw in STYLE:
            v = pts[(key, kind)]
            if kind == "roc":
                d = "M" + " L".join("%.1f %.1f" % (sx(x), sy(y)) for x, y in v)
            else:            # steps: each recall interval carries the precision of its right end; nothing is drawn left of the first grid point
                d = "M%.1f %.1f" % (sx(v[0][0]), sy(v[0][1]))
                for (xa, _ya), (xb, yb) in zip(v, v[1:]): d += " L%.1f %.1f L%.1f %.1f" % (sx(xa), sy(yb), sx(xb), sy(yb))
            f.path(d, stroke=col, sw=sw, dash=dash)
    for i, (key, name, col, dash, sw) in enumerate(reversed(STYLE)):
        x, y = 40 + (i // 4) * 690, 752 + (i % 4) * 44
        f.line(x, y - 7, x + 54, y - 7, col, max(sw, 4), dash=dash)
        f.text(x + 68, y, "%s  (AUROC %.4f, AUPR %.4f)" % ((name,) + area[key]), 20, key == "DeepCoF-MCNN", "start", INK, maxw=610)
    f.line(40, 752 + 4 * 44 - 7, 94, 752 + 4 * 44 - 7, INK, 2, dash="3 6")
    f.text(108, 752 + 4 * 44, "random: diagonal (ROC), precision %.3f (133 of 2,829 residues)" % BASE, 20, False, "start", GREY, maxw=800)
    return f, pts, area


def check():
    f, pts, area = build()
    assert len(pts) == 16 and len(area) == 8
    for (m, c), v in pts.items():
        assert len(v) == {"roc": 20, "pr": 18}[c] and all(0 <= x <= 1 and 0 <= y <= 1 for x, y in v) and [x for x, _ in v] == sorted(x for x, _ in v), (m, c)
    md = (PR.parent / "manuscript" / "supplementary_fixed_split.md").read_text(encoding="utf-8")        # the caption's areas are the legend's areas
    for name in ("DeepCoF-MCNN", "ESM2+Probe+MCNN", "ESM2+Pairformer+MCNN", "LBS-pLM (published)", "P2Rank (published, probability)"):
        assert "%.4f and %.4f" % area[name] in md, name
    return f, K.finish(f, W, H, "x", None, False)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true"); ap.add_argument("--force", action="store_true"); a = ap.parse_args()
    f, txt = check()
    if a.selftest: print("selftest OK: 16 curves, areas equal the caption, %d text items, smallest font %d px" % (len(f.sizes), min(f.sizes))); return
    prov = dict(figure="S4, ROC and PR curves on the 7 test kinases", script=pathlib.Path(__file__).name,
                inputs={p.name: dict(path=K.rel(p), sha256=K.sha(p)) for p in (CURVES, SUMMARY)},
                notes=["model curves are five-seed averages on the grid of the file; published methods are one run", "PR drawn as steps, from the first recall grid point (0.005)"])
    K.write(txt, W, H, "s4_curves_test_fixed", prov, a.force)


if __name__ == "__main__":
    main()
