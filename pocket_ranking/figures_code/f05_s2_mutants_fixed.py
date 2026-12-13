"""Figure S2 for the fixed split (2026-12-13): the 16 mutant forms of AURKA in seed 2026, the drawing of f05_s5_mutants with the new values.
Inputs: results_fixed/f1_aurka_mutants_jaccard_2026-12-13.tsv (per form) and results_fixed/f1_case_aurka_2026-12-09.md (medians M and S).
  python -X utf8 figures_code/f05_s2_mutants_fixed.py [--selftest] [--force]
"""
import argparse, csv, pathlib, re, statistics, sys
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import f05_common as K  # noqa: E402
from f05_common import Fig, INK, GREY, PR  # noqa: E402

CASE = PR / "results_fixed" / "f1_case_aurka_2026-12-09.md"
TSV = PR / "results_fixed" / "f1_aurka_mutants_jaccard_2026-12-13.tsv"
W, H = 1400, 960
KS = (10, 20, 50)


def load():
    forms = {r["mutant"]: dict(J={k: float(r["J%d" % k]) for k in KS}, hits=int(r["hits20_pocket2"]), marks=r["marks"])
             for r in csv.DictReader(open(TSV, encoding="utf-8"), delimiter="\t")}
    m = re.search(r"M = ([\d,./ ]+?) ở k = 10 / 15 / 20 / 30 / 50; S = ([\d,./ ]+?)\.", CASE.read_text(encoding="utf-8"))
    M, S = ([float(v.replace(",", ".")) for v in m[i].split("/")] for i in (1, 2))
    return forms, {k: dict(M=M[i], S=S[i]) for k, i in ((10, 0), (20, 2), (50, 4))}


def short(n): return "K124A+…+E336D (7 substitutions)" if n.count("+") >= 6 else n


def build():
    forms, ref = load(); wt = forms.pop("WT"); names = sorted(forms)
    f = Fig(); LX = 395; P = {10: (430, 650), 20: (715, 935), 50: (1000, 1220)}; HX = 1320
    top = 168; RH = 38; ybot = top + len(names) * RH
    for k, (x0, x1) in P.items():
        f.text((x0 + x1) / 2, 62, "k = %d" % k, 20, True, "middle", INK); f.text((x0 + x1) / 2, 92, "highest scores", 20, False, "middle", GREY, maxw=240)
    f.text(HX, 62, "Pocket 2", 20, True, "middle", INK, maxw=140); f.text(HX, 92, "in top 20", 20, False, "middle", GREY, maxw=140)
    for i, n in enumerate(names):
        y = top + i * RH + RH / 2
        if i % 2 == 0: f.rect(24, y - RH / 2, W - 48, RH, fill="#f4f6f9", rx=6)
    sx = {}
    for k, (x0, x1) in P.items():
        lo, hi = 0.4, 1.0; sx[k] = lambda v, x0=x0, x1=x1: x0 + (v - lo) / (hi - lo) * (x1 - x0)
        for t in (0.4, 0.6, 0.8, 1.0): f.line(sx[k](t), top, sx[k](t), ybot, "#d9dee5", 1.5)
        f.line(sx[k](ref[k]["S"]), top, sx[k](ref[k]["S"]), ybot, GREY, 2.5, dash="8 6")
        f.line(sx[k](ref[k]["M"]), top, sx[k](ref[k]["M"]), ybot, INK, 2.5)
        K.xaxis(f, x0, x1, ybot + 6, lo, hi, (0.4, 0.6, 0.8, 1.0), None, fmt="%.1f")
        f.text((x0 + x1) / 2, ybot + 62, "Jaccard with wild type", 20, False, "middle", INK, maxw=240)
    for i, n in enumerate(names):
        y = top + i * RH + RH / 2; d = forms[n]
        f.text(LX, y + 7, short(n), 20, d["marks"] == "T", "end", INK, maxw=372)
        for k in KS: f.circ(sx[k](d["J"][k]), y, 8.5, fill=K.SEED_FILL, stroke="#ffffff", sw=2)
        f.text(HX, y + 7, str(d["hits"]), 20, False, "middle", INK)
    f.text(HX, ybot + 36, "wild type: %d" % wt["hits"], 20, False, "middle", GREY, maxw=150)
    ly = ybot + 108
    f.line(30, ly, 72, ly, INK, 2.5); f.text(86, ly + 7, "median of the 16 forms (%s)" % ", ".join("%.3f" % ref[k]["M"] for k in KS), 20, False, "start", INK, maxw=600)
    f.line(30, ly + 38, 72, ly + 38, GREY, 2.5, dash="8 6"); f.text(86, ly + 45, "median, wild types of different seeds (%s)" % ", ".join("%.3f" % ref[k]["S"] for k in KS), 20, False, "start", INK, maxw=700)
    return f, forms, wt, ref


def check():
    f, forms, wt, ref = build()
    assert len(forms) == 16
    for k in KS: assert abs(statistics.median(d["J"][k] for d in forms.values()) - ref[k]["M"]) < 0.006, (k, statistics.median(d["J"][k] for d in forms.values()), ref[k]["M"])
    rg = lambda k: (min(d["J"][k] for d in forms.values()), max(d["J"][k] for d in forms.values()))
    assert [rg(k) for k in KS] == [(0.54, 0.82), (0.67, 0.90), (0.75, 0.92)], [rg(k) for k in KS]          # Section 3.6 of the fixed-split manuscript
    assert {d["hits"] for d in forms.values()} == {6, 7} and wt["hits"] == 6
    txt = K.finish(f, W, H, "x", None, False)
    return f, txt, forms, ref


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true"); ap.add_argument("--force", action="store_true"); a = ap.parse_args()
    f, txt, forms, ref = check()
    if a.selftest: print("selftest OK: 16 forms, medians, ranges and hits equal Section 3.6, %d text items, smallest font %d px" % (len(f.sizes), min(f.sizes))); return
    prov = dict(figure="S2, 16 mutant forms of AURKA, fixed split", script=pathlib.Path(__file__).name,
                inputs={p.name: dict(path=K.rel(p), sha256=K.sha(p)) for p in (TSV, CASE)},
                notes=["seed 2026 of the fixed split", "the wild type is 1 by definition and is not drawn", "dashed line: median Jaccard between wild types of different seeds"])
    K.write(txt, W, H, "s2_aurka_mutants_fixed", prov, a.force)


if __name__ == "__main__":
    main()
