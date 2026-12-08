"""Figure S5: the 16 mutant forms of AURKA in seed 2026 (Section 3.6): Jaccard index between the k highest scores of each form and of the wild type at k = 10, 20, 50, and the number
of residues of the second pocket among the 20 highest scores.  Values are parsed from results_s1/s1_case_report.txt (block 'Per mutant, seed 2026', condition C0) and the two reference
lines from the summary of results_experimental_structure/x2_aurka_mutants_report_2026-12-06.md (M: median over the 16 forms; S: median Jaccard between the wild types of different seeds).
--selftest: the medians of the 16 values equal M, the ranges equal those of Section 3.6 of manuscript.md.
  python -X utf8 figures_code/f05_s5_mutants.py --selftest
  python -X utf8 figures_code/f05_s5_mutants.py
"""
import argparse, pathlib, re, statistics, sys
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import f05_common as K  # noqa: E402
from f05_common import Fig, INK, GREY, PR  # noqa: E402

CASE = PR / "results_s1" / "s1_case_report.txt"
X2 = PR / "results_experimental_structure" / "x2_aurka_mutants_report_2026-12-06.md"
W, H = 1400, 960
KS = (10, 20, 50)


def load():
    forms = {}; on = False
    for ln in CASE.read_text(encoding="utf-8").splitlines():
        if ln.startswith("Per mutant, seed 2026"): on = True; continue
        if on:
            m = re.match(r"^\s+(\S+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+(\d+)\s+([\d.]+)\s+(\S)\s*$", ln)
            if m: forms[m[1]] = dict(J={10: float(m[2]), 20: float(m[3]), 50: float(m[4])}, hits=int(m[5]), marks=m[7])
            elif forms: break
    ref = {}
    for ln in X2.read_text(encoding="utf-8").splitlines():
        m = re.match(r"^\s*2026\s+(10|20|50)\s+([\d.]+)\s+([\d.]+)\s+PASS\s", ln)
        if m and int(m[1]) not in ref: ref[int(m[1])] = dict(M=float(m[2]), S=float(m[3]))
    return forms, ref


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
    m = K.MANU.read_text(encoding="utf-8")
    rg = lambda k: (min(d["J"][k] for d in forms.values()), max(d["J"][k] for d in forms.values()))
    assert [round(v, 2) for v in rg(10)] == [0.54, 1.0] and [round(v, 2) for v in rg(20)] == [0.82, 1.0] and [round(v, 2) for v in rg(50)] == [0.72, 0.92], (rg(10), rg(20), rg(50))
    assert "from 0.54 to 1.00 at k = 10" in m and "6 to 8 residues of the second pocket (7 for the wild type)" in m
    assert min(d["hits"] for d in forms.values()) == 6 and max(d["hits"] for d in forms.values()) == 8 and wt["hits"] == 7
    for k in KS: assert ("%.3f" % ref[k]["M"]) in m and ("%.3f" % ref[k]["S"]) in m
    txt = K.finish(f, W, H, "x", None, False)
    return f, txt, forms, ref


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true"); ap.add_argument("--force", action="store_true"); a = ap.parse_args()
    f, txt, forms, ref = check()
    if a.selftest: print("selftest OK: 16 forms, medians equal the declared M, ranges and hits equal Section 3.6 of manuscript.md, %d text items, smallest font %d px" % (len(f.sizes), min(f.sizes))); return
    prov = dict(figure="S5, 16 mutant forms of AURKA", script=pathlib.Path(__file__).name, inputs={"s1_case_report.txt": dict(path=K.rel(CASE), sha256=K.sha(CASE)), "x2_aurka_mutants_report_2026-12-06.md": dict(path=K.rel(X2), sha256=K.sha(X2)), "manuscript.md (read only)": dict(path=K.rel(K.MANU), sha256=K.sha(K.MANU))},
                notes=["seed 2026 is the reference; condition C0 (group G from the Boltz-2 apo structure of each form)", "the Jaccard index of a form is against the wild type of the same seed; the wild type is 1 by definition and is not drawn", "the dashed reference is the median Jaccard between wild types of different seeds, from the declared check of Section 3.6"])
    K.write(txt, W, H, "s5_aurka_mutants", prov, a.force)


if __name__ == "__main__":
    main()
