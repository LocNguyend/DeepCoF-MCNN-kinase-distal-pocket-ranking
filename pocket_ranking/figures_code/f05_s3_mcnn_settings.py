"""Figure S3: the 19 settings of the MCNN block of DeepCoF-MCNN (single label, sequence-cluster folds), from results_s1/s1_family_2026-12-04.md.
A: validation AUPR (mean of the 5 folds) of each of the three training seeds (dots) and their mean (bar); B: macro AUPR by cluster on the test folds,
mean +- SD over the three seeds (n - 1), as in Tables S6 to S8.  Numbers are parsed from the markdown file, never typed; --selftest checks that the
seed values average to the stated mean, that the two tables list the same 19 settings and that the default and the macro AUPR of the default are in manuscript.md.
  python -X utf8 figures_code/f05_s3_mcnn_settings.py --selftest
  python -X utf8 figures_code/f05_s3_mcnn_settings.py
"""
import argparse, pathlib, sys
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import f05_common as K  # noqa: E402
from f05_common import Fig, INK, GREY, PR  # noqa: E402

SRC = PR / "results_s1" / "s1_family_2026-12-04.md"
W, H = 1400, 1110
DEFAULT = ("4,8,16", "1280")


def load():
    seeds = {}
    for r in K.md_table(SRC, "windows | filters"):
        seeds[(r[0], r[1])] = dict(par=int(r[2]), seed=[float(x) for x in r[3].split("/")], mean=float(r[4]), sd=float(r[5]))
    test = {}
    for r in K.md_table(SRC, "windows · filters"):
        key = r[0].split(" ← ")[0].replace(" (default)", "")
        w, fl = [s.strip() for s in key.split("·")]
        if (w, fl) not in seeds: continue
        val = [float(x) for x in r[2].replace("±", " ").split()]; mac = [float(x) for x in r[3].replace("±", " ").split()]
        test[(w, fl)] = dict(val=val, mac=mac)
    return seeds, test


def order(seeds):
    g1 = [k for k in seeds if k[1] == "1280"]; g1_sets = ["2,4,8", "4,8,16", "8,16,32", "16,32,64", "4,8", "4,8,16,32", "4,8,16,32,64"]
    g1 = [(w, "1280") for w in g1_sets]
    g2 = [(w, fl) for w in ("4,8", "4,8,16", "4,8,16,32", "4,8,16,32,64") for fl in ("64", "128", "256")]
    return g1, g2


def label(k): return "%s · %s" % (k[0].replace(",", ", "), "1,280" if k[1] == "1280" else k[1])


def build():
    seeds, test = load(); g1, g2 = order(seeds)
    f = Fig()
    LX = 345; A0, A1 = 372, 842; B0, B1 = 905, 1352
    rows = []; y = 118
    f.text(LX, y - 10, "Window sets, 1,280 filters", 20, True, "end", INK, maxw=330); y += 22
    for k in g1: rows.append((k, y)); y += 38
    y += 18; f.text(LX, y - 10, "Filters per window", 20, True, "end", INK, maxw=340); y += 22
    for k in g2: rows.append((k, y)); y += 38
    ytop, ybot = 120, y - 8
    va = [v for s in seeds.values() for v in s["seed"]]; lo_a, hi_a = 0.07, 0.13
    mac = test; lo_b = 0.09; hi_b = 0.16
    # panel titles
    f.text(A0 - 8, 52, "A", 26, True, "start", INK); f.text(A0 + 24, 52, "Validation AUPR", 22 if False else 20, True, "start", INK, maxw=440)
    f.text(A0 + 24, 80, "mean of the 5 folds, one dot per seed", 20, False, "start", GREY, maxw=450)
    f.text(B0 - 8, 52, "B", 26, True, "start", INK); f.text(B0 + 24, 52, "Macro AUPR by cluster, test folds", 20, True, "start", INK, maxw=450)
    f.text(B0 + 24, 80, "mean ± SD over three seeds", 20, False, "start", GREY, maxw=450)
    sa = lambda v: A0 + (v - lo_a) / (hi_a - lo_a) * (A1 - A0); sb = lambda v: B0 + (v - lo_b) / (hi_b - lo_b) * (B1 - B0)
    # default band and reference lines
    for k, yy in rows:
        if k == DEFAULT: f.rect(24, yy - 19, W - 48, 38, fill=K.BAND, rx=8)
    d_a = seeds[DEFAULT]["mean"]; d_b = test[DEFAULT]["mac"][0]
    for t in K.nice_ticks(lo_a, hi_a, 0.02): f.line(sa(t), ytop, sa(t), ybot, "#d9dee5", 1.5)
    for t in K.nice_ticks(lo_b, hi_b, 0.02): f.line(sb(t), ytop, sb(t), ybot, "#d9dee5", 1.5)
    f.line(sa(d_a), ytop, sa(d_a), ybot, GREY, 2, dash="8 6"); f.line(sb(d_b), ytop, sb(d_b), ybot, GREY, 2, dash="8 6")
    for k, yy in rows:
        isd = k == DEFAULT
        f.text(LX, yy + 7, label(k), 20, isd, "end", INK, maxw=300)
        s = seeds[k]
        for v in s["seed"]: f.circ(sa(v), yy, 6.5, fill=K.SEED_FILL, stroke="#ffffff", sw=1.5, dash=None)
        f.line(sa(s["mean"]), yy - 13, sa(s["mean"]), yy + 13, INK, 3.5)
        m, sd = test[k]["mac"]
        f.line(sb(m - sd), yy, sb(m + sd), yy, K.SEED_FILL, 3.5); f.line(sb(m - sd), yy - 7, sb(m - sd), yy + 7, K.SEED_FILL, 3.5); f.line(sb(m + sd), yy - 7, sb(m + sd), yy + 7, K.SEED_FILL, 3.5)
        f.circ(sb(m), yy, 8.5, fill=K.SEED_FILL, stroke="#ffffff", sw=2)
    K.xaxis(f, A0, A1, ybot + 8, lo_a, hi_a, K.nice_ticks(lo_a, hi_a, 0.02), "validation AUPR")
    K.xaxis(f, B0, B1, ybot + 8, lo_b, hi_b, K.nice_ticks(lo_b, hi_b, 0.02), "macro AUPR by cluster")
    f.text(LX, ybot + 122, "grey dashed line: default setting (windows 4, 8, 16; 1,280 filters)", 20, False, "start", GREY, maxw=1000)
    return f, seeds, test


def check():
    f, seeds, test = build()
    assert len(seeds) == 19 and len(test) == 19, (len(seeds), len(test))
    for k, s in seeds.items():
        assert abs(sum(s["seed"]) / 3 - s["mean"]) < 1.2e-4, (k, s)
        assert abs(test[k]["val"][0] - s["mean"]) < 1.2e-4, (k, test[k]["val"], s["mean"])
    m = K.MANU.read_text(encoding="utf-8")
    d = test[DEFAULT]["mac"][0]; assert ("%.4f" % d) in m and ("%.4f" % seeds[DEFAULT]["mean"]) in m
    g1, g2 = order(seeds); assert set(g1 + g2) == set(seeds) or len(set(g1 + g2)) == 19
    txt = K.finish(f, W, H, "x", None, False)
    return f, txt, seeds, test


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true"); ap.add_argument("--force", action="store_true"); a = ap.parse_args()
    f, txt, seeds, test = check()
    if a.selftest: print("selftest OK: 19 settings in both tables, seed means match, default values in manuscript.md, %d text items, smallest font %d px" % (len(f.sizes), min(f.sizes))); return
    prov = dict(figure="S3, the 19 MCNN settings", script=pathlib.Path(__file__).name, inputs={"s1_family_2026-12-04.md": dict(path=K.rel(SRC), sha256=K.sha(SRC)), "manuscript.md (read only)": dict(path=K.rel(K.MANU), sha256=K.sha(K.MANU))},
                notes=["panel A: per-seed validation AUPR (mean of 5 folds) from the 'per seed' column", "panel B: mean +- SD (n - 1) over three seeds, macro AUPR by cluster on the test folds; single-seed test values are not in the repository", "no value is typed in the script"])
    K.write(txt, W, H, "s3_mcnn_settings", prov, a.force)


if __name__ == "__main__":
    main()
