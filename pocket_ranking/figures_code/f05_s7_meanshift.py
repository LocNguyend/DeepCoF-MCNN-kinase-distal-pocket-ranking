"""Figure S7: sensitivity of the pocket candidates to the width sigma of mean-shift (3 to 6 A) and to hard assignment or tau = 0.3 (Table S5): Top-3 and Top-10 hit rate of
DeepCoF-MCNN and ESM2+Probe+MCNN on the 43 kinases (mean over three training seeds, sequence-cluster split).  Values are parsed from results_meanshift/x3_s1_report_2026-12-06.md;
--selftest checks that they equal Table S5 of manuscript/supplementary.md and that the main cell (sigma 4 A, tau 0.3) equals the values in the text of manuscript.md.
The density-peaks column of the report is not drawn (the manuscript uses mean-shift).  Colour is the hue of the model, darker for higher; the scale is the same in both panels.
  python -X utf8 figures_code/f05_s7_meanshift.py --selftest
  python -X utf8 figures_code/f05_s7_meanshift.py
"""
import argparse, pathlib, sys
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import f05_common as K  # noqa: E402
from f05_common import Fig, INK, GREY, PR  # noqa: E402

REP = PR / "results_meanshift" / "x3_s1_report_2026-12-06.md"
SUPP = K.ROOT / "manuscript" / "supplementary.md"
W, H = 1400, 720
MODELS = (("DeepCoF-MCNN", (213, 94, 0)), ("ESM2+Probe+MCNN", (204, 121, 167)))
HI = 0.45


def load():
    out = {}
    on = False
    for ln in REP.read_text(encoding="utf-8").splitlines():
        if ln.startswith("## Lưới độ nhạy"): on = True; continue
        if on and ln.startswith("| DeepCoF") or on and ln.startswith("| ESM2"):
            c = [x.strip().strip("*") for x in ln.strip().strip("|").split("|")]
            out[c[0]] = [float(x.replace(",", ".")) for x in c[2:]]   # drop the density-peaks column
        elif on and ln.startswith("## "): break
    return out


def supp():
    out = {}
    for r in K.md_table(SUPP, " | σ = 3 Å, hard"): out[r[0]] = [float(x) for x in r[1:]]
    return out


def lum(rgb): return (0.2126 * rgb[0] + 0.7152 * rgb[1] + 0.0722 * rgb[2]) / 255


def build():
    D = load(); f = Fig()
    LX, X0, CW, RH = 330, 350, 120, 70
    cols = [(s, a) for s in (3, 4, 5, 6) for a in ("hard", "τ = 0.3")]
    for i in range(4):
        cx = X0 + i * 2 * CW + CW
        f.text(cx, 56, "σ = %d Å" % (3 + i), 20, True, "middle", INK); f.line(X0 + i * 2 * CW + 6, 72, X0 + (i + 1) * 2 * CW - 6, 72, INK, 2)
    for j, (s, a) in enumerate(cols): f.text(X0 + j * CW + CW / 2, 104, a, 20, False, "middle", GREY, maxw=CW)
    panels = (("A", "Top-3", 150, "Top-3"), ("B", "Top-10", 390, "Top-10"))
    for letter, title, y0, key in panels:
        f.text(30, y0 + 6, letter, 26, True, "start", INK); f.text(70, y0 + 6, "%s hit rate" % title, 20, True, "start", INK, maxw=300)
        for r, (name, base) in enumerate(MODELS):
            y = y0 + 34 + r * RH
            f.text(LX, y + RH / 2 + 7 - 4, name, 20, False, "end", INK, maxw=290)
            vals = D["%s %s" % (name, key)]
            for j, v in enumerate(vals):
                t = max(0, min(1, v / HI)); rgb = tuple(int(255 - (255 - c) * t) for c in base)
                f.rect(X0 + j * CW + 2, y, CW - 4, RH - 6, fill="#%02x%02x%02x" % rgb, stroke="#c9d1da", sw=1.5, rx=5)
                f.text(X0 + j * CW + CW / 2, y + RH / 2 + 4, "%.3f" % v, 20, False, "middle", "#ffffff" if lum(rgb) < 0.55 else INK, maxw=CW)
        # main cell: sigma 4, tau 0.3 = column 3
        f.rect(X0 + 3 * CW - 1, y0 + 34 - 3, CW + 2, 2 * RH - 6 + 6 + 6, fill="none", stroke=INK, sw=4, rx=8)
    # scale bars
    yb = 600
    for r, (name, base) in enumerate(MODELS):
        x = X0 + r * 480
        for k in range(10):
            t = (k + 0.5) / 10; f.rect(x + k * 28, yb, 28, 26, fill="#%02x%02x%02x" % tuple(int(255 - (255 - c) * t) for c in base), stroke="none")
        f.text(x - 10, yb + 21, "0", 20, False, "end", INK); f.text(x + 290, yb + 21, "%.2f" % HI, 20, False, "start", INK)
        f.text(x + 150, yb + 60, name, 20, False, "middle", INK, maxw=280)
    f.text(30, 690, "framed: the setting of the analysis (σ = 4 Å, τ = 0.3)", 20, False, "start", GREY, maxw=700)
    return f, D


def check():
    f, D = build(); S = supp()
    assert len(D) == 4 and set(D) == set(S), (set(D), set(S))
    for k in D:
        assert len(D[k]) == 8 and all(abs(a - b) < 1e-9 for a, b in zip(D[k], S[k])), (k, D[k], S[k])
    m = K.MANU.read_text(encoding="utf-8")
    for k in D: assert "%.3f" % D[k][3] in (m + SUPP.read_text(encoding="utf-8")), (k, D[k][3])
    txt = K.finish(f, W, H, "x", None, False)
    return f, txt, D


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true"); ap.add_argument("--force", action="store_true"); a = ap.parse_args()
    f, txt, D = check()
    if a.selftest: print("selftest OK: 32 values equal Table S5 of supplementary.md, main cells found in the manuscript text, %d text items, smallest font %d px" % (len(f.sizes), min(f.sizes))); return
    prov = dict(figure="S7, sensitivity of mean-shift to sigma and tau", script=pathlib.Path(__file__).name, inputs={"x3_s1_report_2026-12-06.md": dict(path=K.rel(REP), sha256=K.sha(REP)), "supplementary.md (read only)": dict(path=K.rel(SUPP), sha256=K.sha(SUPP)), "manuscript.md (read only)": dict(path=K.rel(K.MANU), sha256=K.sha(K.MANU))},
                notes=["mean over three training seeds, 43 kinases, 114 reference pockets, sequence-cluster split", "the density-peaks column of the report is not drawn", "colour scale 0 to 0.45 is the same in both panels; hue is the model hue"])
    K.write(txt, W, H, "s7_meanshift_sensitivity", prov, a.force)


if __name__ == "__main__":
    main()
