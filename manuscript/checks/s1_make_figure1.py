"""Figure 1 of the manuscript (ROC curve in panel A, precision-recall curve in panel B) of DeepCoF-MCNN, ESM2+Probe+MCNN, LBS-pLM and P2Rank on the 44 proteins
of the single label (18,683 residues, 984 positives), from pocket_ranking/results_s1/s1_curves_single_label.json (made on the server by
pocket_ranking/tools/s1_curves_single_label.py; sha256 in pocket_ranking/s1_data/s1_server_manifest_2026-12-04.tsv). Same drawing code as make_figures.py (copied
lines 9-72), a curve of a model with three seeds is the mean of its three curves at the same grid points, the dashed grey line is the random level.
  python -X utf8 checks/s1_make_figure1.py             draws figures/figure1_curves_44.svg and .png (Edge headless)
  python -X utf8 checks/s1_make_figure1.py --selftest  checks the file (44 proteins, 18683 residues, 984 positives, 20 ROC and 18 PR points per model) and the SVG"""
import json, pathlib, subprocess

MS = pathlib.Path(__file__).resolve().parent.parent
RES = MS.parent / "pocket_ranking" / "results_s1"
OUT = MS / "figures"; OUT.mkdir(exist_ok=True)
D = json.loads((RES / "s1_curves_single_label.json").read_text(encoding="utf-8"))
FPR, REC = D["fpr"], D["recall"]
COL = {"ESM2+MLP": "#7f7f7f", "ESM2+MCNN": "#56b4e9", "ESM2+Pairformer+MCNN": "#009e73", "ESM2+Geometry+MCNN": "#e69f00", "ESM2+Probe+MCNN": "#cc79a7", "DeepCoF-MCNN": "#d55e00",
       "LBS-pLM": "#0072b2", "P2Rank": "#6a3d9a"}
FONT = 'font-family="Arial, Helvetica, sans-serif"'
W, H, PW, PH = 1120, 600, 390, 360
PX = [70, 640]; PY = 40
DEFAULT = "4,8,16 \u00b7 1280"


def esc(s): return s.replace("&", "&amp;").replace("<", "&lt;")


def panel(ax, xs, curves, ymax, xlabel, ylabel, letter, ref):
    x0, y0 = PX[ax], PY
    sx = lambda v: x0 + v * PW
    sy = lambda v: y0 + PH - v / ymax * PH
    o = [f'<text x="{x0 - 52}" y="{y0 - 14}" {FONT} font-size="18" font-weight="bold">{letter}</text>']
    step = 0.1 if ymax <= 0.4 else 0.2
    t = 0.0
    while t <= ymax + 1e-9:
        o.append(f'<line x1="{x0}" y1="{sy(t):.1f}" x2="{x0 + PW}" y2="{sy(t):.1f}" stroke="#e6e6e6"/><text x="{x0 - 8}" y="{sy(t) + 4:.1f}" {FONT} font-size="12" text-anchor="end">{t:.1f}</text>')
        t += step
    for t in (0, 0.2, 0.4, 0.6, 0.8, 1.0):
        o.append(f'<line x1="{sx(t):.1f}" y1="{y0}" x2="{sx(t):.1f}" y2="{y0 + PH}" stroke="#e6e6e6"/><text x="{sx(t):.1f}" y="{y0 + PH + 18}" {FONT} font-size="12" text-anchor="middle">{t:.1f}</text>')
    o.append(f'<rect x="{x0}" y="{y0}" width="{PW}" height="{PH}" fill="none" stroke="#333"/>')
    o.append(f'<text x="{x0 + PW / 2}" y="{y0 + PH + 42}" {FONT} font-size="14" text-anchor="middle">{xlabel}</text>')
    o.append(f'<text transform="translate({x0 - 46},{y0 + PH / 2}) rotate(-90)" {FONT} font-size="14" text-anchor="middle">{ylabel}</text>')
    if ref[0] == "diag":
        o.append(f'<line x1="{sx(0)}" y1="{sy(0):.1f}" x2="{sx(1)}" y2="{sy(1):.1f}" stroke="#555" stroke-dasharray="5 4"/>')
    else:
        o.append(f'<line x1="{sx(0)}" y1="{sy(ref[1]):.1f}" x2="{sx(1)}" y2="{sy(ref[1]):.1f}" stroke="#555" stroke-dasharray="5 4"/>')
    for name, ys, style in curves:
        pts = " ".join(f"{sx(x):.1f},{sy(min(y, ymax)):.1f}" for x, y in zip(xs, ys))
        da = f' stroke-dasharray="{style["dash"]}"' if style.get("dash") else ""
        o.append(f'<polyline points="{pts}" fill="none" stroke="{style["color"]}" stroke-width="{style["w"]}" stroke-opacity="{style.get("op", 1)}"{da} stroke-linejoin="round"/>')
    return "\n".join(o)


def figure(fname, entries, pos_rate, ncol=3, extra=()):
    """entries: (name, roc, pr, style, in_legend, legend_label); extra: (style, label) drawn in the legend only."""
    top = max(max(e[2]) for e in entries)
    ymax = (int(top * 10) + 1) / 10 if top > 0.1 else 0.2
    roc = [(e[0], e[1], e[3]) for e in entries]; pr = [(e[0], e[2], e[3]) for e in entries]
    body = [panel(0, FPR, roc, 1.0, "False-positive rate", "True-positive rate", "A", ("diag",)),
            panel(1, REC, pr, ymax, "Recall", "Precision", "B", ("hline", pos_rate))]
    leg = [(e[3], e[5]) for e in entries if e[4]] + list(extra) + [(dict(color="#555", w=1.4, dash="5 4"), "Random level")]
    lx, ly = 70, PY + PH + 70
    colw = (W - 140) / ncol
    for i, (st, lab) in enumerate(leg):
        x = lx + (i % ncol) * colw; y = ly + (i // ncol) * 22
        da = f' stroke-dasharray="{st["dash"]}"' if st.get("dash") else ""
        body.append(f'<line x1="{x}" y1="{y}" x2="{x + 28}" y2="{y}" stroke="{st["color"]}" stroke-width="{max(st["w"], 2.2)}"{da}/>'
                    f'<text x="{x + 36}" y="{y + 4}" {FONT} font-size="13">{esc(lab)}</text>')
    svg = f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}"><rect width="{W}" height="{H}" fill="white"/>\n' + "\n".join(body) + "\n</svg>\n"
    (OUT / f"{fname}.svg").write_text(svg, encoding="utf-8")


S = lambda c, w=2.2, **k: dict(color=c, w=w, **k)

e5 = [(m, D["models"][m]["roc"], D["models"][m]["pr"], S(COL[m], 3.2 if m == "DeepCoF-MCNN" else 2.4), True, m + (" (published)" if m in ("LBS-pLM", "P2Rank") else ""))
      for m in ("DeepCoF-MCNN", "ESM2+Probe+MCNN", "LBS-pLM", "P2Rank")]


def selftest():
    assert (D["proteins"], D["residues"], D["positives"]) == (44, 18683, 984) and len(FPR) == 20 and len(REC) == 18
    assert all(len(m["roc"]) == 20 and len(m["pr"]) == 18 for m in D["models"].values()) and list(D["models"]) == ["DeepCoF-MCNN", "ESM2+Probe+MCNN", "LBS-pLM", "P2Rank"]
    assert abs(D["models"]["DeepCoF-MCNN"]["roc"][-1] - 1.0) < 1e-9 and abs(sum(D["models"]["DeepCoF-MCNN"]["auroc_runs"]) / 3 - 0.6776) < 5e-4
    assert abs(sum(D["models"]["DeepCoF-MCNN"]["ap_runs"]) / 3 - 0.1310) < 5e-4
    print("selftest ok: 44 proteins, 18683 residues, 984 positives, 20 ROC and 18 PR points per model, mean AUROC 0.6776 and mean AP 0.1310 of DeepCoF-MCNN")


if __name__ == "__main__":
    if "--selftest" in __import__("sys").argv:
        selftest()
    else:
        selftest()
        figure("figure1_curves_44", e5, 984 / 18683, ncol=2)
        EDGE = next((p for p in (r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe", r"C:\Program Files\Microsoft\Edge\Application\msedge.exe") if pathlib.Path(p).exists()), None)
        svg = OUT / "figure1_curves_44.svg"; png = svg.with_suffix(".png")
        if EDGE:
            subprocess.run([EDGE, "--headless=new", "--disable-gpu", "--hide-scrollbars", "--force-device-scale-factor=2", f"--screenshot={png}", f"--window-size={W},{H}", svg.as_uri()], check=True, timeout=180, capture_output=True)
        print(svg.name, png.exists())
