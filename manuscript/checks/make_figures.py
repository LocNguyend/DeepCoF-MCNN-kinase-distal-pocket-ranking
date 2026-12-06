"""Draws Figures 1 to 5 of the manuscript (ROC curve in panel A and precision-recall curve in panel B) from experiments/results/curves_typeIV58_2026-11-29.json
(made by tools/curves_typeIV58.py on the server). Plain SVG written by this script (no plotting library), then one PNG of each by Edge headless.
Figure 1: the six models, 58 proteins (Table 4). Figure 2: the seven sets of windows of the multi-scale block at the block width of 1,280 (Table 5).
Figure 3: the four block widths at the default set of windows (Table 6). Figure 4: DeepCoF-MCNN, LBS-pLM and P2Rank, 58 proteins (Table 7).
Figure 5: the same three on the 19 proteins that are in none of the lists of the LBS-pLM repository (Table 8).
A curve of a model with three seeds is the mean of the three curves at the same grid points. The dashed grey line is the random level (the diagonal for the ROC;
the share of positive residues for the precision-recall curve: 1295/35188 for 58 proteins, 516/10841 for 19 proteins, from the counts of the manuscript).
Run: python -X utf8 checks/make_figures.py   (from the folder manuscript)"""
import json, pathlib, subprocess

MS = pathlib.Path(__file__).resolve().parent.parent
RES = MS.parent / "experiments" / "results"
OUT = MS / "figures"; OUT.mkdir(exist_ok=True)
D = json.loads((RES / "curves_typeIV58_2026-11-29.json").read_text(encoding="utf-8"))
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
RATE58, RATE19 = 1295 / 35188, 516 / 10841
# --- Figure 1: the six models ---
figure("figure1_models", [(m, D["models"][m]["roc"], D["models"][m]["pr"], S(COL[m], 3.2 if m == "DeepCoF-MCNN" else 2.0), True, m) for m in COL if m in D["models"]], RATE58)

abl = D["ablation"]
fmt_w = lambda w: ", ".join(w.split(","))
fw = lambda k: fmt_w(k.split(" \u00b7 ")[0])
# --- Figure 2: the windows, at the block width of 1,280 ---
WCOL = {"4,8": "#0072b2", "2,4,8": "#009e73", "4,8,16": "#d55e00", "8,16,32": "#cc79a7", "16,32,64": "#7f7f7f", "4,8,16,32": "#6a3d9a", "4,8,16,32,64": "#e69f00"}
# the seven sets are told apart by the dash as well as by the colour, so the figure can be read without colour (review point m13)
WDASH = {"4,8": "7 3", "2,4,8": "2 3", "4,8,16": "", "8,16,32": "10 4", "16,32,64": "1 3", "4,8,16,32": "7 3 2 3", "4,8,16,32,64": "12 4 2 4"}
w1280 = [k for k in abl if k.endswith("\u00b7 1280")]
assert len(w1280) == 7 and set(k.split(" \u00b7 ")[0] for k in w1280) == set(WCOL)
order = ["4,8", "2,4,8", "4,8,16", "8,16,32", "16,32,64", "4,8,16,32", "4,8,16,32,64"]
e2 = [(k, abl[k]["roc"], abl[k]["pr"], S(WCOL[w], 3.2 if k == DEFAULT else 2.0, **({"dash": WDASH[w]} if WDASH[w] else {})), True,
       f"Windows {fw(k)}" + (" (default)" if k == DEFAULT else ""))
      for w in order for k in [f"{w} \u00b7 1280"]]
figure("figure2_mcnn_windows", e2, RATE58, ncol=3)
# --- Figure 3: the four block widths at the default set of windows ---
DEFSET = "4,8,16"
WIDTHS = ["64", "128", "256", "1280"]
FCOL = {"64": "#7f7f7f", "128": "#0072b2", "256": "#009e73", "1280": "#d55e00"}
e3 = []
for f in WIDTHS:
    k = f"{DEFSET} · {f}"; assert k in abl, k
    e3.append((k, abl[k]["roc"], abl[k]["pr"], S(FCOL[f], 3.2 if k == DEFAULT else 2.2), True, f"Block width {int(f):,}" + (" (default)" if k == DEFAULT else "")))
figure("figure3_mcnn_width", e3, RATE58, ncol=3)
# --- Figures 4 and 5: the published models ---
for key, fname, rate in (("pub58", "figure4_published_58", RATE58), ("pub19", "figure5_published_19", RATE19)):
    e = [(m, D[key][m]["roc"], D[key][m]["pr"], S(COL[m], 3.2 if m == "DeepCoF-MCNN" else 2.4), True, m + (" (published)" if m != "DeepCoF-MCNN" else ""))
         for m in ("DeepCoF-MCNN", "LBS-pLM", "P2Rank")]
    figure(fname, e, rate)

# --- Figure with the five-state label (Table 9: 44 proteins, 18,683 residues, 984 positives), made by pocket_ranking/tools/curves_five_state_2026-12-02.py on the server ---
D5 = json.loads((MS.parent / "pocket_ranking" / "results" / "curves_five_state_2026-12-02.json").read_text(encoding="utf-8"))
assert (D5["proteins"], D5["residues"], D5["positives"]) == (44, 18683, 984) and D5["fpr"] == FPR and D5["recall"] == REC
e5 = [(m, D5["models"][m]["roc"], D5["models"][m]["pr"], S(COL[m], 3.2 if m == "DeepCoF-MCNN" else 2.4), True, m + (" (published)" if m in ("LBS-pLM", "P2Rank") else ""))
      for m in ("DeepCoF-MCNN", "ESM2+Probe+MCNN", "LBS-pLM", "P2Rank")]
figure("figure_five_state_44", e5, 984 / 18683, ncol=2)

for old in ("figure2_mcnn_settings", "figure3_published_58", "figure4_published_19"):
    for ext in (".svg", ".png"):
        (OUT / (old + ext)).unlink(missing_ok=True)
EDGE = next((p for p in (r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe", r"C:\Program Files\Microsoft\Edge\Application\msedge.exe") if pathlib.Path(p).exists()), None)
for svg in sorted(OUT.glob("*.svg")):
    png = svg.with_suffix(".png")
    if EDGE:
        subprocess.run([EDGE, "--headless=new", "--disable-gpu", "--hide-scrollbars", "--force-device-scale-factor=2", f"--screenshot={png}", f"--window-size={W},{H}", svg.as_uri()], check=True, timeout=180, capture_output=True)
    print(svg.name, png.exists(), png.stat().st_size if png.exists() else 0)
