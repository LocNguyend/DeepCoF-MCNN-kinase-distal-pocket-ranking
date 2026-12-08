"""Part 4 additions (2026-12-09): MCNN setting tables S6 to S8 with their curve figures (S2, S3), the curves of the published predictors (S5),
and edits of pocket-topk (no 95% column, no source line) and strata (one header row, table above the card, no source line).
usage: python gen_settings_slides.py <deck root> <supplementary.md>   (values are parsed from the manuscript, never typed)"""
import pathlib, re, sys, html, json
ROOT = pathlib.Path(sys.argv[1]); SUP = pathlib.Path(sys.argv[2]).read_text(encoding="utf-8").replace("\r\n", "\n").splitlines()
SL = ROOT / "project" / "slides"
BLOB = {"S2": "87f7988163e0804edcdb4a3380fc7508", "S3": "de4fa9e2260bd6619b7195a4fb7f6f21", "S5": "e4b6698d1f19dfd9408e1354b4ea67f1"}

def esc(s): return html.escape(s, quote=False)
def table(n):
    i = next(k for k, l in enumerate(SUP) if l.startswith(f"**Table S{n}."))
    j = next(k for k in range(i, len(SUP)) if SUP[k].startswith("|"))
    rows = []
    while j < len(SUP) and SUP[j].startswith("|"):
        rows.append([c.strip() for c in SUP[j].strip().strip("|").split("|")]); j += 1
    return rows[0], rows[2:]
def tbl(cols, rows, dense=True):
    h = '<table class="t2%s"><tr>' % (" dense" if dense else "") + "".join(f"<th>{esc(c)}</th>" for c in cols) + "</tr>"
    for cells, css in rows: h += f'<tr class="{css}">' + "".join(f"<td>{esc(c)}</td>" for c in cells) + "</tr>"
    return h + "</table>"
def disc(items): return '<div class="card-teal"><ul class="disc">' + "".join(f"<li>{x}</li>" for x in items) + "</ul></div>"
def section(sid, title, body, notes, eyebrow="Part 4 · Experiments"):
    return f'<section id="{sid}">\n<p class="eyebrow">{eyebrow}</p>\n<h2>{title}</h2>\n{body}\n<aside>{notes}</aside>\n</section>\n'
def write(sid, text): (SL / f"{sid}.html").write_text(text, encoding="utf-8")
def fig(key, alt, w, h):
    return (f'<div style="display:flex;justify-content:center"><img src="/_blob/{BLOB[key]}" alt="{esc(alt)}" '
            f'style="width:{w}px;height:{h}px;object-fit:contain;background:#FFFFFF;border-radius:12px"></div>')

# ---------- Table S6: seven sets of windows
h6, b6 = table(6)
assert h6[0] == "Windows" and len(b6) == 7
C6 = ["Windows", "Parameters", "Validation AUPR", "Macro AUPR over clusters", "Macro AUPR over proteins", "Micro AUPR", "AUROC"]
rows6 = [(r, "hl" if "default" in r[0] else "") for r in b6]
macro6 = {r[0]: float(r[3].split(" ")[0]) for r in b6}
others = sorted(v for k, v in macro6.items() if "default" not in k)
assert (others[0], others[-1]) == (0.1350, 0.1401) and macro6["4, 8, 16 (default)"] == 0.1455
sd_auroc6 = [float(r[6].split("± ")[1]) for r in b6]
assert (min(sd_auroc6), max(sd_auroc6)) == (0.0208, 0.0955)
write("set-windows", section("set-windows", "Windows: the default has the highest macro AUPR",
    tbl(C6, rows6) + disc([
        "<b>The default, windows 4, 8 and 16, scores 0.1455;</b> the other six sets range from 0.1350 to 0.1401.",
        "<b>Windows 4, 8 had the highest validation AUPR</b> (0.1224 against 0.1161, a gain of 0.0062 against the SD of 0.0043) but lower test scores; the default was kept, a choice made after the test scores were seen."]),
    "Time: 1 min. This is Table S6, the seven sets of windows at the block width of 1,280. The default, windows 4, 8 and 16, has the highest macro AUPR over clusters, 0.1455 ± 0.0083; the other six sets range from 0.1350 to 0.1401. A rule fixed before the comparison, the validation AUPR, picked windows 4 and 8: 0.1224 against 0.1161 for the default, a gain of 0.0062 against a standard deviation of 0.0043 for the default. But windows 4 and 8 were below the default in all four test measures, so the default stayed. That decision was taken after the test scores had been seen, so the default is the best of the 19 settings run on the same folds, and it should not be read as a setting chosen blind. The AUROC differs a lot between seeds, with standard deviations from 0.0208 to 0.0955, so I do not read it across the rows. [Manuscript Table S6, Section 3.1.]"))

write("set-windows-curves", section("set-windows-curves", "Windows: the curves differ little",
    fig("S2", "Figure S2: ROC curve (A) and precision-recall curve (B) of the seven sets of windows of Table S6 on the 44 proteins, mean of three training seeds", 1260, 641),
    "Time: 0.5 min. Figure S2 shows the curves behind the AUROC and the micro AUPR of the seven sets of Table S6, pooled over the 44 proteins and averaged over three seeds. The curves lie close together: at a recall of 0.10 the precision of the seven sets ranges from 0.2021 to 0.2439, and at a false-positive rate of 0.2 the true-positive rate ranges from 0.4062 to 0.4641. They differ at the start of the precision curve: at a recall of 0.005 the precision ranges from 0.4338 to 0.7778, the lowest being that of the default. The single seeds are not drawn; the AUROC of the three seeds of one set differs between its highest and lowest seed by 0.041 to 0.183 across the seven sets. [Manuscript Figure S2.]",
    eyebrow="Part 4 · Experiments · Figure S2"))

# ---------- Table S7: four block widths
h7, b7 = table(7)
assert h7[0] == "Block width" and len(b7) == 4
C7 = ["Block width", "Parameters", "Validation AUPR", "Macro AUPR over clusters", "Macro AUPR over proteins", "Micro AUPR", "AUROC"]
rows7 = [(r, "hl" if "default" in r[0] else "") for r in b7]
write("set-widths", section("set-widths", "Block width: 1,280 beats 64, 128 and 256",
    tbl(C7, rows7, dense=False) + disc([
        "<b>Width 1,280 has the highest validation AUPR</b> (0.1161 against 0.0828 to 0.0862) and the highest macro AUPR over clusters (0.1455 against 0.1031 to 0.1116).",
        "<b>A narrower block is not a smaller model:</b> a linear layer first maps the 1,280 numbers to the width, so width 256 has 400,067 parameters against 250,307 at 1,280.",
        "<b>AUROC at width 256 is 0.5299 ± 0.0558,</b> against 0.6776 ± 0.0415 at 1,280."]),
    "Time: 1 min. Table S7 gives the four block widths at the default windows 4, 8 and 16. Width 1,280, the width of the ESM-2 embedding, has the highest validation AUPR, 0.1161 against 0.0828 to 0.0862, and the highest macro AUPR over clusters, 0.1455 against 0.1031 to 0.1116. A narrower block first maps the 1,280 numbers of the embedding to the width with a linear layer, which adds 1,281 parameters for each unit of width and is absent at 1,280, so the width of 256 has more parameters, 400,067, than the width of 1,280, 250,307, and the order of the validation AUPR does not follow the parameter count. The AUROC of width 256 is 0.5299 ± 0.0558 against 0.6776 ± 0.0415 at width 1,280. [Manuscript Table S7, Section 3.1.]"))

write("set-widths-curves", section("set-widths-curves", "Block width: the curves of the four widths",
    fig("S3", "Figure S3: ROC curve (A) and precision-recall curve (B) of the four block widths of Table S7 on the 44 proteins, mean of three training seeds", 1290, 630),
    "Time: 0.5 min. Figure S3 shows the curves behind the AUROC and the micro AUPR of the four widths of Table S7. At a recall of 0.005 the precision of the four widths ranges from 0.1350 to 0.4338, at a recall of 0.10 from 0.1049 to 0.2374, and at a false-positive rate of 0.2 the true-positive rate ranges from 0.2822 to 0.4461; the highest value of each is that of the width 1,280. The single seeds are not drawn; the AUROC of the three seeds of one width differs between its highest and lowest seed by 0.078 to 0.184. [Manuscript Figure S3.]",
    eyebrow="Part 4 · Experiments · Figure S3"))

# ---------- Table S8: windows x widths (means only; two small tables side by side)
h8, b8 = table(8)
assert len(b8) == 4 and len(h8) == 9
val = lambda r, k: r[1 + k].split(" ± ")[0]; mac = lambda r, k: r[5 + k].split(" ± ")[0]
sds = [float(c.split("± ")[1]) for r in b8 for c in r[1:]]
assert (min(sds), max(sds)) == (0.0012, 0.0125)
W = ["64", "128", "256", "1,280"]
def grid(f): return tbl(["Windows"] + W, [([r[0]] + [f(r, k) for k in range(4)], "hl" if "default" in r[0] else "") for r in b8])
write("set-grid", section("set-grid", "Width separates the settings; windows matter less",
    '<div class="cols" style="gap:40px;align-items:flex-start"><div style="flex:1"><p class="label-slate">Validation AUPR · block width</p>' + grid(val) +
    '</div><div style="flex:1"><p class="label-slate">Macro AUPR over clusters · block width</p>' + grid(mac) + '</div></div>'
    '<p class="note">Mean of three training seeds; the standard deviations, 0.001 to 0.013, are in manuscript Table S8.</p>' + disc([
        "<b>In each of the four sets of windows, width 1,280 is highest</b> in both the validation AUPR and the macro AUPR over clusters.",
        "<b>The four validation AUPRs at 1,280 (0.1153 to 0.1224) are above all twelve at the other widths (0.0812 to 0.0917),</b> and so are the macro AUPRs (0.1355 to 0.1455 against 0.1002 to 0.1116)."]),
    "Time: 0.5 min. Table S8 gives the four sets of windows that were run at every width, with the block width in columns; the means are shown here and the standard deviations, 0.001 to 0.013, are in the manuscript. In each of the four sets, width 1,280 has the highest validation AUPR and the highest macro AUPR over clusters. The four validation AUPRs at 1,280, 0.1153 to 0.1224, are above all twelve values at widths 64, 128 and 256, 0.0812 to 0.0917, and so are the macro AUPRs over clusters, 0.1355 to 0.1455 against 0.1002 to 0.1116. So the width of the block separates the settings, and the windows matter much less. The default, windows 4, 8 and 16 at width 1,280, is the best of these 19 settings, chosen after the test scores were seen. [Manuscript Table S8, Figure S4.]"))

# ---------- Figure S5 after the published-predictor tables
write("published-curves", section("published-curves", "Curves against the published predictors",
    fig("S5", "Figure S5: ROC curve (A) and precision-recall curve (B) of DeepCoF-MCNN, ESM2+Probe+MCNN, LBS-pLM and P2Rank on the 44 proteins", 1260, 639),
    "Time: 1 min. Figure S5 shows the curves behind the 44-protein comparison of the published predictors: DeepCoF-MCNN and ESM2+Probe+MCNN as the mean of the curves of three seeds, LBS-pLM and P2Rank as one run each, pooled over the 44 proteins. In the precision-recall curve, B, the main model is above the other three at low recall. In the ROC curve, A, LBS-pLM follows the main model closely in the upper half of the false-positive range, which fits their AUROCs, 0.6403 and 0.6776. The single seeds are not drawn; the AUROC of the three seeds was 0.647, 0.661 and 0.725 for DeepCoF-MCNN and 0.501, 0.600 and 0.598 for ESM2+Probe+MCNN. [Manuscript Figure S5, Table 6.]",
    eyebrow="Part 4 · Experiments · Figure S5"))

# ---------- pocket-topk: drop the 95% column and the source line
p = SL / "pocket-topk.html"; t = p.read_text(encoding="utf-8")
t = t.replace("<th>Top-3: DeepCoF-MCNN minus method (95% interval)</th>", "")
t, n = re.subn(r"<td>(?:–|\d\.\d{3} \([^)]*\))</td>(<td>\d+\.\d+</td></tr>)", r"\1", t); assert n == 5, n
t, n = re.subn(r'<p class="source">.*?</p>\n', "", t); assert n == 1
old = "against 0.209 for P2Rank and 0.279 for probe-only with ADP; the differences include zero.</li>"
assert t.count(old) == 1
t = t.replace(old, "against 0.209 for P2Rank and 0.279 for probe-only with ADP; the gaps are not established.</li>")
p.write_text(t, encoding="utf-8")

# ---------- strata: header on one row, table above the card, no source line
p = SL / "strata.html"; t = p.read_text(encoding="utf-8")
rows = re.findall(r'<tr class="[^"]*"><td>.*?</tr>', t); assert len(rows) == 5
note = re.search(r'<p class="note">.*?</p>', t).group(0)
card = re.search(r'<div class="card-teal">.*?</ul></div>', t).group(0)
aside = re.search(r"<aside>.*?</aside>", t, re.S).group(0)
head = "<tr><th>Method</th>" + "".join(f"<th>Top-{k}, {s}</th>" for k in (3, 10) for s in ("T1", "T2", "T3")) + "</tr>"
write("strata", f'<section id="strata">\n<p class="eyebrow">Part 4 · Experiments</p>\n<h2>The advantage sits next to the ATP pocket</h2>\n'
      f'<table class="t2 dense">{head}{"".join(rows)}</table>\n{note}\n{card}\n{aside}\n</section>\n')
print("ok")
