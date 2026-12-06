"""Pocket tables of the single-label rerun (2026-12-04), made from the stored count files, so that no number of a table is typed by hand.
Inputs (pocket_ranking/results_s1/, copies of the server files pocket_ranking_out/s1_single/{d7,d10,d11}/*_counts.tsv and d6/d6_tables.md; sha256 in
pocket_ranking/s1_data/s1_server_manifest_2026-12-04.tsv):
  d7_counts.tsv   variants V0 (rules of the main table), V1 (40 starting residues), V2 (100), V3 (Jaccard 0.1), V4 (Jaccard 0.5), V5 (mean contact frequency)
  d10_counts.tsv  V6 (single linkage at 6 A)
  d11_counts.tsv  H0 (density peaks, 8 A)
  d6_tables.md    nine ways of building and matching candidates (K1-K3 x M1-M2), means of three seeds
  results_meanshift/x3_s1_main_cells_counts_2026-12-06.tsv, x4_dom_counts_2026-12-07.tsv  density peaks and mean-shift (sigma 4 A, tau 0.3), sequence-cluster and domain-cluster folds (Tables 11-14)
Output: manuscript/checks/s1_tables_2026-12-04.md, blocks "<<NAME>>" ... "<</NAME>>" (markdown tables) that checks/s1_splice.py puts into the manuscript.
  python -X utf8 checks/s1_make_tables.py            write the blocks
  python -X utf8 checks/s1_make_tables.py --selftest rebuild known cells (main table of the server, d6 against d7) and the shape of every table
"""
import pathlib, re, statistics, sys

MS = pathlib.Path(__file__).resolve().parent.parent
RES = MS.parent / "pocket_ranking" / "results_s1"
OUT = MS / "checks" / "s1_tables_2026-12-04.md"
NK, NSTRATA, NREF = 43, {"1": 31, "2": 17, "3": 14}, 114
COLS = "variant method split seed cand h1 h3 h5 h10 t1a t2a t3a t1b t2b t3b cov1 cov3 cov5 cov10 atp atp1 ci3".split()
NAME = {"P2": "P2Rank", "c0": "Probe-only, fragments alone (c0)", "c1": "Probe-only, with ADP (c1)", "Q": "ESM2+Probe+MCNN", "DC": "DeepCoF-MCNN"}
SPLIT = {"-": "not used", "seq": "sequence clusters", "dom": "domain clusters"}
ORDER = [("P2", "-"), ("c0", "-"), ("c1", "-"), ("DC", "seq"), ("Q", "seq"), ("DC", "dom"), ("Q", "dom")]


def read_counts(*names):
    rows = []
    for n in names:
        lines = (RES / n).read_text(encoding="utf-8").splitlines()
        assert lines[0].split("\t") == COLS, (n, lines[0])
        rows += [dict(zip(COLS, l.split("\t"))) for l in lines[1:] if l]
    return rows


def group(rows, variant):
    g = {}
    for r in rows:
        if r["variant"] == variant:
            g.setdefault((r["method"], r["split"]), []).append(r)
    return g


def ms(vals, nd=3, pm=True):
    m = statistics.mean(vals)
    if len(vals) == 1 or not pm:
        return f"{m:.{nd}f}"
    return f"{m:.{nd}f} ± {statistics.stdev(vals):.{nd}f}"


def rate(g, key, col, den=NK):
    return [int(r[col]) / den for r in g[key]]


def table_variant(rows, variant, head_extra=True):
    """Top-1/3/5/10 and candidates per kinase; one run for P2Rank and the probe-only baselines, mean ± SD (n - 1) over three seeds for the models."""
    g = group(rows, variant)
    L = ["| Method | Split | Runs | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 |" + (" 95% interval of Top-3 |" if head_extra else ""),
         "|---|---|---:|---:|---|---|---|---|" + ("---|" if head_extra else "")]
    for m, s in ORDER:
        if (m, s) not in g:
            continue
        rs = g[(m, s)]
        ci = rs[0]["ci3"].replace("-", "–") if rs[0]["ci3"] != "–" and rs[0]["ci3"] != "-" else "–"
        L.append(f"| {NAME[m]} | {SPLIT[s]} | {len(rs)} | {ms([int(r['cand']) / NK for r in rs], 1, False)} | " + " | ".join(ms(rate(g, (m, s), c)) for c in ("h1", "h3", "h5", "h10")) + " |" + (f" {ci} |" if head_extra else ""))
    return "\n".join(L)


def table_strata(rows):
    g = group(rows, "V0")
    L = ["| Method | Split | T1 Top-3 | T2 Top-3 | T3 Top-3 | T1 Top-10 | T2 Top-10 | T3 Top-10 |", "|---|---|---|---|---|---|---|---|"]
    for m, s in ORDER:
        rs = g[(m, s)]
        cells = [ms([int(r[f"t{k}{p}"]) / NSTRATA[k] for r in rs]) for p in "ab" for k in "123"]
        L.append(f"| {NAME[m]} | {SPLIT[s]} | " + " | ".join(cells) + " |")
    return "\n".join(L)


def table_checks(rows):
    """Top-3 under the declared checks: one setting changed per column."""
    gs = [group(rows, v) for v in ("V0", "V1", "V2", "V3", "V4", "V5")]
    L = ["| Method | Split | Single linkage at 8 Å | 40 starting residues | 100 starting residues | Jaccard 0.1 | Jaccard 0.5 | Mean contact frequency |", "|---|---|---|---|---|---|---|---|"]
    for m, s in ORDER:
        cells = [ms(rate(g, (m, s), "h3")) if (m, s) in g else "–" for g in gs]
        L.append(f"| {NAME[m]} | {SPLIT[s]} | " + " | ".join(cells) + " |")
    return "\n".join(L)


def table_cov(rows):
    g = group(rows, "V0")
    L = ["| Method | Split | Top-1 | Top-3 | Top-5 | Top-10 | ATP candidate removed (kinases of 43) | ATP candidate removed at rank 1 |", "|---|---|---|---|---|---|---|---|"]
    for m, s in ORDER:
        rs = g[(m, s)]
        L.append(f"| {NAME[m]} | {SPLIT[s]} | " + " | ".join(ms([int(r[c]) for r in rs], 1) for c in ("cov1", "cov3", "cov5", "cov10", "atp", "atp1")) + " |")
    return "\n".join(L)


def table_density(rows):
    """Single linkage (V0) beside density peaks (H0), models only; Top-3, Top-1, Top-5, Top-10, T3 Top-3 and candidates per kinase."""
    a, b = group(rows, "V0"), group(rows, "H0")
    L = ["| Method | Split | Candidates per kinase, linkage | Candidates per kinase, density peaks | Top-3, linkage | Top-1, density peaks | Top-3, density peaks | Top-5, density peaks | Top-10, density peaks | T3 Top-3, density peaks |", "|---|---|---:|---:|---|---|---|---|---|---|"]
    for m, s in ORDER[3:]:
        L.append(f"| {NAME[m]} | {SPLIT[s]} | {ms([int(r['cand']) / NK for r in a[(m, s)]], 1, False)} | {ms([int(r['cand']) / NK for r in b[(m, s)]], 1, False)} | {ms(rate(a, (m, s), 'h3'))} | " +
                 " | ".join(ms(rate(b, (m, s), c)) for c in ("h1", "h3", "h5", "h10")) + f" | {ms([int(r['t3a']) / NSTRATA['3'] for r in b[(m, s)]])} |")
    return "\n".join(L)


X3 = RES.parent / "results_meanshift" / "x3_s1_report_2026-12-06.md"
BASEKEY = {"P2Rank": "P2", "Probe-only c0": "c0", "Probe-only c1": "c1", "ESM2+Probe+MCNN": "Q", "DeepCoF-MCNN": "DC"}


def x3_tables():
    """The tables of the x3 report (two grouping scales, single label, sequence-cluster split) as {heading: rows of cells}, decimal commas turned into points; plus the bootstrap line."""
    secs, cur = {}, None
    txt = X3.read_text(encoding="utf-8")
    for l in txt.splitlines():
        if l.startswith("## "):
            cur = l[3:]
            secs[cur] = []
        elif cur and l.startswith("|") and not l.startswith("|---"):
            secs[cur].append([c.strip().replace(",", ".").replace("**", "") for c in l.strip().strip("|").split("|")])
    ci = {}
    ln = [l for l in txt.splitlines() if l.startswith("Khoảng cluster bootstrap Top-3")][0].replace(",", ".")
    ci["P2"] = {"DP": re.search(r"P2Rank ([\d.]+–[\d.]+)", ln).group(1)}
    ci["P2"]["MS"] = ci["P2"]["DP"]
    for m in ("c0", "c1"):
        ci[m] = {s: re.search(m + r": DP ([\d.]+–[\d.]+)[.,] MS ([\d.]+–[\d.]+)", ln).group(1 if s == "DP" else 2).rstrip(".") for s in ("DP", "MS")}
    key = lambda s: [k for k in secs if k.startswith(s)][0]
    return {"top": {BASEKEY[r[0]]: r[1:] for r in secs[key("Hai thang")][1:]},
            "strata": {BASEKEY[r[0]]: r[1:] for r in secs[key("Tầng")][1:]},
            "cov": {BASEKEY[r[0]]: r[1:] for r in secs[key("Độ phủ")][1:]},
            "grid": secs[key("Lưới")], "ci": ci}


SCALE = {"DP": "Density peaks", "MS": "Mean-shift"}


def table_main(rows):
    """Table 11: mean-shift, the grouping of the results (x3 report, sequence-cluster split); density peaks is in table_dp, the domain-cluster split in table_split."""
    x = x3_tables()
    L = ["| Method | Runs | Top-1 | Top-3 | Top-5 | Top-10 |", "|---|---:|---|---|---|---|"]
    for m, s in ORDER:
        if s == "dom":
            continue
        v = x["top"][m]
        j = 0 if m == "P2" else 1
        L.append(f"| {NAME[m]} | {1 if m in ('P2', 'c0', 'c1') else 3} | " + " | ".join(v[i + j] for i in (0, 2, 4, 6)) + " |")
    return chr(10).join(L)


def table_main_strata(rows):
    x = x3_tables()
    L = ["| Method | T1 Top-3 | T2 Top-3 | T3 Top-3 | T1 Top-10 | T2 Top-10 | T3 Top-10 |", "|---|---|---|---|---|---|---|"]
    for m, s in ORDER:
        if s == "dom":
            continue
        v = [c.split(" / ") for c in x["strata"][m]]
        j = 0 if m == "P2" else 1
        L.append(f"| {NAME[m]} | " + " | ".join(v[i + j][q] for q in (0, 1) for i in (0, 2, 4)) + " |")
    return chr(10).join(L)


XC = {"seq": RES.parent / "results_meanshift" / "x3_s1_main_cells_counts_2026-12-06.tsv", "dom": RES.parent / "results_meanshift" / "x4_dom_counts_2026-12-07.tsv"}


MSW = "MS s4 t0.3"


def x_counts():
    """The per-run counts of the two grouping scales ('DP' density peaks, 'MS s4 t0.3' mean-shift) on both splits: x3 (sequence clusters, with the baselines) and x4 (domain clusters, the two trained models), as {(way, split, method): [row dicts of ints]}."""
    g = {}
    for sp, f in XC.items():
        lines = f.read_text(encoding="utf-8").splitlines()
        head = lines[0].split("\t")
        for l in lines[1:]:
            d = dict(zip(head, l.split("\t")))
            g.setdefault((d["way"], sp, d["method"]), []).append({k: int(v) for k, v in d.items() if k not in ("way", "split", "predset", "method", "seed", "ci3")})
    return g


def xrate(g, way, sp, m, col, den=NK):
    return [r[col] / den for r in g[(way, sp, m)]]


def table_split(rows):
    """Table 13: the two trained models on the sequence-cluster and on the domain-cluster folds, candidates by mean-shift (x3 and x4 counts)."""
    g = x_counts()
    L = ["| Method | Folds | Top-1 | Top-3 | Top-5 | Top-10 | T1 Top-3 | T2 Top-3 | T3 Top-3 |", "|---|---|---|---|---|---|---|---|---|"]
    for m, sp in [("DC", "seq"), ("DC", "dom"), ("Q", "seq"), ("Q", "dom")]:
        L.append(f"| {NAME[m]} | {SPLIT[sp]} | " + " | ".join(ms(xrate(g, MSW, sp, m, c)) for c in ("h1", "h3", "h5", "h10")) + " | " +
                 " | ".join(ms(xrate(g, MSW, sp, m, f"t{q}_3", NSTRATA[q])) for q in "123") + " |")
    return chr(10).join(L)


def table_dp(rows):
    """Supplementary table S25: the same measures with candidates built by density peaks (8 A), both splits (x3 and x4 counts)."""
    g = x_counts()
    L = ["| Method | Folds | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T1 Top-3 | T2 Top-3 | T3 Top-3 |", "|---|---|---:|---|---|---|---|---|---|---|"]
    for m, sp in [("P2", "seq"), ("c0", "seq"), ("c1", "seq"), ("DC", "seq"), ("DC", "dom"), ("Q", "seq"), ("Q", "dom")]:
        k = ("DP", sp, m)
        L.append(f"| {NAME[m]} | {SPLIT['-' if m in ('P2', 'c0', 'c1') else sp]} | {ms([r['cand'] / NK for r in g[k]], 1, False)} | " + " | ".join(ms(xrate(g, "DP", sp, m, c)) for c in ("h1", "h3", "h5", "h10")) + " | " +
                 " | ".join(ms(xrate(g, "DP", sp, m, f"t{q}_3", NSTRATA[q])) for q in "123") + " |")
    return chr(10).join(L)


def table_peeling(blocks_s7):
    """Table 14: peeling (rows of S7, sequence-cluster models) beside mean-shift (x3 counts), for every method; one decimal for candidates and coverage."""
    g = x_counts()
    cut = [[c.strip() for c in l.strip("|").split("|")] for l in blocks_s7.split(chr(10))]
    peel = {r[0]: [r[0]] + r[2:] for r in cut[2:] if "Random" not in r[0]}
    L = ["| Method | Grouping | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |", "|---|---|---:|---|---|---|---|---|---|---:|"]
    for m in ("P2", "DC", "Q", "c0", "c1"):
        if m == "P2":
            L.append(f"| {NAME[m]} | – | " + " | ".join(peel[NAME[m]][1:]) + " |")      # not grouped by any scale: the one row, same in all three
            continue
        for way, k in (("MS s4 t0.3", "MS"),):
            f = lambda c, den=NK: ms(xrate(g, way, "seq", m, c, den), 3, False)
            cells = [ms([r["cand"] / NK for r in g[(way, "seq", m)]], 1, False)] + [f(c) for c in ("h1", "h3", "h5", "h10")] + [f("t3_3", NSTRATA["3"]), f("t3_10", NSTRATA["3"]), ms([r["cov10"] for r in g[(way, "seq", m)]], 1, False)]
            L.append(f"| {NAME[m]} | {SCALE[k]} | " + " | ".join(cells) + " |")
        L.append(f"| {NAME[m]} | Peeling | " + " | ".join(peel[NAME[m]][1:]) + " |")
    return chr(10).join(L)


def table_main_cov(rows):
    """S20: reference pockets matched at Top-3 and Top-10 (of 114), two grouping scales, sequence-cluster split (x3 report)."""
    x = x3_tables()
    L = ["| Method | Split | Density peaks, Top-3 | Density peaks, Top-10 | Mean-shift, Top-3 | Mean-shift, Top-10 |", "|---|---|---|---|---|---|"]
    for m, s in ORDER:
        if s == "dom":
            continue
        v = [c.split(" / ") for c in x["cov"][m]]
        L.append(f"| {NAME[m]} | {SPLIT[s]} | {v[0][0]} | {v[0][1]} | {v[1][0]} | {v[1][1]} |")
    return "\n".join(L)


def table_grid(rows):
    """S24: Top-3 and Top-10 of the two models over the grid of the width sigma and of the assignment of mean-shift, beside density peaks (x3 report)."""
    g = x3_tables()["grid"]
    head = ["", "Density peaks"] + [f"σ = {s} Å, {a}" for s in (3, 4, 5, 6) for a in ("hard", "τ = 0.3")]
    assert len(head) == len(g[0]) and g[0][1] == "DP", g[0]
    g = [head] + g[1:]
    return "\n".join(["| " + " | ".join(r) + " |" for r in g[:1]] + ["|" + "---|" * len(g[0])] + ["| " + " | ".join(r) + " |" for r in g[1:]])


X1 = RES.parent / "results_experimental_structure" / "x1_aurka_report_2026-12-06.md"


X5A = RES.parent / "results_meanshift" / "x5_aurka_ms_counts_2026-12-07.tsv"
X5C = RES.parent / "results_meanshift" / "x5_aurka_ms_candidates_apo_2026-12-07.tsv"
X5L6 = RES.parent / "results_meanshift" / "x5_long6_counts_2026-12-07.tsv"


def x5_digits():
    """Mean-shift on AURKA: four digits (hits at Top-1, 3, 5, 10 summed over the runs) on the Boltz-2 structure and on 4J8N, for the five methods (x5 run)."""
    ln = X5A.read_text(encoding="utf-8").splitlines()
    rows = [dict(zip(ln[0].split("	"), l.split("	"))) for l in ln[1:]]
    out = {}
    for m in ("P2", "c0", "c1", "Q", "DC"):
        out[m] = " / ".join("".join(str(sum(int(r[f"h{k}"]) for r in rows if r["mode"] == mode and r["method"] == m)) for k in (1, 3, 5, 10)) for mode in ("apo_E", "exp_E"))
    return out


def table_x1():
    """S22: hits on AURKA, Boltz-2 apo structure -> experimental 4J8N, from the table 'Từng kinase' of the x1 report (density peaks, single linkage) and the x5 run (mean-shift); the single-label (S1) columns only."""
    rows = {}
    on = False
    for l in X1.read_text(encoding="utf-8").splitlines():
        if l.startswith("## Từng kinase"):
            on = True
        elif l.startswith("## ") and on:
            break
        elif on and l.startswith("|"):
            c = [x.strip() for x in l.strip().strip("|").split("|")]
            if c[0] in ("single linkage", "density peaks"):
                rows[c[0]] = c
    assert set(rows) == {"single linkage", "density peaks"}
    cols = [("P2", 1), ("c0", 2), ("c1", 3), ("Q", 6), ("DC", 7)]   # P2Rank, c0, c1, ESM2+Probe+MCNN (S1), DeepCoF-MCNN (S1)
    msd = x5_digits()
    L = ["| Method | Mean-shift | Density peaks | Single linkage |", "|---|---|---|---|"]
    for m, i in cols:
        L.append(f"| {NAME[m]} | {msd[m]} | " + " | ".join(rows[k][i].replace(" → ", " / ") for k in ("density peaks", "single linkage")) + " |")
    return "\n".join(L)


def d6_blocks():
    t = (RES / "d6_tables.md").read_text(encoding="utf-8").split("\n## ")[1:]
    out = []
    for blk in t:
        lines = blk.strip().splitlines()
        rows = [l for l in lines[2:] if l.startswith("|")]
        out.append((lines[0], rows))
    return out


def d6_table(rows):
    ren = {"P2Rank": "P2Rank", "Probe-only c0": NAME["c0"], "Probe-only c1": NAME["c1"], "diem ngau nhien": "Random residue scores"}
    L = ["| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |", "|---|---|---:|---|---|---|---|---|---|---:|"]
    for r in rows[2:]:
        c = [x.strip() for x in r.strip("|").split("|")]
        c[0] = ren.get(c[0], c[0]); c[1] = {"-": "not used", "seq": "sequence clusters", "dom": "domain clusters"}[c[1]]
        L.append("| " + " | ".join(c) + " |")
    return "\n".join(L)


def md_rows(path, marker, ncols):
    """Rows (list of cells) of the first markdown table after the line that starts with marker, header and separator dropped."""
    lines = (RES / path).read_text(encoding="utf-8").splitlines()
    i = next(k for k, l in enumerate(lines) if l.startswith(marker))
    k = next(j for j in range(i, len(lines)) if lines[j].startswith("|"))
    out = []
    while k < len(lines) and lines[k].startswith("|"):
        out.append([c.strip() for c in lines[k].strip("|").split("|")]); k += 1
    assert all(len(r) == ncols for r in out), (path, marker)
    return out[2:]


MODELS6 = ["ESM2+MLP", "ESM2+MCNN", "ESM2+Pairformer+MCNN", "ESM2+Geometry+MCNN", "ESM2+Probe+MCNN", "DeepCoF-MCNN"]
H5 = ["Macro AUPR over clusters", "Macro AUPR over proteins", "Micro AUPR", "Micro AUPR without fold 0", "AUROC"]


def residue_blocks():
    six = {r[0]: r for r in md_rows("s1_family_2026-12-04.md", "The six models at the default", 8)}
    test = {r[0]: r for r in md_rows("s1_test_scores_2026-12-04.md", "Single-label test scores", 6)}
    assert set(six) == set(MODELS6)
    L = ["| Model | Parameters | Validation AUPR | " + " | ".join(H5) + " |", "|---|---:|---|---|---|---|---|---|"]
    for m in MODELS6:
        r = six[m]; L.append(f"| {m} | {int(r[1]):,} | " + " | ".join(r[2:]) + " |")
    perm = test["DeepCoF-MCNN, labels permuted (seed 2026)"]; rnd = test["random scores (mean of 200 draws)"]
    out = {"T8": "\n".join(L)}
    sh = md_rows("s1_shuf_2026-12-04.md", "Shuffled Boltz-2 groups", 8)
    L = ["| Model | Parameters | Validation AUPR | " + " | ".join(H5) + " |", "|---|---:|---|---|---|---|---|---|"]
    for r in sh:
        L.append(f"| {r[0].replace(' shuffled', ' shuffled across proteins')} | {int(r[1]):,} | " + " | ".join(r[2:]) + " |")
    out["T9"] = "\n".join(L)
    for key, marker in (("T10", "Own models and published"), ("T11", "Same models on the subset")):
        rows = sorted(md_rows("s1_external_2026-12-04.md", marker, 6), key=lambda r: {"DeepCoF-MCNN": 0, "ESM2+Probe+MCNN": 1}.get(r[0], 2))
        L = ["| Model | Runs | Macro AUPR over clusters | Macro AUPR over proteins | Micro AUPR | AUROC |", "|---|---|---|---|---|---|"]
        for r in rows:
            if r[0] in ("ESM2+MLP", "ESM2+MCNN", "ESM2+Pairformer+MCNN", "ESM2+Geometry+MCNN", "random scores"):
                continue
            name = {"random scores": "Random scores"}.get(r[0], r[0])
            L.append(f"| {name} | {r[1].replace('seeds', 'seeds').replace('draws', 'draws')} | " + " | ".join(r[2:]) + " |")
        out[key] = "\n".join(L)
    g = md_rows("s1_family_2026-12-04.md", "DeepCoF-MCNN, MCNN settings", 8)
    assert len(g) == 19
    cell = {}
    for r in g:                                   # (windows, width) -> row of the file
        w, f = r[0].split(" · "); cell[(w, f.split(" ")[0])] = r
    def row(w, f, label):
        r = cell[(w, f)]
        return f"| {label} | {int(r[1]):,} | " + " | ".join(r[2:]) + " |"
    head = " | ".join(H5)
    NL = chr(10)
    lines = (RES / "s1_family_2026-12-04.md").read_text(encoding="utf-8").splitlines()
    k0 = next(k for k, l in enumerate(lines) if l.startswith("| 2,4,8 | 1280 |"))
    val = {}                                      # mean of the three per-seed validation AUPRs, not rounded
    for l in lines[k0:k0 + 19]:
        c = [x.strip() for x in l.strip("|").split("|")]
        val[(c[0], c[1])] = sum(float(x) for x in c[3].split("/")) / 3
    dflt = val[("4,8,16", "1280")]
    def diff(w, f):
        return "–" if (w, f) == ("4,8,16", "1280") else f"{val[(w, f)] - dflt:+.4f}".replace("-", "−")
    def row(w, f, label):
        r = cell[(w, f)]
        return f"| {label} | {int(r[1]):,} | {r[2]} | {diff(w, f)} | " + " | ".join(r[3:]) + " |"
    L = ["| Windows | Parameters | Validation AUPR | Difference from the default | " + head + " |", "|---|---:|---|---:|---|---|---|---|---|"]
    for w in ["4,8", "2,4,8", "4,8,16", "8,16,32", "16,32,64", "4,8,16,32", "4,8,16,32,64"]:
        L.append(row(w, "1280", w.replace(",", ", ") + (" (default)" if w == "4,8,16" else "")))
    out["S16A"] = NL.join(L)
    L = ["| Block width | Parameters | Validation AUPR | Difference from the default | " + head + " |", "|---:|---:|---|---:|---|---|---|---|---|"]
    for f in ("64", "128", "256", "1280"):
        L.append(row("4,8,16", f, f"{int(f):,}" + (" (default)" if f == "1280" else "")))
    out["S16B"] = NL.join(L)
    L = ["| Windows | Validation AUPR, width 64 | Validation AUPR, width 128 | Validation AUPR, width 256 | Validation AUPR, width 1,280 | Macro AUPR over clusters, width 64 | Macro AUPR over clusters, width 128 | Macro AUPR over clusters, width 256 | Macro AUPR over clusters, width 1,280 |", "|---|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for w in ("4,8", "4,8,16", "4,8,16,32", "4,8,16,32,64"):
        L.append(f"| {w.replace(',', ', ')}" + (" (default)" if w == "4,8,16" else "") + " | " + " | ".join(cell[(w, f)][2] for f in ("64", "128", "256", "1280")) + " | " + " | ".join(cell[(w, f)][3] for f in ("64", "128", "256", "1280")) + " |")
    out["S16C"] = NL.join(L)
    return out


U1 = {("Q", "seq"): (3, 5, 1), ("DC", "seq"): (2, 4, 3), ("Q", "dom"): (7, 6, 7), ("DC", "dom"): (4, 3, 4)}   # Top-3 hits of 43 kinases per seed, tables d9_U1 and d9_U1_dom
U2 = {("Q", "seq"): (3, 5, 1), ("DC", "seq"): (2, 4, 3), ("Q", "dom"): (7, 6, 7), ("DC", "dom"): (4, 3, 3)}   # tables d9_U2 and d9_U2_dom (server, sha256 in s1_server_manifest)


def table_unknown(rows):
    """Top-3 when the unknown residues of the classes A and C stay in the candidates and in the match (U1: reference pockets as they are, U2: reduced to verified residues)."""
    g = group(rows, "V0")
    L = ["| Method | Split | Single linkage at 8 Å | Unknown residues of classes A and C kept, reference pockets as they are | Unknown residues of classes A and C kept, reference pockets reduced to verified residues |", "|---|---|---|---|---|"]
    for m, s in ORDER:
        a = ms(rate(g, (m, s), "h3"))
        if (m, s) in U1:
            L.append(f"| {NAME[m]} | {SPLIT[s]} | {a} | {ms([x / NK for x in U1[(m, s)]])} | {ms([x / NK for x in U2[(m, s)]])} |")
        else:
            L.append(f"| {NAME[m]} | {SPLIT[s]} | {a} | {a} | {a} |")
    return "\n".join(L)


def parse_compare():
    t = (RES / "s1_model_compare.txt").read_text(encoding="utf-8").splitlines()
    out = {}
    for l in t:
        for name in ("ESM2+Probe+MCNN", "DeepCoF-MCNN"):
            if l.startswith(name + " "):
                c = l[len(name):].split()
                out.setdefault(name, []).append((c[0], c[1:6], c[6]))
    return out


def parse_null():
    t = (RES / "s1_m5_null_report.txt").read_text(encoding="utf-8").splitlines()
    out, seed = {}, None
    for l in t:
        l = l.strip()
        if l.startswith("seed "):
            seed = l.split()[1]
        elif seed and l[:2].strip().isdigit() and len(l.split()) == 6:
            k, hits, lab, unc, cond, obs = l.split()
            out[(seed, int(k))] = (hits, lab, unc, cond, obs)
    return out


def aurka_blocks():
    cmp_ = parse_compare()
    L = ["| Model | Seed | k = 10 | k = 15 | k = 20 | k = 30 | k = 50 | Average precision |", "|---|---|---:|---:|---:|---:|---:|---:|"]
    for name in ("DeepCoF-MCNN", "ESM2+Probe+MCNN"):
        for seed, ks, ap in cmp_[name]:
            L.append(f"| {name} | {seed} | " + " | ".join(ks) + f" | {ap} |")
    nul = parse_null()
    M = ["| Seed | k | Residues of the second pocket | Positive residues among the top k | Expected over the 258 scored residues | Expected over the 54 positive residues |", "|---|---:|---:|---:|---:|---:|"]
    for seed in ("2026", "2027", "2028"):
        for k in (10, 20, 50):
            h, lab, unc, cond, obs = nul[(seed, k)]
            M.append(f"| {seed} | {k} | {h} | {lab} | {unc} | {obs} |")
    return {"T12": "\n".join(L), "T13": "\n".join(M)}


CAND = {  # candidates for O14965 of the main table (c1_pockets, server) : residues, and the reference pocket matched with its Jaccard index
    "P2Rank": [("147,162,258,260,261,263,273,275,277,290", ""), ("3,27,29,50,51,97,98,102,124,127", ""), ("177,180,181,184,253,280,306", ""), ("219,223,260,290,291,294,321,325,327,330", ""),
               ("245,248,249,308,309,312,373,374,394", ""), ("70,190,191,192,239,242,389,390,392,402", ""), ("38,41,43,187,189,246,250,396,400", "pocket 6 (candidate 7, 0.30)"),
               ("62,65,66,189,190,193,195,211,403", ""), ("15,17,18,21,84,133,134,153", "")],
    "c0": [("139,147,160,174,175,178,181,199,206,211", "")],
    "c1": [("144,162,169,174,177,178,179,181,199,206", "pocket 3 (0.40)")],
    "Q2026": [("144,162,174,177,178,179,181,199,206,274", "pocket 3 (0.50)")], "Q2027": [("144,162,174,177,178,179,181,199,206,274", "pocket 3 (0.50)")], "Q2028": [("162,181,199,206,256,261,274,295,296,311", "")],
    "DC2026": [("144,162,174,177,178,181,199,201,206,274", "pocket 3 (0.50)")], "DC2027": [("152,169,174,177,178,199,206,277,334,338", "")], "DC2028": [("144,162,169,174,177,178,179,199,206,226", "pocket 3 (0.33)")]}
UNK = "1-115,248,308,365-366,373-375,396-403"
POCKET2 = "166,169-170,175,178-179,182-183,199-203,206"


def span(s):
    o = set()
    for p in s.split(","):
        a, _, b = p.partition("-")
        o |= set(range(int(a), int(b or a) + 1))
    return o


HR2P = {"Hr1": 4, "Hr2": 3, "Hr3": 2, "Hr4": 6, "Hr5": 7, "Hr6": 5}   # reference pocket Hr id of the x5 run -> pocket number of the manuscript


def x5_cands():
    """Mean-shift candidates for O14965 on the Boltz-2 structure (x5 run): {key: [(residues, matched label)]}, same keys as CAND."""
    ln = X5C.read_text(encoding="utf-8").splitlines()
    out = {}
    for l in ln[1:]:
        r = dict(zip(ln[0].split("	"), l.split("	")))
        if r["mode"] != "apo_E" or r["rank"] == "ATP":
            continue
        key = r["method"].replace("P2", "P2Rank") + (r["seed"] if r["seed"] != "-" else "")
        m = f"pocket {HR2P[r['matched_ref'].split('_')[1]]} (candidate {r['rank']}, {float(r['jaccard']):.2f})" if r["matched_ref"] else ""
        out.setdefault(key, []).append((r["residues"], m))
    assert list(out) == list(CAND) and [len(v) for v in out.values()] == [9, 2, 2, 3, 4, 3, 4, 5, 4]
    return out


def table_candidates():
    unk, p2 = span(UNK), span(POCKET2) - span(UNK)
    L = ["| Grouping | Method | Seed | Candidates | Highest Jaccard index of a candidate with the second pocket | Rank of that candidate | Reference pocket matched by a candidate |", "|---|---|---|---:|---:|---:|---|"]
    names = {"P2Rank": "P2Rank", "c0": NAME["c0"], "c1": NAME["c1"], "Q": "ESM2+Probe+MCNN", "DC": "DeepCoF-MCNN"}
    for gname, src in (("Mean-shift", x5_cands()), ("Single linkage", CAND)):
        for key, cands in src.items():
            meth = "Q" if key.startswith("Q") else "DC" if key.startswith("DC") else key
            seed = key[-4:] if meth in ("Q", "DC") else "–"
            js = [len((span(r) - unk) & p2) / len((span(r) - unk) | p2) for r, _ in cands]
            best = max(range(len(js)), key=lambda i: (js[i], -i))
            matched = "; ".join(m for _, m in cands if m) or "none"
            L.append(f"| {gname} | {names[meth]} | {seed} | {len(cands)} | {js[best]:.2f} | {best + 1 if js[best] > 0 else '–'} | {matched} |")
    return "\n".join(L)


DATA = MS.parent / "pocket_ranking" / "s1_data"
LABELS, SPLITS = DATA / "s1_labels_single_2026-12-04.tsv", {"seq": DATA / "s1_split_single_2026-12-04.tsv", "dom": DATA / "s1_split_domain_2026-12-04.tsv"}


def spans(s):
    o = set()
    for p in s.split(","):
        if p:
            a, _, b = p.partition("-")
            o |= set(range(int(a), int(b or a) + 1))
    return o


def read_labels():
    out = {}
    for l in LABELS.read_text(encoding="utf-8").splitlines()[1:]:
        u, n, pos, keep = l.split("\t")
        out[u] = (int(n), spans(pos), spans(keep))
    return out


def read_split(key):
    return [dict(zip(("u", "cluster", "outer", "r0", "r1", "r2", "r3", "r4"), l.split("\t"))) for l in SPLITS[key].read_text(encoding="utf-8").splitlines()[1:]]


def table_folds(key):
    """Composition of the five folds: the test part of a fold (clusters, proteins, scored residues, positive residues, rate) and the validation and training proteins used when that fold is the test part."""
    lab, sp = read_labels(), read_split(key)
    L = ["| Fold | Clusters | Proteins | Scored residues | Positive residues | Positive rate | Validation proteins | Training proteins |", "|---|---:|---:|---:|---:|---:|---:|---:|"]
    tot = [0, 0, 0, 0, 0]
    for f in range(5):
        t = [r for r in sp if r["outer"] == str(f)]
        n, p = sum(len(lab[r["u"]][2]) for r in t), sum(len(lab[r["u"]][1]) for r in t)
        v, tr = sum(r[f"r{f}"] == "validation" for r in sp), sum(r[f"r{f}"] == "train" for r in sp)
        L.append(f"| {f} | {len({r['cluster'] for r in t})} | {len(t)} | {n:,} | {p:,} | {p / n:.3f} | {v} | {tr} |")
        tot = [tot[0] + len({r['cluster'] for r in t}), tot[1] + len(t), tot[2] + n, tot[3] + p]
    L.append(f"| All | {len({r['cluster'] for r in sp})} | {len(sp)} | {tot[2]:,} | {tot[3]:,} | {tot[3] / tot[2]:.3f} | | |")
    return "\n".join(L)


def table_cov_header(t):
    return t.replace("| Top-1 | Top-3 | Top-5 | Top-10 | ATP candidate", "| Matched at Top-1 | Matched at Top-3 | Matched at Top-5 | Matched at Top-10 | ATP candidate")


LONG6 = MS.parent / "pocket_ranking" / "results_long6_s1" / "long6_counts.tsv"


def table_long6():
    """Table 18: six long kinases, Top-k hit rate (share of the 6 kinases with a matched reference pocket), mean and SD over three seeds for the two models, one value for the baselines; mean-shift (x5 run) beside density peaks and single linkage (the last two rebuilt in the same run and equal to the stored long6_counts.tsv)."""
    cols = "construction method seed name n_kinase h1 h3 h5 h10 cand t1_3 t2_3 t3_3 t1_10 t2_10 t3_10".split()
    rows = [dict(zip(cols, l.split("	"))) for l in X5L6.read_text(encoding="utf-8").splitlines()[1:] if l]
    assert all(r["n_kinase"] == "6" for r in rows) and len(rows) == 27
    old = [l.split("	")[:10] for l in LONG6.read_text(encoding="utf-8").splitlines()[1:] if l]
    assert sorted(old) == sorted([[r[c] for c in cols[:10]] for r in rows if r["construction"] != "ms"])
    def cell(m, c, col):
        v = [int(r[col]) / 6 for r in rows if r["construction"] == c and r["method"] == m]
        return ms(v) if len(v) > 1 else f"{v[0]:.3f}"
    def cand(m, c):
        v = [int(r["cand"]) / 6 for r in rows if r["construction"] == c and r["method"] == m]
        return ms(v, 1) if len(v) > 1 else f"{v[0]:.1f}"
    L = ["| Method | Mean-shift: Top-1 | Top-3 | Top-10 | Candidates per kinase | Density peaks: Top-3 | Candidates per kinase | Single linkage: Top-3 | Candidates per kinase |", "|---|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for m in ("P2", "c0", "c1", "DC", "Q"):
        L.append(f"| {NAME[m]} | {cell(m, 'ms', 'h1')} | {cell(m, 'ms', 'h3')} | {cell(m, 'ms', 'h10')} | {cand(m, 'ms')} | {cell(m, 'dp', 'h3')} | {cand(m, 'dp')} | {cell(m, 'sl', 'h3')} | {cand(m, 'sl')} |")
    return "\n".join(L)


def build():
    rows = read_counts("d7_counts.tsv", "d10_counts.tsv", "d11_counts.tsv")
    blocks = {"T4": table_main(rows), "T5": table_main_strata(rows), "S24N": table_checks(rows), "T13S": table_split(rows), "S24D": table_dp(rows)}
    d6 = d6_blocks()
    assert len(d6) == 9
    blocks["T7"] = d6_table(d6[6][1])
    for i, (title, r) in enumerate(d6, 1):
        blocks[f"S{i}"] = d6_table(r)
    for name, v in (("S10", "V1"), ("S11", "V2"), ("S12", "V3"), ("S13", "V4"), ("S14", "V5"), ("S19", "V6")):
        blocks[name] = table_variant(rows, v)
    blocks["S15"] = table_cov_header(table_cov(rows))
    blocks["S20"] = table_main_cov(rows)
    blocks["S24"] = table_grid(rows)
    blocks["S22"] = table_variant(rows, "V0")
    blocks["S23"] = table_x1()
    blocks.update(residue_blocks())
    blocks["S21"] = table_unknown(rows)
    blocks.update(aurka_blocks())
    blocks["S17"] = table_candidates()
    blocks["T2"], blocks["T2D"] = table_folds("seq"), table_folds("dom")
    blocks["T15"] = table_long6()
    # the two splits are compared in Section 3.1 only (Tables 4 and 5, S22); every other pocket table uses the sequence-cluster split
    for n in ["S24N", "T7", "S15", "S19", "S21"] + [f"S{i}" for i in range(1, 15)]:
        blocks[n] = "\n".join(l for l in blocks[n].split("\n") if "| domain clusters |" not in l)
    # Table 14 of the manuscript: the rows of S7 without the random scores and without the column of the split (the models are those of the sequence-cluster folds)
    blocks["T7"] = table_peeling(blocks["S7"])
    return blocks, rows, d6


def selftest():
    blocks, rows, d6 = build()
    g = group(rows, "V0")
    assert abs(statistics.mean(rate(g, ("P2", "-"), "h3")) - 0.209) < 5e-4 and abs(statistics.mean(rate(g, ("c1", "-"), "h3")) - 0.163) < 5e-4
    # the main table of the server: DeepCoF-MCNN Top-3 by seed 0.070, 0.093, 0.070; ESM2+Probe+MCNN 0.070, 0.116, 0.023
    assert [round(x, 3) for x in rate(g, ("DC", "seq"), "h3")] == [0.070, 0.093, 0.070] and [round(x, 3) for x in rate(g, ("Q", "seq"), "h3")] == [0.070, 0.116, 0.023]
    # T3 stratum of DeepCoF-MCNN, domain split, seed 2028: 1 of 14 kinases
    assert g[("DC", "dom")][2]["t3a"] == "1" and sum(NSTRATA.values()) == 62
    # d6 (means of three seeds, rounded) against d7: the first d6 table is the rules of Table 4
    k1m1 = {r.split("|")[1].strip() + "/" + r.split("|")[2].strip(): r for r in d6[0][1][2:]}
    for m, s, key in (("DC", "seq", "DeepCoF-MCNN/seq"), ("Q", "dom", "ESM2+Probe+MCNN/dom")):
        cells = [x.strip() for x in k1m1[key].strip("|").split("|")]
        assert abs(float(cells[4]) - statistics.mean(rate(g, (m, s), "h3"))) < 1.1e-3, (key, cells[4])
    # shape: Table 4 has 7 rows, the checks table 7, every d6 table 8 rows
    assert blocks["S24N"].count("\n") == 6 and all(blocks[f"S{i}"].count("\n") == 7 for i in range(1, 10)) and "domain clusters" not in blocks["S15"] + blocks["S19"] + blocks["S21"] + blocks["T7"]
    t13 = blocks["T13S"]; assert t13.count(chr(10)) == 5 and "| DeepCoF-MCNN | domain clusters | 0.132 ± 0.013 | 0.264 ± 0.048 | 0.318 ± 0.075 | 0.333 ± 0.088 | 0.312 ± 0.081 | 0.059 ± 0.000 | 0.048 ± 0.041 |" in t13 and "| ESM2+Probe+MCNN | domain clusters | 0.171 ± 0.013 | 0.240 ± 0.027 | 0.333 ± 0.036 | 0.372 ± 0.040 |" in t13 and "Density" not in t13 + blocks["T4"] + blocks["T5"] + blocks["T7"]
    dp = blocks["S24D"]; assert dp.count(chr(10)) == 8 and "| DeepCoF-MCNN | domain clusters | 4.0 | 0.101 ± 0.013 | 0.264 ± 0.036 | 0.310 ± 0.036 | 0.310 ± 0.036 | 0.269 ± 0.049 | 0.078 ± 0.034 | 0.119 ± 0.041 |" in dp and "| DeepCoF-MCNN | sequence clusters | 4.4 | 0.178 ± 0.013 | 0.302 ± 0.000 | 0.380 ± 0.036 | 0.380 ± 0.036 |" in dp
    t14 = blocks["T7"]; assert "Random residue scores" in blocks["S7"] and "Random" not in t14 and "Split" not in t14 and "domain" not in t14 and t14.count(chr(10)) == 10 and "| DeepCoF-MCNN | Mean-shift | 5.4 | 0.178 | 0.326 | 0.395 | 0.403 | 0.095 | 0.119 | 21.7 |" in t14 and "| DeepCoF-MCNN | Peeling | 7.2 | 0.163 | 0.295 | 0.364 | 0.388 | 0.048 | 0.095 | 24.7 |" in t14 and "| P2Rank | – | 10.0 | 0.070 | 0.209 |" in t14
    r8 = blocks["T8"].split("\n"); assert len(r8) == 8 and "| DeepCoF-MCNN | 250,307 | 0.1161 ± 0.0043 | 0.1455 ± 0.0083 |" in blocks["T8"] and "permuted" not in blocks["T8"] and "Random" not in blocks["T8"]
    assert blocks["T9"].count("\n") == 8 and blocks["T10"].count("\n") == 5 and blocks["T11"].count("\n") == 5 and "Random" not in blocks["T10"] + blocks["T11"] and blocks["S16A"].count(chr(10)) == 8 and blocks["S16B"].count(chr(10)) == 5 and blocks["S16C"].count(chr(10)) == 5 and "| 4, 8 | 228,547 | 0.1224 ± 0.0024 | +0.0062 |" in blocks["S16A"] and "| 1,280 (default) | 250,307 | 0.1161 ± 0.0043 |" in blocks["S16B"] and "0.0812 ± 0.0019" in blocks["S16C"]
    assert "| DeepCoF-MCNN | 3 | 0.178 ± 0.027 | 0.326 ± 0.047 | 0.395 ± 0.023 | 0.403 ± 0.013 |" in blocks["T4"] and "| P2Rank | 1 | 0.070 | 0.209 | 0.256 | 0.372 |" in blocks["T4"] and "95%" not in blocks["T4"] and "none" not in blocks["T4"] + blocks["T5"] and blocks["T4"].count(chr(10)) == 6 and "domain" not in blocks["T4"] + blocks["T5"]
    assert "| DeepCoF-MCNN | 0.387 | 0.098 | 0.095 | 0.473 | 0.157 | 0.119 |" in blocks["T5"] and "| DeepCoF-MCNN | sequence clusters | 14.3 | 19.3 | 16.7 | 21.7 |" in blocks["S20"] and blocks["S24"].count(chr(10)) == 5
    assert "| DeepCoF-MCNN | 3333 / 3333 | 3333 / 3333 | 2222 / 2222 |" in blocks["S23"] and "| ESM2+Probe+MCNN | 2333 / 3333 | 1222 / 3333 | 2222 / 2222 |" in blocks["S23"] and "| P2Rank | 0001 / 0111 | 0001 / 0111 | 0001 / 0111 |" in blocks["S23"] and blocks["S22"].count("\n") == 8
    l6 = blocks["T15"].split("\n")
    assert len(l6) == 7 and l6[5] == "| DeepCoF-MCNN | 0.167 ± 0.000 | 0.167 ± 0.000 | 0.167 ± 0.000 | 5.1 ± 0.8 | 0.167 ± 0.167 | 4.7 ± 0.3 | 0.056 ± 0.096 | 0.9 ± 0.1 |" and l6[3].startswith("| Probe-only, fragments alone (c0) | 0.167 | 0.167 | 0.167 | 1.2 |"), l6
    s17 = blocks["S17"].split(chr(10)); assert len(s17) == 20 and "| Mean-shift | DeepCoF-MCNN | 2028 | 4 | 0.33 | 1 | pocket 2 (candidate 1, 0.33); pocket 7 (candidate 2, 0.39) |" in s17 and "| Single linkage | DeepCoF-MCNN | 2028 | 1 | 0.26 | 1 | pocket 3 (0.33) |" in s17
    assert ms([0.1, 0.2]) == "0.150 ± 0.071" and ms([0.5], 1, False) == "0.5"
    print("selftest ok: Table 4 cells equal the server main table, d6 K1xM1 equals d7 V0 to rounding, strata denominators 31 + 17 + 14, shapes of", len(blocks), "tables")


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        selftest()
    else:
        blocks, _, _ = build()
        OUT.write_text("\n".join(f"<<{k}>>\n{v}\n<</{k}>>\n" for k, v in blocks.items()), encoding="utf-8", newline="\n")
        print("wrote", OUT, len(blocks), "tables")
