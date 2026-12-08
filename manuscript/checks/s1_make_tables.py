"""Pocket tables of the single-label rerun (2026-12-04), made from the stored count files, so that no number of a table is typed by hand.
Inputs: pocket_ranking/results_meanshift/ (x3, x4, x5 counts and reports of the runs with mean-shift, sigma 4 A, tau 0.3), results_s1/ (residue-level reports), results_experimental_structure/ and s1_data/ (labels and splits).
Output: manuscript/checks/s1_tables_2026-12-04.md, blocks "<<NAME>>" ... "<</NAME>>" (markdown tables) that checks/s1_splice.py puts into the manuscript.
  python -X utf8 checks/s1_make_tables.py            write the blocks
  python -X utf8 checks/s1_make_tables.py --selftest rebuild known cells (main table of the server, d6 against d7) and the shape of every table
"""
import decimal, pathlib, re, statistics, sys

MS = pathlib.Path(__file__).resolve().parent.parent
RES = MS.parent / "pocket_ranking" / "results_s1"
OUT = MS / "checks" / "s1_tables_2026-12-04.md"
NK, NSTRATA, NREF = 43, {"1": 31, "2": 17, "3": 14}, 114
COLS = "variant method split seed cand h1 h3 h5 h10 t1a t2a t3a t1b t2b t3b cov1 cov3 cov5 cov10 atp atp1 ci3".split()
NAME = {"P2": "P2Rank", "c0": "Probe-only, fragments alone (c0)", "c1": "Probe-only, with ADP (c1)", "Q": "ESM2+Probe+MCNN", "DC": "DeepCoF-MCNN"}
SPLIT = {"-": "not used", "seq": "sequence clusters", "dom": "domain clusters"}
ORDER = [("P2", "-"), ("c0", "-"), ("c1", "-"), ("DC", "seq"), ("Q", "seq"), ("DC", "dom"), ("Q", "dom")]






def ms(vals, nd=3, pm=True):
    m = statistics.mean(vals)
    if len(vals) == 1 or not pm:
        return f"{m:.{nd}f}"
    return f"{m:.{nd}f} ± {statistics.stdev(vals):.{nd}f}"


def rate(g, key, col, den=NK):
    return [int(r[col]) / den for r in g[key]]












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


X8 = RES.parent / "results_meanshift" / "x8_pocket_selected_2026-12-07.tsv"


def x8_cell(split, m, metric):
    """-> (mean, 95% interval, difference DeepCoF-MCNN minus m with its interval) from x8 (cluster bootstrap of the kinases); the column names of the file are in tools/x8_pocket_boot_budget.py."""
    f = lambda v: str(decimal.Decimal(v).quantize(decimal.Decimal("0.001"), rounding=decimal.ROUND_HALF_UP)).replace("-", "−")   # the file keeps 4 decimals, so a tie such as 0.3125 rounds up
    for l in X8.read_text(encoding="utf-8").splitlines()[1:]:
        d = l.split(chr(9))
        if d[0] == split and d[1] == m and d[2] == metric:
            return d[3], ("–" if d[5] == "NA" else f"{f(d[5])} to {f(d[6])}"), ("–" if d[7] == "NA" else f"{f(d[7])} ({f(d[8])} to {f(d[9])})")
    raise KeyError((split, m, metric))


def table_main(rows):
    """Table 11: mean-shift, the grouping of the results (x3 report, sequence-cluster split); density peaks is in table_dp, the domain-cluster split in table_split."""
    x = x3_tables()
    L = ["| Method | Runs | Top-1 | Top-3 | Top-5 | Top-10 | Top-3, 95% interval | Top-3, DeepCoF-MCNN minus method (95% interval) | Candidates per kinase |", "|---|---:|---|---|---|---|---|---|---|"]
    for m, s in ORDER:
        if s == "dom":
            continue
        v = x["top"][m]
        j = 0 if m == "P2" else 1
        _, iv, df = x8_cell("seq", m, "h3")
        L.append(f"| {NAME[m]} | {1 if m in ('P2', 'c0', 'c1') else 3} | " + " | ".join(v[i + j] for i in (0, 2, 4, 6)) + f" | {iv} | {df} | {x8_cell('seq', m, 'n_cand')[0]} |")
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
    L = ["| Method | Folds | Top-1 | Top-3 | Top-5 | Top-10 | T1 Top-3 | T2 Top-3 | T3 Top-3 | Top-3, 95% interval |", "|---|---|---|---|---|---|---|---|---|---|"]
    for m, sp in [("DC", "seq"), ("DC", "dom"), ("Q", "seq"), ("Q", "dom")]:
        L.append(f"| {NAME[m]} | {SPLIT[sp]} | " + " | ".join(ms(xrate(g, MSW, sp, m, c)) for c in ("h1", "h3", "h5", "h10")) + " | " +
                 " | ".join(ms(xrate(g, MSW, sp, m, f"t{q}_3", NSTRATA[q])) for q in "123") + f" | {x8_cell(sp, m, 'h3')[1]} |")
    return chr(10).join(L)






def table_main_cov(rows):
    """S20: reference pockets matched at Top-3 and Top-10 (of 114), two grouping scales, sequence-cluster split (x3 report)."""
    x = x3_tables()
    L = ["| Method | Split | Top-3 | Top-10 |", "|---|---|---|---|"]
    for m, s in ORDER:
        if s == "dom":
            continue
        v = [c.split(" / ") for c in x["cov"][m]]
        L.append(f"| {NAME[m]} | {SPLIT[s]} | {v[1][0]} | {v[1][1]} |")
    return "\n".join(L)


def table_grid(rows):
    """S24: Top-3 and Top-10 of the two models over the grid of the width sigma and of the assignment of mean-shift, beside density peaks (x3 report)."""
    g = x3_tables()["grid"]
    head = [""] + [f"σ = {s} Å, {a}" for s in (3, 4, 5, 6) for a in ("hard", "τ = 0.3")]
    assert len(head) + 1 == len(g[0]) and g[0][1] == "DP", g[0]
    g = [head] + [[r[0]] + r[2:] for r in g[1:]]
    g = [["Setting"] + [r[0] for r in g[1:]]] + [[g[0][j]] + [r[j] for r in g[1:]] for j in range(1, len(g[0]))]   # one row per setting, one column per model and k
    return "\n".join(["| " + " | ".join(r) + " |" for r in g[:1]] + ["|---|" + "---|" * (len(g[0]) - 1)] + ["| " + " | ".join(r) + " |" for r in g[1:]])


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
    L = ["| Method | Structure | Top-1 | Top-3 | Top-5 | Top-10 |", "|---|---|---|---|---|---|"]
    for m, i in cols:
        for st, d in zip(("Boltz-2", "4J8N"), msd[m].split(" / ")):
            L.append(f"| {NAME[m]} | {st} | " + " | ".join(f"{x} of 3" if m in ("Q", "DC") else x for x in d) + " |")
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
H5 = ["Macro AUPR over clusters", "Macro AUPR over proteins", "Micro AUPR", "AUROC"]
W0 = 6   # column of "Micro AUPR without fold 0" in the rows of the files; the tables of Section 3 leave it out
keep = lambda c: c[:W0] + c[W0 + 1:]


X7 = RES / "x7_residue_selected_2026-12-07.tsv"


def x7_cols(split, arm, ref=7):
    """Two cells from x7 (cluster bootstrap of the macro AUPR over clusters): 95% interval, and the difference from ESM2+MCNN with its interval."""
    f = lambda v: f"{float(v):.4f}".replace("-", "−")
    for l in X7.read_text(encoding="utf-8").splitlines()[1:]:
        d = l.split(chr(9))
        if d[0] == split and d[1] == arm and d[2] == "mc":
            iv = f"{f(d[5])} to {f(d[6])}"
            return iv, ("–" if d[ref] == "NA" else f"{f(d[ref])} ({f(d[ref + 1])} to {f(d[ref + 2])})")
    raise KeyError((split, arm))


XI = " | 95% interval of the macro AUPR over clusters |"   # 2026-12-08 (Loc): Tables 4 and 5 (T8, T9) no longer give the difference from ESM2+MCNN
XHD = XI + " Model minus DeepCoF-MCNN (95% interval) |"


def residue_blocks():
    six = {r[0]: r for r in md_rows("s1_family_2026-12-04.md", "The six models at the default", 8)}
    test = {r[0]: r for r in md_rows("s1_test_scores_2026-12-04.md", "Single-label test scores", 6)}
    assert set(six) == set(MODELS6)
    L = ["| Model | Parameters | Validation AUPR | " + " | ".join(H5) + XI, "|---|---:|---|---|---|---|---|---|"]
    for m in MODELS6:
        r = six[m]; L.append(f"| {m} | {int(r[1]):,} | " + " | ".join(keep(r)[2:]) + " | " + x7_cols("seq44", m)[0] + " |")
    perm = test["DeepCoF-MCNN, labels permuted (seed 2026)"]; rnd = test["random scores (mean of 200 draws)"]
    out = {"T8": "\n".join(L)}
    sh = md_rows("s1_shuf_2026-12-04.md", "Shuffled Boltz-2 groups", 8)
    L = ["| Model | Parameters | Validation AUPR | " + " | ".join(H5) + XI, "|---|---:|---|---|---|---|---|---|"]
    arm9 = {"DeepCoF-MCNN": "DeepCoF-MCNN", "ESM2+MCNN": "ESM2+MCNN"}
    for g in "SGQ": arm9[f"DeepCoF-MCNN, {g} shuffled"] = f"DeepCoF-MCNN_{g}_shuffled"
    arm9["DeepCoF-MCNN, SGQ shuffled"] = "DeepCoF-MCNN_three_groups_shuffled"
    for r in (r for r in sh if "size control" not in r[0]):
        L.append(f"| {r[0].replace(' shuffled', ' shuffled across proteins')} | {int(r[1]):,} | " + " | ".join(keep(r)[2:]) + " | " + x7_cols("seq44", arm9[r[0]])[0] + " |")
    out["T9"] = "\n".join(L)
    for key, marker in (("T10", "Own models and published"), ("T11", "Same models on the subset")):
        rows = sorted(md_rows("s1_external_2026-12-04.md", marker, 6), key=lambda r: {"DeepCoF-MCNN": 0, "ESM2+Probe+MCNN": 1}.get(r[0], 2))
        L = ["| Model | Runs | Macro AUPR over clusters | Macro AUPR over proteins | Micro AUPR | AUROC" + XHD, "|---|---|---|---|---|---|---|---|"]
        for r in rows:
            if r[0] in ("ESM2+MLP", "ESM2+MCNN", "ESM2+Pairformer+MCNN", "ESM2+Geometry+MCNN", "random scores"):
                continue
            name = {"random scores": "Random scores"}.get(r[0], r[0])
            arm = {"LBS-pLM (published)": "LBS-pLM", "P2Rank (published, probability)": "P2Rank"}.get(name, name)
            L.append(f"| {name} | {r[1]} | " + " | ".join(r[2:]) + " | " + " | ".join(x7_cols("seq44" if key == "T10" else "seq14", arm, 10)) + " |")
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
        return f"| {label} | {int(r[1]):,} | {r[2]} | " + " | ".join(keep(r)[3:]) + " |"
    L = ["| Windows | Parameters | Validation AUPR | " + head + " |", "|---|---:|---|---|---|---|---|"]
    for w in ["4,8", "2,4,8", "4,8,16", "8,16,32", "16,32,64", "4,8,16,32", "4,8,16,32,64"]:
        L.append(row(w, "1280", w.replace(",", ", ") + (" (default)" if w == "4,8,16" else "")))
    out["S16A"] = NL.join(L)
    L = ["| Block width | Parameters | Validation AUPR | " + head + " |", "|---:|---:|---|---|---|---|---|"]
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
    for gname, src in (("Mean-shift", x5_cands()),):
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






def table_long6():
    """Table 18: six long kinases, Top-k hit rate (share of the 6 kinases with a matched reference pocket), mean and SD over three seeds for the two models, one value for the baselines; mean-shift (x5 run) beside density peaks and single linkage (the last two rebuilt in the same run and equal to the stored long6_counts.tsv)."""
    cols = "construction method seed name n_kinase h1 h3 h5 h10 cand t1_3 t2_3 t3_3 t1_10 t2_10 t3_10".split()
    rows = [dict(zip(cols, l.split("	"))) for l in X5L6.read_text(encoding="utf-8").splitlines()[1:] if l]
    assert all(r["n_kinase"] == "6" and r["construction"] == "ms" for r in rows) and len(rows) == 9
    def cell(m, c, col):
        v = [int(r[col]) / 6 for r in rows if r["construction"] == c and r["method"] == m]
        return ms(v) if len(v) > 1 else f"{v[0]:.3f}"
    def cand(m, c):
        v = [int(r["cand"]) / 6 for r in rows if r["construction"] == c and r["method"] == m]
        return ms(v, 1) if len(v) > 1 else f"{v[0]:.1f}"
    L = ["| Method | Top-1 | Top-3 | Top-10 | Candidates per kinase |", "|---|---:|---:|---:|---:|"]
    for m in ("P2", "c0", "c1", "DC", "Q"):
        L.append(f"| {NAME[m]} | {cell(m, 'ms', 'h1')} | {cell(m, 'ms', 'h3')} | {cell(m, 'ms', 'h10')} | {cand(m, 'ms')} |")
    return "\n".join(L)


def build():
    blocks = {"T4": table_main(None), "T5": table_main_strata(None), "T13S": table_split(None)}
    blocks["S20"] = table_main_cov(None)
    blocks["S24"] = table_grid(None)
    blocks["S23"] = table_x1()
    blocks.update(residue_blocks())
    blocks.update(aurka_blocks())
    blocks["S17"] = table_candidates()
    blocks["T2"], blocks["T2D"] = table_folds("seq"), table_folds("dom")
    blocks["T15"] = table_long6()
    return blocks


def selftest():
    blocks = build()
    t13 = blocks["T13S"]; assert t13.count(chr(10)) == 5 and "| DeepCoF-MCNN | domain clusters | 0.132 ± 0.013 | 0.264 ± 0.048 | 0.318 ± 0.075 | 0.333 ± 0.088 | 0.312 ± 0.081 | 0.059 ± 0.000 | 0.048 ± 0.041 |" in t13 and "| ESM2+Probe+MCNN | domain clusters | 0.171 ± 0.013 | 0.240 ± 0.027 | 0.333 ± 0.036 | 0.372 ± 0.040 |" in t13 and "Density" not in t13 + blocks["T4"] + blocks["T5"]
    r8 = blocks["T8"].split("\n"); assert len(r8) == 8 and "| DeepCoF-MCNN | 250,307 | 0.1161 ± 0.0043 | 0.1455 ± 0.0083 |" in blocks["T8"] and "permuted" not in blocks["T8"] and "Random" not in blocks["T8"]
    assert blocks["T9"].count("\n") == 7 and blocks["T10"].count("\n") == 5 and blocks["T11"].count("\n") == 5 and "Random" not in blocks["T10"] + blocks["T11"] and blocks["S16A"].count(chr(10)) == 8 and blocks["S16B"].count(chr(10)) == 5 and blocks["S16C"].count(chr(10)) == 5 and "| 4, 8 | 228,547 | 0.1224 ± 0.0024 | 0.1355 ± 0.0017 |" in blocks["S16A"] and "| 1,280 (default) | 250,307 | 0.1161 ± 0.0043 |" in blocks["S16B"] and "0.0812 ± 0.0019" in blocks["S16C"]
    assert "| DeepCoF-MCNN | 3 | 0.178 ± 0.027 | 0.326 ± 0.047 | 0.395 ± 0.023 | 0.403 ± 0.013 | 0.198 to 0.429 | – | 5.36 |" in blocks["T4"] and "| P2Rank | 1 | 0.070 | 0.209 | 0.256 | 0.372 | 0.081 to 0.313 | 0.116 (−0.027 to 0.250) | 9.98 |" in blocks["T4"] and "| Probe-only, with ADP (c1) | 1 | 0.186 | 0.279 | 0.279 | 0.279 | 0.135 to 0.400 | 0.047 (−0.064 to 0.152) | 2.42 |" in blocks["T4"] and "95%" not in blocks["T4"].split(chr(10))[0].replace("95% interval", "").replace("(95% interval)", "") and "none" not in blocks["T4"] + blocks["T5"] and blocks["T4"].count(chr(10)) == 6 and "domain" not in blocks["T4"] + blocks["T5"]
    assert "| DeepCoF-MCNN | 0.387 | 0.098 | 0.095 | 0.473 | 0.157 | 0.119 |" in blocks["T5"] and "| DeepCoF-MCNN | sequence clusters | 16.7 | 21.7 |" in blocks["S20"] and blocks["S24"].count(chr(10)) == 9 and "| σ = 4 Å, τ = 0.3 | 0.326 | 0.403 | 0.202 | 0.326 |" in blocks["S24"]
    assert blocks["S23"].count(chr(10)) == 11 and "| DeepCoF-MCNN | 4J8N | 3 of 3 | 3 of 3 | 3 of 3 | 3 of 3 |" in blocks["S23"] and "| ESM2+Probe+MCNN | Boltz-2 | 2 of 3 | 3 of 3 | 3 of 3 | 3 of 3 |" in blocks["S23"] and "| P2Rank | Boltz-2 | 0 | 0 | 0 | 1 |" in blocks["S23"] and "| P2Rank | 4J8N | 0 | 1 | 1 | 1 |" in blocks["S23"]
    l6 = blocks["T15"].split("\n")
    assert len(l6) == 7 and l6[5] == "| DeepCoF-MCNN | 0.167 ± 0.000 | 0.167 ± 0.000 | 0.167 ± 0.000 | 5.1 ± 0.8 |" and l6[3].startswith("| Probe-only, fragments alone (c0) | 0.167 | 0.167 | 0.167 | 1.2 |"), l6
    s17 = blocks["S17"].split(chr(10)); assert len(s17) == 11 and "| Mean-shift | DeepCoF-MCNN | 2028 | 4 | 0.33 | 1 | pocket 2 (candidate 1, 0.33); pocket 7 (candidate 2, 0.39) |" in s17
    assert "| 0.1053 to 0.1903 |" in blocks["T8"] and "| 0.0657 to 0.1115 |" in blocks["T9"] and "minus" not in blocks["T8"] + blocks["T9"] and all(l.count("|") == 9 for l in (blocks["T8"] + "\n" + blocks["T9"]).split("\n")) and "| 0.0550 to 0.1031 | −0.0674 (−0.1039 to −0.0360) |" in blocks["T10"] and "| 0.1249 to 0.2934 | – |" in blocks["T11"] and "| 0.126 to 0.374 |" in t13   # intervals of x7 and x8
    assert ms([0.1, 0.2]) == "0.150 ± 0.071" and ms([0.5], 1, False) == "0.5"
    print("selftest ok: Table 4 cells, strata denominators 31 + 17 + 14, shapes of", len(blocks), "tables")


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        selftest()
    else:
        blocks = build()
        OUT.write_text("\n".join(f"<<{k}>>\n{v}\n<</{k}>>\n" for k, v in blocks.items()), encoding="utf-8", newline="\n")
        print("wrote", OUT, len(blocks), "tables")
