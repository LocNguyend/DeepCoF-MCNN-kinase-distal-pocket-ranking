"""Figure 3 of the manuscript: the AURKA case (panels A to D), drawn from result files only.

  A  C-alpha trace of the apo structure that Boltz-2 predicted for AURKA (O14965), ATP pocket and second pocket marked
  B  score of DeepCoF-MCNN along the sequence (mean of three seeds), unknown residues left as gaps, label track below
  C  residues of the second pocket among the k highest scores, three seeds each, against the two numbers expected by chance
  D  highest Jaccard index of a candidate pocket (mean-shift) with the second pocket, by method and seed

Inputs (all under pocket_ranking/, read only):
  results/c6_all_kinases_2026-12-01.json         xyz, plddt, unk of O14965
  results/b1_pockets_2026-12-01_res3.tsv         residues of pocket O14965_p1 (ATP) and O14965_p2 (second pocket)
  s1_data/s1_labels_single_2026-12-04.tsv        positive and scored residues of the single label
  results/c4_aurka_scores_2026-12-01.json        residue scores (rounded; used for panel B only)
  results_s1/s1_model_compare.txt                residues of the second pocket among the top k, by seed (panel C)
  results_s1/s1_m5_null_report.txt               positive residues among the top k and the conditional null (panel C)
  results_meanshift/x5_aurka_ms_candidates_apo_2026-12-07.tsv   mean-shift candidates on the apo structure (panel D)

Output (new files, never overwritten without --force): figures_out/f03_aurka.{svg,pdf,png} and f03_aurka_provenance.json.
  python -X utf8 figures_code/f03_aurka.py --selftest     checks the inputs against numbers of the manuscript, draws to memory
  python -X utf8 figures_code/f03_aurka.py                draws the figure
Environment: matplotlib 3.11.2, numpy 2.5.5, pillow 13.0.0 (venv outside the repository; see figures_code/requirements_figures.txt).
"""
import argparse, csv, hashlib, io, json, pathlib, re, sys
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "figures_out"
F = dict(
    c6=ROOT / "results/c6_all_kinases_2026-12-01.json",
    pockets=ROOT / "results/b1_pockets_2026-12-01_res3.tsv",
    labels=ROOT / "s1_data/s1_labels_single_2026-12-04.tsv",
    scores=ROOT / "results/c4_aurka_scores_2026-12-01.json",
    compare=ROOT / "results_s1/s1_model_compare.txt",
    null=ROOT / "results_s1/s1_m5_null_report.txt",
    cands=ROOT / "results_meanshift/x5_aurka_ms_candidates_apo_2026-12-07.tsv",
)
UP = "O14965"
SEEDS = (2026, 2027, 2028)
KS = (10, 15, 20, 30, 50)
# colours: models as in manuscript/checks/s1_make_figure1.py; pockets from the Okabe-Ito set
C_DC, C_PR, C_P2R, C_C0, C_C1 = "#d55e00", "#cc79a7", "#6a3d9a", "#000000", "#7a7a7a"
C_ATP, C_P2, C_BOTH, C_REST, C_POS = "#0072b2", "#009e73", "#e69f00", "#c8c8c8", "#333333"
# Hr numbering of the candidate file -> pocket id of Section 2.8 (checked against the Jaccard values in --selftest)
HR2P = {"O14965_Hr2": "O14965_p3", "O14965_Hr3": "O14965_p2", "O14965_Hr4": "O14965_p6",
        "O14965_Hr5": "O14965_p7", "O14965_Hr6": "O14965_p5"}


def rng(s):
    out = set()
    for p in (s or "").split(","):
        p = p.strip()
        if not p:
            continue
        if "-" in p:
            a, b = p.split("-"); out |= set(range(int(a), int(b) + 1))
        else:
            out.add(int(p))
    return out


def sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def load():
    D = {}
    c6 = json.loads(F["c6"].read_text(encoding="utf-8"))[UP]
    D["n"] = c6["n"]; D["unk"] = set(c6["unk"]); D["plddt"] = np.array(c6["plddt"], float)
    D["xyz"] = np.array(c6["xyz"], float).reshape(-1, 3)
    pk = {r["pocket_id"]: rng(r["residues"]) for r in csv.DictReader(open(F["pockets"], encoding="utf-8"), delimiter="\t") if r["uniprot"] == UP}
    D["pocket_res"] = pk
    D["atp"] = pk[UP + "_p1"]; D["p2"] = pk[UP + "_p2"]
    lab = [r for r in csv.DictReader(open(F["labels"], encoding="utf-8"), delimiter="\t") if r["uniprot"] == UP][0]
    D["pos"] = rng(lab["pos"]); D["keep"] = rng(lab["keep"])
    sc = json.loads(F["scores"].read_text(encoding="utf-8"))["scores"]
    D["scores"] = {}
    for k in ("DeepCoF-MCNN s%d" % s for s in SEEDS):
        v = [float(x) if x.strip() != "" else np.nan for x in sc[k].split(",")]
        D["scores"][k] = np.array(v)
    # panel C: counts by seed
    cnt = {}
    for line in F["compare"].read_text(encoding="utf-8").splitlines():
        m = re.match(r"^(DeepCoF-MCNN|ESM2\+Probe\+MCNN)\s+(\d{4})\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+([\d.]+)\s*$", line)
        if m:
            cnt[(m.group(1), int(m.group(2)))] = [int(m.group(i)) for i in range(3, 8)]
    D["counts"] = cnt
    nul, seed = {}, None
    for line in F["null"].read_text(encoding="utf-8").splitlines():
        m = re.match(r"^\s+seed (\d{4})\s*$", line)
        if m:
            seed = int(m.group(1)); continue
        m = re.match(r"^\s+(\d+)\s+(\d+)\s+(\d+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s*$", line)
        if m and seed:
            nul[(seed, int(m.group(1)))] = dict(hits=int(m.group(2)), labelled=int(m.group(3)), uncond=float(m.group(4)),
                                                cond=float(m.group(5)), cond_obs=float(m.group(6)))
    D["null"] = nul
    # panel D: best Jaccard of a candidate with the second pocket (unknown residues removed from both)
    unk = D["unk"]; P2 = D["p2"] - unk
    rows = [r for r in csv.DictReader(open(F["cands"], encoding="utf-8"), delimiter="\t")
            if r["mode"] == "apo_E" and r["rank"] != "ATP" and r["predset"] in ("pub", "S1")]
    best = {}
    for r in rows:
        key = (r["method"], r["seed"])
        c = rng(r["residues"]) - unk
        j = len(c & P2) / len(c | P2) if (c | P2) else 0.0
        rec = best.setdefault(key, dict(j=-1.0, rank=None, matched=None, n=0))
        rec["n"] += 1
        if j > rec["j"] + 1e-12:
            rec.update(j=j, rank=int(r["rank"]), matched=r["matched_ref"], jmatch=float(r["jaccard"]) if r["jaccard"] else None, residues=c)
    D["best"] = best
    D["cand_rows"] = rows
    return D


# numbers of the manuscript used as checks (Tables 11, S1 and Section 3.5)
T11 = {("DeepCoF-MCNN", 2026): [4, 6, 7, 7, 7], ("DeepCoF-MCNN", 2027): [4, 5, 6, 6, 7], ("DeepCoF-MCNN", 2028): [6, 6, 6, 6, 8],
       ("ESM2+Probe+MCNN", 2026): [4, 4, 4, 7, 8], ("ESM2+Probe+MCNN", 2027): [4, 6, 8, 8, 9], ("ESM2+Probe+MCNN", 2028): [2, 2, 3, 3, 5]}
S1J = {("P2", "-"): 0.00, ("c0", "-"): 0.33, ("c1", "-"): 0.26, ("Q", "2026"): 0.20, ("Q", "2027"): 0.20, ("Q", "2028"): 0.14,
       ("DC", "2026"): 0.26, ("DC", "2027"): 0.14, ("DC", "2028"): 0.33}


def check(D):
    assert D["n"] == 403 and D["xyz"].shape == (403, 3) and len(D["plddt"]) == 403
    assert len(D["unk"]) == 145, len(D["unk"])
    scored = D["keep"]; assert len(scored) == 258 and not (scored & D["unk"])
    assert len(D["pos"]) == 54 and D["pos"] <= scored
    assert len(D["atp"]) == 56 and len(D["p2"]) == 14 and len(D["atp"] & D["p2"]) == 3
    assert D["p2"] <= D["pos"] and D["p2"] <= scored and D["atp"] <= scored
    assert len(D["p2"] - D["atp"]) == 11 and len(D["atp"] - D["p2"]) == 53
    for k, v in D["scores"].items():
        assert len(v) == 403, (k, len(v))
        assert not np.isnan(v).any(), k  # the file holds a score for every position; unknown residues are masked in the figure
    assert D["counts"] == T11, D["counts"]
    for s in SEEDS:
        for k in KS:
            n = D["null"][(s, k)]
            assert n["hits"] == T11[("DeepCoF-MCNN", s)][KS.index(k)]
            assert abs(n["uncond"] - k * 14 / 258) < 0.006
    # panel D must reproduce Table S1 (highest Jaccard of a candidate with the second pocket)
    for key, want in S1J.items():
        got = round(D["best"][key]["j"], 2) if D["best"][key]["j"] > 0 else 0.0
        assert abs(got - want) < 0.006, (key, got, want)
    # Hr numbering: the Jaccard of a matched candidate with the mapped pocket equals the file value
    unk = D["unk"]
    for r in D["cand_rows"]:
        if r["matched_ref"] in HR2P:
            c = rng(r["residues"]) - unk; P = D["pocket_res"][HR2P[r["matched_ref"]]] - unk
            assert abs(len(c & P) / len(c | P) - float(r["jaccard"])) < 0.002, r
    print("inputs OK: 403 residues, 258 scored, 54 positive, 145 unknown, ATP pocket 56, second pocket 14 (3 shared);",
          "Table 11 counts and Table S1 Jaccard values reproduced")


def rotate_view(D):
    """Orthographic view that puts the ATP pocket and the second pocket side by side in the image plane."""
    X = D["xyz"]; idx = lambda S: np.array(sorted(S)) - 1
    a = X[idx(D["atp"] - D["p2"])].mean(0); b = X[idx(D["p2"] - D["atp"])].mean(0)
    u = (b - a) / np.linalg.norm(b - a)
    Xc = X[idx(D["keep"])]; Xc = Xc - Xc.mean(0)
    w, V = np.linalg.eigh(np.cov(Xc.T)); v = V[:, np.argmax(w)]
    v = v - v.dot(u) * u
    if np.linalg.norm(v) < 1e-6:
        v = V[:, 1] - V[:, 1].dot(u) * u
    v /= np.linalg.norm(v); n = np.cross(u, v)
    R = np.stack([u, v, n])  # rows: image x, image y, depth
    return R


def figure(D):
    import matplotlib as mpl
    mpl.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                         "xtick.major.size": 2.5, "ytick.major.size": 2.5, "pdf.fonttype": 42, "svg.fonttype": "none", "axes.spines.top": False,
                         "axes.spines.right": False, "legend.frameon": False, "legend.fontsize": 7, "axes.labelsize": 7, "xtick.labelsize": 7, "ytick.labelsize": 7})
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    fig = plt.figure(figsize=(180 / 25.4, 165 / 25.4), layout="constrained")
    gs = fig.add_gridspec(2, 2, width_ratios=[0.9, 1.1], height_ratios=[1.1, 1.0])
    # ---- A
    ax = fig.add_subplot(gs[0, 0]); ax.set_aspect("equal"); ax.axis("off")
    R = rotate_view(D); P = D["xyz"] @ R.T
    first = min(D["keep"])  # residues before the first scored residue (1 to 115) are low-confidence tail, not drawn
    shown = np.arange(first - 1, 403)
    for i in shown[:-1]:
        both = (i + 1) in D["keep"] and (i + 2) in D["keep"]
        ax.plot(P[i:i + 2, 0], P[i:i + 2, 1], color="#8a8a8a" if both else "#d4d4d4", lw=0.7 if both else 0.5, solid_capstyle="round", zorder=1)
    only_atp, only_p2, both_p = D["atp"] - D["p2"], D["p2"] - D["atp"], D["atp"] & D["p2"]
    for S, col, mk, sz in ((only_atp, C_ATP, "o", 11), (only_p2, C_P2, "o", 14), (both_p, C_BOTH, "D", 13)):
        pts = P[np.array(sorted(S)) - 1]
        ax.scatter(pts[:, 0], pts[:, 1], s=sz, c=col, marker=mk, edgecolors="white", linewidths=0.4, zorder=3)
    ca = P[np.array(sorted(only_atp)) - 1].mean(0)[:2]; cb = P[np.array(sorted(only_p2)) - 1].mean(0)[:2]
    xs, ys = P[shown, 0], P[shown, 1]
    x0, x1, y0, y1 = xs.min(), xs.max(), ys.min(), ys.max(); pad = 6
    ax.set_xlim(x0 - pad, x1 + pad); ax.set_ylim(y0 - pad - 8, y1 + pad + 8)
    ax.annotate("ATP pocket\n(56 residues)", xy=ca, xytext=(ca[0] - 2, y1 + pad + 3), ha="center", va="bottom", color=C_ATP, fontsize=7, fontweight="bold",
                arrowprops=dict(arrowstyle="-|>", color=C_ATP, lw=0.7, shrinkA=0, shrinkB=3), zorder=5)
    ax.annotate("second pocket\n(14 residues)", xy=cb, xytext=(cb[0] + 2, y0 - pad - 3), ha="center", va="top", color=C_P2, fontsize=7, fontweight="bold",
                arrowprops=dict(arrowstyle="-|>", color=C_P2, lw=0.7, shrinkA=0, shrinkB=3), zorder=5)
    ax.plot([x0 - pad + 1, x0 - pad + 11], [y0 - pad + 2] * 2, color="black", lw=1.0); ax.text(x0 - pad + 6, y0 - pad + 3.2, "10 Å", ha="center", va="bottom", fontsize=7)
    ax.text(0.0, 1.0, "A", transform=ax.transAxes, fontsize=9, fontweight="bold", va="top")
    # ---- B
    sub = gs[0, 1].subgridspec(2, 1, height_ratios=[10, 1.1], hspace=0.05)
    axb = fig.add_subplot(sub[0]); axt = fig.add_subplot(sub[1], sharex=axb)
    mean = np.nanmean(np.stack([D["scores"]["DeepCoF-MCNN s%d" % s] for s in SEEDS]), axis=0)
    pos_ = np.arange(1, 404)
    col = []
    for r in pos_:
        col.append(C_BOTH if r in both_p else C_P2 if r in only_p2 else C_ATP if r in only_atp else C_REST)
    mean = mean.copy(); mean[np.array(sorted(D["unk"])) - 1] = np.nan  # unknown residues are not scored in the study: gaps
    ok = ~np.isnan(mean)
    axb.bar(pos_[ok], mean[ok], width=1.0, color=np.array(col)[ok], linewidth=0)
    axb.set_ylim(0, np.nanmax(mean) * 1.06); axb.set_ylabel("Score of DeepCoF-MCNN\n(mean of three seeds)")
    plt.setp(axb.get_xticklabels(), visible=False); axb.tick_params(axis="x", length=0)
    axb.legend(handles=[Patch(color=C_P2, label="second pocket only (11)"), Patch(color=C_BOTH, label="both pockets (3)"),
                        Patch(color=C_ATP, label="ATP pocket only (53)"), Patch(color=C_REST, label="other scored residues"),
                        Patch(color=C_POS, label="positive in the label (54)"),
                        Patch(facecolor="white", edgecolor="#8a8a8a", hatch="////", linewidth=0.0, label="unknown, not scored (145)")],
               loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncol=2, handlelength=1.0, borderaxespad=0.0, labelspacing=0.3, columnspacing=1.0)
    axt.set_ylim(0, 1); axt.set_yticks([])
    for sp in ("left", "bottom"):
        axt.spines[sp].set_visible(False)
    import matplotlib as _m; _m.rcParams["hatch.linewidth"] = 0.5
    run = None
    for r in range(1, 405):
        u = r in D["unk"]
        if u and run is None:
            run = r
        if (not u) and run is not None:
            axt.axvspan(run - 0.5, r - 0.5, facecolor="white", edgecolor="#8a8a8a", hatch="////", linewidth=0.0); run = None
    for r in D["pos"]:
        axt.bar(r, 1, width=1.0, color=C_POS, linewidth=0)
    axt.set_xlim(0, 404); axt.set_xlabel("Residue position in UniProt O14965")
    axt.spines["bottom"].set_visible(True); axt.set_xticks([1, 100, 200, 300, 403])
    axt.text(-0.015, 0.5, "Label", transform=axt.transAxes, ha="right", va="center", fontsize=7)
    axb.text(-0.17, 1.30, "B", transform=axb.transAxes, fontsize=9, fontweight="bold", va="top", ha="left")
    # ---- C
    axc = fig.add_subplot(gs[1, 0])
    offs = {"DeepCoF-MCNN": -0.17, "ESM2+Probe+MCNN": 0.17}; cols = {"DeepCoF-MCNN": C_DC, "ESM2+Probe+MCNN": C_PR}; jit = {2026: -0.06, 2027: 0.0, 2028: 0.06}
    for i, k in enumerate(KS):
        axc.hlines(k * 14 / 258, i - 0.4, i + 0.4, color="#555555", lw=0.8, ls=(0, (3, 2)), zorder=1)
        for m in offs:
            for s in SEEDS:
                axc.scatter(i + offs[m] + jit[s], D["counts"][(m, s)][i], s=14, color=cols[m], zorder=3, linewidths=0)
        for s in SEEDS:
            axc.scatter(i + offs["DeepCoF-MCNN"] + jit[s] + 0.0, D["null"][(s, k)]["cond_obs"], s=14, marker="D", facecolors="none", edgecolors="#555555", linewidths=0.6, zorder=2)
    axc.set_xticks(range(len(KS))); axc.set_xticklabels([str(k) for k in KS]); axc.set_xlim(-0.55, len(KS) - 0.45)
    axc.set_ylim(0, 10.5); axc.set_xlabel("k, number of highest scores"); axc.set_ylabel("Residues of the second pocket\namong the k highest scores")
    axc.legend(handles=[Line2D([], [], marker="o", ls="", color=C_DC, label="DeepCoF-MCNN, one dot per seed"),
                        Line2D([], [], marker="o", ls="", color=C_PR, label="ESM2+Probe+MCNN, one dot per seed"),
                        Line2D([], [], color="#555555", lw=0.8, ls=(0, (3, 2)), label="chance, 14k/258"),
                        Line2D([], [], marker="D", ls="", mfc="none", mec="#555555", mew=0.6, label="chance among positive residues (DeepCoF-MCNN)")],
               loc="upper left", bbox_to_anchor=(-0.05, -0.2), ncol=1, handletextpad=0.4, borderaxespad=0, labelspacing=0.3)
    axc.text(-0.2, 1.02, "C", transform=axc.transAxes, fontsize=9, fontweight="bold", va="top", ha="left")
    # ---- D
    axd = fig.add_subplot(gs[1, 1])
    order = [("P2", "-", "P2Rank", C_P2R), ("c0", "-", "Probe-only, fragments alone", C_C0), ("c1", "-", "Probe-only, with ADP", C_C1)] + \
            [("DC", str(s), "DeepCoF-MCNN, seed %d" % s, C_DC) for s in SEEDS] + [("Q", str(s), "ESM2+Probe+MCNN, seed %d" % s, C_PR) for s in SEEDS]
    hits = {}
    for r_i, (m, s, lab, colr) in enumerate(order):
        rec = D["best"][(m, s)]; j = max(rec["j"], 0.0)
        reach = j >= 0.25
        mp = HR2P.get(rec["matched"] or "", None)
        kind = "matched" if (reach and mp == "O14965_p2") else ("other" if reach else "below")
        hits[(m, s)] = (j, kind)
        y = len(order) - 1 - r_i
        if kind == "matched":
            axd.scatter(j, y, s=30, color=colr, zorder=3, linewidths=0)
        elif kind == "other":
            axd.scatter(j, y, s=30, marker="D", color=colr, zorder=3, linewidths=0)
        else:
            axd.scatter(j, y, s=30, facecolors="white", edgecolors=colr, linewidths=1.0, zorder=3)
        left = 0.05 < j < 0.25
        axd.text(j - 0.025 if left else j + 0.025, y, "%.2f" % j, va="center", ha="right" if left else "left", fontsize=7)
        axd.text(0.655, y, str(rec["n"]), va="center", ha="right", fontsize=7)
    axd.text(0.655, len(order) - 0.35, "candidates (n)", ha="right", va="bottom", fontsize=7)
    axd.axvline(0.25, color="#555555", lw=0.8, ls=(0, (3, 2)), zorder=1)
    axd.set_yticks(range(len(order))); axd.set_yticklabels([o[2] for o in order][::-1]); axd.set_xlim(-0.03, 0.66); axd.set_ylim(-0.7, len(order) - 0.1)
    axd.set_xticks([0, 0.1, 0.2, 0.3, 0.4, 0.5]); axd.set_xlabel("Highest Jaccard index with the second pocket")
    axd.legend(handles=[Line2D([], [], marker="o", ls="", color="#444444", label="candidate matched to the second pocket"),
                        Line2D([], [], marker="D", ls="", color="#444444", label="at least 0.25, candidate counted for another pocket"),
                        Line2D([], [], marker="o", ls="", mfc="white", mec="#444444", mew=1.0, label="below 0.25"),
                        Line2D([], [], color="#555555", lw=0.8, ls=(0, (3, 2)), label="match threshold 0.25")],
               loc="upper center", bbox_to_anchor=(0.35, -0.2), ncol=1, handletextpad=0.4, labelspacing=0.3, borderaxespad=0)
    axd.text(-0.62, 1.02, "D", transform=axd.transAxes, fontsize=9, fontweight="bold", va="top", ha="left")
    return fig, hits


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true"); ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    D = load(); check(D)
    fig, hits = figure(D)
    exp = {("P2", "-"): "below", ("c0", "-"): "matched", ("c1", "-"): "other", ("DC", "2026"): "other", ("DC", "2027"): "below", ("DC", "2028"): "matched",
           ("Q", "2026"): "below", ("Q", "2027"): "below", ("Q", "2028"): "below"}
    assert {k: v[1] for k, v in hits.items()} == exp, hits
    if a.selftest:
        buf = io.BytesIO(); fig.savefig(buf, format="png", dpi=100); assert buf.tell() > 20000
        print("selftest OK: panel D reproduces the statuses of Table S1 (second pocket matched by probe-only c0 and DeepCoF-MCNN seed 2028); figure draws in memory")
        return
    OUT.mkdir(exist_ok=True)
    paths = [OUT / ("f03_aurka." + e) for e in ("svg", "pdf", "png")] + [OUT / "f03_aurka_provenance.json"]
    if not a.force and any(p.exists() for p in paths):
        sys.exit("refusing to overwrite: " + ", ".join(p.name for p in paths if p.exists()))
    fig.savefig(paths[0]); fig.savefig(paths[1]); fig.savefig(paths[2], dpi=600)
    import matplotlib, PIL
    prov = dict(figure="Figure 3 (AURKA), plan figures_plan/figure_plan_2026-12-07.md", script=pathlib.Path(__file__).name,
                versions=dict(python=sys.version.split()[0], matplotlib=matplotlib.__version__, numpy=np.__version__, pillow=PIL.__version__),
                inputs={k: dict(path=str(v.relative_to(ROOT)), sha256=sha(v)) for k, v in F.items()},
                notes=["scores in c4_aurka_scores are rounded and are used for panel B only; counts of panel C come from s1_model_compare.txt",
                       "residues 1 to 115 (unknown, low pLDDT) are not drawn in panel A", "the score file holds a value at every position; unknown residues (not ranked in the study) are masked as gaps in panel B",
                       "result files of the pocket analysis have no recorded hash in the repository manifest; hashes above were computed at drawing time"],
                panel_D={"%s|%s" % k: dict(jaccard=round(v[0], 3), status=v[1]) for k, v in hits.items()})
    paths[3].write_text(json.dumps(prov, indent=1, ensure_ascii=False), encoding="utf-8")
    print("written:", ", ".join(p.name for p in paths))


if __name__ == "__main__":
    main()
