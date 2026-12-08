"""AURKA case, second figure: (A) score of DeepCoF-MCNN along the sequence, (B) highest Jaccard index of a candidate pocket with the second pocket.
Panels come from f03_aurka.py (its panels B and D) and are re-lettered; the panel of counts among the k highest scores is not drawn.
Inputs: the files of f03_aurka.py.  Output (new files, never overwritten without --force): figures_out/f04_aurka_profile_candidates.{svg,pdf,png}
and f04_aurka_profile_candidates_provenance.json.
  python -X utf8 figures_code/f04_aurka_profile_candidates.py --selftest
  python -X utf8 figures_code/f04_aurka_profile_candidates.py
"""
import argparse, io, json, pathlib, sys
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import f03_aurka as B  # noqa: E402

EXP = {("P2", "-"): "below", ("c0", "-"): "matched", ("c1", "-"): "other", ("DC", "2026"): "other", ("DC", "2027"): "below", ("DC", "2028"): "matched",
       ("Q", "2026"): "below", ("Q", "2027"): "below", ("Q", "2028"): "below"}


def figure(D):
    import matplotlib as mpl
    mpl.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5,
                         "ytick.major.size": 2.5, "pdf.fonttype": 42, "svg.fonttype": "none", "axes.spines.top": False, "axes.spines.right": False,
                         "legend.frameon": False, "legend.fontsize": 7, "axes.labelsize": 7, "xtick.labelsize": 7, "ytick.labelsize": 7, "hatch.linewidth": 0.5})
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    C = B
    fig = plt.figure(figsize=(180 / 25.4, 125 / 25.4), layout="constrained")
    gs = fig.add_gridspec(2, 1, height_ratios=[1.0, 1.05])
    both_p = D["atp"] & D["p2"]; only_atp = D["atp"] - D["p2"]; only_p2 = D["p2"] - D["atp"]
    sub = gs[0].subgridspec(2, 1, height_ratios=[10, 1.1], hspace=0.05)
    axb = fig.add_subplot(sub[0]); axt = fig.add_subplot(sub[1], sharex=axb)
    mean = np.nanmean(np.stack([D["scores"]["DeepCoF-MCNN s%d" % s] for s in B.SEEDS]), axis=0)
    mean[np.array(sorted(D["unk"])) - 1] = np.nan  # the score file has a value at every position; unknown residues are not scored in the study
    pos_ = np.arange(1, 404)
    col = np.array([C.C_BOTH if r in both_p else C.C_P2 if r in only_p2 else C.C_ATP if r in only_atp else C.C_REST for r in pos_])
    ok = ~np.isnan(mean)
    axb.bar(pos_[ok], mean[ok], width=1.0, color=col[ok], linewidth=0)
    axb.set_ylim(0, np.nanmax(mean) * 1.06); axb.set_ylabel("Score of DeepCoF-MCNN\n(mean of three seeds)")
    plt.setp(axb.get_xticklabels(), visible=False); axb.tick_params(axis="x", length=0)
    axb.legend(handles=[Patch(color=C.C_P2, label="second pocket only (11)"), Patch(color=C.C_BOTH, label="both pockets (3)"), Patch(color=C.C_ATP, label="ATP pocket only (53)"),
                        Patch(color=C.C_REST, label="other scored residues"), Patch(color=C.C_POS, label="positive in the label (54)"),
                        Patch(facecolor="white", edgecolor="#8a8a8a", hatch="////", linewidth=0.0, label="unknown, not scored (145)")],
               loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncol=3, handlelength=1.0, borderaxespad=0.0, labelspacing=0.3, columnspacing=1.2)
    axt.set_ylim(0, 1); axt.set_yticks([])
    for sp in ("left",): axt.spines[sp].set_visible(False)
    run = None
    for r in range(1, 405):
        u = r in D["unk"]
        if u and run is None: run = r
        if (not u) and run is not None:
            axt.axvspan(run - 0.5, r - 0.5, facecolor="white", edgecolor="#8a8a8a", hatch="////", linewidth=0.0); run = None
    for r in D["pos"]: axt.bar(r, 1, width=1.0, color=C.C_POS, linewidth=0)
    axt.set_xlim(0, 404); axt.set_xlabel("Residue position in UniProt O14965"); axt.set_xticks([1, 100, 200, 300, 403])
    axt.text(-0.015, 0.5, "Label", transform=axt.transAxes, ha="right", va="center", fontsize=7)
    axb.text(-0.1, 1.38, "A", transform=axb.transAxes, fontsize=9, fontweight="bold", va="top", ha="left")
    axd = fig.add_subplot(gs[1])
    order = [("P2", "-", "P2Rank (published)", C.C_P2R), ("c0", "-", "Probe-only, fragments alone", C.C_C0), ("c1", "-", "Probe-only, with ADP", C.C_C1)] + \
            [("DC", str(s), "DeepCoF-MCNN, seed %d" % s, C.C_DC) for s in B.SEEDS] + [("Q", str(s), "ESM2+Probe+MCNN, seed %d" % s, C.C_PR) for s in B.SEEDS]
    hits = {}
    for r_i, (m, s, lab, colr) in enumerate(order):
        rec = D["best"][(m, s)]; j = max(rec["j"], 0.0); reach = j >= 0.25
        mp = C.HR2P.get(rec["matched"] or "", None)
        kind = "matched" if (reach and mp == "O14965_p2") else ("other" if reach else "below"); hits[(m, s)] = (j, kind)
        y = len(order) - 1 - r_i
        if kind == "matched": axd.scatter(j, y, s=30, color=colr, zorder=3, linewidths=0)
        elif kind == "other": axd.scatter(j, y, s=30, marker="D", color=colr, zorder=3, linewidths=0)
        else: axd.scatter(j, y, s=30, facecolors="white", edgecolors=colr, linewidths=1.0, zorder=3)
        left = 0.05 < j < 0.25
        axd.text(j - 0.012 if left else j + 0.012, y, "%.2f" % j, va="center", ha="right" if left else "left", fontsize=7)
        axd.text(0.655, y, str(rec["n"]), va="center", ha="right", fontsize=7)
    axd.text(0.655, len(order) - 0.35, "candidates (n)", ha="right", va="bottom", fontsize=7)
    axd.axvline(0.25, color="#555555", lw=0.8, ls=(0, (3, 2)), zorder=1)
    axd.set_yticks(range(len(order))); axd.set_yticklabels([o[2] for o in order][::-1]); axd.set_xlim(-0.02, 0.66); axd.set_ylim(-0.7, len(order) - 0.1)
    axd.set_xticks([0, 0.1, 0.2, 0.3, 0.4, 0.5]); axd.set_xlabel("Highest Jaccard index of a candidate with the second pocket")
    axd.legend(handles=[Line2D([], [], marker="o", ls="", color="#444444", label="candidate matched to the second pocket"),
                        Line2D([], [], marker="D", ls="", color="#444444", label="at least 0.25, candidate counted for another pocket"),
                        Line2D([], [], marker="o", ls="", mfc="white", mec="#444444", mew=1.0, label="below 0.25"),
                        Line2D([], [], color="#555555", lw=0.8, ls=(0, (3, 2)), label="match threshold 0.25")],
               loc="upper left", bbox_to_anchor=(0.0, -0.22), ncol=2, handletextpad=0.4, labelspacing=0.3, columnspacing=1.5, borderaxespad=0)
    axd.text(-0.3, 1.04, "B", transform=axd.transAxes, fontsize=9, fontweight="bold", va="top", ha="left")
    return fig, hits


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true"); ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    D = B.load(); B.check(D)
    fig, hits = figure(D)
    assert {k: v[1] for k, v in hits.items()} == EXP, hits
    if a.selftest:
        buf = io.BytesIO(); fig.savefig(buf, format="png", dpi=100); assert buf.tell() > 20000
        print("selftest OK: panel B reproduces the statuses of Table S1; figure draws in memory"); return
    B.OUT.mkdir(exist_ok=True)
    paths = [B.OUT / ("f04_aurka_profile_candidates." + e) for e in ("svg", "pdf", "png")] + [B.OUT / "f04_aurka_profile_candidates_provenance.json"]
    if not a.force and any(p.exists() for p in paths):
        sys.exit("refusing to overwrite: " + ", ".join(p.name for p in paths if p.exists()))
    fig.savefig(paths[0]); fig.savefig(paths[1]); fig.savefig(paths[2], dpi=600)
    import matplotlib, PIL
    prov = dict(figure="AURKA score profile and candidate Jaccard", script=pathlib.Path(__file__).name,
                versions=dict(python=sys.version.split()[0], matplotlib=matplotlib.__version__, numpy=np.__version__, pillow=PIL.__version__),
                inputs={k: dict(path=str(v.relative_to(B.ROOT)), sha256=B.sha(v)) for k, v in B.F.items()},
                notes=["scores in c4_aurka_scores are rounded and the file has a value at every position; unknown residues are masked as gaps",
                       "highest Jaccard index recomputed from the candidate residues (unknown residues removed from both sets) and equal to Table S1",
                       "result files of the pocket analysis have no recorded hash in the repository manifest; hashes were computed at drawing time"],
                panel_B={"%s|%s" % k: dict(jaccard=round(v[0], 3), status=v[1]) for k, v in hits.items()})
    paths[3].write_text(json.dumps(prov, indent=1, ensure_ascii=False), encoding="utf-8"); print("written:", ", ".join(p.name for p in paths))


if __name__ == "__main__":
    main()
