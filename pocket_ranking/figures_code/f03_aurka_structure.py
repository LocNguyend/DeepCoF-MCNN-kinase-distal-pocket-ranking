"""Structure figure of the AURKA case: the reference pockets on the apo structure that Boltz-2 predicted, and the candidate pockets of each
method (top three candidates, mean-shift) on the same view.  Panels: A reference pockets; B P2Rank; C probe-only (fragments alone);
D probe-only (with ADP); E to G DeepCoF-MCNN, seeds 2026 to 2028; H to J ESM2+Probe+MCNN, seeds 2026 to 2028.

LBS-pLM is not drawn: its pocket candidates were not built in the pocket analysis and its residue scores for AURKA are not among the files of
the repository (the manuscript reports 0 residues of the second pocket among its top k at every k).

Inputs: the files of f03_aurka.py (shared loader and checks).  Output (new files, never overwritten without --force):
  figures_out/f03_aurka_structure.{svg,pdf,png} and f03_aurka_structure_provenance.json
  python -X utf8 figures_code/f03_aurka_structure.py --selftest
  python -X utf8 figures_code/f03_aurka_structure.py
"""
import argparse, io, json, pathlib, sys
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import f03_aurka as B  # noqa: E402

PCOL = {"O14965_p2": "#009e73", "O14965_p3": "#e69f00", "O14965_p4": "#56b4e9", "O14965_p5": "#cc79a7", "O14965_p6": "#d55e00", "O14965_p7": "#0072b2"}
PTIER = {"O14965_p2": "T1", "O14965_p3": "T1", "O14965_p4": "T1", "O14965_p5": "T1", "O14965_p6": "T2", "O14965_p7": "T1"}
PANELS = [("ref", "-", "Reference pockets"), ("P2", "-", "P2Rank (published)"), ("c0", "-", "Probe-only, fragments alone"), ("c1", "-", "Probe-only, with ADP"),
          ("DC", "2026", "DeepCoF-MCNN, seed 2026"), ("DC", "2027", "DeepCoF-MCNN, seed 2027"), ("DC", "2028", "DeepCoF-MCNN, seed 2028"), None,
          ("Q", "2026", "ESM2+Probe+MCNN, seed 2026"), ("Q", "2027", "ESM2+Probe+MCNN, seed 2027"), ("Q", "2028", "ESM2+Probe+MCNN, seed 2028")]
NCAND = {("P2", "-"): 9, ("c0", "-"): 2, ("c1", "-"): 2, ("Q", "2026"): 3, ("Q", "2027"): 4, ("Q", "2028"): 3, ("DC", "2026"): 4, ("DC", "2027"): 5, ("DC", "2028"): 4}


def hull(pts):
    pts = sorted(map(tuple, pts))
    if len(pts) <= 2:
        return np.array(pts)
    def cr(o, a, b): return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
    lo = []
    for p in pts:
        while len(lo) >= 2 and cr(lo[-2], lo[-1], p) <= 0: lo.pop()
        lo.append(p)
    up = []
    for p in reversed(pts):
        while len(up) >= 2 and cr(up[-2], up[-1], p) <= 0: up.pop()
        up.append(p)
    return np.array(lo[:-1] + up[:-1])


def padded_hull(pts, r=3.0):
    th = np.linspace(0, 2 * np.pi, 12, endpoint=False)
    ring = np.array([[r * np.cos(t), r * np.sin(t)] for t in th])
    return hull(np.vstack([p + ring for p in pts]))


def cand_list(D, m, s):
    out = []
    for r in D["cand_rows"]:
        if r["method"] == m and r["seed"] == s:
            out.append(dict(rank=int(r["rank"]), res=B.rng(r["residues"]) - D["unk"], matched=B.HR2P.get(r["matched_ref"] or "", None),
                            j=float(r["jaccard"]) if r["jaccard"] else None))
    return sorted(out, key=lambda x: x["rank"])


def best_view(D, n=4000, seed=2026):
    """Rotation that spreads the centroids of the ATP pocket and of the six reference pockets as far apart as possible in the image plane
    (maximum of the smallest pairwise distance over n random rotations, seed fixed); the ATP pocket is put on the left."""
    rng = np.random.default_rng(seed); X = D["xyz"]
    cents = [X[np.array(sorted(D["atp"])) - 1].mean(0)] + [X[np.array(sorted(D["pocket_res"][p] - D["unk"])) - 1].mean(0) for p in PCOL]
    C = np.array(cents); best = (-1, None)
    for _ in range(n):
        Q, _r = np.linalg.qr(rng.normal(size=(3, 3)))
        if np.linalg.det(Q) < 0: Q[:, 0] = -Q[:, 0]
        c2 = C @ Q.T[:, :2]
        d = np.linalg.norm(c2[:, None] - c2[None], axis=-1)[np.triu_indices(len(c2), 1)].min()
        if d > best[0]: best = (d, Q)
    Q = best[1]
    if (C @ Q.T)[0, 0] > (C @ Q.T)[1:, 0].mean(): Q = Q * np.array([[-1], [1], [-1]])  # mirror image of a rotation is avoided: x and depth flipped together
    assert abs(np.linalg.det(Q) - 1) < 1e-9 and np.allclose(Q @ Q.T, np.eye(3))
    return Q, best[0]


def check(D):
    B.check(D)
    for k, n in NCAND.items():
        assert len(cand_list(D, *k)) == n, (k, len(cand_list(D, *k)))
    refs = json.loads(B.F["c6"].read_text(encoding="utf-8"))[B.UP]["refs"]
    assert sorted(r[0] for r in refs) == sorted(PCOL) and {r[0]: r[1] for r in refs} == PTIER
    # pockets of the plot are the reference pockets of the study with unknown residues removed; none is empty
    for p in PCOL:
        assert len(D["pocket_res"][p] - D["unk"]) > 0
    print("structure figure inputs OK: candidate counts (Table S1), six reference pockets with tiers")


def figure(D):
    import matplotlib as mpl
    mpl.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.linewidth": 0.6, "pdf.fonttype": 42, "svg.fonttype": "none", "legend.frameon": False,
                         "legend.fontsize": 7})
    import matplotlib.pyplot as plt
    from matplotlib.patches import Polygon, Patch
    from matplotlib.lines import Line2D
    R, dmin = best_view(D); P = D["xyz"] @ R.T
    first = min(D["keep"]); shown = np.arange(first - 1, 403)
    cand_res = set().union(*[c["res"] for sp in PANELS if sp and sp[0] != "ref" for c in cand_list(D, sp[0], sp[1]) if c["rank"] <= 3])
    roi = np.array(sorted(set().union(D["atp"], cand_res, *[D["pocket_res"][p] - D["unk"] for p in PCOL]))) - 1
    xs, ys = P[roi, 0], P[roi, 1]
    xl = (xs.min() - 8, xs.max() + 8); yl = (ys.min() - 8, ys.max() + 8)  # window on the pockets; the trace is clipped by it
    fig = plt.figure(figsize=(180 / 25.4, 150 / 25.4), layout="constrained")
    gs = fig.add_gridspec(3, 4, hspace=0.02, wspace=0.02)
    pk = {p: np.array(sorted(D["pocket_res"][p] - D["unk"])) for p in PCOL}
    atp = np.array(sorted(D["atp"]))
    letters = iter("ABCDEFGHIJ")
    summary = {}
    for idx, spec in enumerate(PANELS):
        ax = fig.add_subplot(gs[idx // 4, idx % 4])
        if spec is None:
            ax.axis("off")
            ax.legend(handles=[Patch(facecolor=PCOL[p], alpha=0.35, edgecolor=PCOL[p], label="pocket %s (%s)" % (p[-1], PTIER[p])) for p in PCOL] +
                      [Line2D([], [], color="#555555", lw=0.8, ls=(0, (1, 1.5)), label="ATP pocket"),
                       Line2D([], [], color="black", lw=1.1, label="candidate, rank in the white circle"), Line2D([], [], marker="o", color="black", ls="", ms=2.5, label="candidate residue")],
                      loc="center", handlelength=1.4, labelspacing=0.45, borderaxespad=0, handletextpad=0.5)
            continue
        m, s, title = spec
        ax.set_aspect("equal"); ax.set_xlim(*xl); ax.set_ylim(*yl); ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values(): sp.set_color("#bbbbbb"); sp.set_linewidth(0.5)
        for i in shown[:-1]:
            both = (i + 1) in D["keep"] and (i + 2) in D["keep"]
            ax.plot(P[i:i + 2, 0], P[i:i + 2, 1], color="#9a9a9a" if both else "#dcdcdc", lw=0.5 if both else 0.35, zorder=1, solid_capstyle="round")
        ax.add_patch(Polygon(padded_hull(P[atp - 1, :2], 2.0), closed=True, fill=False, ec="#555555", lw=0.7, ls=(0, (1, 1.5)), zorder=2))
        for p, idxs in pk.items():
            h = padded_hull(P[idxs - 1, :2], 3.0)
            ax.add_patch(Polygon(h, closed=True, fc=PCOL[p], ec=PCOL[p], alpha=0.22, lw=0.0, zorder=2))
            ax.add_patch(Polygon(h, closed=True, fill=False, ec=PCOL[p], lw=0.8, zorder=3))
            if m == "ref":
                c = P[idxs - 1, :2].mean(0)
                ax.text(c[0], c[1], p[-1], ha="center", va="center", fontsize=7, fontweight="bold", zorder=6,
                        bbox=dict(boxstyle="circle,pad=0.12", fc="white", ec=PCOL[p], lw=0.8))
        line = ""
        if m != "ref":
            cl = cand_list(D, m, s); top = [c for c in cl if c["rank"] <= 3]
            for c in top:
                idxs = np.array(sorted(c["res"]))
                pts = P[idxs - 1, :2]
                ax.add_patch(Polygon(padded_hull(pts, 2.2), closed=True, fill=False, ec="black", lw=1.0, zorder=4))
                ax.scatter(pts[:, 0], pts[:, 1], s=3.5, c="black", zorder=5, linewidths=0)
                cc = pts.mean(0)
                ax.text(cc[0], cc[1], str(c["rank"]), ha="center", va="center", fontsize=7, fontweight="bold", color="black", zorder=7,
                        bbox=dict(boxstyle="circle,pad=0.12", fc="white", ec="black", lw=0.8))
            parts = ["%d: %s" % (c["rank"], ("p%s %.2f" % (c["matched"][-1], c["j"])) if c["matched"] else "–") for c in top]
            later = ["%d: p%s %.2f" % (c["rank"], c["matched"][-1], c["j"]) for c in cl if c["rank"] > 3 and c["matched"]]
            line = " · ".join(parts) + ("\nlater: " + ", ".join(later) if later else "")
            summary["%s|%s" % (m, s)] = dict(candidates=len(cl), top3=parts, later=later)
        ax.set_title("%s  %s" % (next(letters), title), fontsize=7, loc="left", pad=2, fontweight="bold")
        if line:
            ax.text(0.5, -0.02, line, transform=ax.transAxes, ha="center", va="top", fontsize=7)
    return fig, summary


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true"); ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    D = B.load(); check(D)
    fig, summ = figure(D)
    # matches of the top three candidates stated in Table S1 and Section 3.5
    assert "1: p3 0.40" in summ["DC|2026"]["top3"][0] and "1: p2 0.33" in summ["DC|2028"]["top3"][0] and "1: p2 0.33" in summ["c0|-"]["top3"][0]
    assert summ["P2|-"]["later"] == ["7: p6 0.30"] and all(x.endswith("–") for x in summ["P2|-"]["top3"])
    if a.selftest:
        buf = io.BytesIO(); fig.savefig(buf, format="png", dpi=100); assert buf.tell() > 20000
        print("selftest OK: candidate matches reproduce Table S1 (e.g. DeepCoF-MCNN seed 2028 rank 1 to pocket 2, 0.33); figure draws in memory")
        return
    OUT = B.OUT; OUT.mkdir(exist_ok=True)
    paths = [OUT / ("f03_aurka_structure." + e) for e in ("svg", "pdf", "png")] + [OUT / "f03_aurka_structure_provenance.json"]
    if not a.force and any(p.exists() for p in paths):
        sys.exit("refusing to overwrite: " + ", ".join(p.name for p in paths if p.exists()))
    fig.savefig(paths[0]); fig.savefig(paths[1]); fig.savefig(paths[2], dpi=600)
    import matplotlib, PIL
    prov = dict(figure="AURKA structure figure (reference pockets and candidates)", script=pathlib.Path(__file__).name,
                versions=dict(python=sys.version.split()[0], matplotlib=matplotlib.__version__, numpy=np.__version__, pillow=PIL.__version__),
                inputs={k: dict(path=str(v.relative_to(B.ROOT)), sha256=B.sha(v)) for k, v in B.F.items()},
                notes=["orthographic projection of the Boltz-2 apo structure (C-alpha only), one view for every panel, chosen from 4000 random rotations (seed 2026) to spread the pocket centroids; overlaps in the picture are projections; the window is cut to the ATP pocket, the reference pockets and the drawn candidates",
                       "candidates are those of mean-shift in x5_aurka_ms_candidates_apo; only ranks 1 to 3 are drawn, later matches are written as text",
                       "reference pockets are the six of Section 2.8 (unknown residues removed); pocket numbers are those of the manuscript",
                       "LBS-pLM is not drawn: no pocket candidates and no residue scores for AURKA in the repository",
                       "result files of the pocket analysis have no recorded hash in the repository manifest; hashes were computed at drawing time"],
                panels=summ)
    paths[3].write_text(json.dumps(prov, indent=1, ensure_ascii=False), encoding="utf-8")
    print("written:", ", ".join(p.name for p in paths))


if __name__ == "__main__":
    main()
