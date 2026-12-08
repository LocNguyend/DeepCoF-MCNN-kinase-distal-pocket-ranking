"""2026-12-09: three curve slides after the table slides of Part 4 (res-ladder, res-groups, res-controls) and the new numbers of the supplementary figures (manuscript: S2, S3 and S7 are new,
S2 to S4 become S4 to S6, S5 becomes S8, S6 to S8 become S9 to S11). The numbers in the asides are read from pocket_ranking/results_s1/s1_curves_models.json.
Run once from this folder (a second run stops at the first assert):  python -X utf8 gen_model_curve_slides.py"""
import json, pathlib, re

HERE = pathlib.Path(__file__).resolve().parent
SL = HERE / "project" / "slides"
J = json.loads((HERE.parent.parent / "results_s1" / "s1_curves_models.json").read_text(encoding="utf-8"))
M, F, R = J["models"], J["fpr"], J["recall"]
pr = lambda m, r: f"{M[m]['pr'][R.index(r)]:.4f}"
roc = lambda m, f: f"{M[m]['roc'][F.index(f)]:.4f}"
spread = lambda ms: [max(M[m]["auroc_runs"]) - min(M[m]["auroc_runs"]) for m in ms]
MLP, MCN, S, G, Q, DC = "ESM2+MLP", "ESM2+MCNN", "ESM2+Pairformer+MCNN", "ESM2+Geometry+MCNN", "ESM2+Probe+MCNN", "DeepCoF-MCNN"
SS, GS, QS, AS = (f"{DC}, {x} shuffled" for x in ("S", "G", "Q", "SGQ"))
BLOB = {"ladder": ("13c40653c94669b124495d3050321195", 586), "groups": ("5945a1504778a20409618dea1e83d884", 612), "controls": ("ad574c80dbc66f6774ebf7d1b17d8996", 636)}
above = lambda a, b, fs: all(M[a]["roc"][F.index(f)] > M[b]["roc"][F.index(f)] for f in fs)

# statements of the asides, checked against the file
assert above(MLP, DC, (0.5, 0.6, 0.7, 0.8, 0.9)) and not above(MLP, DC, (0.4,))
assert above(S, DC, (0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9)) and above(MCN, Q, (0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9))
assert all(M[QS]["roc"][F.index(f)] >= M[DC]["roc"][F.index(f)] for f in (0.2, 0.3, 0.4, 0.5, 0.6, 0.7))
assert max(abs(a - b) for a, b in zip(M[AS]["pr"], M[MCN]["pr"])) < 0.02
sp = lambda ms: f"{min(spread(ms)):.3f} to {max(spread(ms)):.3f}"
auroc = lambda m: sum(M[m]["auroc_runs"]) / 3

SLIDES = {
    "res-ladder-curves": ("ladder", "Figure S2", "The lift is at the top of the ranking",
        "Figure S2: ROC curve (A) and precision-recall curve (B) of ESM2+MLP, ESM2+MCNN and DeepCoF-MCNN on the 44 proteins, mean of three training seeds",
        f"Time: 0.5 min. Figure S2 shows the curves behind the AUROC and the micro AUPR of Table 4 for the sequence-only {MLP}, {MCN} and {DC}, pooled over the 44 proteins and averaged over three seeds. "
        f"The lift is at the top of the ranking: at a recall of 0.005 the precision of {DC} is {pr(DC, 0.005)} against {pr(MLP, 0.005)} and {pr(MCN, 0.005)}, at a recall of 0.10 it is {pr(DC, 0.1)} against {pr(MLP, 0.1)} and {pr(MCN, 0.1)}, and the share of positive residues is 5.27 percent. "
        f"In the ROC curve the three models are closer: at a false-positive rate of 0.2 the true-positive rate is {roc(DC, 0.2)} against {roc(MLP, 0.2)} and {roc(MCN, 0.2)}, and the curve of {MLP} lies above that of {DC} from a false-positive rate of 0.5 on. "
        f"The AUROC of the three seeds of one model differs between its highest and lowest seed by {sp((MLP, MCN, DC))}, more than the {auroc(DC) - auroc(MLP):.3f} between {DC} and {MLP}; the single seeds are not drawn. [Manuscript Figure S2.]"),
    "res-groups-curves": ("groups", "Figure S3", "S and Q lift the top of the ranking, G does not",
        "Figure S3: ROC curve (A) and precision-recall curve (B) of ESM2+MCNN, the three models with one Boltz-2 group added, and DeepCoF-MCNN on the 44 proteins, mean of three training seeds",
        f"Time: 0.5 min. Figure S3 shows the curves behind Table 4 for the groups added one at a time to {MCN}. At a recall of 0.005 the precision is {pr(S, 0.005)} with S, {pr(Q, 0.005)} with Q and {pr(G, 0.005)} with G, against {pr(MCN, 0.005)} without a group and {pr(DC, 0.005)} for the three groups, "
        f"so S and Q lift the top of the ranking and G does not. In the ROC curve the model with S is above {DC} from a false-positive rate of 0.15 on ({roc(S, 0.2)} against {roc(DC, 0.2)} at 0.2), which agrees with its higher AUROC, {auroc(S):.4f} against {auroc(DC):.4f}; "
        f"the model with Q is below {MCN} from 0.15 on ({roc(Q, 0.2)} against {roc(MCN, 0.2)} at 0.2), and has the lowest AUROC of the six, {auroc(Q):.4f}. "
        f"The AUROC of the three seeds of one model differs between its highest and lowest seed by {sp((MCN, S, G, Q, DC))}; the single seeds are not drawn. [Manuscript Figure S3.]"),
    "res-controls-curves": ("controls", "Figure S7", "Shuffling S or Q cuts the top of the ranking",
        "Figure S7: ROC curve (A) and precision-recall curve (B) of DeepCoF-MCNN, of DeepCoF-MCNN with the group S, G, Q or the three groups shuffled across proteins, and of ESM2+MCNN on the 44 proteins, mean of three training seeds",
        f"Time: 0.5 min. Figure S7 shows the curves behind Table 5. At a recall of 0.005 the precision of {DC} is {pr(DC, 0.005)}; it is {pr(SS, 0.005)} with S shuffled and {pr(QS, 0.005)} with Q shuffled, so shuffling S or Q cuts the top of the ranking, and {pr(GS, 0.005)} with G shuffled, which leaves it. "
        f"With the three groups shuffled the precision-recall curve stays within 0.02 of that of {MCN} at every recall of the grid ({pr(AS, 0.005)} against {pr(MCN, 0.005)} at 0.005). "
        f"The ROC curve does not separate the controls as the macro AUPR does: at a false-positive rate of 0.2 the true-positive rate is {roc(QS, 0.2)} with Q shuffled against {roc(DC, 0.2)} for {DC}, and the curve with Q shuffled lies at or above that of the main model from 0.2 to 0.7, its AUROC being {auroc(QS):.4f} against {auroc(DC):.4f}. "
        f"The AUROC of the three seeds of one model differs between its highest and lowest seed by {sp((DC, SS, GS, QS, AS, MCN))}, the largest being that of the three groups shuffled; the single seeds are not drawn. [Manuscript Figure S7.]"),
}
MAP = {"1": "1", "2": "4", "3": "5", "4": "6", "5": "8", "6": "9", "7": "10", "8": "11"}
ORDER = {"res-ladder": "res-ladder-curves", "res-groups": "res-groups-curves", "res-controls": "res-controls-curves"}


def main():
    for sid, (key, fig, title, alt, aside) in SLIDES.items():
        assert not (SL / f"{sid}.html").exists(), sid
        blob, h = BLOB[key]
        assert len(aside) < 4000
        (SL / f"{sid}.html").write_text(
            f'<section id="{sid}">\n<p class="eyebrow">Supplementary · Part 4 · Experiments · {fig}</p>\n<h2>{title}</h2>\n'
            f'<div style="display:flex;justify-content:center"><img src="/_blob/{blob}" alt="{alt}" style="width:1260px;height:{h}px;object-fit:contain;background:#FFFFFF;border-radius:12px"></div>\n'
            f"<aside>{aside}</aside>\n</section>\n", encoding="utf-8")
    # the figures that moved: set-windows-curves S2 -> S4, set-widths-curves S3 -> S5, set-grid S4 -> S6, published-curves S5 -> S8, aurka-mut S7 -> S10, aurka-cofold S8 -> S11
    for sid in ("set-windows-curves", "set-widths-curves", "set-grid", "published-curves", "aurka-mut", "aurka-cofold"):
        p = SL / f"{sid}.html"; t = p.read_text(encoding="utf-8")
        t2 = re.sub(r"\bFigure S(\d+)\b", lambda m: "Figure S" + MAP[m.group(1)], t)
        assert t2 != t, sid
        p.write_text(t2, encoding="utf-8")
    d = json.loads((HERE / "project" / "deck.json").read_text(encoding="utf-8"))
    o = []
    for x in d["order"]:
        o.append(x)
        if x in ORDER: o.append(ORDER[x])
    assert len(o) == len(d["order"]) + 3
    d["order"] = o
    (HERE / "project" / "deck.json").write_text(json.dumps(d, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print("done:", len(o), "slides")


if __name__ == "__main__":
    main()
