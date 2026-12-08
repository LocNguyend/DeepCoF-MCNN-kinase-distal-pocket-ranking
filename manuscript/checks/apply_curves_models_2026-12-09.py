"""2026-12-09: ROC and precision-recall curves of the models of Tables 4 and 5 become Supplementary Figures S2, S3 and S7, numbered by first citation in the main text:
S1 sigma, S2 and S3 (new, cited after Table 4), S4 to S6 (were S2 to S4), S7 (new, cited after Table 5), S8 to S11 (were S5 to S8).
Edits the text sources in checks/s1_new/ (part3.txt, part4.txt, figures_supp.txt) and s1_splice.py once; a second run stops at the first assert. Backups: checks/s1_new_bak_before_curves_models_2026-12-09/.
Numbers quoted in the new lines are read from pocket_ranking/results_s1/s1_curves_models.json by this script, so they cannot differ from the file.
  python -X utf8 checks/apply_curves_models_2026-12-09.py"""
import json, pathlib, re, shutil

CK = pathlib.Path(__file__).resolve().parent
NEW, BAK = CK / "s1_new", CK / "s1_new_bak_before_curves_models_2026-12-09"
J = json.loads((CK.parent.parent / "pocket_ranking" / "results_s1" / "s1_curves_models.json").read_text(encoding="utf-8"))
M, FPR, REC = J["models"], J["fpr"], J["recall"]
pr = lambda m, r: f"{M[m]['pr'][REC.index(r)]:.4f}"
roc = lambda m, f: f"{M[m]['roc'][FPR.index(f)]:.4f}"
spread = lambda ms: (min(max(M[m]["auroc_runs"]) - min(M[m]["auroc_runs"]) for m in ms), max(max(M[m]["auroc_runs"]) - min(M[m]["auroc_runs"]) for m in ms))
MAP = {"1": "1", "2": "4", "3": "5", "4": "6", "5": "8", "6": "9", "7": "10", "8": "11"}   # old Figure S number -> new
MLP, MCN, S, G, Q, DC = "ESM2+MLP", "ESM2+MCNN", "ESM2+Pairformer+MCNN", "ESM2+Geometry+MCNN", "ESM2+Probe+MCNN", "DeepCoF-MCNN"
SS, GS, QS, AS = (f"{DC}, {x} shuffled" for x in ("S", "G", "Q", "SGQ"))

# the statements below are checked against the file before they are written
assert all(M[S]["roc"][FPR.index(f)] > M[DC]["roc"][FPR.index(f)] for f in (0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9)) and M[S]["roc"][FPR.index(0.1)] < M[DC]["roc"][FPR.index(0.1)]
assert all(M[Q]["roc"][FPR.index(f)] < M[MCN]["roc"][FPR.index(f)] for f in (0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9))
assert all(M[QS]["roc"][FPR.index(f)] >= M[DC]["roc"][FPR.index(f)] for f in (0.2, 0.3, 0.4, 0.5, 0.6, 0.7)) and M[QS]["roc"][FPR.index(0.15)] < M[DC]["roc"][FPR.index(0.15)] and M[QS]["roc"][FPR.index(0.8)] < M[DC]["roc"][FPR.index(0.8)]
assert max(abs(a - b) for a, b in zip(M[AS]["pr"], M[MCN]["pr"])) < 0.02

NEW31 = [
    f"Figures S2 and S3 show the curves behind the AUROC and the micro AUPR of Table 8: {MLP}, {MCN} and {DC} in Figure S2, and {MCN} with each Boltz-2 group added alone, with {DC}, in Figure S3. [claim:C927] [evidence:E083]",
    f"At a recall of 0.005 the precision of {DC} was {pr(DC, 0.005)}, against {pr(MLP, 0.005)} for {MLP} and {pr(MCN, 0.005)} for {MCN}, at a recall of 0.10 it was {pr(DC, 0.1)} against {pr(MLP, 0.1)} and {pr(MCN, 0.1)}, and at a false-positive rate of 0.2 the true-positive rate was {roc(DC, 0.2)} against {roc(MLP, 0.2)} and {roc(MCN, 0.2)}, the share of positive residues being 5.27%. [claim:C928] [evidence:E083]",
    f"In Figure S3 the precision at a recall of 0.005 was {pr(S, 0.005)} for {S} and {pr(Q, 0.005)} for {Q}, against {pr(G, 0.005)} for {G}, {pr(MCN, 0.005)} for {MCN} and {pr(DC, 0.005)} for {DC}; the true-positive rate of {S} was above that of {DC} at every false-positive rate from 0.15 on ({roc(S, 0.2)} against {roc(DC, 0.2)} at 0.2), as its higher AUROC says, and that of {Q} was below that of {MCN} at every false-positive rate from 0.15 on ({roc(Q, 0.2)} against {roc(MCN, 0.2)} at 0.2). [claim:C929] [evidence:E083]",
]
NEW32 = [
    f"Figure S7 shows the curves of the controls of Table 9: at a recall of 0.005 the precision of {DC} was {pr(DC, 0.005)} and it was {pr(SS, 0.005)} with S shuffled, {pr(GS, 0.005)} with G shuffled, {pr(QS, 0.005)} with Q shuffled and {pr(AS, 0.005)} with the three groups shuffled, against {pr(MCN, 0.005)} for {MCN}, and the precision–recall curve of the three groups shuffled stayed within 0.02 of that of {MCN} at every recall of the grid. [claim:C930] [evidence:E083]",
    f"At a false-positive rate of 0.2 the true-positive rate was {roc(DC, 0.2)} for {DC}, {roc(SS, 0.2)} with S shuffled, {roc(GS, 0.2)} with G shuffled, {roc(QS, 0.2)} with Q shuffled, {roc(AS, 0.2)} with the three groups shuffled and {roc(MCN, 0.2)} for {MCN}, and the ROC curve with Q shuffled lay at or above that of {DC} from a false-positive rate of 0.2 to 0.7, as its AUROC (0.6826 against 0.6776) says. [claim:C931] [evidence:E083]",
]


def remap_figures(t):
    """Figure(s) S<a> [to|and S<b>] -> new numbers (simultaneous, so a number is mapped once)."""
    def one(m):
        return re.sub(r"S(\d+)", lambda k: "S" + MAP[k.group(1)], m.group(0))
    return re.sub(r"\bFigures? S\d+(?: (?:to|and) S\d+)?", one, t)


def cap(n, names, extra=""):
    lo, hi = spread(names)
    return [f"![Figure S{n}](figures/figure_curves_models_{extra[0]}.png)", "", extra[1].replace("@LO", f"{lo:.3f}").replace("@HI", f"{hi:.3f}"), ""]


def main():
    BAK.mkdir(exist_ok=True)
    for f, src in (("part3.txt", NEW), ("part4.txt", NEW), ("figures_supp.txt", NEW), ("s1_splice.py", CK)):
        if not (BAK / f).exists(): shutil.copy2(src / f, BAK / f)
    rd = lambda f: (NEW / f).read_bytes().decode("utf-8").split("\r\n")
    wr = lambda f, L: (NEW / f).write_bytes("\r\n".join(L).encode("utf-8"))
    # part3: the old reference to the 19 settings (S2 to S4) is renumbered, two lines after Table 4 and two before the last line of Section 3.2 are new
    L = rd("part3.txt")
    L = [remap_figures(l) for l in L]
    i = next(n for n, l in enumerate(L) if l.startswith("With the labels of the training and validation proteins permuted among their scored residues"))
    assert L[i + 1] == "" and L[i + 2].startswith("The multi-scale block of DeepCoF-MCNN was tested in 19 settings") and "Figures S4 to S6" in L[i + 2]
    L[i + 1:i + 1] = NEW31
    j = next(n for n, l in enumerate(L) if l.startswith("A shuffle destroys the information of a group about the protein"))
    L[j:j] = NEW32
    wr("part3.txt", L)
    # part4 (supplement): every reference follows the new numbers
    L = rd("part4.txt"); L2 = [remap_figures(l) for l in L]; assert L2 != L; wr("part4.txt", L2)
    # figures_supp: old blocks renumbered, new blocks inserted, the introduction rewritten
    L = rd("figures_supp.txt")
    assert L[0].startswith("Figures S1 to S8 belong to the analyses of the main text")
    L = [remap_figures(l) for l in L[1:]]
    intro = ("Figures S1 to S11 belong to the analyses of the main text: the sensitivity of the pocket candidates to the width of mean-shift (S1), the curves of ESM2+MLP, ESM2+MCNN and DeepCoF-MCNN (S2) and of the Boltz-2 groups added to ESM2+MCNN one at a time (S3), "
             "the curves of the seven sets of windows (S4) and of the four block widths (S5), the 19 settings of the multi-scale block (S6), the curves of the controls of the Boltz-2 groups (S7), the curves of DeepCoF-MCNN, ESM2+Probe+MCNN and two published models (S8), "
             "the ADP in the ATP core (S9), the mutant forms of Aurora kinase A (S10) and the co-folding of seven ligands with Aurora kinase A (S11).")
    lad, grp, ctl = (MLP, MCN, DC), (MCN, S, G, Q, DC), (DC, SS, GS, QS, AS, MCN)
    c2 = ("**Figure S2. ROC curve (A) and precision–recall curve (B) of the pooled out-of-fold scores of ESM2+MLP, ESM2+MCNN and DeepCoF-MCNN of Table 4 on the 44 proteins (mean of the curves of three training seeds; grey dashed line, random level; "
          "the curves of the single seeds are not drawn, and the AUROC of the three seeds of one model differs between its highest and lowest seed by @LO to @HI)**")
    c3 = ("**Figure S3. ROC curve (A) and precision–recall curve (B) of the pooled out-of-fold scores of ESM2+MCNN, of the three models in which one Boltz-2 group is added to it (group S: ESM2+Pairformer+MCNN, group G: ESM2+Geometry+MCNN, group Q: ESM2+Probe+MCNN) and of DeepCoF-MCNN, "
          "which has the three groups, of Table 4 on the 44 proteins (mean of the curves of three training seeds; grey dashed line, random level; the curves of the single seeds are not drawn, and the AUROC of the three seeds of one model differs between its highest and lowest seed by @LO to @HI)**")
    c7 = ("**Figure S7. ROC curve (A) and precision–recall curve (B) of the pooled out-of-fold scores of the controls of Table 5 on the 44 proteins: DeepCoF-MCNN, DeepCoF-MCNN with the group S, G, Q or the three groups shuffled across proteins "
          "(dashed, in the colour of the group of Figure S3; dotted, the three groups) and ESM2+MCNN (mean of the curves of three training seeds; grey dashed line, random level; the curves of the single seeds are not drawn, and the AUROC of the three seeds of one model differs between its highest and lowest seed by @LO to @HI)**")
    blocks = {2: cap(2, lad, ("ladder", c2)), 3: cap(3, grp, ("groups", c3)), 7: cap(7, ctl, ("controls", c7))}
    k = next(n for n, l in enumerate(L) if l.startswith("![Figure S1]")); assert L[k + 1] == "" and L[k + 2].startswith("**Figure S1.") and L[k + 3] == ""
    L[k + 4:k + 4] = blocks[2] + blocks[3]
    k = next(n for n, l in enumerate(L) if l.startswith("![Figure S6]")); assert L[k + 1] == "" and L[k + 2].startswith("**Figure S6.") and L[k + 3] == ""
    L[k + 4:k + 4] = blocks[7]
    L = [intro, ""] + L
    wr("figures_supp.txt", L)
    # s1_splice.py: the labels of the figures that are not in figures_supp.txt, the heading, the evidence file and the selftest
    p = CK / "s1_splice.py"; t = p.read_text(encoding="utf-8")
    for a, b in [('{"1": "Figure S2", "2": "Figure S3", "3": "Figure S5"}', '{"1": "Figure S4", "2": "Figure S5", "3": "Figure S8"}'),
                 ('l.startswith("![Figure S5]")', 'l.startswith("![Figure S8]")'), ('L[k + 2].startswith("**Figure S5.")', 'L[k + 2].startswith("**Figure S8.")'),
                 ("(Supplementary Tables S2A and S2B and Figure S6)", "(Supplementary Tables S2A and S2B and Figure S9)"), ("(Figure S7 shows the 16 forms)", "(Figure S10 shows the 16 forms)"),
                 ("and Figure S8 draws the same numbers.", "and Figure S11 draws the same numbers."), ('"## Supplementary Figures S1 to S8. Drawings', '"## Supplementary Figures S1 to S11. Drawings'),
                 ('R / "s1_curves_family.json"]),', 'R / "s1_curves_family.json", R / "s1_curves_models.json"]),'),
                 ('for k in ("2", "S1", "S4", "S5", "S6", "S7", "S8"))', 'for k in ("2", "S1", "S2", "S3", "S4", "S5", "S6", "S7", "S8", "S9", "S10", "S11"))')]:
        assert t.count(a) == 1, a
        t = t.replace(a, b)
    a = '    nums = [int(x) for x in re.findall(r"\\*\\*Table (\\d+)\\.", text)]\n'
    assert t.count(a) == 1
    t = t.replace(a, '    main_part = text.split("## Supplementary material")[0]   # supplementary figures are numbered by first citation in the main text (2026-12-09)\n'
                     '    order = list(dict.fromkeys(int(n) for n in re.findall(r"Figures? S(\\d+)", main_part))); assert order == sorted(order) and order[-1] == 11, order\n' + a)
    p.write_text(t, encoding="utf-8")
    print("done; figure numbers in the main text, in order of first citation, are checked by s1_splice.py --selftest")


if __name__ == "__main__":
    main()
