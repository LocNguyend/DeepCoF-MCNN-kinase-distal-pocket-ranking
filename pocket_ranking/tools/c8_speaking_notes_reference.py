"""C8: speaking notes co them doan giai thich REFERENCE POCKET, doan demo viet lai cho trang 43 kinase (c7),
va sua cau o slide 4, 6, 11, 15 (xem FIXES).

  python -I -X utf8 pocket_ranking/tools/c8_speaking_notes_reference.py [--selftest]
Dung lai noi dung va bo ghi .docx cua c5_speaking_notes_docx.py (khong sua file do, khong ghi de ban cu).
Ra: pocket_ranking/results/speaking_notes_2026-12-01_ref.docx
--selftest va lan chay that deu tinh lai tu du lieu cac con so duoc doc trong doan moi.
"""
import collections, csv, json, pathlib, re, sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import c5_speaking_notes_docx as N

RES = pathlib.Path(__file__).resolve().parent.parent / "results"
PAGE = "c7_kinases_3d_2026-12-01.html"

N.OUT = RES / "speaking_notes_2026-12-01_ref.docx"

N.DEMO = ("Live demo · the interactive 3D page", "2", [
    "Now I will show an interactive 3D page that we built from our own pipeline, in the spirit of the concept animation you shared. It is a single file that opens in a browser without a network connection. It covers all 43 kinases of our endpoint, so no case is hand-picked. I can choose a kinase and one of nine methods: DeepCoF-MCNN and ESM2+Probe+MCNN with three seeds each, the probe-only ranking without and with ADP, and P2Rank.",
    "The structure is the Boltz-2 apo structure. The helices and strands are estimated from the C-alpha positions, for display only. The story has four steps. Step one shows the known ATP site. Step two colours every residue by the rank percentile of its score. Step three groups the top residues into ranked candidate pockets, and the candidate that matches the ATP site is taken out. Step four adds the answer key, the known distal pockets, and says whether a candidate is counted for them.",
    "One button opens the results on all 43 kinases. P2Rank is a Top-3 hit in 9 of 43 kinases, and DeepCoF-MCNN in 3 or 4 of 43 over three seeds. For known distal pockets at least 10 angstroms from the ATP site, DeepCoF-MCNN is a Top-3 hit in 0 of 14 kinases and P2Rank in 3 of 14.",
], "Open the file before the talk and press Motion if nothing moves. Keys: 1 to 4 change the step, left and right change the kinase, G opens the results on all kinases, Esc leaves.")

REF_TITLE = "Live demo · what the reference pockets are"
REF_MIN = 2.0
REF_PARAS = [
    "On the page there are two kinds of known sites. The known ATP site is what we are given. It is the starting point of the question. The answer key holds the known distal pockets, which the slides call the reference distal pockets. We use them to judge the candidates of a method. They are not an input to the method.",
    "Where do they come from? For each kinase we take the experimental structures in the PDB that Kincore annotates. In each one we find the residues within 4 angstroms of a bound ligand and map them to the UniProt numbering. Ligand copies whose residue sets overlap with a Jaccard index of at least 0.5 are grouped into one pocket, and the pocket is the union of their residues. A pocket becomes a reference distal pocket when at least one of its copies is a drug-like molecule that Kincore calls Allosteric. A pocket that is mostly the ATP site, with half or more of its residues in the ATP core, is left out of the evaluation.",
    "Each reference pocket also has a distance tier. T1 means next to the ATP site: it shares some residues with the ATP core, but less than half, or it comes within 5 angstroms. T2 is 5 to 10 angstroms away, and T3 is at least 10 angstroms away. In total there are 114 reference pockets on 43 kinases: 58 in T1, 23 in T2 and 33 in T3. 23 of the 43 kinases have only one.",
    "How is a candidate judged? We compare two sets of residues, after removing the residues with an unknown label. A candidate matches a reference pocket when the Jaccard index is at least 0.25. Each candidate counts for one reference pocket only, and each reference pocket is counted once. The best overlap is assigned first.",
    "On the screen, for Aurora kinase A, each orange button under Answer key is one known distal pocket. There are six, pocket 2 to pocket 7; pocket 1 is the ATP site. The tick shows that the selected method recovers that pocket. The large orange rings mark the selected pocket, and the small rings mark the others. White balls are the known ATP site. Green balls are counted guesses. When a method has guesses that are not counted, they are blue, or dark blue below rank 10. A ball inside a large ring is a residue that is also in the selected pocket. The box at the bottom left explains only the marks that are on the screen at that moment. Pocket 2 is our case study. It has 14 residues, and ligands that pass our drug-like filter were seen there in 41 PDB entries. It shares no residue with the ATP core, but it comes within 3.6 angstroms of it, so it is in tier T1. Here distal means outside the ATP site, not far from it.",
    "With DeepCoF-MCNN, seed 2026, there is one candidate of 10 residues. It shares 5 residues with pocket 2, a Jaccard of 0.26, and 6 residues with pocket 3, a Jaccard of 0.40. It can count only once, so it is counted for pocket 3. Pocket 3 is also in tier T1, and 4 of its 11 residues belong to the ATP core.",
    "Two limits. First, Kincore defines the class Allosteric by position, not by a proven effect on function, so we call these pockets distal ligand-binding pockets. Second, the answer key holds only what has been seen in a structure. A candidate that matches no reference pocket is counted as a miss, but that does not prove that no ligand can bind there.",
]
REF_CUE = ("If asked whether the model saw these pockets: the MCNN scores are out-of-fold, so the labels of the kinase on screen were not used to train the network that scores it. "
           "Our split still leaves two homologous pairs in different folds, ABL1 with SRC and KIT with FGFR2. P2Rank was not trained on our labels, and the probe-only ranking has no training. "
           "Why do the numbers start at 2: pocket 1 is the ATP site. "
           "Why 114 here and 119 on slide 11: of the 119 reference distal pockets, 3 are mostly the ATP site and 2 have a distance that could not be measured.")


# Sua loi cua c5 (khong sua file c5 de ban cu van dung lai duoc): (slide, cau cu, cau moi); slide co the sua ca dong cue
FIXES = [
    (4, "Thirty of the 36 entries for that pocket come from studies of the AURKA and TPX2 interaction.",
        "In our first grouping, which counts ligands of at least 15 heavy atoms, this pocket has 36 entries, and 30 of them come from studies of the AURKA and TPX2 interaction. The grouping we use for the pocket evaluation has no such size limit and finds 41 entries: 36 with ligands of at least 15 heavy atoms, and 5 with ligands of 11 to 14."),
    (6, "It is the reference, and it is removed from the candidates.",
        "It is the starting point, and the candidate that matches it is removed from the list."),
    (11, "After the drug-like filter, 44 kinases remain, with 985 positive residues and 119 reference distal pockets.",
        "After the drug-like filter, 44 kinases remain, with 119 reference distal pockets. That filter gave 985 positive residues. When we also require a resolution of 3.0 angstroms or better, there are 984."),
    (11, "After the filter: 44 kinases, 985 positives, 119 reference distal pockets.",
        "After the filter: 44 kinases, 119 reference distal pockets, and 984 positives (985 before the resolution filter)."),
    (15, "with the known ATP pocket in grey, pocket 2 as the amber ring with 14 residues, and pocket 3, the reference pocket next to the ATP site, as the thin grey ring. Teal residues are predicted pockets, numbered by rank among all predicted pockets.",
        "with the known ATP pocket in white, pocket 2 as the thick orange ring with 14 residues, and pocket 3, another reference pocket, as the thin pale orange ring. Both are in tier T1, next to the ATP site: pocket 2 shares no residue with the ATP core but comes within 3.6 angstroms of it, and 4 of the 11 residues of pocket 3 belong to the ATP core. Predicted pockets are blue, and a predicted pocket that is counted for a reference pocket is green. The numbers are ranks among all predicted pockets."),
    (15, "below the 0.25 rule.",
        "below the 0.25 rule. Its pocket 7 is green because it is counted for pocket 6, which is not drawn."),
    (15, "a Jaccard of 0.26, so pocket 2 is at rank 1 of 1.", "a Jaccard of 0.26, so on overlap alone it reaches pocket 2."),
    (15, "Across the three seeds, pocket 2 is recovered by DeepCoF-MCNN in one seed and by ESM2+Probe+MCNN in all three. Two cautions. The MCNN models return a single pocket for this kinase, so rank 1 is the only rank.",
        "Across the three seeds, the overlap with pocket 2 reaches 0.25 in one seed of DeepCoF-MCNN and in all three seeds of ESM2+Probe+MCNN. Under our one-to-one rule, however, pocket 2 is counted in none of the three seeds of DeepCoF-MCNN and in two of the three seeds of ESM2+Probe+MCNN. In the other runs the candidate matches pocket 3 better. Two cautions. In five of these six runs the model returns only one candidate for this kinase, so rank 1 is the only rank."),
]


def apply_fixes(parts):
    done = [0] * len(FIXES)

    def fix(n, text):
        for i, (slide, old, new) in enumerate(FIXES):
            if slide == n and old in text:
                text, done[i] = text.replace(old, new), done[i] + 1
        return text

    out = [(name, [(n, t, m, [fix(n, x) for x in paras], fix(n, cue) if cue else cue) for n, t, m, paras, cue in slides])
           for name, slides in parts]
    assert done == [1] * len(FIXES), ("moi cau cu phai gap dung mot lan", done)
    return out


def check_fixes(a):
    """cac con so trong cau sua cua slide 4, 11, 15"""
    cp = [r for r in csv.DictReader(open(RES / "b1_copies_2026-12-01_res3.tsv", encoding="utf-8"), delimiter="	")
          if r["pocket_id"] == "O14965_p2"]
    big = {r["pdb"] for r in cp if int(r["n_atoms"]) >= 15}
    small = [int(r["n_atoms"]) for r in cp if int(r["n_atoms"]) < 15]
    assert (len(big), len(small), min(small), max(small), len({r["pdb"] for r in cp})) == (36, 5, 11, 14, 41)
    for suffix, pos in (("_pdbfull", 985), ("_pdbfull_res3", 984)):
        text = (RES / f"a1_summary_2026-12-01{suffix}.txt").read_text(encoding="utf-8")
        assert f"Positive: {pos} " in text, suffix
    unk, ref2 = set(a["unk"]), set(next(r[2] for r in a["refs"] if r[0] == "O14965_p2"))
    single = 0
    for model, over, counted in (("DeepCoF-MCNN", 1, 0), ("ESM2+Probe+MCNN", 3, 2)):
        got_over = got_counted = 0
        for seed in ("s2026", "s2027", "s2028"):
            cand = [p for p in a["m"][f"{model} {seed}"]["pk"] if p[1] > 0]
            single += len(cand) == 1
            x = [set(p[5]) - unk for p in cand]
            got_over += max(len(s & (ref2 - unk)) / len(s | (ref2 - unk)) for s in x) >= 0.25
            got_counted += any(p[3] == "O14965_p2" for p in cand)
            assert any(p[3] in ("O14965_p2", "O14965_p3") for p in cand)
        assert (got_over, got_counted) == (over, counted), (model, got_over, got_counted)
    assert single == 5, single


def check():
    """cac con so duoc doc trong doan moi, tinh lai tu du lieu"""
    pk = {r["pocket_id"]: r for r in csv.DictReader(
        open(RES / "b1_pockets_2026-12-01_res3.tsv", encoding="utf-8"), delimiter="\t") if r["uniprot"] == "O14965"}
    d = json.loads((RES / "c6_all_kinases_2026-12-01.json").read_text(encoding="utf-8"))
    tiers = collections.Counter(r[1] for v in d.values() for r in v["refs"])
    assert len(d) == 43 and dict(tiers) == {"T1": 58, "T2": 23, "T3": 33}, tiers
    assert sum(len(v["refs"]) == 1 for v in d.values()) == 23
    a = d["O14965"]
    refs = {r[0]: set(r[2]) for r in a["refs"]}
    assert sorted(refs) == [f"O14965_p{i}" for i in range(2, 8)] and pk["O14965_p1"]["kind"] == "atp"
    p2, p3 = pk["O14965_p2"], pk["O14965_p3"]
    assert (p2["stratum"], p2["n_res"], p2["n_shared_core"], f"{float(p2['d_min']):.1f}") == ("T1", "14", "0", "3.6")
    assert (p3["stratum"], p3["n_res"], p3["n_shared_core"]) == ("T1", "11", "4")
    entries = {r["pdb"] for r in csv.DictReader(open(RES / "b1_copies_2026-12-01_res3.tsv", encoding="utf-8"), delimiter="\t")
               if r["pocket_id"] == "O14965_p2" and r["drug_like"] == "1" and r["ltype"] == "Allosteric"}
    assert len(entries) == 41, len(entries)
    cand = [p for p in a["m"]["DeepCoF-MCNN s2026"]["pk"] if p[1] > 0]
    assert len(cand) == 1 and len(cand[0][5]) == 10 and cand[0][3] == "O14965_p3" and cand[0][4] == "0.400", cand
    unk = set(a["unk"])
    for key, n, j in (("O14965_p2", 5, "0.26"), ("O14965_p3", 6, "0.40")):
        x, y = set(cand[0][5]) - unk, refs[key] - unk
        assert len(x & y) == n and f"{len(x & y) / len(x | y):.2f}" == j, (key, len(x & y))
    check_fixes(a)
    for m, hit, far in (("P2Rank", {9}, {3}), ("DeepCoF-MCNN", {3, 4}, {0})):
        keys = [k for k in a["m"] if k.startswith(m)]
        top = lambda v, ids, k: any(p[3] in ids and 0 < p[1] <= 3 for p in v["m"][k]["pk"])
        assert {sum(top(v, {r[0] for r in v["refs"]}, k) for v in d.values()) for k in keys} == hit, m
        t3 = [(v, {r[0] for r in v["refs"] if r[1] == "T3"}) for v in d.values()]
        t3 = [(v, ids) for v, ids in t3 if ids]
        assert len(t3) == 14 and {sum(top(v, ids, k) for v, ids in t3) for k in keys} == far, m
    print("selftest ok: so trong doan reference va doan demo khop du lieu (114 pocket/43 kinase, AURKA pocket 2 va 3, Top-3)")


_base = N.build_body


def build_body():
    doc = _base().replace("c4_aurka_3d_2026-12-01.html", PAGE)
    block = [N.para("Heading2", N.run(REF_TITLE)), N.para("Meta", N.run(f"Suggested time: {REF_MIN:g} min. Show step 4 on AURKA."))]
    block += [N.para("Normal", N.run(p)) for p in REF_PARAS]
    block.append(N.para("Cue", N.run(REF_CUE, italic=True)))
    doc, n = re.subn(r"about (\d+) minutes", lambda m: f"about {int(m.group(1)) + int(REF_MIN)} minutes", doc)
    assert n == 1 and doc.count("<w:sectPr>") == 1 and PAGE in doc
    return doc.replace("<w:sectPr>", "".join(block) + "<w:sectPr>")


if __name__ == "__main__":
    check()
    apply_fixes(N.PARTS)
    if "--selftest" not in sys.argv:
        N.PARTS = apply_fixes(N.PARTS)
        N.build_body = build_body
        N.main()
