"""Adds the pocket-level analysis to the manuscript (decision of the author of 2026-12-01): Methods 2.9, Results 3.9 with
Tables 15 to 17, supplementary.md with Tables S1 to S9, four sources and their claims. The old Methods 2.9 becomes 2.10.
Every table number is read from the result files of pocket_ranking/results/; the standard deviations of Table 17 come from
pocket_ranking_out/d6/d6_per_run.tsv of the server (K3 x M1 rows), and their means are checked against the local table.
Run once, from the folder manuscript:  python -X utf8 checks/add_pocket_2026-12-01.py [--selftest]
then checks/make_clean_manuscript.py.
"""
import csv, hashlib, json, pathlib, re, statistics, sys

MS = pathlib.Path(__file__).resolve().parent.parent
RES = MS.parent / "pocket_ranking" / "results"
TAG, CSVF, SRC = MS / "manuscript_tagged.md", MS / "claims.csv", MS / "source_manifest.json"
CLAIM, EVID = re.compile(r"\[claim:(C\d+)\]"), re.compile(r"\[evidence:(E\d+(?:,E\d+)*)\]")
line_hash = lambda l: hashlib.sha256(" ".join(EVID.sub("", CLAIM.sub("", l)).split()).encode("utf-8")).hexdigest()


def sections(path):
    out, sec = {}, "top"
    for l in open(path, encoding="utf-8"):
        if l.startswith("## "):
            sec = l[3:].strip()
        c = [x.strip() for x in l.strip().strip("|").split("|")]
        if l.startswith("| ") and len(c) > 1:
            if "Ung vien/kinase" in c:
                sec = "MAIN"
            out.setdefault(sec, {})[c[0]] = c[1:]
    return out


SEQ = sections(RES / "c1_main_table_2026-12-01.md")
DOM = sections(RES / "c1_main_table_2026-12-01_res3_clean.md")
pick = lambda s, key: next(v for k, v in s.items() if k.startswith(key))
NKIN = {"T1": 31, "T2": 17, "T3": 14}


def seeds(table, model):
    keys = [k for k in table if k.startswith(model + " [s")]
    assert len(keys) == 3, (model, keys)
    return keys


def msd(values, digits=3):
    return f"{statistics.mean(values):.{digits}f} ± {statistics.stdev(values):.{digits}f}"


def rate(cell, n):
    return round(float(cell.split()[0]) * n) / n          # bang ghi 3 chu so; khoi phuc dung phan so k/n


def table15():
    rows = ["| Method | Split | Runs | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 |", "|---|---|---:|---:|---|---|---|---|"]
    for label, key in (("P2Rank", "P2Rank (hang goc)"), ("Probe-only, fragments alone (c0)", "Probe-only c0 (max)"),
                       ("Probe-only, with ADP (c1)", "Probe-only c1 (max)")):
        v = SEQ["MAIN"][key]
        assert v == DOM["MAIN"][key], key                  # khong phu thuoc split
        rows.append(f"| {label} | not used | 1 | {v[4]} | " + " | ".join(v[:4]) + " |")
    for split, t in (("sequence clusters", SEQ), ("domain clusters", DOM)):
        for model in ("ESM2+Probe+MCNN", "DeepCoF-MCNN"):
            ks = seeds(t["MAIN"], model)
            cand = statistics.mean(float(t["MAIN"][k][4]) for k in ks)
            rows.append(f"| {model} | {split} | 3 | {cand:.1f} | " +
                        " | ".join(msd([rate(t["MAIN"][k][i], 43) for k in ks]) for i in range(4)) + " |")
    return rows


def table16():
    rows = ["| Method | Split | T1 Top-3 | T1 Top-10 | T2 Top-3 | T2 Top-10 | T3 Top-3 | T3 Top-10 |", "|---|---|---|---|---|---|---|---|"]
    for label, key in (("P2Rank", "P2Rank (hang goc)"), ("Probe-only, fragments alone (c0)", "Probe-only c0 (max)"),
                       ("Probe-only, with ADP (c1)", "Probe-only c1 (max)")):
        rows.append(f"| {label} | not used | " +
                    " | ".join(pick(SEQ, "Tang " + s)[key][i] for s in NKIN for i in (1, 3)) + " |")
    for split, t in (("sequence clusters", SEQ), ("domain clusters", DOM)):
        for model in ("ESM2+Probe+MCNN", "DeepCoF-MCNN"):
            rows.append(f"| {model} | {split} | " + " | ".join(
                msd([rate(pick(t, "Tang " + s)[k][i], n) for k in seeds(t["MAIN"], model)])
                for s, n in NKIN.items() for i in (1, 3)) + " |")
    return rows


# D6: bang (K, M) -> {(method, split): [cand, top1, top3, top5, top10, T3top3, T3top10, cov10]}
def read_d6():
    T, key = {}, None
    for l in open(RES / "d6_tables_2026-12-01.md", encoding="utf-8"):
        if l.startswith("## "):
            key = l[3:].strip(); T[key] = {}
        c = [x.strip() for x in l.strip().strip("|").split("|")]
        if key and len(c) == 10 and c[0] != "Phuong phap" and not c[0].startswith("---"):
            T[key][(c[0], c[1])] = c[2:]
    assert len(T) == 9 and all(len(v) == 10 for v in T.values())
    return T


# (mean, sd) cua top1, top3, top5, top10, T3 top3, T3 top10 o K3 x M1, tu d6_per_run.tsv tren server
K3SD = {("ESM2+Probe+MCNN", "cong bo"): "0.109~0.013 0.240~0.027 0.333~0.059 0.349~0.084 0.000~0.000 0.071~0.000",
        ("DeepCoF-MCNN", "cong bo"): "0.124~0.027 0.209~0.047 0.279~0.047 0.326~0.047 0.024~0.041 0.048~0.041",
        ("ESM2+Probe+MCNN", "sach"): "0.140~0.023 0.271~0.036 0.295~0.027 0.349~0.023 0.095~0.041 0.095~0.041",
        ("DeepCoF-MCNN", "sach"): "0.070~0.000 0.202~0.054 0.271~0.013 0.333~0.013 0.071~0.071 0.167~0.082"}
NAME = {"P2Rank": "P2Rank", "Probe-only c0": "Probe-only, fragments alone (c0)", "Probe-only c1": "Probe-only, with ADP (c1)",
        "ESM2+Probe+MCNN": "ESM2+Probe+MCNN", "DeepCoF-MCNN": "DeepCoF-MCNN", "diem ngau nhien": "Random residue scores"}
SPLIT = {"-": "not used", "cong bo": "sequence clusters", "gpuref": "sequence clusters, retrained", "sach": "domain clusters"}


def table17():
    t = read_d6()[next(k for k in read_d6() if k.startswith("K3") and "M1" in k)]
    rows = ["| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 |",
            "|---|---|---:|---|---|---|---|---|---|"]
    for key in (("P2Rank", "-"), ("Probe-only c0", "-"), ("Probe-only c1", "-"), ("ESM2+Probe+MCNN", "cong bo"), ("DeepCoF-MCNN", "cong bo"),
                ("ESM2+Probe+MCNN", "sach"), ("DeepCoF-MCNN", "sach"), ("diem ngau nhien", "-")):
        v = t[key]
        cells = v[1:7]
        if key in K3SD:
            pairs = [x.split("~") for x in K3SD[key].split()]
            assert [m for m, _ in pairs] == cells, (key, pairs, cells)
            cells = [f"{m} ± {s}" for m, s in pairs]
        rows.append(f"| {NAME[key[0]]} | {SPLIT[key[1]]} | {v[0]} | " + " | ".join(cells) + " |")
    return rows


def supplementary():
    T = read_d6()
    cluster = {"K1": "single linkage at 8 Å (the rule of the Methods)", "K2": "single linkage at 5 Å", "K3": "peeling at 8 Å"}
    match = lambda k: ("Jaccard index of at least 0.25" if "M1" in k else
                       "centres within 8 Å" if "<= 8 A" in k.split("|")[1] else "centres within 4 Å")
    L = ["# Supplementary material", "", "## Supplementary Tables S1 to S9. Other ways of building and matching candidate pockets", "",
         "These nine combinations are an exploratory check that was added after the results of the main text had been seen; the rules are in the Methods "
         "(pocket-level ranking). All are over 43 kinases and 114 reference pockets. Rows of the two models are means over three training seeds, "
         "and the row of random residue scores is the mean of 20 draws. The removal of the ATP candidate is the same in all nine. The random "
         "scores pass through the same candidate construction as the methods that score residues and are not a matched baseline for P2Rank, "
         "which keeps its own pockets. No test is run.", ""]
    for n, (key, rows) in enumerate(T.items(), 1):
        L += [f"**Table S{n}. Candidates by {cluster[key[:2]]}; match by {match(key)}**", "",
              "| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |",
              "|---|---|---:|---|---|---|---|---|---|---:|"]
        L += [f"| {NAME[m]} | {SPLIT[s]} | " + " | ".join(v) + " |" for (m, s), v in rows.items()]
        L.append("")
    return "\n".join(L).rstrip("\n") + "\n"


# ---------------------------------------------------------------- van ban: ("P" = het doan) / (kind, intent, evidence, sentence)
M, N, R, X = ("method", "not_applicable"), ("numeric", "descriptive"), ("result", "descriptive"), ("numeric", "exploratory")
P = "P"
METHODS = [
    (M, "E071", "A second analysis ranks three-dimensional pockets instead of residues and asks, for each kinase, whether at least one of the three highest-ranked candidate pockets, with the ATP pocket set aside, matches a pocket in which a drug-like ligand of the Kincore class Allosteric was observed."),
    (M, "E070,E071", "This analysis was added after the residue-level results of this study had been obtained; its rules for reference pockets and for matching were written in dated files before the reference pockets were built, its rules for predicted pockets before any score file was read for it, and the definitions of the ATP pocket and of the distance strata were corrected once after a check on the labels of AURKA, before any model score was used."),
    P,
    (M, "E070", "For this analysis the residues of the 44 proteins that have a drug-like positive residue are given states, with the filter of drug-like ligands of Table 1."),
    (M, "E070", "A residue is positive when it lies within 4.0 Å of a drug-like ligand that Kincore labels Allosteric, and it is unknown when only a ligand of that class that is not drug-like lies there, when no usable structure of the protein resolves it, or, for a residue that would otherwise be negative, when a drug-like molecule without a Kincore ligand label contacts it from a site that does not essentially lie in the ATP pocket; every other residue is negative."),
    (N, "E070", "A structure is usable when its resolution is 3.0 Å or better; resolved residues are read from the 835 entries above and from 3,609 further entries, downloaded mostly to cover all entries of the accessions of these proteins, and 4,077 of the 4,444 entries pass this filter."),
    (N, "E070", "On the 44 proteins (25,673 residues in 35 sequence clusters) 984 residues are positive, 17,699 negative and 6,990 unknown (221, 6,555 and 214 of the three kinds in the order given above), and unknown residues are left out of every overlap between pockets."),
    (M, "E070,E071", "The rule for the molecules without a label and the resolution filter were added after a first run of the pocket table, whose hit rates are the same with and without them."),
    (M, "E070", "The resolution filter acts on the residue states and not on the ligand copies from which the reference pockets are built; applied to those copies it would remove none of the reference pockets and would shrink two of them."),
    P,
    (M, "E070", "The ligand copies of a protein were grouped into pockets by single linkage on the Jaccard index of their contact residues in UniProt numbering, with a threshold of 0.5, and a pocket is a reference pocket when it holds at least one drug-like copy of the class Allosteric."),
    (M, "E070", "The ATP pocket is the pocket with the most nucleotide copies, or without a nucleotide the pocket with the most copies of the ligand types of the ATP site, and its core is the set of residues that at least 25% of its nucleotide copies contact (of its copies of those ligand types when it holds no nucleotide)."),
    (M, "E070", "Each reference pocket was placed in one of four strata by the share f of its residues that lie in the ATP core and by the smallest distance d between heavy atoms of the pocket and of the core on one experimental structure: T0 when f is at least 0.5; otherwise T1 when f is above 0 or d is below 5 Å; and, with f equal to 0, T2 for d from 5 Å to below 10 Å and T3 for d of 10 Å or more."),
    (N, "E070", "This gave 256 pockets, of which 119 are reference pockets (3 in T0, 58 in T1, 23 in T2, 33 in T3 and 2 whose distance could not be measured), and the pocket measures are computed over the 43 kinases that have an ATP pocket and a reference pocket in T1 to T3, with 114 reference pockets."),
    P,
    (M, "E071", "For a method that scores residues, the 60 highest-scoring residues of a protein were linked when any of their heavy atoms lay within 8 Å of each other on the apo structure predicted by Boltz-2, and each connected group of at least 4 residues is a candidate pocket."),
    (M, "E071", "A candidate keeps its 10 highest-scoring residues, its score is the mean of its 5 highest residue scores, and the candidates of a protein are ranked by this score."),
    (M, "E071,E043", "P2Rank, the only published predictor in this analysis, keeps its own pockets and their ranks, each cut to the 10 residues with its highest residue scores."),
    (M, "E071", "The probe-only baseline uses no neural network: the score of a residue is the largest of its contact frequencies with the three probe fragments of group Q, taken separately for the fragments alone (c0) and with ADP (c1); one run with ADP failed for JAK2, which therefore has two fragments in that condition."),
    (M, "E071", "A candidate matches a reference pocket when the Jaccard index of their residues, after the unknown residues are removed from both, is at least 0.25; the candidate that best matches the ATP core at this threshold, if one does, is removed before the ranks are counted, and each candidate and each reference pocket is matched at most once."),
    (M, "E071", "The Top-k hit rate is the share of the 43 kinases in which at least one reference pocket of T1 to T3 is matched among the k highest-ranked candidates; Top-3 is the main value, Top-1, Top-5 and Top-10 are given beside it, and each stratum is also scored over the kinases that have a reference pocket in it."),
    (M, "E071", "For a method with one run a 95% interval comes from 1,000 resamples of the sequence clusters (seed 2026), and for the two models of this study the mean and standard deviation over the three training seeds are given; no test is run and neither model is said to rank pockets better than the other."),
    (M, "E071", "The rules also declared checks with 40 and 100 starting residues, with Jaccard thresholds of 0.1 and 0.5 for every method, and with the mean instead of the largest contact frequency in the probe-only baseline; the numbers of starting residues were run for the two models and the thresholds for DeepCoF-MCNN alone, both with seed 2026 only, and the mean of the probe-only baseline has not been run."),
    P,
    (M, "E072", "Because the clusters of the split were built on full sequences, they were checked on the kinase catalytic domains (UniProt annotation) by local alignment (Smith–Waterman, BLOSUM62, linear gap penalty of 6), counting pairs with at least 150 aligned columns."),
    (M, "E072", "A threshold of 30% identity had been written down first, but on catalytic domains it joins the 44 proteins into 2 clusters, from which five folds cannot be formed, so 50% is reported."),
    (N, "E072", "At 50% identity five pairs among the 58 proteins lie in different folds, two of them among the 44 proteins: ABL1 with SRC (identity 0.510) and KIT with FGFR2 (0.528)."),
    (M, "E072", "As a robustness check added after the pocket results of this split had been seen, DeepCoF-MCNN and ESM2+Probe+MCNN were trained again, with three seeds each, on folds built by the same packing rule from domain clusters at 50% identity (47 clusters of the 58 proteins, 259 positive residues in each fold and no such pair across folds), with the labels, settings and seeds unchanged."),
    (N, "E072", "As a control the same code and GPU trained the six runs again on the sequence clusters: five reproduced the stored scores in every residue, and ESM2+Probe+MCNN of seed 2026 did not (largest difference 0.255), which leaves the hit rates, strata and numbers of matched pockets of Tables 15 and 16 unchanged, changes the rank of the ATP pocket in one kinase and raises the Top-3 hit rate of that run with 40 starting residues from 0.163 to 0.186."),
    (N, "E072", "The two splits differ in much more than these pairs: for the same test protein their training sets have on average a Jaccard index of 0.48, so a difference between the splits cannot be assigned to the pairs."),
    P,
    (("method", "exploratory"), "E073", "After all the results above had been seen, other ways of building and of matching candidates were run as an exploratory check, with their rules written in a dated file before the run."),
    (("method", "exploratory"), "E073", "Candidates were built by the linkage above, by the same linkage at 5 Å, or by peeling: the highest-scoring unused starting residue takes the unused starting residues within 8 Å of it, a group of at least 4 residues becomes a candidate that keeps its 10 highest-scoring residues, only these are marked as used, and the step is repeated, a residue whose group is too small no longer starting a group but remaining available to others."),
    (("method", "exploratory"), "E073", "A candidate was matched by the Jaccard rule above or when the centres of the heavy atoms of the two residue sets lay within 8 Å or within 4 Å, and the removal of the ATP candidate was left unchanged."),
    (("method", "exploratory"), "E073", "Each of the nine combinations has a baseline of uniform random residue scores passed through the same steps (mean of 20 draws, seed 2026), and all nine are given in Supplementary Tables S1 to S9."),
]

RESULTS_A = [
    (R, "E071,E072", "Table 15 gives the Top-k hit rates on the 43 kinases under the rules of the Methods, and Table 16 gives them by stratum."),
]
RESULTS_B = [
    (N, "E071", "In Table 15 P2Rank offered 11.0 candidates per kinase, and its hit rate rose from 0.070 at Top-1 to 0.209 at Top-3 and 0.372 at Top-10; the overlap of its training data with these proteins was not analysed."),
    (N, "E071,E072", "The methods that score residues offered only 0.9 to 1.8 candidates per kinase, so their Top-3, Top-5 and Top-10 hit rates are equal or nearly so and do not show how they would rank a longer list."),
    (N, "E071", "On the sequence-cluster split the Top-3 hit rate was 0.101 ± 0.036 for ESM2+Probe+MCNN and 0.085 ± 0.013 for DeepCoF-MCNN, below the values of the probe-only baseline with ADP (0.163) and with the fragments alone (0.116)."),
    (N, "E072", "On the domain-cluster split the two values were 0.062 ± 0.036 and 0.039 ± 0.013."),
    (N, "E071", "In the declared checks that were run (sequence-cluster split, seed 2026), the Top-3 hit rate with 40 and with 100 starting residues was 0.093 and 0.070 for DeepCoF-MCNN and 0.163 and 0.070 for ESM2+Probe+MCNN, and that of DeepCoF-MCNN was 0.256 at a Jaccard threshold of 0.1 and 0.000 at 0.5."),
]
RESULTS_C = [
    (N, "E071,E072", "In the stratum T3, with 14 kinases, neither model matched a reference pocket at any k on the sequence-cluster split, whereas on the domain-cluster split DeepCoF-MCNN matched one in 1 of the 14 kinases at Top-3 with each of the three seeds and ESM2+Probe+MCNN matched none; P2Rank had a Top-3 hit rate of 0.214 in this stratum."),
    (N, "E071", "On the sequence-cluster split the centre of the highest-ranked candidate of the two models lay on average 9.8 to 11.2 Å from the centre of the ATP core (range over the two models and three seeds), against 21.5 Å for the reference pockets."),
    (N, "E072", "With the stored scores of the sequence-cluster split, the four kinases of the two pairs across folds were not matched at Top-3 by P2Rank or by seed 2026 of either model, while the probe-only baseline with ADP matched one of them; without these four, the Top-3 hit rate rose from 0.209 to 0.231 for P2Rank and from 0.093 to 0.103 for that seed of each model."),
]
RESULTS_D = [
    (X, "E073", "Table 17 gives one of the other ways of the Methods, peeling with the same Jaccard match, which was chosen for the main text after its results had been seen because it is the way that gives every method a list long enough for Top-3, Top-5 and Top-10 to differ."),
]
RESULTS_E = [
    (X, "E073", "With peeling the methods that score residues offered 7.0 to 7.9 candidates per kinase (Table 17), whereas linkage at 5 Å raised the number for the two models only to between 2.0 and 2.2."),
    (X, "E073", "On the sequence-cluster split the probe-only baseline with ADP had the highest Top-3 hit rate of Table 17, 0.326, against 0.240 ± 0.027 for ESM2+Probe+MCNN, 0.209 ± 0.047 for DeepCoF-MCNN, 0.209 for P2Rank and 0.040 for random residue scores."),
    (X, "E073", "The control trained again on the same split gave a Top-3 of 0.256 and a Top-10 of 0.326 for ESM2+Probe+MCNN, and for DeepCoF-MCNN the values of the stored scores."),
    (X, "E073", "On the domain-cluster split the Top-3 hit rates of the two models were 0.271 ± 0.036 and 0.202 ± 0.054."),
    (X, "E073", "The random scores pass through the same construction of candidates as the methods that score residues, so they are not a matched baseline for P2Rank, which keeps its own pockets."),
    P,
    (X, "E073", "Across the nine combinations (Supplementary Tables S1 to S9) on the sequence-cluster split, the probe-only baseline with ADP had a higher Top-3 hit rate than DeepCoF-MCNN in all nine and than ESM2+Probe+MCNN in eight."),
    (X, "E073", "From the control to the domain-cluster split, the Top-3 hit rate of DeepCoF-MCNN fell in five combinations, rose in three and was unchanged in one, and that of ESM2+Probe+MCNN fell in four, rose in three and was unchanged in two, so the lower values of the domain-cluster split in Table 15 do not hold for every way of measuring."),
    (X, "E073", "In T3 on the sequence-cluster split the Top-3 hit rate of DeepCoF-MCNN was above that of random scores in one of the nine combinations and that of ESM2+Probe+MCNN in none."),
    (X, "E073", "A distance of 8 Å between centres is a lenient match, since with peeling random scores already reached a Top-10 hit rate of 0.390."),
    (X, "E073", "The nine combinations use the same data and are not independent, no test is run, and none of them replaces the rules behind Table 15."),
]
CAP15 = "**Table 15. Top-k pocket hit rate on 43 kinases with 114 reference pockets (one run with its 95% cluster-bootstrap interval, or mean ± standard deviation over three training seeds)**"
CAP16 = "**Table 16. Top-3 and Top-10 pocket hit rates by distance stratum: T1 (58 reference pockets, 31 kinases), T2 (23, 17) and T3 (33, 14) (one run, or mean ± standard deviation over three training seeds)**"
CAP17 = "**Table 17. Exploratory check added after the other results: candidates built by peeling and matched by the same Jaccard rule, 43 kinases (one run; mean ± standard deviation over three training seeds; mean of 20 draws for random scores)**"

SOURCES = {
    "E070": ("Project residue states, reference pockets, ATP pockets and distance strata of the pocket-level analysis (2026-12-01)",
             ["pocket_ranking/02_rules_label_2026-12-01.md", "pocket_ranking/04_rules_pocket_2026-12-01.md",
              "pocket_ranking/results/a1_summary_2026-12-01_pdbfull_res3.txt", "pocket_ranking/results/a4_summary_2026-12-01.txt",
              "pocket_ranking/results/b1_summary_2026-12-01_res3.txt"]),
    "E071": ("Project predicted-pocket rules and pocket hit rates on the sequence-cluster split (2026-12-01)",
             ["pocket_ranking/05_rules_predicted_pocket_2026-12-01.md", "pocket_ranking/tools/c1_pocket_ranking.py",
              "pocket_ranking/results/c1_main_table_2026-12-01.md", "pocket_ranking/results/c2_diag_pockets_2026-12-01.md"]),
    "E072": ("Project catalytic-domain audit of the split, retraining on domain clusters and pocket hit rates on them (2026-12-01)",
             ["pocket_ranking/06_rules_split_2026-12-01.md", "pocket_ranking/07_rules_split_clean_2026-12-01.md",
              "pocket_ranking/results/d1_domain_split_2026-12-01.txt", "pocket_ranking/results/d2_leak_2026-12-01.md",
              "pocket_ranking/results/d3_split_summary_2026-12-01.txt", "pocket_ranking/tools/d4_retrain_clean.py",
              "pocket_ranking/results/c1_main_table_2026-12-01_res3_clean.md"]),
    "E073": ("Project exploratory check of other ways to build and match candidate pockets (2026-12-01)",
             ["pocket_ranking/08_rules_measure_sensitivity_2026-12-01.md", "pocket_ranking/tools/d6_measure_sensitivity.py",
              "pocket_ranking/results/d6_tables_2026-12-01.md"]),
}


def selftest():
    s = TAG.read_bytes().decode("utf-8").replace("\r\n", "\n")
    have = {CLAIM.findall(l)[0]: line_hash(l) for l in s.split("\n") if CLAIM.search(l)}
    rows = list(csv.DictReader(CSVF.read_bytes().decode("utf-8-sig").splitlines()))
    bad = [r["claim_id"] for r in rows if have.get(r["claim_id"]) != r["claim_text_sha256"]]
    assert not bad, bad
    assert msd([0.1158, 0.1236, 0.1134], 4) == "0.1176 ± 0.0053"                      # Table 4, DeepCoF-MCNN
    t15 = table15()
    assert "| P2Rank | not used | 1 | 11.0 |" in t15[2] and "0.209 [0.081–0.314]" in t15[2]
    for line, top3 in zip(t15[5:], ("0.101 ± 0.036", "0.085 ± 0.013", "0.062 ± 0.036", "0.039 ± 0.013")):
        assert line.split("|")[6].strip() == top3, (line, top3)                          # dung so viet trong van ban
    for key, top3 in (("DeepCoF-MCNN [hat giong 40]", "0.093"), ("DeepCoF-MCNN [hat giong 100]", "0.070"), ("ESM2+Probe+MCNN [hat giong 40]", "0.163"),
                      ("ESM2+Probe+MCNN [hat giong 100]", "0.070"), ("DeepCoF-MCNN [Jaccard 0.1]", "0.256"), ("DeepCoF-MCNN [Jaccard 0.5]", "0.000")):
        assert pick(SEQ, "Do ben")[key][1].split()[0] == top3, key                      # cac phep kiem da khai bao
    assert len(table16()) == 9 and len(table17()) == 10 and supplementary().count("**Table S") == 9
    print(f"selftest ok: tinh lai dung {len(rows)} hash da co, do lech chuan cua Table 4, va cac so Top-3 viet trong van ban")


def main():
    s = TAG.read_bytes().decode("utf-8").replace("\r\n", "\n")
    assert "Pocket-level ranking" not in s, "da chen roi"
    raw = CSVF.read_bytes().decode("utf-8-sig")
    nl = "\r\n" if "\r\n" in raw else "\n"
    rows = list(csv.DictReader(raw.splitlines()))
    next_id = max(int(r["claim_id"][1:]) for r in rows) + 1

    def block(items, section):
        nonlocal next_id
        out = []
        for it in items:
            if it == P:
                out.append(""); continue
            (kind, intent), ev, text = it
            cid = f"C{next_id}"; next_id += 1
            line = f"{text} [claim:{cid}] [evidence:{ev}]"
            out.append(line)
            rows.append(dict(claim_id=cid, section=section, claim_kind=kind, claim_text_sha256=line_hash(line),
                             evidence_ids=ev.replace(",", ";"), verification_status="unverified", uncertainty="not_estimated",
                             analysis_intent=intent))
        return out

    methods = ["### 2.9 Pocket-level ranking of distal ligand-binding sites", ""] + block(METHODS, "Methods") + [""]
    results = (["### 3.9 Ranking of distal ligand-binding pockets", ""] + block(RESULTS_A, "Results") +
               ["", CAP15, ""] + table15() + [""] + block(RESULTS_B, "Results") +
               ["", CAP16, ""] + table16() + [""] + block(RESULTS_C, "Results") +
               [""] + block(RESULTS_D, "Results") + ["", CAP17, ""] + table17() + [""] + block(RESULTS_E, "Results") + [""])
    old = "### 2.9 Implementation and computing environment"
    assert s.count(old + "\n") == 1 and s.count("\n## 4 Discussion\n") == 1
    s = s.replace(old, "\n".join(methods) + "\n" + old.replace("2.9", "2.10"))
    s = s.replace("\n## 4 Discussion\n", "\n" + "\n".join(results) + "\n## 4 Discussion\n")

    man = json.loads(SRC.read_text(encoding="utf-8"))
    template = man["sources"][-1]
    assert template["evidence_id"] == "E069"
    for eid, (title, files) in SOURCES.items():
        loc = "; ".join(f"boltz_direction/{f} (sha256 {hashlib.sha256((MS.parent / f).read_bytes()).hexdigest()})" for f in files)
        man["sources"].append(dict(template, evidence_id=eid, title=title, locator=loc))

    TAG.write_bytes(s.encode("utf-8"))
    eol = "\r\n" if b"\r\n" in SRC.read_bytes() else "\n"                          # giu kieu xuong dong cua file
    SRC.write_text(json.dumps(man, ensure_ascii=False, indent=1) + "\n", encoding="utf-8", newline=eol)
    with CSVF.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator=nl); w.writeheader(); w.writerows(rows)
    (MS / "supplementary.md").write_text(supplementary(), encoding="utf-8", newline="\n")
    print(f"da them claim toi C{next_id - 1}; tong {len(rows)} claim, {len(man['sources'])} nguon")


if __name__ == "__main__":
    selftest() if "--selftest" in sys.argv[1:] else main()
