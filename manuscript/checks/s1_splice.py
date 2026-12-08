"""Rewrites manuscript_tagged.md for the single label (2026-12-04): new sections from checks/s1_new/part*.txt, patches of the kept sections, tables from
checks/s1_tables_2026-12-04.md (made by s1_make_tables.py), then claims.csv and source_manifest.json are brought in line. It always starts from the backup
checks/bak_rewrite_2026-12-04/, so it can be run again after the text files change.
  python -X utf8 checks/s1_splice.py             write manuscript_tagged.md, claims.csv, source_manifest.json (then run make_clean_manuscript.py and rehash_claims.py)
  python -X utf8 checks/s1_splice.py --selftest  splice in memory and check the shape of the result (no leftover placeholder, unique claim ids, every table block used, no old number)
Text files: one line is one claim and ends with {E082,E084} (evidence ids; a trailing ! after the ids marks a claim that checks/claim_checks_s1_2026-12-04.py checks);
lines that start with | ** ![ <p # @@ and empty lines are copied as they are; @@SECTION name@@ starts a block, @@T4@@ puts a table block of the table file.
"""
import csv, hashlib, importlib.util, json, pathlib, re, shutil, sys

MS = pathlib.Path(__file__).resolve().parent.parent
CK = MS / "checks"
BAK, NEW, TABLES = CK / "bak_rewrite_2026-12-04", CK / "s1_new", CK / "s1_tables_2026-12-04.md"
FIRST_ID = 600
RAW = ("|", "**", "![", "<p", "#", "@@")
PLACE = re.compile(r" \{(E\d{3}(?:,E\d{3})*)(!?)\}$")
CLAIM = re.compile(r" \[claim:(C\d+)\] \[evidence:([^\]]*)\]\s*$")


def read(p):
    return pathlib.Path(p).read_bytes().decode("utf-8").replace("\r\n", "\n")


def sections():
    out = {}
    for f in sorted(NEW.glob("part*.txt")):
        name = None
        for l in read(f).split("\n"):
            m = re.match(r"@@SECTION (\w+)@@$", l)
            if m:
                name = m.group(1)
                assert name not in out, name
                out[name] = []
            elif name is not None:
                out[name].append(l)
    for k, v in out.items():
        while v and not v[-1]:
            v.pop()
    return out


def tables():
    return {m.group(1): m.group(2) for m in re.finditer(r"<<(\w+)>>\n(.*?)\n<</\1>>", read(TABLES), re.S)}


def ix(L, prefix, start=0):
    h = [i for i in range(start, len(L)) if L[i].startswith(prefix)]
    assert len(h) == 1, (prefix, len(h))
    return h[0]


def sub(L, prefix, pairs, changed):
    i = ix(L, prefix)
    for a, b in pairs:
        assert L[i].count(a) == 1, (prefix, a, L[i].count(a))
        L[i] = L[i].replace(a, b)
    m = CLAIM.search(L[i])
    if m:
        changed.add(m.group(1))


def block(L, a, b, new):
    i, j = ix(L, a), ix(L, b)
    assert i < j, (a, b)
    L[i:j] = new


def build():
    old, S, T, changed = read(BAK / "manuscript_tagged.md").split("\n"), sections(), tables(), set()
    L = list(old)
    tick = lambda name: list(S[name])
    # abstract, introduction
    block(L, "We ask whether, with the ATP pocket set aside", "## 1 Introduction", tick("ABSTRACT") + [""])
    sub(L, "The models of references 2 and 3", [("references 2 and 3", "references 4 and 5"), ("from 58 human proteins", "from 44 human proteins")], changed)
    i = ix(L, "AURKA is one of the 58 kinases of this study")
    L[i:i + 1] = tick("AURKA13")
    del L[ix(L, "The label of AURKA mixes pockets")]
    i = ix(L, "The 36 entries of the second pocket cite")
    L[i + 1:i + 1] = tick("AURKA13B")
    sub(L, "### 2.2 Dataset construction", [("sequence-cluster cross-validation", "sequence-cluster cross-validation, with a domain-cluster split as a test")], changed)
    sub(L, "No interval is computed and no test is run: models", [("No interval is computed and no test is run:", "At the residue level no test is run:")], changed)  # 2026-12-08: the clause 'no interval is computed' is dropped, Table 4 and Section 3.1 give a bootstrap interval of the macro AUPR over clusters (see add_after below)
    sub(L, "[[TODO: insert only verified approvals", [("[[TODO: insert only verified approvals, identifiers, consent language, or a verified not-applicable statement]]", 'This study used only public data on protein sequences and crystal structures [21,24] and published software, and it involved no human participants, animals, human tissue or personal data, so no ethical approval and no consent were needed.')], changed)
    sub(L, "# Ranking distal ligand-binding pockets of human", [("# Ranking distal ligand-binding pockets of human protein kinases with frozen co-folding and protein language model features, with a closer look at Aurora kinase A", "# DeepCoF-MCNN: frozen Boltz-2 and ESM-2 features for distal ligand-binding residues and candidate pocket ranking in human protein kinases")], changed)  # 2026-12-07: title chosen by the author (M4)
    sub(L, "[[TODO: state actual access", [("[[TODO: state actual access conditions, repositories, persistent identifiers and limits]]", 'The crystal structures, sequences and kinase annotations come from public sources: the Protein Data Bank [21], from whose file server the mmCIF files were downloaded and each recorded with its SHA-256, UniProt [24] and the Kincore tables [1]. The models and programs that were run as they are are public: ESM-2 [12], Boltz-2 version 2.2.1 [11], P2Rank version 2.5.1 [32], the code and the released weights of LBS-pLM [4,5] and MMseqs2 [25]. The labels, the folds, the code, the rules of each analysis (written in dated files before its run) and the result tables that the tables of this paper were made from are in the public repository https://github.com/LocNguyend/DeepCoF-MCNN-kinase-distal-pocket-ranking (first commit 30f267b), with the SHA-256 of the residue-level result files that were copied from the compute server on 4 December 2026 in pocket_ranking/s1_data/s1_server_manifest_2026-12-04.tsv (the later pocket-ranking and interval result files have no recorded hash); the repository leaves out the PDB structure files, which can be downloaded again. The out-of-fold scores of each residue for each model and seed, the stored Boltz-2 features, the per-kinase hit tables and the lists of candidate pockets are on the compute server and are not in the repository, and the environment is described by the versions of Section 2.10 and not by a lock file.')], changed)
    del L[ix(L, "## Funding"):ix(L, "## Ethics and consent")]  # 2026-12-07: the funding and competing-interests statements are left out at the author's request
    sub(L, "[[TODO: the authors decide", [("[[TODO: the authors decide the disclosure according to the target journal's policy]]", 'The text of this manuscript and of its supplementary material was written with Claude (Anthropic), used through Claude Code. Claude was also used to write and run the scripts that build the tables from the result files and that check the numbers of the text against those files, and to organise the files of the project. The experiments were designed and decided by the author, who is responsible for the content of the work.')], changed)
    sub(L, "For each residue, condition and fragment the frequency", [("two conditions times two summaries.", "two conditions times two summaries. The frequency of one fragment in one condition can take only the values 0, 1/3, 2/3 and 1, the three samples come from one Boltz-2 seed, and no second seed and no second set of fragments was run, so the sampling noise of group Q is not measured here (Section 4.7).")], changed)
    sub(L, "### 2.4 Frozen Boltz-2 features", [("Frozen Boltz-2 features and their combination with ESM-2", "Frozen Boltz-2 features")], changed)
    sub(L, "### 2.5 Network architecture", [("Network architecture and model variants", "Network architectures, combination of ESM-2 and Boltz-2 features, and model variants")], changed)
    sub(L, "### 2.8 Pockets, scoring rule", [("Pockets, scoring rule and mutant forms of Aurora kinase A", "Aurora kinase A: pockets, scoring rule, mutant forms and co-folding check")], changed)
    sub(L, "### 2.9 Pocket-level ranking", [("Pocket-level ranking of distal ligand-binding sites", "Pocket-level ranking of distal ligand-binding sites")], changed)
    sub(L, "Second, for AURKA, a kinase of the 58", [("a kinase of the 58 that", "a kinase of the 44 that")], changed)
    sub(L, "First, with the ATP pocket set aside", [("how do DeepCoF-MCNN, ESM2+Probe+MCNN, the probe", "how do DeepCoF-MCNN, the probe")], changed)
    sub(L, "The main model, DeepCoF-MCNN, is a network", [("; ESM2+Probe+MCNN receives the group Q alone.", ".")], changed)
    block(L, "To answer them we use", "Boltz-2 was trained on structures", tick("AIMS") + [""])
    # methods 2.1, 2.2
    sub(L, "The 835 entries of the chains", [("447 of these entries hold an Allosteric ligand of one of the 58 proteins", "403 of these entries hold a drug-like ligand of the class Allosteric of one of the 44 proteins")], changed)
    block(L, "Two labels are built from these ligands", "The cut was made after the lengths", tick("S21"))
    block(L, "A residue of the protein chain is positive for a ligand", "### 2.3", tick("S22") + [""])
    # 2.3 to 2.5
    sub(L, "The loss is the binary cross-entropy", [("over the <i>n</i> residues of a batch", "over the <i>n</i> scored residues of a batch"), (", the padded positions not being scored", ", the padded positions and the unknown residues not being scored")], changed)
    sub(L, "In Equation 4, ", [("in the training part of the fold", "among the scored residues of the training part of the fold")], changed)
    sub(L, "The weights were trained with AdamW", [("when the AUPR on the validation proteins", "when the AUPR on the scored residues of the validation proteins")], changed)
    i = ix(L, "A training seed was set at the start of each fold")
    L[i + 1:i + 1] = tick("PERM")
    sub(L, "The check compared each fragment", [("of the labels of the earlier version of the study (Type 3 and Allosteric ligands of 117 proteins, which include the ligands of the present label)", "of the Type 3 and Allosteric ligands of the 117 proteins that Kincore lists, which include the ligands of the present label,")], changed)
    sub(L, "Group G has no value for three proteins", [(", and for 6 of the other 55 only the aspartate anchor was found", "")], changed)
    L[ix(L, "The block and its windows were chosen after"):ix(L, "The block and its windows were chosen after") + 1] = [""] + tick("CHAIN")
    sub(L, "For a method with one run a 95% interval", [("and for the two models of this study the mean and standard deviation over the three training seeds are given; no test is run and neither model is said to rank pockets better than the other.", "and for the models of this study the mean and standard deviation over the three training seeds are given; no test is run. DeepCoF-MCNN is the model of this analysis. ESM2+Probe+MCNN, which receives the group Q alone, was added to the pocket ranking as a comparison after the residue-level controls had shown that group Q matters (shuffling it cost the largest part of the gain of the main model in the macro AUPR over clusters, Section 3.3); it goes through the same rules, its pocket results are exploratory, and neither model is said to rank pockets better than the other.")], changed)
    sub(L, "Table 3 lists the six models", [("and the network over neighbouring residues (MCNN).", "and the network over neighbouring residues (MCNN). Only DeepCoF-MCNN is the main model; the other five are the steps of the ladder that leads to it and the ablations of its groups, and ESM2+Probe+MCNN was carried into the pocket ranking of Section 2.9 as a comparison, after the residue-level controls had shown that group Q matters (shuffling it cost the largest part of the gain of the main model in the macro AUPR over clusters, Section 3.3), so its pocket scores are exploratory.")], changed)
    L[ix(L, "The default had a mean validation AUPR of 0.1466"):ix(L, "The default had a mean validation AUPR of 0.1466") + 1] = tick("ABL")
    for pre in ("Nineteen settings of DeepCoF-MCNN", "In Table 3 the column of the Boltz-2 groups"):
        i = ix(L, pre); del L[i]
        if L[i] == "" and L[i - 1] == "": del L[i]
    for pre in ("A protein without the file of a group stays without it", "The windows 4, 8 and 16 with no projection were set before any model"):
        i = ix(L, pre); del L[i]
        if L[i] == "" and L[i - 1] == "": del L[i]
    # 2.6, 2.7
    sub(L, "Every model gives a score to each of the 35,188 residues", [("each of the 35,188 residues", "each of the 18,683 scored residues")], changed)
    i = ix(L, "Every model gives a score to each of the")
    L[i + 1:i + 1] = tick("S26")
    sub(L, "Macro AUPR over proteins is the mean over the 58 proteins", [("over the 58 proteins", "over the 44 proteins"), ("over the 45 clusters", "over the 35 clusters")], changed)
    sub(L, "The precision–recall curve and the average precision are read before", [("because 3.7% of the residues are positive", "because 5.3% of the scored residues are positive")], changed)
    sub(L, "The random level of a measure is its mean over 200 draws", [("every residue of the 58 proteins receives", "every scored residue of the 44 proteins receives")], changed)
    sub(L, "Four comparisons of residue-level scores were declared", [
        ("Four comparisons of residue-level scores were declared before the runs, when the ranking of residues by the six models was one of the questions of this study, in this order: DeepCoF-MCNN against ESM2+MCNN (C1), and ESM2+Pairformer+MCNN, ESM2+Geometry+MCNN and ESM2+Probe+MCNN each against ESM2+MCNN (C2 to C4); they are reported with the six models in the Supplementary material.",
         "Four comparisons of residue-level scores are made, each of a model against ESM2+MCNN, the same network with no Boltz-2 group, so that each model differs from it by its Boltz-2 groups only. Three were declared before the runs, when the ranking of residues by the models was one of the questions of this study, in this order: DeepCoF-MCNN against ESM2+MCNN (the three groups S, G and Q added), ESM2+Pairformer+MCNN against ESM2+MCNN (group S added) and ESM2+Geometry+MCNN against ESM2+MCNN (group G added). The fourth, ESM2+Probe+MCNN against ESM2+MCNN (group Q added), was added after the residue-level controls had shown that group Q matters (Section 3.3), so it is exploratory and is reported beside the declared ones.")], changed)
    sub(L, "Two published predictors of ligand-binding residues were scored", [("the same 58 proteins", "the same 44 proteins")], changed)
    sub(L, "A sequence longer than 1,022 residues was read in windows of 1,022 residues with a stride of 511 residues and the score of", [("four of the 58 proteins are longer", "four of the 44 proteins are longer")], changed)
    a = S["S27A"]
    L[ix(L, "The repository lists the training and validation proteins")] = a[0]
    L[ix(L, "To remove this overlap from the comparison")] = a[1]
    sub(L, "P2Rank is a machine-learning tool", [("predicted for the 58 proteins", "predicted for the 44 proteins")], changed)
    sub(L, "P2Rank was trained by its authors", [("with the 58 proteins", "with the 44 proteins")], changed)
    # 2.8
    sub(L, "AURKA (UniProt O14965, 403 residues) is the protein", [("it is one of the 58 proteins", "it is one of the 44 proteins")], changed)
    sub(L, "The label of AURKA is not changed", [("on the label of the 58 proteins, and the split of its 61 positive residues", "on the single label, and the split of its 54 positive residues")], changed)
    del L[ix(L, "Of the 61, 39 residues touch only pockets")]
    i = ix(L, "The model used here is DeepCoF-MCNN")
    L[i + 1:i + 1] = tick("S28A")
    sub(L, "For each of five values of <i>k</i>, 10, 15", [("the set of the <i>k</i> residues with the highest scores", "the set of the <i>k</i> scored residues with the highest scores")], changed)
    sub(L, "In Equations 10 and 11,", [("<i>k</i> / 403 and an expected precision of 14 / 403", "<i>k</i> / 258 and an expected precision of 14 / 258")], changed)
    sub(L, "The average precision of the 403 residues", [("of the 403 residues", "of the 258 scored residues"), ("14 / 403 as", "14 / 258 as")], changed)
    sub(L, "The expectation <i>k</i> × 14 / 403", [("<i>k</i> × 14 / 403 treats the 403 residues", "<i>k</i> × 14 / 258 treats the 258 scored residues"), ("the 61 residues of AURKA", "the 54 residues of AURKA"), ("among those 61", "among those 54"), ("14 / 61", "14 / 54"), ("taken as given.", "taken as given. The script of the case also gives a third measure, the area under the ROC curve of the 11 residues that belong to the second pocket only against the 53 residues that belong to the ATP pocket only, the 3 shared residues being left out, which is 0.5 when the scores show no preference for one pocket.")], changed)
    sub(L, "Its features are made by the same code", [("as for the 58 proteins (", "as for the other proteins (")], changed)
    # 2.8 shortened (2026-12-05): lines dropped or reduced to their core
    def rebody(prefix, body):
        i = ix(L, prefix); j = L[i].index(" [claim:"); L[i] = body + L[i][j:]
        changed.add(CLAIM.search(L[i]).group(1))
    for pre in ("At a threshold of 0.3, used for the first grouping", "The features of the form with seven substitutions failed", "The SMILES are those of the Chemical Component Dictionary",
                "The 14 inputs went into one call", "The residues are not merged into sites", "The rule was written before the scores were read; AURKA is one protein", "Its features are made by the same code", "A chain was used when the alignment", "In the size control ESM2+MCNN is given two more windows"):
        i = ix(L, pre); del L[i]
    rebody("All 202 entries that the RCSB lists", "All 202 entries that the RCSB lists for O14965 were downloaded as mmCIF files, and not only those that Kincore lists with an Allosteric ligand, because the pockets are defined from every ligand of AURKA, including the nucleotides of the ATP pocket; a chain was used when the alignment of the file maps it to O14965 with at least 0.9 identity over at least 30 residues, as for the labels, and 200 of the 202 entries gave a usable structure.")
    rebody("The sequence of a form is the sequence of UniProt", "The sequence of a form is the sequence of UniProt with its substitutions, read in full (403 residues) with features made by the same code and settings as for the other proteins, and the wild type is run again through the whole chain as a control.")
    rebody("Of the 200 structures, 119 carry no substitution", "Of the 200 structures, 119 carry no substitution, 65 make 18 distinct mutant forms with 21 distinct substitutions, and 16 have no usable field; 2 substitutions cannot be placed on the UniProt sequence and are not used.")
    rebody("Two controls are read before the scores of AURKA", "Two controls are read before the scores of AURKA: the out-of-fold scores of the run that scores the forms must equal those of the earlier run of the same seed, and the wild type run again through the whole chain is compared with the stored scores of AURKA, which measures the noise of the chain itself.")
    rebody("Five occupy the second pocket in crystal structures", "Five occupy the second pocket in crystal structures of four compound campaigns (codes 5DN, T4O, JRW, A6H and A5W), and two are negatives: tozasertib (code VX6), a ligand of the ATP pocket of AURKA, and ibuprofen (code IBP), a decoy that is not known to bind AURKA and was not checked.")
    rebody("The expectation <i>k</i> × 14 / 258", "The expectation <i>k</i> × 14 / 258 treats the 258 scored residues as exchangeable, but the 14 residues of <i>R</i> are among the 54 residues of AURKA that the label marks positive and that the model is trained to rank high, so the number of the <i>k</i> highest scores that are positive residues of the label is reported too, with that count multiplied by 14 / 54, which is what the comparison expects once the ranking of the labelled residues is taken as given; a third measure is the area under the ROC curve of the 11 residues of the second pocket only against the 53 of the ATP pocket only, the 3 shared residues being left out, which is 0.5 when the scores show no preference.")
    rebody("The ATP pocket is the pocket that holds the most copies", "The ATP pocket is the pocket that holds the most copies of a nucleotide (15 component codes fixed in the script, among them ATP, ADP and ANP), and the target pocket is the second pocket by size; the two rules were fixed in the scripts before any score of AURKA was read and use no score of any model.")
    rebody("The rule was fixed before the run, five positives", "The rule was fixed before the run, five positives and two negatives are described and not compared, no test is run, and if a negative ligand also enters the second pocket the check does not separate the two kinds of ligand.")
    rebody("A ligand is placed in the second pocket when", "A ligand is placed in the second pocket when the share of its contact residues (residues with a heavy atom within 4.0 Å of a heavy atom of the ligand) that lies in the 14 residues of the second pocket is at least 0.5 in at least two of the three samples of the first condition; samples are never chosen by their confidence.")
    del L[ix(L, "For each sample the contact residues of the ligand are")]
    rebody("The 36 structures of the target pocket are used by no model", "The 36 structures of the target pocket are used by no model and are not independent of the label, which is made from structures of the same kind, so they show that ligands are found at the 14 residues and do not test the label.")
    block(L, "AURKA (UniProt O14965, 403 residues) is the protein", "### 2.9", tick("S28N") + [""])
    # 2.9, 2.10
    L[ix(L, "This analysis was added after the residue-level results"):ix(L, "This analysis was added after the residue-level results") + 1] = tick("S29A")
    sub(L, "Three of the five measures are computed on pooled residues", [("Three of the five measures", "Two of the four measures"), ("the micro AUPR, the micro AUPR without fold 0 and the AUROC, the second of them on a subset of the same residues, and two are averages", "the micro AUPR and the AUROC, and two are averages"), ("in all five measures is not above it in five independent measures", "in all four measures is not above it in four independent measures")], changed)
    sub(L, "The micro scores pool the scores of five models", [(", so micro AUPR is also given without fold 0.", ".")], changed)
    sub(L, "Two controls separate the information in a Boltz-2 group", [("Two controls separate the information in a Boltz-2 group from the inputs and the parameters that the group adds to the network.", "A control separates the information in a Boltz-2 group from the inputs that the group adds to the network.")], changed)
    sub(L, "The pocket analysis uses the five-state label", [("the five-state label", "the single label")], changed)
    L[ix(L, "Part of these checks had first been run"):ix(L, "Part of these checks had first been run") + 1] = tick("S29B")
    block(L, "Because the clusters of the split were built on full sequences", "After all the results above had been seen", tick("S29C") + [""])
    sub(L, "After all the results above had been seen", [("After all the results above had been seen, other ways", "After the results under the rules of Table 4 had been seen, other ways")], changed)
    L[ix(L, "A candidate that holds only unknown residues cannot match"):ix(L, "A candidate that holds only unknown residues cannot match") + 1] = tick("S29D")
    sub(L, "Two further checks of the construction", [("were run after the results above had been seen, each changing", "were run after the results under the rules of Table 4 had been seen, each changing")], changed)
    sub(L, "The rules of Table 4, single linkage at 8", [("Supplementary Tables S23 and S24", "Supplementary Tables S19 and S20")], changed)
    sub(L, "A third check kept the unknown residues", [("(Supplementary Table S25)", "(Supplementary Table S21)")], changed)
    block(L, "The main question is answered by ranking", "### 2.10", tick("S29N") + [""])
    L[ix(L, "The ESM-2 embedding of 117 proteins"):ix(L, "The ESM-2 embedding of 117 proteins") + 1] = tick("S210") + ["", "### 2.11 Held-out check on six long kinases", ""] + tick("S211")
    # results
    j = ix(L, "The condition with ADP did largely")
    k = j
    while L[k]:
        k += 1
    adp = [x.replace("Supplementary Table S22", "Supplementary Table S18") for x in L[j:k]]
    s35 = L[ix(L, "### 3.5 Reproducibility"):ix(L, "### 3.6 Scores")]
    s38 = [x.replace("Table 15", "Table 14") for x in L[ix(L, "### 3.8 Co-folding"):ix(L, "## 4 Discussion")]]
    supp_adp = [x.replace("S22", "S18") for x in L[ix(L, "## Supplementary Table S22"):ix(L, "## Supplementary Tables S23 to S25")]]
    res = tick("R32") + [""] + tick("R33") + [""] + tick("R34") + [""] + tick("R31") + [""] + adp + [""] + s35 + tick("R36") + [""] + tick("R37") + [""] + s38 + tick("R38") + [""]
    block(L, "### 3.1 Ranking of distal ligand-binding pockets", "## 4 Discussion", res)
    block(L, "## 4 Discussion", "## Author contributions", tick("DISCUSSION") + [""] + tick("CONCLUSION") + [""])
    i = ix(L, "[[TODO: insert only the human-approved statement")
    assert L[i - 2] == "## Author contributions" and L[i + 1] == "" and L[i + 2] == "## Ethics and consent", (L[i - 2], L[i + 1], L[i + 2])
    del L[i - 2:i + 2]
    supp = []
    for x in tick("SUPP"):
        supp += supp_adp if x == "@@ADPTABLE@@" else [x]
    i = ix(L, "## Supplementary material")
    L[i:] = supp + [""]
    # 2026-12-07: results in the order residue level (old 3.2), controls (3.3), published models (3.4), pocket ranking (3.1); tables and sections are numbered again
    S_MAP, T_MAP = {"1": "4", "2": "1", "3": "2", "4": "3"}, {"4": "8", "5": "9", "6": "10", "7": "11", "8": "4", "9": "5", "10": "6", "11": "7"}
    renum = lambda l: re.sub(r"\bTable (\d+)\b", lambda m: "Table " + T_MAP.get(m.group(1), m.group(1)), re.sub(r"\bSection 3\.(\d)\b", lambda m: "Section 3." + S_MAP.get(m.group(1), m.group(1)), re.sub(r"^### 3\.(\d) ", lambda m: "### 3." + S_MAP.get(m.group(1), m.group(1)) + " ", l)))
    L = [renum(l) if not l.startswith("@@") else l for l in L]
    # 2026-12-07: the three tables and two figures of the multi-scale block (sources: Table N5 to N7, Figure N1, N2) come first in Section 3.1; tables from 5 on move up by 3, figures by 2, and the supplementary tables S17 to S24 become S16 to S23 (the old S16A to S16C are Tables 5 to 7 now)
    def shift(l):
        l = re.sub(r"\bTable (\d+)\b", lambda m: "Table " + str(int(m.group(1)) + 3 * (int(m.group(1)) >= 5)), l)
        l = re.sub(r"\bFigure (\d+)\b", lambda m: "Figure " + str(int(m.group(1)) + 2), l)
        l = re.sub(r"\b(Table|Figure) N(\d+)\b", lambda m: m.group(1) + " " + m.group(2), l)
        l = re.sub(r"\bS(1[7-9]|2[0-4])\b", lambda m: "S" + str(int(m.group(1)) - 1), l)
        return re.sub(r"\bS24D\b", "S25", re.sub(r"\bS24N\b", "S24", l))
    L = [shift(l) if not l.startswith("@@") else l for l in L]
    # 2026-12-07: one grouping only (mean-shift): the supplementary tables that remain are renumbered S1 to S5 and Tables 15 to 18 become 14 to 17 (the old Table 14, peeling, is gone)
    SUPP_MAP = {"S16": "S1", "S17": "S2", "S19": "S3", "S22": "S4", "S23": "S5"}
    L = [re.sub(r"\bTable (1[5-8])\b", lambda m: "Table " + str(int(m.group(1)) - 1), re.sub(r"\bS(16|17|19|22|23)\b", lambda m: SUPP_MAP[m.group(0)], l)) if not l.startswith("@@") else l for l in L]
    # 2026-12-07: density peaks [34] is no longer cited; the reference is dropped and the two after it move up by one
    L = [l for l in L if not l.startswith("34. Rodriguez A, Laio A.")]
    cite = lambda m: "[" + re.sub(r"\d+", lambda n: str(int(n.group(0)) - (int(n.group(0)) > 34)), m.group(1)) + "]"
    L = [re.sub(r"^(3[56])\. ", lambda m: str(int(m.group(1)) - 1) + ". ", re.sub(r"\[(\d+(?:[,–]\d+)*)\]", cite, l)) if not l.startswith("@@") else l for l in L]
    # 2026-12-07: Sections 3.5 and 3.6 become one section; 3.7 to 3.9 move up by one
    L = [l for l in L if l != "### 3.6 Scores of the second-pocket residues in wild-type AURKA"]
    L = [re.sub(r"^### 3\.5 Reproducibility controls for Aurora kinase A", "### 3.5 Reproducibility controls and scores of the second-pocket residues in Aurora kinase A", l) for l in L]
    L = [re.sub(r"^### 3\.([789]) ", lambda m: "### 3." + str(int(m.group(1)) - 1) + " ", re.sub(r"\bSection 3\.([6789])\b", lambda m: "Section 3." + str(int(m.group(1)) - 1), l)) if not l.startswith("@@") else l for l in L]
    sub(L, "The condition with ADP did largely what it was meant to do", [("The condition with ADP did largely", "Group Q is built in two conditions, with the fragment alone and with ADP, and the condition with ADP, like the probe-only baseline with ADP, assumes that the ADP occupies the ATP pocket, so this was checked with the rule of Section 2.4. The condition with ADP did largely")], changed)
    # 2026-12-07: Sections 3.6 (substitutions) and 3.7 (co-folding of seven ligands) become Section 3.6; the long kinases move from 3.8 to 3.7
    L = [l for l in L if l != "### 3.7 Co-folding of seven ligands with AURKA"]
    L = [l.replace("### 3.6 Effect of substitutions in the mutant forms of AURKA", "### 3.6 Effect of substitutions in the mutant forms and co-folding of seven ligands with AURKA").replace("### 3.8 Held-out check", "### 3.7 Held-out check") if not l.startswith("@@") else l for l in L]
    i = ix(L, "Given alone, 3 of the 5 ligands of the second pocket")
    while L[i - 1] == "":
        del L[i - 1]; i -= 1
    # 2026-12-07: the paragraph on the ADP condition joins the paragraph before it in Section 3.4
    i = ix(L, "Group Q is built in two conditions"); assert L[i - 1] == "", L[i - 1]; del L[i - 1]
    # 2026-12-07: the first paragraph of Section 3.5 and the one that introduces Table 14 become one
    i = ix(L, "Table 14 gives, for each of the three seeds"); assert L[i - 1] == "" == L[i - 2], L[i - 2:i]; del L[i - 2:i]
    # 2026-12-07: in Sections 1 and 2 the prose paragraphs that follow each other (no table, equation or sub-heading between) become one paragraph
    prose = lambda l: l != "" and not re.match(r"(\||\*\*|!\[|<p|#|@@|[AB]\. |\d+\. |[-*] )", l)
    a0, a1 = ix(L, "## 1 Introduction"), ix(L, "## 3 Results")
    keep = [True] * len(L)
    for k in range(a0 + 1, a1 - 1):
        if L[k] == "" and prose(L[k - 1]) and prose(L[k + 1]):
            keep[k] = False
    L = [l for l, kp in zip(L, keep) if kp]
    # 2026-12-07 (review m9): the recitation of the numbers of references 4 to 6, 10 and 15 in Sections 1.1 and 1.2 is cut (every reference stays cited)
    for pre in ("In the first study the AUROC is 0.968", "The second study reports the same ordering", "The first study states that the link between frustration"):
        i = ix(L, pre); del L[i]
    sub(L, "LIGYSIS is a resource", [(" of proteins of every family, in which a site is defined by aggregating the protein–ligand interfaces of the biological assemblies of one protein, and its web version holds 65,000 sites across 25,000 proteins", " of proteins of every family")], changed)
    sub(L, "The zPocket study", [("an overall per-target area under the precision–recall curve (AUPR) of 0.745, against 0.598 and 0.595 for the strongest baselines retrained on the same split and 0.477 for P2Rank", "an overall per-target area under the precision–recall curve (AUPR) above those of the strongest baselines retrained on the same split and of P2Rank")], changed)
    sub(L, "A pocket that is not open", [(", and it reports an AUROC of 0.87 on a set of 39 experimentally confirmed cryptic pockets", "")], changed)
    # 2026-12-07 (review m9): the multi-scale block of Tables 5 to 7 and Figures 1 and 2 moves to the supplement (Tables S6 to S8, Figures S1 and S2); Tables 8 to 17 become 5 to 14 and Figure 3 becomes Figure 1
    def relabel(l):
        l = re.sub(r"\bTable (\d+)\b", lambda m: (f"Table S{int(m.group(1)) + 1}" if 5 <= int(m.group(1)) <= 7 else f"Table {int(m.group(1)) - 3}" if int(m.group(1)) >= 8 else m.group(0)), l)
        return re.sub(r"\bFigure ([123])\b", lambda m: {"1": "Figure S4", "2": "Figure S5", "3": "Figure S8"}[m.group(1)], l)
    L = [relabel(l) if not l.startswith("@@") else l for l in L]
    # 2026-12-08: Figure 3 (Aurora kinase A in three dimensions, drawn in pocket_ranking/figures_code/f03_aurka_structure3d_one.py) closes Section 3.5; its text is in final numbering and is not renumbered
    j = next(i for i, l in enumerate(L) if l.startswith("### 3.") and "Effect of substitutions in the mutant forms" in l)
    L[j:j] = [x for x in (NEW / "figure3_aurka.txt").read_text(encoding="utf-8").splitlines()] + [""]
    # 2026-12-08: Figures 1 and 2 (concept, framework) and Figures S3 to S7 (drawn in pocket_ranking/figures_code) are inserted; the curves of the 44 proteins (source Figure 3) become Figure S8 and move to the supplement. Text of the new figures is in final numbering
    def rep(a, b):
        k = [n for n, l in enumerate(L) if a in l]
        assert len(k) == 1 and L[k[0]].count(a) == 1, (a, len(k))
        L[k[0]] = L[k[0]].replace(a, b)
        m = CLAIM.search(L[k[0]])
        if m: changed.add(m.group(1))
    rd = lambda f: (NEW / f).read_text(encoding="utf-8").splitlines()
    k = next(n for n, l in enumerate(L) if l.startswith("![Figure S8]"))
    assert L[k + 1] == "" and L[k + 2].startswith("**Figure S8.") and L[k + 3] == ""
    moved = L[k:k + 4]; del L[k:k + 4]
    # 2026-12-08: the ATP pocket as the problem of the study is stated at the head of Section 1.4 (refs 4 to 8 are already cited above, so the order of first citation holds)
    i4 = ix(L, "### 1.4 Aims and study design"); assert L[i4 + 1] == ""
    L[i4 + 2:i4 + 2] = rd("intro_atp.txt") + [""]
    i2 = ix(L, "## 2 Materials and Methods"); L[i2 + 1:i2 + 1] = [""] + rd("figure2_methods.txt")
    L[i2:i2] = rd("figure1_intro.txt") + [""]
    rep("shows the sensitivity of the hit rates to them (Supplementary Table S5)", "shows the sensitivity of the hit rates to them (Supplementary Table S5 and Figure S1)")
    rep("by a median of 0.11 (Supplementary Table S2)", "by a median of 0.11 (Supplementary Tables S2A and S2B and Figure S9)")
    rep("0.482 between the wild types of different seeds", "0.482 between the wild types of different seeds (Figure S10 shows the 16 forms)")
    rep("whether the declared rule places the ligand in the second pocket.", "whether the declared rule places the ligand in the second pocket, and Figure S11 draws the same numbers.")
    L += [""] if L[-1] else []
    L += ["## Supplementary Figures S1 to S11. Drawings and curves of the analyses of the main text", ""]
    for l in rd("figures_supp.txt"):
        L += (moved if l == "@@FIGROC@@" else [l])
    L += [""]
    # 2026-12-08: Table S2 becomes S2A (share of the footprint of the ADP in the ATP core) and S2B (contact with the ADP); the cells are those of the old table, only regrouped
    h = ix(L, "## Supplementary Table S2. The ADP of the condition with ADP")
    c = next(n for n in range(h, h + 6) if L[n].startswith("**Table S2. Whether the ADP"))
    cells = [[x.strip() for x in l.strip().strip("|").split("|")] for l in L[c + 2:c + 7]]
    assert len(cells) == 5 and all(len(r) == 11 for r in cells) and L[c + 7] == "" and cells[0][2].startswith("ADP in the ATP core, share"), cells
    foot = L[c][L[c].index("(footprint"):-2]
    pick = lambda cols, head: [head] + [[r[j] for j in cols] for r in cells[2:]]
    md = lambda rows: ["| " + " | ".join(rows[0]) + " |", "|---|" + "---:|" * (len(rows[0]) - 1)] + ["| " + " | ".join(r) + " |" for r in rows[1:]]
    a = pick([0, 1, 3, 2, 4, 6], ["Set", "Runs or samples", "Share ≥ 0.3", "Share ≥ 0.5", "Share ≥ 0.7", "Median share"])
    b = pick([0, 5, 7, 8, 9, 10], ["Set", "Proteins with ≥ 2 of 3 fragments", "Median coverage of the core", "Fragment within 4 Å of ADP (samples)", "Pairs with lower core contact with ADP", "Median difference"])
    L[h] = "## Supplementary Tables S2A and S2B. The ADP of the condition with ADP"
    L[c:c + 7] = ["**Table S2A. Share of the ADP footprint that lies in the ATP core.**", "", "Note: " + foot[1:].rstrip(")") + ".", ""] + md(a) + ["", "**Table S2B. Coverage of the ATP core and contact of the fragments and ligands with the ADP.**", "", "Note: " + foot[1:].rstrip(")") + ".", ""] + md(b)
    # 2026-12-08: Table 13 gets two columns, the share of the contact residues in the reference pockets 3 to 7 of AURKA (without the residues shared with pocket 2) and in the ATP pocket alone; the share in the second pocket and the Placed rule are unchanged (tools/x10_cofold_any_pocket.py, results_s1/x10_cofold_shares_2026-12-08.tsv)
    sh = {}
    for l in (MS.parent / "pocket_ranking" / "results_s1" / "x10_cofold_shares_2026-12-08.tsv").read_text(encoding="utf-8").splitlines()[1:]:
        c = l.split("	"); sh.setdefault((c[0], c[1]), []).append((float(c[3]), float(c[4]), float(c[-1])))
    h = next(n for n, l in enumerate(L) if l.startswith("**Table 13. Placement of seven ligands"))
    assert L[h + 1] == "" and L[h + 2].startswith("| Ligand | Role | Condition | Share in the second pocket | ipTM | Placed |"), L[h + 2]
    old = L[h + 2:h + 18]; assert len(old) == 16 and old[-1].startswith("| IBP | negative (decoy) | c1"), old[-1]
    fmt = lambda v: ", ".join(f"{x:.2f}" for x in v)
    rows = ["| Ligand | Role | Condition | Share in the second pocket | Share in the reference pockets 3 to 7 | Share in the ATP pocket alone | ipTM | Placed |", "|---|---|---|---|---|---|---|---|"]
    for l in old[2:]:
        c = [x.strip() for x in l.strip().strip("|").split("|")]; s = sh[(c[0], c[2])]
        assert c[3] == fmt([x[0] for x in s]), (c, s)
        rows.append("| " + " | ".join(c[:4] + [fmt([x[2] for x in s]), fmt([x[1] for x in s])] + c[4:]) + " |")
    L[h] = L[h].replace("share of the contact residues in the second pocket, ipTM", "share of the contact residues in the second pocket, in the reference pockets 3 to 7 and in the ATP pocket alone, ipTM"); assert "in the reference pockets 3 to 7 and in the ATP pocket alone, ipTM" in L[h]
    L[h + 2:h + 18] = rows
    i = ix(L, "In Table 13 each row is one ligand in one condition"); j = i
    while L[j]: j += 1
    L[j:j] = ["The two columns that follow the share in the second pocket were added after the first reading, because the second pocket alone is too narrow a target: they give the share of the contact residues in the five other reference pockets of AURKA of the pocket analysis (pockets 3 to 7 of Table S1 and Figure 3, without the residues that they share with the second pocket) and in the 53 residues of the ATP pocket that are not in the second pocket. {E093}",
              "No sample had more than 0.17 of its contact residues in pockets 3 to 7, so no ligand was placed in another reference pocket; with the share in pockets 2 to 7 together in place of the share in the second pocket, the Placed column was also the same in all 14 rows. {E093}",
              "The seven samples with no contact residue in the second pocket (the three samples of T4O and of A6H alone, and one sample of JRW alone) had 0.79 to 1.00 of their contact residues in the ATP pocket alone and at most 0.17 in pockets 3 to 7, so the ligands that were not placed in the second pocket sat in the ATP pocket and not in another reference pocket. {E093}"]
    # 2026-12-08 (Loc): reference 30 (scikit-learn; JMLR gives no DOI) carries its arXiv number
    sub(L, "30. Pedregosa F", [("2011;12:2825–2830.", "2011;12:2825–2830. arXiv:1201.0490")], changed)
    # 2026-12-08 (Loc): seven sentences that say what the models output (2.5), how the residue scores are measured (2.6) and in what order the pocket analysis goes (2.9); each joins the paragraph of the line before it (no blank line,
    # no sentence moved) and carries a fixed claim number, so that the numbers given to the other new claims do not move; claims.csv takes its row from new_row() and the hash from rehash_claims.py
    def add_after(prefix, text, cid, ev):
        i = ix(L, prefix)
        assert not any(f"[claim:{cid}]" in l for l in L), cid
        L[i + 1:i + 1] = [f"{text} [claim:{cid}] [evidence:{ev}]"]
    add_after("The groups enter through Equation 8, whose terms", "Each model gives every scored residue of a protein one score <i>p</i><sub><i>i</i></sub> between 0 and 1 (Equation 3), a higher score marking a residue that the model takes to be more likely positive; Section 2.6 describes how these scores are measured, and Section 2.9 how the highest of them are grouped into candidate pockets.", "C911", "E005")
    add_after("A pooled score is dominated by the proteins", "Of the two macro measures, the macro AUPR over clusters is the primary measure of the residue level, since every cluster counts once whatever its number of residues.", "C912", "E019,E023")
    add_after("The random level of a measure is its mean over 200", "The values of the random level are given with the results in Section 3.1.", "C913", "E083")
    add_after("The figures show the ROC curve and the precision", "These measures score the residues; the ranking of the candidate pockets built from the highest residue scores is scored with the Top-k hit rate of Section 2.9.", "C914", "E071")
    add_after("At the residue level no test is run: models", "The macro AUPR over clusters of a model is also given with a 95% interval from a bootstrap over the 35 sequence clusters (1,000 resamples, seed 2026; for each resample the three seeds are scored and averaged), and so is its difference from ESM2+MCNN, in Section 3.1.", "C915", "E083,E092")
    add_after("The rules for reference pockets and for matching were written", "This section describes in turn the reference pockets, which are built from the ligand copies of the structures, the candidate pockets of each method, which are built from its residue scores or, for P2Rank, taken from its own pockets, and the scoring of the ranking of the candidates against the reference pockets.", "C916", "E071")
    add_after("A candidate of at least 4 residues keeps its 10", "The candidates of a protein are ranked by this score, from the highest.", "C917", "E071,E091")
    # 2026-12-08 (Loc, 'cần phải thêm cái phương thức evaluation này lại trong manuscript'): the measures of Section 2.6 and the hit rate of Section 2.9 are written as formulas.
    # Equations 9 to 14 are new (2.6, after the paragraph) and 18 is new (2.9, after the paragraph); the equations of Section 2.8 (Jaccard index, precision and recall of the k highest scores) were 9 to 11 and become 15 to 17.
    # Sections 2.6 and 2.9 stay one paragraph each: the new sentences give the symbols and name the equations, which stand after the paragraph. The Jaccard index of Section 2.9 is Equation 15, not repeated.
    n_shift = [0, 0]
    def shift_eq(l):
        if l.startswith("@@"): return l
        a = re.sub(r"Equations 10 and 11\b", "Equations 16 and 17", l)
        a = re.sub(r"\bEquation 9\b", "Equation 15", a)
        a = re.sub(r"&emsp;&emsp; \((9|10|11)\)</p>", lambda m: f"&emsp;&emsp; ({int(m.group(1)) + 6})</p>", a)
        n_shift[a != l] += 1
        return a
    L = [shift_eq(l) for l in L]
    assert n_shift[1] == 8, n_shift  # three lines that name Equation 9, two that name Equations 10 and 11, three displays
    ev = lambda *s: [""] + [x for e in s for x in (e, "")][:-1]
    EQ26 = ['<p align="center">Precision(<i>t</i>) = TP(<i>t</i>) / (TP(<i>t</i>) + FP(<i>t</i>)), &emsp; Recall(<i>t</i>) = TP(<i>t</i>) / (TP(<i>t</i>) + FN(<i>t</i>)) &emsp;&emsp; (9)</p>',
            '<p align="center">AP = Σ<sub><i>n</i> = 1</sub><sup><i>m</i></sup> ( Recall<sub><i>n</i></sub> − Recall<sub><i>n</i>−1</sub> ) Precision<sub><i>n</i></sub> &emsp;&emsp; (10)</p>',
            '<p align="center">AUPR<sub>proteins</sub> = (1 / <i>N</i><sub>p</sub>) Σ<sub><i>p</i> = 1</sub><sup><i>N</i><sub>p</sub></sup> AP<sub><i>p</i></sub> &emsp;&emsp; (11)</p>',
            '<p align="center">AUPR<sub>clusters</sub> = (1 / <i>N</i><sub>c</sub>) Σ<sub><i>c</i> = 1</sub><sup><i>N</i><sub>c</sub></sup> ( (1 / |<i>c</i>|) Σ<sub><i>p</i> ∈ <i>c</i></sub> AP<sub><i>p</i></sub> ) &emsp;&emsp; (12)</p>',
            '<p align="center">TPR(<i>t</i>) = TP(<i>t</i>) / (TP(<i>t</i>) + FN(<i>t</i>)), &emsp; FPR(<i>t</i>) = FP(<i>t</i>) / (FP(<i>t</i>) + TN(<i>t</i>)) &emsp;&emsp; (13)</p>',
            '<p align="center">AUROC = (1 / (<i>N</i><sub>+</sub> <i>N</i><sub>−</sub>)) Σ<sub><i>i</i> ∈ pos</sub> Σ<sub><i>j</i> ∈ neg</sub> ( [ <i>s</i><sub><i>i</i></sub> &gt; <i>s</i><sub><i>j</i></sub> ] + ½ [ <i>s</i><sub><i>i</i></sub> = <i>s</i><sub><i>j</i></sub> ] ) &emsp;&emsp; (14)</p>']
    EQ29 = ['<p align="center"><i>H</i><sub><i>k</i></sub> = (1 / <i>N</i><sub>kin</sub>) Σ<sub><i>u</i></sub> [ ∃ <i>r</i> ∈ <i>Z</i><sub><i>u</i></sub> : <i>ρ</i>( <i>a</i><sub><i>u</i></sub>(<i>r</i>) ) ≤ <i>k</i> ] &emsp;&emsp; (18)</p>']
    i = ix(L, "The comparison of ESM2+MCNN with ESM2+MLP changes the network only"); L[i + 1:i + 1] = ev(*EQ26)
    i = ix(L, "The structure is not among those of the study"); L[i + 1:i + 1] = ev(*EQ29)
    add_after("Every model gives a score to each of the", "The measures are made from the counts at a threshold <i>t</i> on the scores, which takes every score value in turn and is never chosen: the residues with a score of at least <i>t</i> are the positive predictions, TP(<i>t</i>) and FP(<i>t</i>) are the numbers of positive and negative residues among them, FN(<i>t</i>) and TN(<i>t</i>) are the numbers of positive and negative residues below <i>t</i>, and the precision and the recall at <i>t</i> are given by Equation 9.", "C918", "E019")
    add_after("The measures are made from the counts at a threshold", "Let <i>t</i><sub>1</sub> > … > <i>t</i><sub><i>m</i></sub> be the distinct scores in decreasing order, Precision<sub><i>n</i></sub> and Recall<sub><i>n</i></sub> the values of Equation 9 at <i>t</i><sub><i>n</i></sub> and Recall<sub>0</sub> = 0; the average precision (AP) is then the sum of Equation 10, in which each gain of the recall is weighted by the precision at the threshold that gives it.", "C919", "E019,E062")
    add_after("Macro AUPR over proteins is the mean over the 44 proteins", "With AP<sub><i>p</i></sub> the average precision (Equation 10) of the scored residues of protein <i>p</i> alone, the macro AUPR over proteins is the mean of AP<sub><i>p</i></sub> over the <i>N</i><sub>p</sub> = 44 proteins (Equation 11), and the macro AUPR over clusters is the mean over the <i>N</i><sub>c</sub> = 35 clusters of the mean of AP<sub><i>p</i></sub> over the proteins of a cluster <i>c</i>, |<i>c</i>| being their number (Equation 12).", "C920", "E019,E023")
    add_after("Micro AUPR is the average precision of all residues pooled", "The micro AUPR is Equation 10 applied once to all the scored residues of the 44 proteins pooled.", "C921", "E019")
    add_after("The micro AUPR is Equation 10 applied once", "The true-positive rate and the false-positive rate at <i>t</i> are given by Equation 13, the true-positive rate being the recall, and the AUROC is the probability that a positive residue has a higher score than a negative residue, an equal score counting one half (Equation 14), in which <i>N</i><sub>+</sub> and <i>N</i><sub>−</sub> are the numbers of positive and negative residues of the set scored, <i>s</i><sub><i>i</i></sub> is the score of residue <i>i</i>, and [ ] is 1 when the statement in it is true and 0 otherwise.", "C922", "E019")
    add_after("The true-positive rate and the false-positive rate at", "Equation 14 is the area under the curve of the true-positive rate against the false-positive rate, and it gives the same number as the rank sum of the positive residues with tied scores given their average rank.", "C923", "E019")
    add_after("The candidates of a protein are ranked by this score", "The rank of a candidate is its position in this order, rank 1 being the highest score, with a tie of scores ordered by the larger number of residues and then by the smallest residue number that the candidate holds, and the ranks are counted after the removal of the ATP candidate described below.", "C924", "E071,E091")
    add_after("A candidate matches a reference pocket when the Jaccard index", "The Jaccard index of a candidate and a reference pocket is Equation 15, with <i>A</i> and <i>B</i> their residue sets; the pairs of a candidate and a reference pocket with an index of at least 0.25 are taken in decreasing order of the index, equal indices in the order of the rank of the candidate, and a pair is kept when neither of its two members is in a kept pair, which is how each is matched at most once.", "C925", "E071")
    add_after("The Top-k hit rate is the share of the 43 kinases", "With <i>Z</i><sub><i>u</i></sub> the reference pockets of T1 to T3 of kinase <i>u</i>, <i>a</i><sub><i>u</i></sub>(<i>r</i>) the candidate kept in a pair with the reference pocket <i>r</i> and <i>ρ</i>(<i>c</i>) the rank of a candidate, the Top-k hit rate is Equation 18, in which the condition is false for a reference pocket without a kept pair and <i>N</i><sub>kin</sub> is the number of kinases, 43.", "C926", "E071")
    # tags and tables
    out, nid, marks = [], FIRST_ID, {}
    need = set(re.findall(r"@@(\w+)@@", "\n".join(L)))
    used = set()
    for l in L:
        m = re.fullmatch(r"@@(\w+)@@", l)
        if m:
            used.add(m.group(1))
            out += T[m.group(1)].split("\n")
            continue
        p = PLACE.search(l)
        if p:
            cid = f"C{nid}"
            nid += 1
            marks[cid] = p.group(2) == "!"
            l = l[:p.start()] + f" [claim:{cid}] [evidence:{p.group(1)}]"
        out.append(l)
    assert used == need and not (need - set(T)), (need - set(T))
    return out, marks, changed


def sections_of(lines):
    """claim id -> section name by the heading above it."""
    sec, res = "Abstract", {}
    for l in lines:
        if l.startswith("## "):
            sec = {"Abstract": "Abstract", "1 Introduction": "Introduction", "2 Materials and Methods": "Methods", "3 Results": "Results", "4 Discussion": "Discussion", "5 Conclusion": "Conclusion"}.get(l[3:], "Results" if l.startswith("## Supplementary") else sec)
        m = CLAIM.search(l)
        if m:
            res[m.group(1)] = (sec, l[:m.start()], [e for e in m.group(2).split(",") if e])
    return res


def new_row(cid, sec, text, ev, checked):
    kind = "method" if sec == "Methods" else "numeric" if re.search(r"\d", text) else "interpretive" if sec in ("Discussion", "Conclusion") else "factual"
    status = "verified" if checked else "design_description" if sec in ("Methods", "Introduction") else "partially_verified"
    intent = "exploratory" if "exploratory" in text.lower() else "not_applicable" if sec in ("Methods", "Introduction") else "descriptive"
    return dict(claim_id=cid, section=sec, claim_kind=kind, claim_text_sha256="", evidence_ids=";".join(ev), verification_status=status, uncertainty="not_estimated", analysis_intent=intent)


def evidence():
    def sha(p):
        return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()
    P = MS.parent / "pocket_ranking"
    R = P / "results_s1"
    ent = [("E082", "Project single-label rules, data and splits: the log of the rerun, the labels, the sequence-cluster and domain-cluster splits", [P / "12_rules_single_label_2026-12-04.md", P / "s1_data" / "s1_labels_single_2026-12-04.tsv", P / "s1_data" / "s1_split_single_2026-12-04.tsv", P / "s1_data" / "s1_split_domain_2026-12-04.tsv", P / "s1_data" / "s1_server_manifest_2026-12-04.tsv"]),
           ("E083", "Project residue-level test scores of the models trained on the single label, the controls, the published models, the setting grid and the curves (copies of server files, sha256 in s1_server_manifest_2026-12-04.tsv)", [R / "s1_test_scores_2026-12-04.md", R / "s1_shuf_2026-12-04.md", R / "s1_external_2026-12-04.md", R / "s1_family_2026-12-04.md", R / "s1_curves_single_label.json", R / "s1_curves_family.json", R / "s1_curves_models.json"]),
           ("E084", "Project pocket-level counts of the models trained on the single label with candidates built by mean-shift, and the tables made from them", [P / "results_meanshift" / "x3_s1_main_cells_counts_2026-12-06.tsv", P / "results_meanshift" / "x4_dom_counts_2026-12-07.tsv", P / "results_meanshift" / "x3_s1_report_2026-12-06.md", CK / "s1_make_tables.py"]),
           ("E085", "Project AURKA case on the single label: scores of the second pocket, the second null, the six-model comparison, the mutant forms", [R / "s1_case_report.txt", R / "s1_m5_null_report.txt", R / "s1_model_compare.txt"]),
           ("E087", "Project held-out check on six long kinases: rules written before the run, scores of the models of the single label, hit rates, controls, and the MMseqs2 hits that show no link to the 44 proteins", [P / "13_rules_long6_single_label_2026-12-04.md", P / "24_rules_meanshift_long6_aurka_2026-12-07.md", P / "results_meanshift" / "x5_long6_counts_2026-12-07.tsv", P / "results_long6_s1" / "long6_controls_2026-12-04.txt", MS.parent / "dataset_v2" / "mmseqs_hits_fullrule_117.tsv"]),
           ("E088", "Project code of the held-out check on six long kinases: trainer with the scores of all five folds, build of the score root, evaluation", [P / "tools" / "s1_long6_make_trainer.py", P / "tools" / "s1_long6_scores.py", P / "tools" / "s1_long6_mk_eval.py", P / "tools" / "s1_long6_eval.py"]),
           ("E089", "Project pocket-level construction of candidates by mean-shift: the report of the single-label run on the sequence-cluster split and the code of the tables", [P / "results_meanshift" / "x3_s1_report_2026-12-06.md", CK / "s1_make_tables.py"]),
           ("E090", "Project AURKA on the experimental structure 4J8N (T287D form): rules written before the run, hits of the pocket ranking and of the mutant forms with the group G computed from the structure", [P / "16_rules_experimental_structure_2026-12-06.md", P / "18_rules_aurka_mutants_experimental_structure_2026-12-06.md", P / "results_experimental_structure" / "x1_aurka_report_2026-12-06.md", P / "results_experimental_structure" / "x2_aurka_mutants_report_2026-12-06.md"]),
           ("E091", "Project mean-shift grouping of candidate pockets: rules written before the runs and the report of the single-label run on the sequence-cluster split", [P / "19_rules_meanshift_overlap_pockets_2026-12-06.md", P / "21_rules_two_grouping_measures_2026-12-06.md", P / "22_rules_meanshift_domain_2026-12-07.md", P / "results_meanshift" / "x3_s1_report_2026-12-06.md"]),
           ("E092", "Project additional analyses of the review of 2026-12-07: rules written before the runs, code and selected results of the bootstrap intervals, the candidates offered, the residue scores on the domain-cluster folds and the variant with the groups S and Q", [P / "26_rules_review_q1_extra_analyses_2026-12-07.md", P / "tools" / "x6_pocket_per_kinase.py", P / "tools" / "x7_residue_boot_domain.py", P / "tools" / "x8_pocket_boot_budget.py", P / "results_s1" / "x7_residue_selected_2026-12-07.tsv", P / "results_meanshift" / "x8_pocket_selected_2026-12-07.tsv"]),
           ("E093", "Project co-folding of seven ligands with AURKA read against every reference pocket outside the ATP pocket (2026-12-08): the contact residues of the 42 samples, the code and the shares", [P / "tools" / "x10_cofold_any_pocket.py", P / "results_s1" / "x10_cofold_contacts_2026-12-08.tsv", P / "results_s1" / "x10_cofold_shares_2026-12-08.tsv"]),
           ("E086", "Project code of the single-label rerun: training, scoring, curves, tables, splice and claim checks", [P / "tools" / "s1_train_single_label.py", P / "tools" / "s1_curves_single_label.py", P / "tools" / "s1_curves_family.py", CK / "s1_make_figures_family.py", P / "tools" / "s1_case_single_label.py", P / "tools" / "s1_external_single_label.py", CK / "claim_checks_s1_2026-12-04.py"])]
    base = MS.parent.name
    return [{"authors": [], "confidentiality": "public", "evidence_id": e, "identifiers": {"doi": "", "isbn": "", "pmcid": "", "pmid": "", "url": ""},
             "locator": "; ".join(f"{base}/{pathlib.Path(f).relative_to(MS.parent).as_posix()} (sha256 {sha(f)})" for f in fs), "source_type": "other", "title": t,
             "verification": {"source_opened": False, "status": "unverified", "verified_by": "", "verified_on": ""}, "year": None} for e, t, fs in sorted(ent)]


def banned(text):
    body = text.split("## References")[0] + text.split("## Supplementary material")[1]
    bad = ["35,188", "1,295", "binary label", "five-state", "45 clusters", "45 sequence clusters", "Tables 10 to 15", "S16 to S20", "than before", "earlier version", "old label", "Figure 4", "Table 19", "S26", "so với bản trước"]
    return [b for b in bad if b in body]


def checked_set(lines, marks):
    ck = importlib.util.spec_from_file_location("ck", CK / "claim_checks_s1_2026-12-04.py")
    m = importlib.util.module_from_spec(ck)
    ck.loader.exec_module(m)
    nd = m.needles()
    ok, bad = set(), []
    for l in lines:
        c = CLAIM.search(l)
        if c and marks.get(c.group(1)):
            (ok.add(c.group(1)) if any(n in l for n in nd) else bad.append(c.group(1)))
    return ok, bad, nd


def selftest():
    lines, marks, changed = build()
    text = "\n".join(lines)
    assert "{E" not in text and "@@" not in text, "placeholder left"
    ids = re.findall(r"\[claim:(C\d+)\]", text)
    assert len(ids) == len(set(ids)) and all(re.search(r"\[evidence:E\d{3}", l) for l in lines if "[claim:" in l)
    assert not banned(text), banned(text)
    for t in ("T4", "T5", "T6", "T7", "T8", "T9", "T10", "T11", "T12", "T13", "T2", "T2D", "S17", "S21", "S22", "S23", "S24", "S24D", "T15"):
        assert f"<<{t}>>" not in text
    main_part = text.split("## Supplementary material")[0]   # supplementary figures are numbered by first citation in the main text (2026-12-09)
    order = list(dict.fromkeys(int(n) for n in re.findall(r"Figures? S(\d+)", main_part))); assert order == sorted(order) and order[-1] == 11, order
    nums = [int(x) for x in re.findall(r"\*\*Table (\d+)\.", text)]
    assert nums == sorted(nums) == list(range(1, 15)), nums
    assert [int(x) for x in re.findall(r"\*\*Table S(\d+)\.", text)][-3:] == [6, 7, 8] and "Figure S2." in text and "Figure S3." in text and "**Figure 1." in text and "**Figure 3. Reference pockets of Aurora kinase A (AURKA)" in text and "figures/figure3_aurka_structure3d.png" in text and all(f"**Figure {k}." in text for k in ("2", "S1", "S2", "S3", "S4", "S5", "S6", "S7", "S8", "S9", "S10", "S11")) and "figures/figure1_concept.png" in text and "figures/figure3_curves_44.png" in text
    ok, bad, nd = checked_set(lines, marks)
    assert not bad, ("lines marked ! without a needle:", bad)
    miss = [n for n in nd if n not in text]
    assert not miss, miss
    print("selftest ok:", len(ids), "claims,", len(ok), "checked by claim_checks_s1,", len(lines), "lines, tables 1 to 14 and S6 to S8 in order")


def main():
    lines, marks, changed = build()
    ok, bad, nd = checked_set(lines, marks)
    assert not bad and not [n for n in nd if n not in "\n".join(lines)], bad
    text = "\n".join(lines)
    assert not banned(text), banned(text)
    (MS / "manuscript_tagged.md").write_bytes(text.encode("utf-8"))
    sec = sections_of(lines)
    raw = read(BAK / "claims.csv").lstrip("﻿")
    rows = list(csv.DictReader(raw.splitlines()))
    fields = list(rows[0].keys())
    keep = [r for r in rows if r["claim_id"] in sec]
    for r in keep:
        if r["claim_id"] in changed and r["verification_status"] == "verified":
            r["verification_status"] = "partially_verified"
    have = {r["claim_id"] for r in keep}
    for cid, (s, t, ev) in sec.items():
        if cid not in have:
            keep.append(new_row(cid, s, t, ev, cid in ok))
    keep.sort(key=lambda r: r["claim_id"])
    with (MS / "claims.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, lineterminator="\r\n" if "\r\n" in raw else "\n")
        w.writeheader()
        w.writerows(keep)
    man = json.loads(read(BAK / "source_manifest.json"))
    man["sources"] = [s for s in man["sources"] if s["evidence_id"] not in ("E082", "E083", "E084", "E085", "E086", "E087", "E088", "E089", "E090", "E091", "E092", "E093")] + evidence()
    (MS / "source_manifest.json").write_text(json.dumps(man, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"claims: {len(rows)} before, {len(keep)} after, {len(rows) - len([r for r in rows if r['claim_id'] in sec])} removed, {len(sec) - len(have & set(sec))} new, {len(ok)} checked by claim_checks_s1, {len(changed)} old lines patched")


if __name__ == "__main__":
    selftest() if "--selftest" in sys.argv else main()
