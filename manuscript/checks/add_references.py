"""Adds the references that the Methods and the Introduction used without citing them (software, algorithms, databases) and four
references of content (the type I to VI classification of kinase inhibitors, allosteric inhibitors, the conserved subdomains of the
kinase domain, cryptic-pocket prediction, the Aurora-A/TPX2 structure, LIGYSIS, PrankWeb, the precision-recall plot on imbalanced data).

Every numbered citation of manuscript_tagged.md is first turned into a key, the new citations are written as keys as well, the keys are
then numbered by the order of their first citation (the order that make_clean_manuscript.py checks, counting the numbers that it adds
itself from the evidence of a line) and the reference list is written in that order. The bibliographic record of every new reference was
read in Crossref (api.crossref.org/works/<doi>) and, for the references of content, the abstract was read in Europe PMC; no full text was
opened, so every new claim stays unverified like the others.

Run once: python -X utf8 checks/add_references.py   (from the folder manuscript)
"""
import csv, hashlib, json, pathlib, re, shutil

MS = pathlib.Path(__file__).resolve().parent.parent
TAG, CSVF, MAN = MS / "manuscript_tagged.md", MS / "claims.csv", MS / "source_manifest.json"
BAK = MS / "checks" / "bak_add_references"
BAK.mkdir(exist_ok=True)
for f in (TAG, CSVF, MAN):
    shutil.copy2(f, BAK / f.name)

CLAIM = re.compile(r"\[claim:(C[0-9]{3,8})\]")
EVID = re.compile(r"\[evidence:((?:E[0-9]{3,8})(?:,E[0-9]{3,8})*)\]")
CITE = re.compile(r"\[@(E[0-9]{3,8})\]")
hash_line = lambda l: hashlib.sha256(" ".join(CITE.sub("", EVID.sub("", CLAIM.sub("", l))).split()).encode("utf-8")).hexdigest()

# ---- the 15 references of the current list, in their order -------------------------------------------------
OLD = ["kincore", "riedlova", "gatlin", "parikh", "cafe", "skrinjar", "zpocket", "boltz2", "esm2", "af2bind",
       "nikonova", "du", "gustafson", "janecek", "p2rank"]
BIB = {
    "kincore": "Modi V, Dunbrack RL. Kincore: a web resource for structural classification of protein kinases and their inhibitors. Nucleic Acids Research. 2021. doi:10.1093/nar/gkab920",
    "riedlova": "Riedlová K, Škrhák V, Gatlin WG, Ludwick M, Turano L, Novotný M, et al. Predicting and Decoding Allosteric Binding Sites Using Protein Language Models and Structure-Based Machine Learning: An Energy Landscape-Guided Explainable AI Framework. Journal of Chemical Theory and Computation. 2026. doi:10.1021/acs.jctc.6c00427",
    "gatlin": "Gatlin W, Ludwick M, Turano L, Foley B, Riedlová K, Škrhák V, et al. Decoding the allosteric grammar of protein kinases: a dual-stream framework integrating protein language models and energy landscape frustration analysis. Protein Science. 2026. doi:10.1002/pro.70714",
    "parikh": "Parikh V, Foley B, Gatlin W, Ludwick M, Turano L, Verkhivker GM. Explainable AI reveals the allosteric blind spot in protein-ligand binding predictions. Cell Reports Physical Science. 2026. doi:10.1016/j.xcrp.2026.103448",
    "cafe": "Purnomo J, Sun K, Head-Gordon T. CAFE: a co-folding approach for fragment exploration of allosteric and cryptic binding sites. bioRxiv (preprint). 2026. doi:10.64898/2026.07.19.739466",
    "skrinjar": "Škrinjar P, Eberhardt J, Studer G, Tauriello G, Schwede T, Durairaj J. Evaluating generalization in protein–ligand cofolding methods. Nature Structural & Molecular Biology. 2026. doi:10.1038/s41594-026-01797-5",
    "zpocket": "Portnoi T, Keys AM, DiFrancesco BR, Gruver N. zPocket: better pocket finding with frozen co-folding features. arXiv (preprint). 2026. arXiv:2610.17696",
    "boltz2": "Passaro S, Corso G, Wohlwend J, Reveiz M, Thaler S, Somnath VR, et al. Boltz-2: towards accurate and efficient binding affinity prediction. bioRxiv (preprint). 2025. doi:10.1101/2025.06.14.659707",
    "esm2": "Lin Z, Akin H, Rao R, Hie B, Zhu Z, Lu W, et al. Evolutionary-scale prediction of atomic-level protein structure with a language model. Science. 2023. doi:10.1126/science.ade2574",
    "af2bind": "Gazizov A, Lian A, Goverde C, Mou J, Ovchinnikov S, Polizzi NF. AF2BIND: predicting small-molecule binding sites using the pair representation of AlphaFold2. Nature Methods. 2026. doi:10.1038/s41592-026-03011-2",
    "nikonova": "Nikonova AS, Astsaturov I, Serebriiskii IG, Dunbrack RL, Golemis EA. Aurora A kinase (AURKA) in normal and pathological cell division. Cellular and Molecular Life Sciences. 2013. doi:10.1007/s00018-012-1073-7",
    "du": "Du R, Huang C, Liu K, Li X, Dong Z. Targeting AURKA in Cancer: molecular mechanisms and opportunities for Cancer therapy. Molecular Cancer. 2021. doi:10.1186/s12943-020-01305-3",
    "gustafson": "Gustafson WC, Meyerowitz JG, Nekritz EA, Chen J, Benes C, Charron E, et al. Drugging MYCN through an allosteric transition in Aurora kinase A. Cancer Cell. 2014. doi:10.1016/j.ccr.2014.07.015",
    "janecek": "Janeček M, Rossmann M, Sharma P, Emery A, Huggins DJ, Stockwell SR, et al. Allosteric modulation of AURKA kinase activity by a small-molecule inhibitor of its protein-protein interaction with TPX2. Scientific Reports. 2016. doi:10.1038/srep28528",
    "p2rank": "Krivák R, Hoksza D. P2Rank: machine learning based tool for rapid and accurate prediction of ligand binding sites from protein structure. Journal of Cheminformatics. 2018. doi:10.1186/s13321-018-0285-8",
    # ---- new ----
    "roskoski": "Roskoski R Jr. Classification of small molecule protein kinase inhibitors based upon the structures of their drug-enzyme complexes. Pharmacological Research. 2016. doi:10.1016/j.phrs.2015.10.021",
    "wu": "Wu P, Clausen MH, Nielsen TE. Allosteric small-molecule kinase inhibitors. Pharmacology & Therapeutics. 2015. doi:10.1016/j.pharmthera.2015.10.002",
    "hanks": "Hanks SK, Hunter T. Protein kinases 6. The eukaryotic protein kinase superfamily: kinase (catalytic) domain structure and classification. The FASEB Journal. 1995. doi:10.1096/fasebj.9.8.7768349",
    "ligysis": "Utgés JS, MacGowan SA, Barton GJ. LIGYSIS-web: a resource for the analysis of protein-ligand binding sites. Nucleic Acids Research. 2025. doi:10.1093/nar/gkaf411",
    "pocketminer": "Meller A, Ward M, Borowsky J, Kshirsagar M, Lotthammer JM, Oviedo F, et al. Predicting locations of cryptic pockets from single protein structures using the PocketMiner graph neural network. Nature Communications. 2023. doi:10.1038/s41467-023-36699-3",
    "alphafold": "Jumper J, Evans R, Pritzel A, Green T, Figurnov M, Ronneberger O, et al. Highly accurate protein structure prediction with AlphaFold. Nature. 2021. doi:10.1038/s41586-021-03819-2",
    "bayliss": "Bayliss R, Sardon T, Vernos I, Conti E. Structural basis of Aurora-A activation by TPX2 at the mitotic spindle. Molecular Cell. 2003. doi:10.1016/s1097-2765(03)00392-7",
    "pdb": "Berman HM, Westbrook J, Feng Z, Gilliland G, Bhat TN, Weissig H, et al. The Protein Data Bank. Nucleic Acids Research. 2000. doi:10.1093/nar/28.1.235",
    "uniprot": "UniProt Consortium. UniProt: the Universal Protein Knowledgebase in 2025. Nucleic Acids Research. 2025. doi:10.1093/nar/gkae1010",
    "mmseqs": "Steinegger M, Söding J. MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets. Nature Biotechnology. 2017. doi:10.1038/nbt.3988",
    "sw": "Smith TF, Waterman MS. Identification of common molecular subsequences. Journal of Molecular Biology. 1981. doi:10.1016/0022-2836(81)90087-5",
    "blosum": "Henikoff S, Henikoff JG. Amino acid substitution matrices from protein blocks. Proceedings of the National Academy of Sciences. 1992. doi:10.1073/pnas.89.22.10915",
    "shrake": "Shrake A, Rupley JA. Environment and exposure to solvent of protein atoms. Lysozyme and insulin. Journal of Molecular Biology. 1973. doi:10.1016/0022-2836(73)90011-9",
    "morgan": "Rogers D, Hahn M. Extended-connectivity fingerprints. Journal of Chemical Information and Modeling. 2010. doi:10.1021/ci100050t",
    "adamw": "Loshchilov I, Hutter F. Decoupled weight decay regularization. In: 7th International Conference on Learning Representations (ICLR). 2019. arXiv:1711.05101",
    "pytorch": "Ansel J, Yang E, He H, Gimelshein N, Jain A, Voznesensky M, et al. PyTorch 2: faster machine learning through dynamic Python bytecode transformation and graph compilation. In: Proceedings of the 29th ACM International Conference on Architectural Support for Programming Languages and Operating Systems (ASPLOS). 2024. doi:10.1145/3620665.3640366",
    "transformers": "Wolf T, Debut L, Sanh V, Chaumond J, Delangue C, Moi A, et al. Transformers: state-of-the-art natural language processing. In: Proceedings of the 2020 Conference on Empirical Methods in Natural Language Processing: System Demonstrations. 2020. doi:10.18653/v1/2020.emnlp-demos.6",
    "sklearn": "Pedregosa F, Varoquaux G, Gramfort A, Michel V, Thirion B, Grisel O, et al. Scikit-learn: machine learning in Python. Journal of Machine Learning Research. 2011;12:2825–2830.",
    "saito": "Saito T, Rehmsmeier M. The precision-recall plot is more informative than the ROC plot when evaluating binary classifiers on imbalanced datasets. PLOS ONE. 2015. doi:10.1371/journal.pone.0118432",
    "prankweb": "Jakubec D, Škoda P, Krivák R, Novotný M, Hoksza D. PrankWeb 3: accelerated ligand-binding site predictions for experimental and modelled protein structures. Nucleic Acids Research. 2022. doi:10.1093/nar/gkac389",
}

# ---- the new sources of the manifest ------------------------------------------------------------------------
XREF = "Bibliographic record read by Claude in Crossref (api.crossref.org/works/{doi}) on 2026-11-30"
EPMC = "; abstract read in the Europe PMC record on 2026-11-30"
NOFULL = "; the full text was not opened"
NEW_SOURCES = [
    ("E046", "roskoski", "journal_article", "Classification of small molecule protein kinase inhibitors based upon the structures of their drug-enzyme complexes",
     ["Roskoski R Jr"], 2016, "10.1016/j.phrs.2015.10.021", "26529477", EPMC + ": the abstract gives the types I, I1/2, II, III, IV, V and VI and states that types III and IV are allosteric" + NOFULL),
    ("E047", "wu", "journal_article", "Allosteric small-molecule kinase inhibitors", ["Wu P", "Clausen MH", "Nielsen TE"], 2015,
     "10.1016/j.pharmthera.2015.10.002", "26478442", EPMC + ": the abstract states the sequential and structural similarity of the ATP pockets, the resulting problem of selectivity, and allosteric pockets as a proposed alternative against poor selectivity and drug resistance" + NOFULL),
    ("E048", "hanks", "journal_article", "Protein kinases 6. The eukaryotic protein kinase superfamily: kinase (catalytic) domain structure and classification",
     ["Hanks SK", "Hunter T"], 1995, "10.1096/fasebj.9.8.7768349", "7768349", EPMC + ": the abstract states that the kinase domain of 250 to 300 residues holds 12 conserved subdomains that fold into a common catalytic core" + NOFULL),
    ("E049", "ligysis", "journal_article", "LIGYSIS-web: a resource for the analysis of protein-ligand binding sites", ["Utgés JS", "MacGowan SA", "Barton GJ"], 2025,
     "10.1093/nar/gkaf411", "40377089", EPMC + ": the abstract gives 65,000 binding sites across 25,000 proteins and the definition of a site by aggregating the protein-ligand interfaces of the biological assemblies of one protein" + NOFULL),
    ("E050", "pocketminer", "journal_article", "Predicting locations of cryptic pockets from single protein structures using the PocketMiner graph neural network",
     ["Meller A", "Ward M", "Borowsky J", "Kshirsagar M", "Lotthammer JM", "Oviedo F", "Ferres JL", "Bowman GR"], 2023, "10.1038/s41467-023-36699-3", "36859488",
     EPMC + ": the abstract states that PocketMiner predicts where pockets open in molecular dynamics simulations and reports an AUROC of 0.87 on 39 experimentally confirmed cryptic pockets" + NOFULL),
    ("E051", "bayliss", "journal_article", "Structural basis of Aurora-A activation by TPX2 at the mitotic spindle", ["Bayliss R", "Sardon T", "Vernos I", "Conti E"], 2003,
     "10.1016/s1097-2765(03)00392-7", "14580337", EPMC + ": the abstract states the crystal structures of phosphorylated Aurora-A with and without a 43-residue domain of TPX2, and that TPX2 pulls the activation segment and buries the phosphothreonine without a global conformational change" + NOFULL),
    ("E052", "pdb", "journal_article", "The Protein Data Bank", ["Berman HM", "Westbrook J", "Feng Z", "Gilliland G", "Bhat TN", "Weissig H"], 2000,
     "10.1093/nar/28.1.235", "10592235", XREF + "; cited for the archive from which the mmCIF files of this study were taken" + NOFULL),
    ("E053", "uniprot", "journal_article", "UniProt: the Universal Protein Knowledgebase in 2025", ["UniProt Consortium"], 2025,
     "10.1093/nar/gkae1010", "", XREF + "; cited for the accessions, sequences and organism records used in this study" + NOFULL),
    ("E054", "mmseqs", "journal_article", "MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets", ["Steinegger M", "Söding J"], 2017,
     "10.1038/nbt.3988", "29035372", XREF + "; cited for the program that searched the 117 sequences against each other" + NOFULL),
    ("E055", "sw", "journal_article", "Identification of common molecular subsequences", ["Smith TF", "Waterman MS"], 1981,
     "10.1016/0022-2836(81)90087-5", "7265238", XREF + "; cited for the local alignment used to map chains to UniProt" + NOFULL),
    ("E056", "blosum", "journal_article", "Amino acid substitution matrices from protein blocks", ["Henikoff S", "Henikoff JG"], 1992,
     "10.1073/pnas.89.22.10915", "1438297", XREF + "; cited for the BLOSUM62 matrix used by that alignment" + NOFULL),
    ("E057", "shrake", "journal_article", "Environment and exposure to solvent of protein atoms. Lysozyme and insulin", ["Shrake A", "Rupley JA"], 1973,
     "10.1016/0022-2836(73)90011-9", "4760134", XREF + "; cited for the algorithm of the solvent accessibility of group G" + NOFULL),
    ("E058", "morgan", "journal_article", "Extended-connectivity fingerprints", ["Rogers D", "Hahn M"], 2010,
     "10.1021/ci100050t", "20426451", XREF + "; cited for the fingerprints used to compare the probe fragments with the ligand codes of the labels" + NOFULL),
    ("E059", "adamw", "conference_paper", "Decoupled weight decay regularization", ["Loshchilov I", "Hutter F"], 2019,
     "", "", XREF.format(doi="") + "; record read at arxiv.org/abs/1711.05101; cited for the optimiser that trained every model of this study" + NOFULL),
    ("E060", "pytorch", "conference_paper", "PyTorch 2: faster machine learning through dynamic Python bytecode transformation and graph compilation",
     ["Ansel J", "Yang E", "He H", "Gimelshein N", "Jain A", "Voznesensky M"], 2024, "10.1145/3620665.3640366", "", XREF + "; cited for the library in which the models were trained" + NOFULL),
    ("E061", "transformers", "conference_paper", "Transformers: state-of-the-art natural language processing",
     ["Wolf T", "Debut L", "Sanh V", "Chaumond J", "Delangue C", "Moi A"], 2020, "10.18653/v1/2020.emnlp-demos.6", "", XREF + "; cited for the library that ran ESM-2" + NOFULL),
    ("E062", "sklearn", "journal_article", "Scikit-learn: machine learning in Python",
     ["Pedregosa F", "Varoquaux G", "Gramfort A", "Michel V", "Thirion B", "Grisel O"], 2011, "", "",
     "Journal of Machine Learning Research 2011;12:2825-2830, a journal without a DOI; cited for the functions that compute every average precision, every AUROC and every curve of this study" + NOFULL),
    ("E063", "saito", "journal_article", "The precision-recall plot is more informative than the ROC plot when evaluating binary classifiers on imbalanced datasets",
     ["Saito T", "Rehmsmeier M"], 2015, "10.1371/journal.pone.0118432", "25738806",
     EPMC + ": the abstract states that the visual interpretation of a ROC plot can be deceptive on an imbalanced data set and that a precision-recall plot evaluates the share of true positives among the positive predictions" + NOFULL),
    ("E064", "prankweb", "journal_article", "PrankWeb 3: accelerated ligand-binding site predictions for experimental and modelled protein structures",
     ["Jakubec D", "Škoda P", "Krivák R", "Novotný M", "Hoksza D"], 2022, "10.1093/nar/gkac389", "35609995",
     EPMC + ": the abstract states that PrankWeb 3 predicts binding sites for structures of the AlphaFold model database when no experimental structure is available" + NOFULL),
    ("E065", "alphafold", "journal_article", "Highly accurate protein structure prediction with AlphaFold",
     ["Jumper J", "Evans R", "Pritzel A", "Green T", "Figurnov M", "Ronneberger O"], 2021, "10.1038/s41586-021-03819-2", "34265844",
     XREF + "; cited for the model whose pair representation AF2BIND reads and whose predicted structures the profile of P2Rank was made for" + NOFULL),
]
KEY2E = {k: e for e, k, *_ in NEW_SOURCES}

# ---- the edits of the text ---------------------------------------------------------------------------------
# (old, new) ; a new citation is written {{key}} or {{key,key}} and is numbered below
EDITS = [
    # 1.1 the names of the types, and the reason for looking outside the ATP pocket
    ("""are both more than 6.5 Å [1]. [claim:C029] [evidence:E007]
""",
     """are both more than 6.5 Å [1]. [claim:C029] [evidence:E007]
The names of the types are older than these two studies: type I inhibitors bind the active conformation of the kinase, type I½ and type II inactive conformations, type III inhibitors bind next to the ATP pocket, and type IV inhibitors bind neither the ATP pocket nor the site of the peptide substrate, the last two being the allosteric types {{roskoski}}. [claim:C401] [evidence:E046]
The reason given for looking outside the ATP pocket is that the ATP pockets of kinases are similar in sequence and in structure, which makes a selective inhibitor of that pocket hard to obtain, so allosteric pockets have been proposed as a way around poor selectivity and drug resistance {{wu}}. [claim:C402] [evidence:E047]
"""),
    # 1.1 what LIGYSIS is
    ("""the first study reports the same contrast for the structure-based method P2Rank [2,3]. [claim:C013] [evidence:E008,E009]
""",
     """the first study reports the same contrast for the structure-based method P2Rank [2,3]. [claim:C013] [evidence:E008,E009]
LIGYSIS is a resource of protein–ligand binding sites of proteins of every family, in which a site is defined by aggregating the protein–ligand interfaces of the biological assemblies of one protein, and its web version holds 65,000 sites across 25,000 proteins {{ligysis}}. [claim:C403] [evidence:E049]
"""),
    # 1.2 AlphaFold2 next to AF2BIND, and cryptic-pocket prediction
    ("""which stand in for the ligand, as input [10]. [claim:C037] [evidence:E017]
""",
     """which stand in for the ligand, as input {{af2bind,alphafold}}. [claim:C037] [evidence:E017,E065]
A pocket that is not open in a single structure is the subject of other methods: PocketMiner is a graph neural network that predicts from one structure where a pocket is likely to open in a molecular dynamics simulation, and it reports an AUROC of 0.87 on a set of 39 experimentally confirmed cryptic pockets {{pocketminer}}. [claim:C404] [evidence:E050]
That is a different question from the one asked here, because a positive residue of this study touched a molecule in a deposited structure, so its pocket was observed and is not predicted to open. [claim:C405] [evidence:E050,E022]
"""),
    # 1.3 the TPX2 structure behind the second pocket
    ("""without affecting ATP binding to the active site [14]. [claim:C155] [evidence:E034]
""",
     """without affecting ATP binding to the active site [14]. [claim:C155] [evidence:E034]
The crystal structures of phosphorylated Aurora A with and without a 43-residue domain of TPX2 show that TPX2 causes no global change of conformation but pulls the activation segment of the kinase, which swings the phosphothreonine into a buried position and locks the active conformation {{bayliss}}. [claim:C406] [evidence:E051]
"""),
    # 2.1 the archive the files come from
    ("""were downloaded as mmCIF files from the file server of the Protein Data Bank""",
     """were downloaded as mmCIF files from the file server of the Protein Data Bank {{pdb}}"""),
    # 2.2 the alignment and the matrix
    ("""or by a local alignment (BLOSUM62) when the identity of the structure with UniProt at the mapped positions is below 0.9. [claim:C044] [evidence:E015,E019]""",
     """or by a local alignment of the Smith–Waterman kind with the BLOSUM62 substitution matrix and a linear gap penalty of 6 when the identity of the structure with UniProt at the mapped positions is below 0.9 {{sw,blosum}}. [claim:C044] [evidence:E015,E019,E055,E056]"""),
    # 2.2 UniProt and MMseqs2
    ("""The 58 proteins are all human according to the organism recorded in UniProt""",
     """The 58 proteins are all human according to the organism recorded in UniProt {{uniprot}}"""),
    ("""were searched against each other with MMseqs2 (easy-search, sensitivity 7.5""",
     """were searched against each other with MMseqs2 {{mmseqs}} (easy-search, sensitivity 7.5"""),
    # 2.3 the optimiser
    ("""The weights were trained with AdamW (learning rate 1e-3, weight decay 1e-2)""",
     """The weights were trained with AdamW {{adamw}} (learning rate 1e-3, weight decay 1e-2)"""),
    # 2.4 solvent accessibility, the anchors and the fingerprints
    ("""its relative solvent accessibility (Shrake–Rupley, probe radius 1.4 Å)""",
     """its relative solvent accessibility (Shrake–Rupley, probe radius 1.4 Å {{shrake}})"""),
    ("""The anchors are the glycine-rich loop, the lysine of the VAIK motif and the aspartate of the DFG motif, found from the sequence and not from any ligand.""",
     """The anchors are the glycine-rich loop, the lysine of the VAIK motif and the aspartate of the DFG motif, three elements of the conserved subdomains of the kinase catalytic domain {{hanks}}, found from the sequence and not from any ligand."""),
    ("""with Morgan fingerprints of radius 2 and 2,048 bits""",
     """with Morgan fingerprints of radius 2 and 2,048 bits {{morgan}}"""),
    # 2.6 scikit-learn and the reason for reading the precision-recall curve first
    ("""Average precision is the step-form area under the precision–recall curve, as in scikit-learn, with tied scores treated as one threshold. [claim:C096] [evidence:E019]
""",
     """Average precision is the step-form area under the precision–recall curve, as in scikit-learn {{sklearn}}, with tied scores treated as one threshold. [claim:C096] [evidence:E019,E062]
The precision–recall curve and the average precision are read before the AUROC because 3.7% of the residues are positive: on such a label the visual reading of a ROC plot can be too favourable, while a precision–recall plot shows the share of true positives among the positive predictions {{saito}}. [claim:C407] [evidence:E063,E023]
"""),
    # 2.6 the per-fold micro AUPR that is not reported
    ("""so micro AUPR is also given inside each fold and without fold 0.""",
     """so micro AUPR is also given without fold 0."""),
    # 2.7 the profile of P2Rank for predicted structures
    ("""and the score of a residue is the probability column of its residue table. [claim:C268] [evidence:E043,E044]
""",
     """and the score of a residue is the probability column of its residue table. [claim:C268] [evidence:E043,E044]
The profile alphafold is the model that P2Rank offers for a predicted structure, which its web server added for the structures of the AlphaFold model database when no experimental structure is available {{prankweb,alphafold}}. [claim:C408] [evidence:E064,E065]
"""),
    # 2.9 the libraries
    ("""in an environment with torch 2.5.1 (CUDA 12.1), transformers 4.48.1, numpy 2.3.4 and scikit-learn 1.7.2""",
     """in an environment with torch 2.5.1 (CUDA 12.1) {{pytorch}}, transformers 4.48.1 {{transformers}}, numpy 2.3.4 and scikit-learn 1.7.2 {{sklearn}}"""),
]
# the new claims: id -> (section, kind, evidence ids, intent)
NEW_CLAIMS = {
    "C401": ("Introduction", "factual", "E046", "not_applicable"),
    "C402": ("Introduction", "factual", "E047", "not_applicable"),
    "C403": ("Introduction", "factual", "E049", "not_applicable"),
    "C404": ("Introduction", "factual", "E050", "not_applicable"),
    "C405": ("Introduction", "interpretive", "E050;E022", "not_applicable"),
    "C406": ("Introduction", "factual", "E051", "not_applicable"),
    "C407": ("Methods", "method", "E063;E023", "not_applicable"),
    "C408": ("Methods", "method", "E064;E065", "not_applicable"),
}
CHANGED_EV = {"C037": "E017;E065", "C044": "E015;E019;E055;E056", "C096": "E019;E062"}

# ---- 1. the text, with every citation as a key --------------------------------------------------------------
s = TAG.read_bytes().decode("utf-8")
crlf = "\r\n" in s
s = s.replace("\r\n", "\n")
body, refpart = s.split("## References")


def to_keys(m):
    return "{{" + ",".join(OLD[int(n) - 1] for n in m.group(1).split(",")) + "}}"


body = re.sub(r"\[(\d+(?:,\d+)*)\]", to_keys, body)
assert not re.search(r"\[\d+(?:,\d+)*\]", body), "a numbered citation is left"

for old, new in EDITS:
    old_k = re.sub(r"\[(\d+(?:,\d+)*)\]", to_keys, old)
    assert body.count(old_k) == 1, old[:70]
    body = body.replace(old_k, new, 1)

# ---- 2. the order of first citation, counting the numbers that make_clean_manuscript.py adds ----------------
man = json.loads(MAN.read_text(encoding="utf-8"))
doi2key = {}
for k, b in BIB.items():
    m = re.search(r"(?:doi:(\S+)|arXiv:(\S+))\s*$", b)
    if m:
        doi2key[(m.group(1) or m.group(2)).lower()] = k
e2key = {}
for src in man["sources"]:
    d = (src["identifiers"].get("doi") or "").lower()
    if d in doi2key:
        e2key[src["evidence_id"]] = doi2key[d]
e2key["E013"] = "zpocket"
for e, k, *_ in NEW_SOURCES:
    e2key[e] = k

lines = body.split("\n")
a, i1 = lines.index("## Abstract"), lines.index("## 1 Introduction")
order = []
for i, l in enumerate(lines):
    keys = [k for g in re.findall(r"\{\{([^}]*)\}\}", l) for k in g.split(",")]
    if not keys and not (a < i < i1):
        m = EVID.search(l)
        if m:  # the clean script adds the numbers of the evidence of this line
            auto = sorted({e2key[e] for e in m.group(1).split(",") if e in e2key})
            new_here = [k for k in auto if k not in order]
            assert len(new_here) <= 1, f"two new references first cited by one line: {new_here}\n{l[:90]}"
            keys = auto
    if a < i < i1:
        continue  # the Abstract names references in words
    for k in keys:
        if k not in order:
            order.append(k)
assert set(order) == set(BIB), f"not cited: {set(BIB) - set(order)} | unknown: {set(order) - set(BIB)}"
num = {k: i + 1 for i, k in enumerate(order)}
print("references:", len(order))
print("renumbering:", {k: (OLD.index(k) + 1, num[k]) for k in OLD})

body = re.sub(r"\{\{([^}]*)\}\}", lambda m: "[" + ",".join(str(num[k]) for k in m.group(1).split(",")) + "]", body)
refs = "## References\n\n" + "\n".join(f"{num[k]}. {BIB[k]}" for k in order) + "\n"
s = body + refs
TAG.write_bytes((s.replace("\n", "\r\n") if crlf else s).encode("utf-8"))

# ---- 3. the manifest ---------------------------------------------------------------------------------------
have = {src["evidence_id"] for src in man["sources"]}
for e, k, st, title, authors, year, doi, pmid, loc in NEW_SOURCES:
    assert e not in have, e
    man["sources"].append({
        "authors": authors, "confidentiality": "public", "evidence_id": e,
        "identifiers": {"doi": doi, "isbn": "", "pmcid": "", "pmid": pmid,
                        "url": "https://arxiv.org/abs/1711.05101" if k == "adamw" else ""},
        "locator": loc.format(doi=doi), "source_type": st, "title": title,
        "verification": {"source_opened": False, "status": "unverified", "verified_by": "", "verified_on": ""},
        "year": year})
MAN.write_text(json.dumps(man, indent=1, ensure_ascii=False, sort_keys=True) + "\n", encoding="utf-8")

# ---- 4. the claims: the new rows and every hash ------------------------------------------------------------
raw = CSVF.read_bytes().decode("utf-8-sig")
nl = "\r\n" if "\r\n" in raw else "\n"
rows = list(csv.DictReader(raw.splitlines()))
fields = list(rows[0].keys())
for cid, (sec, kind, ev, intent) in NEW_CLAIMS.items():
    assert not any(r["claim_id"] == cid for r in rows), cid
    rows.append({"claim_id": cid, "section": sec, "claim_kind": kind, "claim_text_sha256": "",
                 "evidence_ids": ev, "verification_status": "unverified", "uncertainty": "not_estimated",
                 "analysis_intent": intent})
for r in rows:
    if r["claim_id"] in CHANGED_EV:
        r["evidence_ids"] = CHANGED_EV[r["claim_id"]]
newhash = {}
for l in s.split("\n"):
    ids = CLAIM.findall(l)
    if len(ids) == 1:
        newhash[ids[0]] = hash_line(l)
changed = 0
for r in rows:
    h = newhash.get(r["claim_id"])
    if h and h != r["claim_text_sha256"]:
        r["claim_text_sha256"] = h
        changed += 1
rows.sort(key=lambda r: int(r["claim_id"][1:]))
with CSVF.open("w", encoding="utf-8", newline=nl) as f:
    w = csv.DictWriter(f, fieldnames=fields, lineterminator=nl)
    w.writeheader()
    w.writerows(rows)
print("claims:", len(rows), "| hashes written:", changed, "| sources:", len(man["sources"]))
