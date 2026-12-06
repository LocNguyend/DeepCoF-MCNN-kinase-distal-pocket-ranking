"""C5: speaking notes (tieng Anh) cho tung slide + doan gioi thieu trang HTML 3D, xuat ra .docx.

Chay local, khong can thu vien ngoai (ghi thang cac file XML cua .docx bang zipfile):
  python -I -X utf8 pocket_ranking/tools/c5_speaking_notes_docx.py
Ra: pocket_ranking/results/speaking_notes_2026-12-01.docx
Noi dung khop voi deck 15 slide (xem artifact), so lieu lay tu manuscript va pocket_ranking/results.
"""
import pathlib, re, zipfile
from xml.etree import ElementTree as ET

OUT = pathlib.Path(__file__).resolve().parent.parent / "results" / "speaking_notes_2026-12-01.docx"
TITLE = "Speaking notes: ranking distal ligand-binding pockets of protein kinases"

# (slide, title, minutes, speech paragraphs, numbers-to-have-ready or None)
PARTS = [
    ("Part 1 · Report", [
        (1, "Cover", "0.5", [
            "Thank you for the time today. I will report on our work on ranking distal ligand-binding pockets of protein kinases.",
            "The talk has two parts. In the first part I give the problem, the abstract, the introduction and the framework of our model. In the second part I explain why we changed the direction after your recommendation: a new central question, and five concrete changes in how we evaluate the model. At the end I show the first figure for Aurora kinase A and a small interactive 3D page.",
        ], "The bars on the cover are decoration only: grey marks a known ATP pocket, teal marks a distal pocket."),
        (2, "Problem: where to look beyond the ATP pocket", "1", [
            "I will start with the problem in one line: we know where ATP-site ligands bind, but we do not know where to look beyond that site.",
            "The ATP pockets of kinases look alike across the family. That makes ATP-site inhibitors hard to make selective, and they meet drug resistance. A pocket away from the ATP site could be targeted instead.",
            "Tools exist. There are structure-based pocket finders such as P2Rank, and protein language models fine-tuned on ligand-binding residues. Both are reported to rank ATP-competitive sites well. The gap is on the right. For residues of distal, type IV ligands, a fine-tuned ESM-2 reaches an AUPR of only 0.077, against 0.629 to 0.749 for types I, I.5 and II.",
            "The dark strip says what an experimental team needs. For a kinase whose ATP pocket is known, it wants a short ranked list of additional pockets worth testing, and it can test about three. The rest of the talk is about how to build and evaluate that list.",
        ], "AUPR 0.077 for type IV, against 0.629 to 0.749 for types I, I.5 and II."),
        (3, "Abstract", "1.5", [
            "This is the abstract of our current draft, shortened, with one sentence about the problem added at the start.",
            "The task is at the residue level. We rank the residues of human kinases that touch a ligand far from the ATP pocket, which Kincore calls the class Allosteric. The data are 58 kinases with 35,188 residues, of which 1,295 are positive. Our main model, DeepCoF-MCNN, combines frozen ESM-2 embeddings, a multi-scale convolutional network and three groups of frozen Boltz-2 features.",
            "On the table, the macro AUPR over clusters is 0.1176 for DeepCoF-MCNN. It is 0.0873 for ESM2+MCNN, 0.0785 for LBS-pLM, 0.0759 for P2Rank and 0.0434 for random scores. LBS-pLM and P2Rank were run once, the other models over three seeds.",
            "In Aurora kinase A, the ten highest scores of the three seeds held 5, 4 and 2 of the 14 residues of its second pocket.",
            "One caution that comes back later: an ESM2+MCNN of the same size, with no Boltz-2 input, reached the same AUROC. So part of the difference between the models is the number of parameters.",
        ], "58 kinases, 35,188 residues, 1,295 positive. Macro AUPR: 0.1176, 0.0873, 0.0785, 0.0759, random 0.0434."),
        (4, "Introduction", "1.5", [
            "Three points and one case.",
            "First, why distal pockets. ATP pockets look alike, so selective ATP-site inhibitors are hard to make. Pockets away from the ATP site are proposed as a way around poor selectivity and drug resistance.",
            "Second, what is hard. A fine-tuned ESM-2 ranks the residues of ATP-competitive ligands well, with an AUROC of 0.968 for type I. For distal type IV ligands it drops to an AUROC of 0.676 and an AUPR of 0.077.",
            "Third, our approach. We keep ESM-2 and Boltz-2 frozen and train only a small head. Frozen co-folding features have ranked pockets well on other proteins. For example, zPocket reports an AUPR of 0.745 against 0.477 for P2Rank.",
            "Our case is Aurora kinase A, a cancer drug target. Besides its ATP pocket, its structures show a second pocket of 14 residues, residues 166 to 206. Thirty of the 36 entries for that pocket come from studies of the AURKA and TPX2 interaction.",
        ], "Pocket 2 comes back many times: 14 residues, positions 166 to 206."),
        (5, "Framework: DeepCoF-MCNN", "2", [
            "This is the model as we built it. I read it from left to right.",
            "The input is the sequence of one human kinase. Two frozen encoders read it once. ESM-2, with 650 million parameters, gives 1,280 numbers per residue. Boltz-2, run without any ligand, gives three groups of features per residue. Group S holds summaries of the Pairformer single and pair representations. Group G holds five numbers of geometry from the predicted apo structure. Group Q holds contact frequencies of three probe fragments, alone and with ADP added, four numbers per residue. Nothing in these two encoders is trained.",
            "The trained part has 250,307 parameters. First, the ESM-2 embedding and the three groups are added per residue, with S through two gates and G and Q through one linear map each. Then a multi-scale convolution block with windows of 4, 8 and 16 residues reads the neighbours. Last, a small head with a sigmoid gives one score per residue.",
            "The label is a residue within 4 Å of a Kincore Allosteric ligand: 1,295 positive residues out of 35,188, in 58 kinases. We evaluate with five folds split by sequence cluster and three seeds, always on out-of-fold scores. Aurora kinase A is then examined in more detail.",
        ], "ESM-2 650M, 1,280 numbers. Trained part 250,307 parameters. Windows 4, 8, 16. Five folds, three seeds."),
    ]),
    ("Part 2 · Why we change", [
        (6, "The new central question", "1", [
            "Part 2 starts here. After your recommendation, the central question is this: given the location of the ATP pocket in a human kinase held out from model development, can our method identify additional distal pockets worth investigating for small-molecule binding, and place at least one structurally supported pocket among the top three candidates?",
            "Three words carry it. Known: the ATP pocket is given, so the method does not have to find it. It is the reference, and it is removed from the candidates. Pocket: the unit of prediction and of evaluation is a 3D pocket, not a residue. Top 3: a lab can test about three candidates, so success is counted per kinase, as at least one supported pocket among the first three.",
        ], None),
        (7, "Evaluation: before and after", "1", [
            "This table is the map for the next five slides. The model itself, the one on the framework slide, does not change. What changes is how we ask the question and how we evaluate. There are five columns: input, unit, candidates, reference and metric.",
            "The top row is what we did before, in grey. The bottom row is what we do now. Solid teal cells are changed steps. The one outlined cell, the input, is kept, because the model scores stay.",
            "The line at the bottom shows the same change for Aurora kinase A. Before, we asked how many of the top ten residues fall in pocket 2. Now we ask where pocket 2 ranks among all predicted pockets, with the ATP pocket included. I will now go through the columns one by one.",
        ], None),
        (8, "Input: baselines next to the same scores", "1.5", [
            "Input. Before, the only thing we evaluated was our own model: frozen features into the MCNN head, which scores every residue. Now the model scores are unchanged, and two baselines sit next to them.",
            "The first is P2Rank, run as it is, with its own pocket ranking. The second is a probe-only ranking. It takes the contact frequency of the Boltz-2 probe fragments directly as the score of a residue, with no network, once without a blocker and once with ADP placed in the ATP pocket. ESM2+Probe+MCNN and DeepCoF-MCNN are the two trained models. One pocket rule covers all four methods.",
            "The reason is in the old comparison. A same-size sequence-only model has an AUROC of 0.7622 and DeepCoF-MCNN has 0.7631, so they are equal. Shuffling the probe group lowers the macro AUPR from 0.1176 to 0.0940, so the probe contacts are the clearest contributor. But the same-size sequence model reaches 0.0971, so model capacity and receptive field may explain part of the gap. The probe-only baseline has no network, so it shows what ESM-2 and the MCNN really add.",
            "We do not declare a winner between the two MCNN models on this set. A new test set will show whether probe features alone are enough.",
        ], "AUROC 0.7622 against 0.7631. Macro AUPR 0.1176, shuffled probe 0.0940, same-size model 0.0971."),
        (9, "Unit: from a residue to a pocket", "1.5", [
            "Unit. Before, every residue had its own score and was judged on its own. That does not tell us which site the model ranks first.",
            "Now the unit is a pocket. For the residue-score methods, we take the 60 highest-scoring residues of a kinase. Two of them are linked when their heavy atoms lie within 8 Å on the Boltz-2 apo structure of that kinase. Every connected group of at least four residues is a pocket, with at most ten residues. P2Rank keeps its own pockets.",
            "Why pockets? A lab tests a site, not a residue. And the grouping must follow 3D distance, not sequence position: pocket 2 of AURKA has a gap of 16 residues along the chain, so a grouping by position would split it. The small drawing on the slide is a schematic, not data.",
        ], "60 seed residues, 8 Å link, at least 4 and at most 10 residues per pocket."),
        (10, "Candidates: a ranked list without the ATP pocket", "1.5", [
            "Candidates. Before, every residue was a candidate. For Aurora kinase A we simply counted how many of the top ten scores fell in pocket 2: 5, 4 and 2 of 14 over three seeds.",
            "Now the candidates are pockets, ranked by the mean of their five highest residue scores. The known ATP pocket is removed from the list, and we report the rank it had before removal.",
            "The reason is practical. The lab already knows the ATP site, so the list should hold additional pockets. For Aurora kinase A the question becomes the rank of pocket 2 among all predicted pockets, ATP pocket included. The original rank of the ATP pocket also tells us whether a method finds the ATP site at all. In our first run the probe-only ranking finds it in 37 of 43 kinases, and the two MCNN models in 0 to 2 of 43.",
        ], "Pocket score: mean of the 5 best residues. ATP pocket found in 37 of 43 (probe-only), 0 to 2 of 43 (MCNN)."),
        (11, "Reference: curated labels with three states", "1.5", [
            "Reference. Before, a residue was positive if it lay within 4 Å of a ligand that Kincore calls Allosteric, and negative otherwise. No ligand was excluded, so ions and crystallisation additives counted.",
            "Now the label has three states: positive, negative and unknown. Only drug-like ligands define positives. A residue that was never resolved, or that is held only by a molecule that is not drug-like, is unknown. It is left out of every measure and never counted as negative. Ligand copies that share residues are grouped into reference pockets.",
            "The reason is that the Kincore class is defined by geometry, not by function, and 14 of the 58 kinases had positives only from non-drug-like molecules. After the drug-like filter, 44 kinases remain, with 985 positive residues and 119 reference distal pockets. This is curation step 1. Step 2, reading each publication to separate distal binding from proven allosteric regulation, is still to do.",
        ], "14 of 58 kinases. After the filter: 44 kinases, 985 positives, 119 reference distal pockets."),
        (12, "Metric: Top-3 pocket hit rate per kinase", "1.5", [
            "Metric. Before, we reported AUPR and AUROC over residues, averaged over proteins and clusters or pooled over all residues.",
            "Now the primary metric is the Top-3 pocket hit rate per kinase. A kinase is a hit when one of its reference pockets matches one of the three highest-ranked candidate pockets. A match means a Jaccard index of at least 0.25 between the two residue sets, after unknown residues are removed. The hit rate is the share of kinases that are hits. Top-1, Top-5 and Top-10 are supporting, and so is coverage, the number of different reference pockets recovered at each cutoff.",
            "This answers the question a lab asks: is a supported pocket among the first three to test? Each kinase counts once, and we always show the result split by the distance of the reference pocket to the ATP site, so that one pooled number never stands alone. The residue metrics stay as supporting results.",
        ], "Match: Jaccard at least 0.25. Cutoffs 1, 3, 5, 10. Three distance strata."),
        (13, "From residue scores to ranked pockets", "1", [
            "This schematic puts the five changes into one picture. It is a drawing, not data.",
            "Step 1: every method gives a score to every residue. The grey bars are the known ATP pocket. Step 2: the highest-scoring residues that lie within 8 Å of each other on the Boltz-2 apo structure join into pockets, here A, B and C, next to the ATP pocket. Step 3: the pockets are ranked, the known ATP pocket is removed, and the top three are matched to the reference pockets. P2Rank keeps its own pockets and its own ranking.",
        ], None),
        (14, "What stays, what changes, what is next", "1", [
            "A short summary. What stays: DeepCoF-MCNN as the prespecified main model, the residue metrics as supporting results, the AURKA mutant and co-folding checks without extension, and the rule that every definition is written before any score is seen.",
            "What changes: the question, the unit, the labels and the baselines.",
            "What is next, as you asked: a main table with the Top-1, 3, 5 and 10 hit rate for all methods under one matching rule, an AURKA structure figure, a check that ADP really occupies the ATP site in the co-folding runs, curation step 2, and later a new test set. The AURKA figure is ready, so I show it next.",
        ], "The AURKA figure in the Next column is now done: it is the next slide."),
    ]),
    ("Part 3 · AURKA", [
        (15, "AURKA: where the ranked pockets fall", "1.5", [
            "This is the Aurora kinase A figure. It shows the Boltz-2 apo structure as a trace, with the known ATP pocket in grey, pocket 2 as the amber ring with 14 residues, and pocket 3, the reference pocket next to the ATP site, as the thin grey ring. Teal residues are predicted pockets, numbered by rank among all predicted pockets.",
            "On the left, DeepCoF-MCNN with seed 2026. It returns one pocket, and the ATP pocket is not found as a pocket. The pocket shares 5 of the 14 residues of pocket 2, a Jaccard of 0.26, so pocket 2 is at rank 1 of 1. But it matches pocket 3 better, with a Jaccard of 0.40, so under our one-to-one rule it is counted for pocket 3.",
            "In the middle, ESM2+Probe+MCNN with seed 2026. Also one pocket, with 6 of the 14 residues, a Jaccard of 0.33, counted for pocket 2.",
            "On the right, P2Rank returns nine pockets. None shares a residue with pocket 2, and its pocket at the ATP site has a Jaccard of 0.21 with the ATP residues, below the 0.25 rule.",
            "Across the three seeds, pocket 2 is recovered by DeepCoF-MCNN in one seed and by ESM2+Probe+MCNN in all three. Two cautions. The MCNN models return a single pocket for this kinase, so rank 1 is the only rank. And this is one kinase, so it is not an estimate for kinases in general.",
        ], "Jaccard with pocket 2 over seeds 2026, 2027, 2028: DeepCoF-MCNN 0.26, 0.20, 0.09. ESM2+Probe+MCNN 0.33, 0.41, 0.26. P2Rank 0.00."),
    ]),
]

DEMO = ("Live demo · the interactive 3D page", "2", [
    "Finally, I would like to show a small interactive 3D page that we built from our own pipeline, in the spirit of the concept animation you shared. It is a single file that opens in any browser. It shows Aurora kinase A on the Boltz-2 apo structure, drawn as a Cα trace that I can rotate, zoom and hover over to read each residue. On the left I can choose one of nine methods: DeepCoF-MCNN and ESM2+Probe+MCNN with three seeds each, the probe-only ranking without and with ADP, and P2Rank. Four boxes summarise the selected method: how many pockets it predicts, whether the ATP pocket was found, where pocket 2 ranks and how many of its 14 residues the pocket shares, and which reference pocket the prediction is counted for. The story has four steps. Step one shows the known ATP pocket, 19 residues, as the reference that is removed from the list. Step two colours every residue by the rank percentile of its score for the selected method. Step three shows the residues of each predicted pocket as spheres with the rank number, built from the 60 top residues linked within 8 Å. Step four adds the reference pockets, pocket 2 as an amber ring and pocket 3 next to the ATP site as a grey ring, and the sentence at the top states the result for that method. The list on the right gives the score, the size and the overlap of every pocket, and clicking a row zooms to it. With DeepCoF-MCNN seed 2026 you see a single pocket next to the amber ring that shares 5 of the 14 residues of pocket 2 but is counted for pocket 3. With ESM2+Probe+MCNN it shares 6 of 14. With P2Rank there are nine pockets and none touches pocket 2. The data are the stage C run for this one kinase, so the page is a visual check of the logic and not a tool for new kinases.",
], "Open the file before the talk. Keys: 1 to 4 change the step, space stops the rotation, Esc leaves cinema mode.")


# ------------------------------------------------------------------ minimal .docx writer
NS = ('xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main" '
      'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"')


def esc(t):
    return t.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def run(t, bold=False, italic=False, color=None, size=None):
    pr = ""
    if bold: pr += "<w:b/>"
    if italic: pr += "<w:i/>"
    if color: pr += f'<w:color w:val="{color}"/>'
    if size: pr += f'<w:sz w:val="{size}"/>'
    return f'<w:r>{"<w:rPr>" + pr + "</w:rPr>" if pr else ""}<w:t xml:space="preserve">{esc(t)}</w:t></w:r>'


def para(style, *runs):
    return f'<w:p><w:pPr><w:pStyle w:val="{style}"/></w:pPr>{"".join(runs)}</w:p>'


STYLES = f"""<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<w:styles {NS}>
<w:docDefaults><w:rPrDefault><w:rPr><w:rFonts w:ascii="Calibri" w:hAnsi="Calibri" w:eastAsia="Calibri" w:cs="Calibri"/><w:sz w:val="22"/><w:szCs w:val="22"/><w:lang w:val="en-US"/></w:rPr></w:rPrDefault>
<w:pPrDefault><w:pPr><w:spacing w:after="140" w:line="300" w:lineRule="auto"/></w:pPr></w:pPrDefault></w:docDefaults>
<w:style w:type="paragraph" w:default="1" w:styleId="Normal"><w:name w:val="Normal"/><w:qFormat/></w:style>
<w:style w:type="paragraph" w:styleId="Title"><w:name w:val="Title"/><w:basedOn w:val="Normal"/><w:next w:val="Normal"/><w:qFormat/><w:pPr><w:spacing w:before="0" w:after="100"/></w:pPr><w:rPr><w:b/><w:color w:val="12262E"/><w:sz w:val="44"/></w:rPr></w:style>
<w:style w:type="paragraph" w:styleId="Subtitle"><w:name w:val="Subtitle"/><w:basedOn w:val="Normal"/><w:next w:val="Normal"/><w:qFormat/><w:pPr><w:spacing w:after="60"/></w:pPr><w:rPr><w:color w:val="43555B"/><w:sz w:val="24"/></w:rPr></w:style>
<w:style w:type="paragraph" w:styleId="Heading1"><w:name w:val="heading 1"/><w:basedOn w:val="Normal"/><w:next w:val="Normal"/><w:qFormat/><w:pPr><w:keepNext/><w:pBdr><w:bottom w:val="single" w:sz="8" w:space="4" w:color="0F7C6D"/></w:pBdr><w:spacing w:before="480" w:after="160"/><w:outlineLvl w:val="0"/></w:pPr><w:rPr><w:b/><w:color w:val="0F7C6D"/><w:sz w:val="32"/></w:rPr></w:style>
<w:style w:type="paragraph" w:styleId="Heading2"><w:name w:val="heading 2"/><w:basedOn w:val="Normal"/><w:next w:val="Normal"/><w:qFormat/><w:pPr><w:keepNext/><w:spacing w:before="300" w:after="40"/><w:outlineLvl w:val="1"/></w:pPr><w:rPr><w:b/><w:color w:val="12262E"/><w:sz w:val="26"/></w:rPr></w:style>
<w:style w:type="paragraph" w:customStyle="1" w:styleId="Meta"><w:name w:val="Meta"/><w:basedOn w:val="Normal"/><w:next w:val="Normal"/><w:pPr><w:keepNext/><w:spacing w:after="100"/></w:pPr><w:rPr><w:i/><w:color w:val="66767C"/><w:sz w:val="20"/></w:rPr></w:style>
<w:style w:type="paragraph" w:customStyle="1" w:styleId="Cue"><w:name w:val="Cue"/><w:basedOn w:val="Normal"/><w:pPr><w:pBdr><w:left w:val="single" w:sz="18" w:space="8" w:color="F0B25E"/></w:pBdr><w:spacing w:before="60" w:after="160"/><w:ind w:left="200"/></w:pPr><w:rPr><w:color w:val="43555B"/><w:sz w:val="20"/></w:rPr></w:style>
</w:styles>"""

CONTENT_TYPES = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">
<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>
<Default Extension="xml" ContentType="application/xml"/>
<Override PartName="/word/document.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.document.main+xml"/>
<Override PartName="/word/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.styles+xml"/>
<Override PartName="/word/footer1.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.footer+xml"/>
</Types>"""

ROOT_RELS = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="word/document.xml"/>
</Relationships>"""

DOC_RELS = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="styles.xml"/>
<Relationship Id="rId2" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/footer" Target="footer1.xml"/>
</Relationships>"""

FOOTER = f"""<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<w:ftr {NS}><w:p><w:pPr><w:jc w:val="center"/></w:pPr>
<w:r><w:rPr><w:color w:val="66767C"/><w:sz w:val="18"/></w:rPr><w:t xml:space="preserve">Speaking notes · page </w:t></w:r>
<w:r><w:rPr><w:color w:val="66767C"/><w:sz w:val="18"/></w:rPr><w:fldChar w:fldCharType="begin"/></w:r>
<w:r><w:rPr><w:color w:val="66767C"/><w:sz w:val="18"/></w:rPr><w:instrText xml:space="preserve"> PAGE </w:instrText></w:r>
<w:r><w:rPr><w:color w:val="66767C"/><w:sz w:val="18"/></w:rPr><w:fldChar w:fldCharType="separate"/></w:r>
<w:r><w:rPr><w:color w:val="66767C"/><w:sz w:val="18"/></w:rPr><w:t>1</w:t></w:r>
<w:r><w:rPr><w:color w:val="66767C"/><w:sz w:val="18"/></w:rPr><w:fldChar w:fldCharType="end"/></w:r>
</w:p></w:ftr>"""


def build_body():
    total = sum(float(m) for _, sl in PARTS for (_, _, m, _, _) in sl) + float(DEMO[1])
    b = [para("Title", run(TITLE)),
         para("Subtitle", run("Progress report, 1 December 2026. Deck: 15 slides, plus a live demo of the 3D page.")),
         para("Meta", run(f"Suggested total time: about {round(total)} minutes. Read each block aloud as written, or use it as a guide. "
                          "The shaded line under a block lists the numbers to have ready."))]
    for part, slides in PARTS:
        b.append(para("Heading1", run(part)))
        for n, title, mins, paras, cue in slides:
            b.append(para("Heading2", run(f"Slide {n} · {title}")))
            b.append(para("Meta", run(f"Suggested time: {mins} min")))
            b += [para("Normal", run(p)) for p in paras]
            if cue:
                b.append(para("Cue", run(cue, italic=True)))
        if part.startswith("Part 3"):
            title, mins, paras, cue = DEMO
            b.append(para("Heading2", run(title)))
            b.append(para("Meta", run(f"Suggested time: {mins} min. File: c4_aurka_3d_2026-12-01.html")))
            b += [para("Normal", run(p)) for p in paras]
            b.append(para("Cue", run(cue, italic=True)))
    sect = ('<w:sectPr><w:footerReference w:type="default" r:id="rId2"/><w:pgSz w:w="11906" w:h="16838"/>'
            '<w:pgMar w:top="1304" w:right="1304" w:bottom="1304" w:left="1304" w:header="709" w:footer="709" w:gutter="0"/></w:sectPr>')
    return f'<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n<w:document {NS}><w:body>{"".join(b)}{sect}</w:body></w:document>'


def main():
    doc = build_body()
    parts = {"[Content_Types].xml": CONTENT_TYPES, "_rels/.rels": ROOT_RELS, "word/document.xml": doc,
             "word/styles.xml": STYLES, "word/footer1.xml": FOOTER, "word/_rels/document.xml.rels": DOC_RELS}
    for name, xml in parts.items():
        ET.fromstring(xml.encode("utf-8"))          # phai la XML hop le
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(OUT, "w", zipfile.ZIP_DEFLATED) as z:
        for name, xml in parts.items():             # khong ghi muc thu muc; [Content_Types].xml di dau
            z.writestr(name, xml.encode("utf-8"))
    # tu kiem: doc lai, dem slide va tu
    with zipfile.ZipFile(OUT) as z:
        text = ET.fromstring(z.read("word/document.xml")).itertext()
        body = " ".join(text)
    heads = re.findall(r"Slide (\d+) ·", body)
    assert [int(h) for h in heads] == list(range(1, 16)), heads
    assert "Live demo" in body
    print(f"wrote {OUT} ({OUT.stat().st_size} bytes): {len(heads)} slides + demo, {len(body.split())} words")


if __name__ == "__main__":
    main()
