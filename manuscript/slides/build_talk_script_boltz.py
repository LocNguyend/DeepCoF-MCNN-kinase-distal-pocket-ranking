"""Speaking script (English, .docx) for boltz_direction_methods_talk.pptx: the words to say, slide by slide.

    set PYTHONPATH=<folder with python-docx>
    python -X utf8 build_talk_script_boltz.py boltz_direction_methods_talk_script.docx

Text in **double stars** is bold (the sentence to stress); text in [square brackets] is a stage direction. The numbers are those of the
32-slide deck, which are those of manuscript/manuscript.md; if the manuscript or the deck changes, update this text.
"""
import re
import sys

from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Pt, RGBColor, Inches

OUT = sys.argv[1] if len(sys.argv) > 1 else 'boltz_direction_methods_talk_script.docx'
NAVY = RGBColor(0x19, 0x35, 0x6B)
MUTED = RGBColor(0x66, 0x66, 0x66)

PARTS = []


def part(heading, slides):
    PARTS.append((heading, slides))


part('Opening', [
    ('1', 'Title', [
        'Good morning, everyone. My name is Nguyen Duc Loc, and today I will talk about a study design: how to rank the residues of protein kinases that touch '
        'a drug-like molecule outside the ATP pocket, using a protein language model together with a structure model called Boltz-2.',
        'I want to be clear about the status from the first minute. **The sequence-only model, which I call ESM2, has been run. The models that add Boltz-2 '
        'information have not been run yet.** So this talk is about the question, the data and the method, and it ends with what is still open. It has no result '
        'of a Boltz-2 model, and I will not guess one.']),
    ('2', 'Study overview: question, data, models, limits', [
        'This table is the whole study on one page.',
        'The question: can the residues that contact a ligand outside the ATP pocket be ranked from the kinase sequence, on sequence clusters the model has not seen, '
        'and what do frozen Boltz-2 features add to a model that reads only the sequence?',
        'The data are 835 crystal structures from Kincore, merged by protein into 117 kinases: 79 human and 38 from 21 other species. They have 90,570 residues, and '
        '2,597 of them, 2.9 percent, lie within 4 Å of a Type III or allosteric ligand.',
        'The 117 proteins fall into 81 sequence clusters, in five folds, and every protein is scored once by a model trained on other clusters.',
        'The models are ESM2, which is a frozen ESM-2 with a small head, and four models that add frozen Boltz-2 features. I compare them with four comparisons that I '
        'fix in advance, and I do not test any difference.',
        'The last row is the limits. I will come back to them at the end, in one place.'])])

part('1  Introduction', [
    ('3', 'Section 1: Introduction', [
        'I will start with the introduction, in three steps: which residues we look for and what earlier studies report; how this study is set up; and the two questions.']),
    ('4', 'Residues that touch ligands outside the ATP pocket', [
        'First, which residues? Take one amino acid of a kinase, a residue. In a crystal structure, a molecule, a ligand, sits on the protein. The residue is called '
        '**positive** if one of its heavy atoms is within 4 Å of a heavy atom of the ligand.',
        'Kincore gives every ligand a type. Types 1, 1.5 and 2 bind in the ATP site, where ATP binds, at the hinge, the strand that joins the two lobes of the kinase. '
        'They are not the target of this study.',
        'Type 3 binds in the back pocket, the space behind the ATP site, without displacing ATP. Kincore defines it as more than 6 Å from the hinge and at least three '
        'contacts in the back pocket. I write it as Type III.',
        'Allosteric means any small molecule outside the ATP site: more than 6.5 Å from both the hinge and the Glu(+4) residue of the C-helix, a helix that moves when the '
        'kinase switches state.',
        '**Our label is one label for both classes:** a residue is positive when it contacts a Type 3 or an Allosteric ligand in at least one structure. '
        'The earlier studies call these classes type III and type IV; I keep Kincore\'s names and my own short form.']),
    ('5', 'Earlier work: allosteric residues are ranked worse', [
        'What do earlier studies report? A fine-tuned ESM-2 protein language model was tested on Kincore, on 453 human kinases.',
        '[Point to the table.] For ligands in the ATP site, types I, I.5 and II, the AUROC is 0.941 to 0.975, and the AUPR is 0.629 to 0.749. For type III, the AUROC is 0.910 and '
        'the AUPR is 0.363. For the allosteric class, which these authors call type IV, the AUROC is 0.676 and the AUPR is 0.077.',
        'Two terms. AUROC is the chance that a positive residue gets a higher score than a negative one; 0.5 is chance. AUPR is precision averaged over recall, and its chance level '
        'is the share of positive residues, which is 5.40 percent for type III and 3.22 percent for type IV.',
        '**So the ranking falls from about 0.63 to 0.75 at the ATP site to 0.077 for allosteric ligands, where 3.22 percent of residues are positive.**',
        'The authors relate this gap to local energy-landscape frustration. They give it as their explanation, and they state that it is a correlation, not a cause. '
        'A second study from the same group reports per-structure medians that are close to these numbers, so I treat the two as one line of evidence.']),
    ('6', 'Related work: frozen features, memorisation, pockets', [
        'Other studies point in the same direction. I will go through the table quickly, and these are reported results, not mine.',
        'A study of five co-folding models, AlphaFold3, Protenix, Boltz-2, Chai-1 and DynamicBind, reports a consistent and substantial gap for allosteric complexes.',
        'CAFE placed fragments on kinases with Boltz-2. Without a blocker, the fragments default to the ATP site; adding ADP to block it diverts them. '
        'Another evaluation, on 2,600 systems released after the training cutoff of four methods, concludes that the methods largely memorise ligand poses.',
        'Then two studies that use frozen features. zPocket trains pocket heads on frozen co-folding features and reports an AUPR of 0.745, against 0.598 and 0.595 for the '
        'strongest baselines and 0.477 for P2Rank, a structure-based pocket predictor. AF2BIND does something similar with the frozen pair representation of AlphaFold2.',
        'A co-folding model is a network that predicts the structure of a protein together with a ligand; Boltz-2 is an open one. Frozen means its weights are not trained again. '
        '**The point for us: features of a co-folding model can be used without training it again.**']),
    ('7', 'What this study adds: Boltz-2 combined with ESM-2', [
        'So what does this study add? I would put it in five lines.',
        'The sequence reference is ESM2: a frozen ESM-2 embedding with a small trained head. Boltz-2 is used as a frozen extractor: I run it on each kinase sequence, none of its weights '
        'is trained, and I read numbers from it for every residue.',
        'I read three groups of numbers: S, the numbers inside Boltz-2; G, the geometry of the structure it predicts; and Q, the contacts of probe ligand fragments.',
        'The two models meet at each residue, in the small head. And each group is added alone and all three together. The target is the same as before: residues that contact '
        'Type 3 or Allosteric ligands, on clusters held out of training.',
        '**ESM-2 and Boltz-2 both stay frozen; only the small head is trained, one residue at a time.** I do not claim that this is new; I describe what is done.']),
    ('8', 'Two questions on held-out sequence clusters', [
        'The study answers two questions.',
        'Question 1: how well do frozen ESM-2 embeddings with a small trained head rank these residues? There is no declared comparison for it; it is answered by the scores of ESM2 '
        'placed next to the random level of each measure.',
        'Question 2: how does the ranking change when the head also receives frozen Boltz-2 features, S, G and Q, each group alone and all three together? Four declared comparisons '
        'answer it.',
        'Here apo means a structure predicted without a ligand. Everything is scored for every residue of every protein, out of fold.'])])

part('2  Materials and Methods', [
    ('9', 'Section 2: Materials and Methods', [
        'Now the methods: how the labels are made and the five folds; the reference model, what Boltz-2 is and the groups that are added; and finally the comparisons, the measures and the limits.']),
    ('10', 'From Kincore tables to residue labels', [
        'First, the labels, in five steps.',
        'Kincore tables of human and non-human kinase chains, downloaded on 21 November 2026, list 835 structures that carry a Type 3 or Allosteric ligand. I downloaded those '
        'structure files. 831 of them give contacts: 1,471 ligand rows. In three files the listed ligand was not found, and in one no residue was within 4.0 Å.',
        'I map each contact residue to its position in the UniProt sequence, using the alignment the depositors give in the file, or a local alignment if the identity is below 0.9. '
        '12 of 13,912 contact residues, 0.09 percent, could not be mapped. I then merge by protein: 117 proteins, 90,570 residues, 2,597 positive.',
        'The rule: any heavy atom within 4.0 Å, in the first model of the file, hydrogens removed, taking the alternative location of highest occupancy. A position is positive if it '
        'is a contact residue in at least one chain of at least one entry.',
        '**No ligand is excluded: ions and crystallisation additives are kept. So a positive residue means some molecule sat there in the crystal, and a negative residue means only '
        'that none was seen.**']),
    ('11', 'Composition of the labelled data by ligand class', [
        'This is Table 1 of the manuscript: the composition of the data by Kincore class.',
        'Type 3: 225 entries, 335 ligand rows, 31 proteins, 624 positive residues. Allosteric: 629 entries, 1,136 rows, 104 proteins, 2,018 positive residues. Either class, which is the merged label: '
        '831 entries, 1,471 rows, 117 proteins and 2,597 positive residues.',
        '23 entries carry both classes, 18 proteins have both, and 45 residues are positive for both. The 117 proteins are 79 human and 38 from 21 other species, and 23 of them are longer '
        'than 1,022 residues.',
        '**Notice the imbalance: allosteric ligands give 104 of the 117 proteins and 2,018 of the 2,597 positive residues.** The Methods report the two classes separately for this reason.']),
    ('12', 'Five folds built from sequence clusters', [
        'Next, the split. I search the 117 sequences against each other with MMseqs2, a fast sequence-search program. Two proteins are linked when a hit has an identity of at least 0.30 '
        'and a coverage of at least 0.8 on both sequences. Single linkage gives 81 clusters: 63 hold one protein, and the largest holds 11 proteins and 690 positives, 26.6 percent.',
        'The clusters are packed into five folds without random numbers; the largest cluster alone is fold 0. For each test fold, the validation part holds about 20 percent of the remaining '
        'positives, taken from whole clusters.',
        '[Point to the table.] Fold 0 has 1 cluster, 11 proteins, 4,124 residues and 690 positives, a positive rate of 0.167. The other four folds have 20 clusters each, and positive rates '
        'from 0.018 to 0.025.',
        '**Fold 0 is one cluster with 27 percent of the positives. No cluster lies in two parts of a fold.**']),
    ('13', 'The reference model: ESM2', [
        'Now the reference model, ESM2.',
        'ESM-2, the 650-million-parameter version, reads the whole sequence once and gives 1,280 numbers for each residue. A small head, trained on our labels, turns the 1,280 numbers of one '
        'residue into one score. ESM-2 itself is frozen.',
        '[Point to the stack.] The head has a linear layer from 1,280 to 64 numbers, 81,984 parameters; a layer normalisation that rescales the 64 numbers, 128 parameters; a linear layer '
        'from 64 to 64 followed by GELU, a smooth non-linearity, 4,160 parameters; and a linear layer from 64 to one number followed by a sigmoid, 65 parameters. In total 86,337 parameters, '
        'and no dropout.',
        '**ESM2 scores each residue alone:** its score depends neither on other residues nor on the other proteins in the batch.']),
    ('14', 'From sequence to shape: predicting a protein structure', [
        'Before I describe what we take from Boltz-2, I need two slides for those who have not met these models. First, structure prediction.',
        'A protein is a chain of amino acids. A residue is one amino acid of the chain. The chain folds into a 3D shape, and the shape decides which small molecules can stick to the protein and where.',
        'A structure-prediction model guesses the 3D shape of a protein from its sequence alone, without a new experiment. These models learn from structures that experiments have already '
        'solved, collected in the Protein Data Bank, the PDB. **Boltz-2 is such a model, and it was trained on structures from the PDB.**']),
    ('15', 'Co-folding: the protein and a small molecule together', [
        'Second, co-folding. A ligand is a small molecule that binds a protein. Drugs are ligands; so is ADP, the molecule left when ATP gives up a phosphate.',
        'A co-folding model takes the protein sequence and the ligand and predicts the structure of both together, so it can place the ligand on the protein. Boltz-2 is a co-folding model.',
        'It can also predict binding affinity, how tightly a ligand binds. **We do not use that output.**',
        'What we ask Boltz-2 is where small probe fragments would sit on each kinase; the labelled ligands are never given to it.']),
    ('16', 'Example: Boltz-2 on one kinase, CDK2', [
        'Here is a real example, from a pilot run on our server. The input is CDK2, a kinase of 298 residues; I used the single sequence, with no alignment.',
        'In run 1 I gave Boltz-2 the protein alone, which is the apo case. In run 2 I gave it the protein with ADP and indole, an illustrative fragment, and asked for ten samples.',
        'The output is a structure file for each sample, confidence scores, and, on request, the numbers s and z. For CDK2, s has 298 rows and z has 298 by 298 cells.',
        'The numbers from the pilot: run 1 took 115 seconds and a peak of 3,766 MiB of GPU memory, with a mean pLDDT of 0.911 and a pTM of 0.943. Run 2 took 164 seconds and 4,710 MiB, with '
        'an ipTM of 0.92 and 0.89 for the first two samples. pLDDT is the confidence at each residue from 0 to 1; pTM and ipTM are the confidence in the whole structure and in the ligand placement.']),
    ('17', 'What Boltz-2 holds inside: s and z', [
        'Now the two things we read from inside Boltz-2. I will use a schematic protein of five residues. A vector is just a list of numbers.',
        '**s is one list of 384 numbers for each residue.** It is what the model has worked out about that residue, given the whole sequence around it.',
        '**z is one list of 128 numbers for each pair of residues.** [Point to the highlighted cell.] This cell is the list for the pair R2 and R4. It is what the model has worked out about how two '
        'residues relate, for example whether they are close in the 3D shape. That description is my plain-words reading, not a quotation.',
        'Where do they come from? s and z are the output of the Pairformer, the central block of Boltz-2. It updates s and z together over several passes, which are called recycling, and we read them at its end.']),
    ('18', 'From the table z to numbers for each residue', [
        'There is a problem: z has one list for every pair, so its size grows with the length of the protein, but the head needs a fixed list of numbers for each residue.',
        'So for a residue, here R3, I take three lists from z. The mean of its row, 128 numbers. The mean of its column, 128 numbers. And the diagonal entry, the list of the pair R3 with R3, 128 numbers. '
        'Joined, they make 384 numbers.',
        '**Group S for residue R3 is the 384 numbers of s plus the 384 numbers of this summary: 768 numbers.**',
        'The colours on the grid are the row, the column and the diagonal entry. Every residue gets a fixed-length list, whatever the length of the protein.']),
    ('19', 'How we use Boltz-2: read its numbers, never train it', [
        'To be precise about how we use Boltz-2. We read: the numbers s and z, which give group S; the structure it predicts without a ligand, group G; and the structures it predicts with probe fragments, group Q.',
        'We do not train or fine-tune it, we do not use its affinity output, and we do not give it any ligand of the labelled structures.',
        'Frozen means its weights never change. It is run once for each protein and its numbers are stored. The small head reads them next to the ESM-2 embedding of the same residue.',
        '**Boltz-2 and ESM-2 never see each other:** each reads the sequence once, and their numbers meet at each residue, in the small head.']),
    ('20', 'Framework: frozen extractors and a small trained head', [
        'This is the framework in three stages.',
        'Stage 1: extract once for each protein. ESM-2 gives E, 1,280 numbers per residue. Boltz-2 without a ligand gives S, 768 numbers per residue, and G, a few geometry numbers per residue. '
        'Boltz-2 with probe fragments, alone and with ADP, gives Q, 4 numbers per residue. One file per protein is stored, so nothing is computed twice. Everything in stage 1 is frozen.',
        'Stage 2: train the head, fold by fold. The input of each residue is E, plus the groups that the model uses. The head is small, from 86,337 parameters upward. The loss is weighted '
        'cross-entropy, with early stopping on the validation clusters. Five folds, one seed.',
        'Stage 3: score the test proteins. The trained head scores every residue of the test proteins of its fold, and the scores of the five fold models are pooled for the measures.',
        '**Only stage 2 learns; the two large models are used as they are.**']),
    ('21', 'What the Boltz-2 groups add: S, G and Q', [
        'This is the key slide for what the new experiments add. The sequence goes to four sources. E is ESM-2: 1,280 numbers per residue, already in ESM2.',
        'S is the numbers inside Boltz-2: 768 numbers per residue, which are s, 384, plus the summary of the pair table z, 384, from a run without a ligand.',
        'G is the structure predicted by Boltz-2, from the same run as S: a few geometry numbers per residue, namely confidence, number of neighbours, solvent exposure and distance to '
        'anchors of the ATP pocket. The exact list is not fixed yet.',
        'Q comes from Boltz-2 with probe fragments: 4 numbers per residue, the mean and the maximum over three fragments, for the fragment alone and with ADP in the ATP pocket.',
        '**S and G come from the same Boltz-2 run without a ligand: S reads the numbers inside the model, and G reads the structure it predicts.** The orange boxes are the information the experiments '
        'add; all of it is computed once, frozen, and uses no label. All four go to the small trained head, which gives the score of each residue.']),
    ('22', 'Group Q: why probe a kinase with small fragments', [
        'Group Q needs a word on purpose, because it is the least obvious one.',
        'Step 1: place a fragment. A fragment is a small piece of a drug-like molecule. Boltz-2 places it on the kinase, where it fits best.',
        'Step 2: block the ATP pocket. Alone, a fragment tends to sit in the ATP pocket. With ADP already in that pocket, it is pushed to other places. CAFE reports 11.7 percent of samples outside the ATP '
        'pocket without ADP and 85.0 percent with it. These two numbers are from CAFE, not from my work.',
        'Step 3: count the landings. For each residue, count how often a fragment lands next to it, alone and with ADP, and summarise over the fragments: four numbers per residue.',
        'Why do this? Our labels mark residues next to ligands outside the ATP pocket. Fragments that keep landing outside the ATP pocket give each residue numbers about such places, which the head '
        'can read next to the ESM-2 embedding. The probes are not the labelled ligands; the same small fragments are used for every kinase.',
        '**Whether these numbers help the ranking is what the model ESM2+Q measures; nothing is assumed in advance.**']),
    ('23', 'Group Q: how the contact frequencies are computed', [
        'Now how the four numbers are computed, with made-up numbers for one residue; the table says so.',
        'For each of three fragments, Boltz-2 builds the kinase with the fragment in two conditions: the fragment alone, and with ADP placed first in the ATP pocket. Three structure samples are drawn for each. '
        'The frequency of a residue is the share of the three samples in which a heavy atom of the residue lies within 4.0 Å of a heavy atom of the fragment.',
        '[Point to the table.] Fragment A touches this made-up residue in 3 of 3 samples when alone, frequency 1.00, and in 2 of 3 with ADP, 0.67. Fragment B: 0.33 and 0.00. Fragment C: 0.00 and 0.33.',
        'Over the three fragments I take the mean and the maximum. Alone: mean 0.44, maximum 1.00. With ADP: mean 0.33, maximum 0.67. So this residue has q equal to 0.44, 1.00, 0.33, 0.67.',
        '**Four is two conditions times two summaries.** The mean says how often the fragments land next to the residue on average; the maximum says whether any one fragment lands there often.',
        'To keep the answer from leaking: the fragments are the same for every protein, they are not cut from any labelled ligand, they are not chosen by Boltz-2 confidence, and no constraint uses labelled residues.']),
    ('24', 'How the groups are added to give the score of a residue', [
        'This is the data flow for one residue, i. Every row ends in 64 numbers.',
        'Row 1, E: the 1,280 numbers of ESM-2 go through a linear layer to 64 numbers and a layer normalisation, and give e_i.',
        'Rows 2 and 3 are the two parts of S. Part 1 is the single representation s, 384 numbers; part 2 is the summary of the pair table z, also 384 numbers. Each goes through a linear layer to 32 numbers, '
        'a layer normalisation, and is lifted to 64 numbers; then it is multiplied by a gate.',
        '**What does multiply by a gate mean?** All 64 numbers of the row are multiplied by one number g between 0 and 1. Near 0 the row is turned down; near 1 it is kept. Each residue gets its own g, '
        'computed from e_i and the two S rows after they are cut to 32 numbers each.',
        'Row 4, G: the geometry features go through one linear layer to 64 numbers. Row 5, Q: the 4 numbers go through a linear layer from 4 to 64. G and Q have no gate.',
        '**Why 64 numbers?** Rows can only be added if they have the same length, and 64 is the length of the E row. So all rows are added to h_i; then the head, a linear layer from 64 to 64, GELU and '
        'a linear layer from 64 to 1, and a sigmoid, gives the score of the residue, a number from 0 to 1.',
        'This is the design. The code for these models is not written yet, and the sizes 32 and 64 come from the design notes.']),
    ('25', 'Four comparisons declared in advance', [
        'Now the comparisons. I fix four before running any Boltz-2 model.',
        'C1: ESM2 plus all three groups, ESM2+SGQ, against ESM2. C2, C3 and C4: ESM2+S, ESM2+G and ESM2+Q, each against ESM2. All four serve question 2.',
        'They are reported first, in this order, as scores side by side. Every other comparison is exploratory. Question 1 has no declared comparison.',
        '**No test and no interval: there are four comparisons and no adjustment for their number, because nothing is tested.**']),
    ('26', 'Model matrix: what each model adds', [
        'The model matrix: one row for each model, and which parts are present.',
        'ESM2 has the ESM-2 embedding and nothing else, with 86,337 parameters. ESM2+S adds the Boltz-2 single and pair summaries, 115,587 parameters. ESM2+G adds the geometry of the predicted apo structure. '
        'ESM2+Q adds the probe-fragment contact frequencies, 86,657 parameters. ESM2+SGQ adds all three. The parameter counts of ESM2+G and ESM2+SGQ are still to be counted, since the list of G features is not fixed.',
        'ESM2 is measured; the four models with Boltz-2 groups are not run.',
        'The input of every model is the frozen embedding of 1,280 numbers per residue, and the head and the recipe are the same, so **the models differ only in the groups that are switched on.** '
        'Each model adds Boltz-2 numbers to ESM2: one group at a time, then all three.']),
    ('27', 'Measures: what is averaged and what is counted', [
        'The measures, before any result. Macro AUPR over proteins is the mean over the 117 proteins of the average precision of one protein. Macro AUPR over clusters is the mean over the proteins of a cluster, '
        'then the mean over the 81 clusters. Micro AUPR is the average precision of all 90,570 residues pooled, dominated by long proteins. AUROC is pooled over all residues, and tied scores get their average rank. '
        'And micro AUPR inside each fold, and without fold 0, because the pooled scores come from five fold models whose scales may differ.',
        'Average precision is the step-form area under the precision-recall curve, as in scikit-learn. **All measures are threshold-free: I choose no cut-off on the score.**',
        'The unit is one residue: a score is right for one residue and can be wrong for another in the same protein.']),
    ('28', 'Worked example of the pooled scores', [
        'A small example with made-up numbers, eight residues of one protein; I computed the scores from them in the script.',
        '[Point to the table.] The residues are ranked by score. The positives are r2 at rank 2 and r4 at rank 4. For average precision, at each positive take the precision of the residues ranked so far: at '
        'rank 2 it is one half, at rank 4 it is two quarters, and the mean is 0.50.',
        'For AUROC, count pairs of one positive and one negative residue. There are 12; the positive scores higher in 9, so 0.75. The pair r1, r2 is wrong, because the negative r1 scores above the positive r2. The pair r2, r3 is right. '
        'The same model is right for one pair and wrong for another.',
        'The chance level of average precision here is the positive rate, 2 over 8, which is 0.25.',
        '**A pooled score counts residues, not proteins, so proteins with many residues weigh more; macro scores give every protein or cluster one vote.**']),
    ('29', 'Limits that the design cannot remove', [
        'I will say the limits once, here.',
        'One seed, no interval, no test: the spread between training runs is unknown, and the scores are only placed side by side.',
        'Relatives across folds: 109 of the 117 proteins have a kinase-domain relative in another cluster, so the folds do not separate kinase families.',
        'Memorisation: Boltz-2 was trained on PDB structures, and our labels come from such structures, so a gain from its features cannot be separated from memorisation.',
        'No control for a group: no noise or shuffle control is run, so a difference may come from the added inputs and parameters and not from the information in a group.',
        'The meaning of the label: any molecule counts, including additives, and allosteric ligands give 104 of the 117 proteins; a positive residue is not a proven drug pocket.',
        'And species: 38 of the 117 proteins are not human, so this is not directly comparable with the human-only studies.']),
    ('30', 'What is measured and what is still open', [
        'What is done, and what is open. The labels, clusters and folds are done; I recomputed the counts from the project files. ESM2 has been run once on the server, with one seed and five folds.',
        'Not computed: the Boltz-2 groups S, G and Q. Open: the fragment table, the Boltz-2 settings, the list of G features and the rate of switching off Boltz-2 terms during training; these are slots in the Methods. '
        'Not written: the code of the head with the groups, Equation 5 in the manuscript, and its parameter counts. Not measured: ESM2+S, ESM2+G, ESM2+Q and ESM2+SGQ.',
        '**Next: compute the three Boltz-2 groups, then train the four models with the same head and recipe as ESM2.** Then the Results can be written; I will not guess them.']),
    ('31', 'Training recipe: one seed, early stopping', [
        '[This slide is for the detail; use it if someone asks.]',
        'The loss is binary cross-entropy, with positive residues weighted by the number of negatives divided by the number of positives in the training part. The optimiser is AdamW, a gradient-based optimiser, '
        'with a learning rate of 1e-3 and a weight decay of 1e-2. Batches are eight proteins, with their residues concatenated. At most 100 epochs, the training proteins reshuffled every epoch.',
        'Early stopping: stop when the AUPR on the validation proteins has not improved for 10 epochs, and the best epoch scores the test proteins. One seed, 2026, set at the start of each fold.',
        'Hardware: one server with an NVIDIA GeForce RTX 4060 Ti; embedding the 117 proteins took 11 seconds, and one fold about 1 to 3 seconds.',
        '**Every protein is scored once, by a model that saw neither its cluster in training nor in validation.**'])])

part('Backup', [
    ('32', 'Backup: sources of the reported numbers', [
        '[Backup slide; do not read it out.] It lists the ten sources: Kincore; the two kinase studies on language models and frustration; the study of five co-folding models; CAFE; the cofolding evaluation; zPocket; Boltz-2; '
        'ESM-2; and AF2BIND. The numbers I quoted come from them. I read most of them at the level of the abstract; the exceptions are Kincore, the two kinase studies, CAFE, AF2BIND and the data section of Boltz-2.'])])

QA = [
    ('Does adding Boltz-2 help?',
     'I do not know yet. The four models with Boltz-2 groups have not been run. The four declared comparisons will put their scores next to ESM2, and I will report the numbers without a test.'),
    ('How well does ESM2 do already?',
     'It has been run once, with one seed. Its macro AUPR is 0.154 over clusters and 0.166 over proteins, its micro AUPR is 0.096 and its AUROC is 0.795, against random-score values of 0.043, 0.057, 0.029 and 0.505. '
     'There is no interval, and without fold 0 the micro AUPR is 0.078, against 0.023 at random.'),
    ('Why keep both models frozen?',
     'Both are large, and I have 2,597 positive residues, so I train only a small head, from 86,337 parameters upward. It also means any difference between models comes from what is added to the head, '
     'although I cannot separate that from the added inputs and parameters.'),
    ('Could the result be memorisation?',
     'Yes, and I cannot separate it. Boltz-2 was trained on PDB structures, and the labels come from PDB complexes. I report this as a limit, and I do not claim that the features carry information beyond memory.'),
    ('Why no noise or shuffle controls?',
     'They are not part of this paper. The consequence is stated as a limit: a difference between two models may come from the added inputs and parameters, not from the information in a group.'),
    ('Why merge Type 3 and Allosteric into one label?',
     'The question is about residues that contact a ligand outside the ATP pocket. The merged label has an imbalance, 104 of 117 proteins from the allosteric class, so the Methods report the two classes separately, as description only.'),
    ('Is a positive residue a drug pocket?',
     'No. The Allosteric class counts any small molecule outside the ATP site, including crystallisation additives. A positive residue means some molecule sat there in the crystal.'),
    ('Why only one seed?',
     'It was the choice for the first run; the spread between training runs is therefore unknown and the scores are placed side by side without a test. More seeds could be added later.'),
    ('What is the difference between s and z?',
     's is one list of 384 numbers for each residue; z is one list of 128 numbers for each pair of residues. Both are outputs of the Pairformer, the central block of Boltz-2. To get a list for each residue from z, I take the mean of its row, the mean of its column and the diagonal entry.'),
    ('Why block the ATP pocket with ADP?',
     'Because alone, fragments mostly land in the ATP pocket; CAFE reports 11.7 percent outside it without ADP and 85.0 percent with ADP. With ADP present, fragment landings outside the ATP pocket are counted for each residue.'),
    ('Why macro and micro?',
     'Micro pools all 90,570 residues and is dominated by long proteins; macro gives every protein, or every cluster, one vote. The micro score pools five fold models, so I also give it inside each fold and without fold 0.'),
    ('Does the study include non-human kinases?',
     'Yes: 38 of the 117 proteins, from 21 species other than human. The earlier language-model studies used human kinases only, so the numbers are not directly comparable.')]


def shade(par, fill):
    pPr = par._p.get_or_add_pPr()
    shd = OxmlElement('w:shd')
    shd.set(qn('w:val'), 'clear')
    shd.set(qn('w:color'), 'auto')
    shd.set(qn('w:fill'), fill)
    pPr.append(shd)


def add_text(par, text, size=None):
    """**bold** and [stage direction] markup"""
    for tok in re.split(r'(\*\*.+?\*\*|\[[^\]]+\])', text):
        if not tok:
            continue
        if tok.startswith('**'):
            r = par.add_run(tok[2:-2])
            r.bold = True
        elif tok.startswith('['):
            r = par.add_run(tok)
            r.italic = True
            r.font.color.rgb = MUTED
        else:
            r = par.add_run(tok)
        if size:
            r.font.size = Pt(size)


doc = Document()
sec0 = doc.sections[0]
sec0.page_width, sec0.page_height = Inches(8.5), Inches(11)
sec0.left_margin = sec0.right_margin = Inches(1.0)
sec0.top_margin = sec0.bottom_margin = Inches(0.8)
stl = doc.styles
stl['Normal'].font.name = 'Calibri'
stl['Normal'].font.size = Pt(12)
stl['Normal'].element.rPr.rFonts.set(qn('w:eastAsia'), 'Calibri')
stl['Normal'].paragraph_format.line_spacing = 1.25
stl['Normal'].paragraph_format.space_after = Pt(6)
for name, size, before, after in (('Title', 26, 0, 6), ('Heading 1', 17, 18, 6), ('Heading 2', 13, 12, 3)):
    s_ = stl[name]
    s_.font.name = 'Calibri'
    s_.font.size = Pt(size)
    s_.font.bold = True
    s_.font.color.rgb = NAVY
    s_.element.rPr.rFonts.set(qn('w:ascii'), 'Calibri')
    s_.element.rPr.rFonts.set(qn('w:hAnsi'), 'Calibri')
    s_.paragraph_format.space_before = Pt(before)
    s_.paragraph_format.space_after = Pt(after)
    s_.paragraph_format.keep_with_next = True

fp = sec0.footer.paragraphs[0]
fp.alignment = WD_ALIGN_PARAGRAPH.CENTER
r = fp.add_run('Boltz-2 and ESM-2 for kinase ligand-contact residues - talk script - page ')
r.font.size = Pt(9)
r.font.color.rgb = MUTED
for t, txt in (('begin', None), (None, 'PAGE'), ('end', None)):
    run = fp.add_run()
    run.font.size = Pt(9)
    run.font.color.rgb = MUTED
    if t:
        c = OxmlElement('w:fldChar')
        c.set(qn('w:fldCharType'), t)
        run._r.append(c)
    else:
        it = OxmlElement('w:instrText')
        it.set(qn('xml:space'), 'preserve')
        it.text = txt
        run._r.append(it)

words = sum(len(t.split()) for _, sl_ in PARTS for _, _, ps in sl_ for t in ps)
doc.add_paragraph('Talk script: Boltz-2 combined with ESM-2 for kinase ligand-contact residues', style='Title')
p = doc.add_paragraph()
rr = p.add_run('The words to say, slide by slide, for boltz_direction_methods_talk.pptx (32 slides, from the Abstract to the end of the Materials and Methods; about %s spoken words, '
               'roughly 30 minutes at a calm pace). Bold = the sentence to stress. [Italic in brackets] = a stage direction. The talk contains no result of a model with Boltz-2 features.'
               % format(round(words, -2), ','))
rr.italic = True
rr.font.color.rgb = MUTED

for heading, slides in PARTS:
    doc.add_heading(heading, level=1)
    for num, title, paras in slides:
        doc.add_heading('Slide %s. %s' % (num, title), level=2)
        for t in paras:
            add_text(doc.add_paragraph(), t)

doc.add_heading('If you are asked (short answers)', level=1)
for q, a in QA:
    p = doc.add_paragraph()
    p.add_run(q).bold = True
    p.paragraph_format.keep_with_next = True
    p.paragraph_format.space_after = Pt(2)
    add_text(doc.add_paragraph(), a)

doc.save(OUT)
print('saved', OUT, 'spoken words', words)
