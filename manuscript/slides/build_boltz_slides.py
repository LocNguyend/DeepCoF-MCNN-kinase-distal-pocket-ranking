"""Builds the talk deck (Abstract, Introduction, Materials and Methods only) from manuscript/manuscript.md.

    set KDECK_PYLIB=<folder with python-pptx, Pillow, lxml>
    python -X utf8 build_boltz_slides.py ..\\manuscript.md boltz_direction_methods_talk.pptx

Slide text in plain English, speaker notes in Vietnamese. Tables 1 and 2 are read from the manuscript; other numbers are copied
from its text. Reference marks stay out of the slides (sources are in the notes and in the backup slide).
Worked examples use made-up numbers, labelled on the slide; the scores of the example are computed here.
"""
import os
import re
import sys

sys.path.insert(0, os.environ.get('KDECK_PYLIB', ''))
sys.path.insert(0, r'D:\locnd\computaional-biology-2026\Final\kinase-project\src\deck')

import kdeck as K
from kdeck import (Inches, Presentation, W, H, X0, CW, NAVY, INK, MUTED, GREEN, GREEN_T, AMBER, AMBER_T,
                   BLUE_T, GREY_L)

SRC = sys.argv[1] if len(sys.argv) > 1 else '../manuscript.md'
OUT = sys.argv[2] if len(sys.argv) > 2 else 'boltz_direction_methods_talk.pptx'
TABLES = K.draft_tables(SRC)
ORANGE, ORANGE_T = 'C46A12', 'FBEFE3'


def P(text, **kw):
    run_keys = {k: kw.pop(k) for k in ('size', 'b', 'i', 'color') if k in kw}
    d = {'runs': [(text, run_keys)]}
    d.update(kw)
    return d


def B(text):
    return (text, {'b': True})


prs = Presentation()
prs.slide_width = Inches(W)
prs.slide_height = Inches(H)


def page_number(slide):
    K.tb(slide, W - 1.0, H - 0.42, 0.55, 0.28, [P(str(K.CUR['n']), size=10, color=MUTED, align='r')], name='PageNo',
         scale=False, check=False, margin=0.0)


def slide_(title_text, tag=None, amber=False, subtitle=None):
    s = K.new_slide(prs)
    K.title(s, title_text, subtitle=subtitle, tag=tag, tag_amber=amber)
    page_number(s)
    return s


def divider(num, title_, lines, note=''):
    s = K.new_slide(prs)
    K.rect(s, 0, 0, 0.45, H, fill=NAVY, name='Band')
    K.tb(s, 1.0, 1.8, 2.0, 1.8, [P(str(num), size=96, b=True, color=NAVY)], scale=False, name='SecNum', anchor='m')
    K.tb(s, 3.0, 2.1, 9.4, 1.3, [P(title_, size=40, b=True, color=NAVY)], scale=False, name='SecTitle', anchor='m')
    K.line(s, 3.05, 3.55, 8.8)
    K.tb(s, 3.0, 3.75, 9.4, 2.4, [P(t_, size=18, color=INK, bullet=True, after=0.08) for t_ in lines], scale=False, name='SecList')
    page_number(s)
    K.notes(s, note or 'Mục lớn %s của manuscript.' % num)
    return s


# ================================================================ title
s = K.new_slide(prs)
K.rect(s, 0, 0, 0.45, H, fill=NAVY, name='Band')
K.tb(s, 1.0, 1.1, 11.4, 2.5, [
    P('Ranking kinase residues that contact Type III and allosteric ligands from sequence and frozen Boltz-2 features '
      'on held-out sequence clusters', size=30, b=True, color=NAVY)], scale=False, name='TitleBlock')
K.line(s, 1.0, 3.7, 11.4)
K.tb(s, 1.0, 3.9, 11.4, 1.7, [
    P('Nguyen Duc Loc · M.Sc. year 1, Computer Science', size=18, b=True, after=0.04),
    P('Advisor: Prof. Yu-Yen Ou', size=16, after=0.04),
    P('Dept. of Computer Science and Engineering, Yuan Ze University', size=16, after=0.04),
    P('Study design and Materials and Methods · November 2026', size=16, color=MUTED)], scale=False, name='Presenter')
K.notes(s, 'Slide mở đầu. Bài nói chỉ đến Materials and Methods (Abstract, Introduction, Methods). Nói rõ ngay: ESM2 đã chạy '
           '(E0, một seed), các mô hình có đặc trưng Boltz-2 (ESM2+S, +G, +Q, +SGQ) chưa chạy. Tiêu đề lấy nguyên văn từ manuscript; tên và tên mô hình '
           'là do tác giả chọn.')

# ================================================================ abstract
s = slide_('Study overview: question, data, models, limits')
rows = [['Part', 'Content'],
        ['Question', 'Can residues that contact a ligand outside the ATP pocket be ranked from the kinase sequence on sequence clusters the '
                     'model has not seen, and what do frozen Boltz-2 features add to a model that reads only the sequence?'],
        ['Data', '835 crystal structures from Kincore, merged by protein into 117 kinases (79 human, 38 from 21 other species): '
                 '90,570 residues, of which 2,597 (2.9%) lie within 4 Å of a Type III or allosteric ligand'],
        ['Split', '81 sequence clusters in five folds; every protein is scored once, by a model trained on other clusters'],
        ['Models', 'ESM2 (frozen ESM-2 plus a small head); ESM2+S, ESM2+G, ESM2+Q and ESM2+SGQ add frozen '
                   'Boltz-2 features'],
        ['Comparisons', 'Four, declared in advance and reported first (C1 to C4); scores are placed side by side, no difference is tested'],
        ['Limits', 'One training seed; no intervals; kinase relatives remain across folds; Boltz-2 saw PDB structures (see the limits slide)']]
K.table(s, X0, 1.35, [1.9, 10.19], rows, size=13, aligns=['l', 'l'], bold_first_col=True, name='AbstractTable', row_pad=0.1)
K.notes(s, 'Tóm tắt Abstract trong một bảng. Số liệu: 835 cấu trúc, 117 protein (79 người, 38 từ 21 loài khác), 90.570 residue, 2.597 dương (2,9%), '
           '81 cụm, 5 fold, 1 seed. Bốn so sánh khai báo C1 đến C4. Các giới hạn được nói đầy đủ ở slide Limits.')

# ================================================================ 1. INTRODUCTION
divider(1, 'Introduction', ['Which residues we look for, and what earlier studies report',
                            'How this study differs from the two kinase studies',
                            'Two questions on held-out sequence clusters'],
        'Mục lớn 1: Introduction của manuscript.')

# ---------------------------------------------------------------- which residues
s = slide_('Residues that touch ligands outside the ATP pocket')
flow = [('Kinase residue', 'one amino acid of the protein'), ('A ligand in a crystal', 'a molecule sitting on the protein'),
        ('Positive residue', 'a heavy atom lies within 4 Å of a heavy atom of the ligand')]
fw, fg = 3.5, 0.795
for i, (a_, b_) in enumerate(flow):
    x = X0 + i * (fw + fg)
    K.box(s, x, 1.35, fw, 1.1, [P(a_, size=16, b=True, color=NAVY), P(b_, size=12, color=MUTED)], name='Flow%d' % i)
    if i < 2:
        K.arrow(s, x + fw + 0.05, 1.9, x + fw + fg - 0.05, 1.9)
cards = [('ATP-pocket ligands', 'Kincore types 1, 1.5 and 2. They bind in the ATP site, where ATP binds, at the hinge (the strand that joins '
                                'the two lobes of the kinase). Not the target of this study.', 'blue'),
         ('Type 3', 'In the back pocket (the space behind the ATP site) without displacing ATP: more than 6 Å from the hinge and at least '
                    'three contacts in the back pocket. Called Type III here.', 'green'),
         ('Allosteric', 'Any small molecule outside the ATP site: more than 6.5 Å from both the hinge and the Glu(+4) residue of the C-helix '
                        '(a helix that moves when the kinase switches state).', 'green')]
for i, (h_, t_, kind) in enumerate(cards):
    x = X0 + i * (3.85 + 0.27)
    tint, bar = (BLUE_T, NAVY) if kind == 'blue' else (GREEN_T, GREEN)
    K.rect(s, x, 2.8, 3.85, 2.75, fill=tint, name='Card%d' % i)
    K.rect(s, x, 2.8, 3.85, 0.05, fill=bar, name='CardBar%d' % i)
    K.tb(s, x + 0.15, 2.92, 3.55, 2.6, [P(h_, size=18, b=True, color=bar, after=0.06), P(t_, size=15.5)], scale=False, name='CardText%d' % i)
K.callout(s, None, 'Our label', ['A residue is positive when it contacts a ', B('Type 3 or an Allosteric ligand'),
                                  ' in at least one structure; the two Kincore classes are merged into one label.'], kind='green')
K.notes(s, 'Kincore gán mỗi ligand một loại: Type 1, 1.5, 2 (khe ATP), Type 3 (túi sau, không đẩy ATP; cách hinge hơn 6 Å, ít nhất 3 tiếp xúc ở túi sau) '
           'và Allosteric (cách hinge và Glu(+4) của C-helix hơn 6,5 Å) [Modi và Dunbrack, NAR 2021]. Hai bài kinase trước gọi hai lớp này là type III và type IV; '
           'bài này viết Type III và allosteric. Residue dương: nguyên tử nặng của residue cách nguyên tử nặng của ligand trong 4 Å.')

# ---------------------------------------------------------------- reported gap
s = slide_('Earlier work: allosteric residues are ranked worse')
rows = [['Ligand class', 'Where it binds', 'AUROC', 'AUPR', 'Positive residues'],
        ['Types I, I.5, II', 'ATP site', '0.941 to 0.975', '0.629 to 0.749', '–'],
        ['Type III', 'Pocket next to the ATP site', '0.910', '0.363', '5.40%'],
        ['Type IV (Kincore: Allosteric)', 'Far from the ATP site', '0.676', '0.077', '3.22%']]
K.table(s, X0, 1.4, [3.1, 3.4, 1.9, 1.9, 1.79], rows, size=14, aligns=['l', 'l', 'r', 'r', 'r'], bold_first_col=True,
        name='GapTable', row_pad=0.14)
K.tb(s, X0, 3.65, 12.0, 1.35, [
    P('Reported for a fine-tuned ESM-2 protein language model on Kincore, 453 human kinases.', size=13.5, after=0.08),
    P('AUROC: the chance that a positive residue gets a higher score than a negative one (0.5 is chance).', size=13, color=MUTED,
      after=0.05),
    P('AUPR: precision averaged over recall; its chance level is the share of positive residues.', size=13, color=MUTED)],
     scale=False, name='GapDefs')
K.tb(s, X0, 5.0, 12.0, 0.7, [P('The authors relate the gap to local energy-landscape frustration; they give it as their explanation and state that it is '
                                'a correlation, not a cause.', size=13.5, i=True)], scale=False, name='GapWhy')
K.callout(s, None, '', [B('AUPR falls from 0.63 to 0.75 at the ATP site to 0.077 for allosteric ligands'),
                         ', where 3.22% of residues are positive.'], kind='amber')
K.notes(s, 'Số của Riedlová và cs. (JCTC 2026): AUROC 0,968, 0,975, 0,941 (type I, I.5, II), 0,910 (III), 0,676 (IV); AUPR 0,629 đến 0,749, 0,363, 0,077; '
           'tỉ lệ dương 5,40% và 3,22%. Bài ghi AUPR type III còn là 0,362, 0,36 và 0,37 ở chỗ khác. Bài thứ hai (Gatlin và cs., Protein Sci 2026) cho trung vị '
           'theo từng cấu trúc gần như trùng: AUPR 0,63 đến 0,75, khoảng 0,36 và khoảng 0,08. Hai bài chung năm trong sáu tác giả đầu và cùng loại mô hình, '
           'nên là một dòng bằng chứng. Giải thích frustration là của tác giả; Riedlová nêu rõ đó là tương quan, không phải nhân quả.')

# ---------------------------------------------------------------- related work
s = slide_('Related work: frozen features, memorisation, pockets')
rows = [['Study', 'What it looks at', 'Reported'],
        ['Five co-folding models', 'AlphaFold3, Protenix, Boltz-2, Chai-1 and DynamicBind on orthosteric and allosteric complexes',
         'A consistent, substantial gap for allosteric complexes'],
        ['CAFE', 'Fragments placed on kinases by Boltz-2, with ADP added to block the ATP site',
         'Fragments default to the ATP site; blocking it diverts them'],
        ['Cofolding evaluation', '2,600 protein-ligand systems released after the training cutoff of four methods',
         'The methods largely memorise ligand poses'],
        ['zPocket', 'Pocket heads trained on frozen co-folding features', 'AUPR 0.745, against 0.598, 0.595 and 0.477 (P2Rank, a structure-based pocket predictor)'],
        ['AF2BIND', 'Logistic regression on the frozen pair representation of AlphaFold2',
         'Predicts residues that contact a small molecule']]
K.table(s, X0, 1.35, [2.5, 5.6, 3.99], rows, size=12.5, aligns=['l', 'l', 'l'], bold_first_col=True, name='RelTable', row_pad=0.1)
K.tb(s, X0, 5.35, 12.0, 0.55, [P('Co-folding model: a network that predicts the structure of a protein together with a ligand; Boltz-2 is an open one. Frozen: its '
                                  'weights are not trained again.', size=13, color=MUTED, i=True)], scale=False, name='RelDefs')
K.callout(s, None, '', [B('Features of a co-folding model can be used without training it again.')], kind='blue')
K.notes(s, 'Tài liệu: Parikh và cs., Cell Rep Phys Sci 2026 (khoảng cách allosteric ở năm mô hình co-folding); Purnomo, Sun, Head-Gordon, CAFE, bioRxiv 2026; '
           'Škrinjar và cs., Nat Struct Mol Biol 2026 (2.600 hệ, ghi nhớ tư thế); Portnoi và cs., zPocket, arXiv:2610.17696; Gazizov và cs., AF2BIND, Nat Methods 2026. '
           'Chỉ ở mức abstract cho Parikh, Škrinjar, zPocket; CAFE đã đọc toàn văn trước đó. Không có tuyên bố "mới" nào trong bài.')

# ---------------------------------------------------------------- what this study adds
s = slide_('What this study adds: Boltz-2 combined with ESM-2')
rows = [['Element', 'What this study does'],
        ['Sequence reference', 'A frozen ESM-2 embedding with a small trained head (ESM2) is the sequence-only reference'],
        ['Boltz-2 as a frozen extractor', 'Boltz-2 is run on each kinase sequence and none of its weights is trained; numbers are read from it for every residue'],
        ['Three groups of Boltz-2 numbers', 'S: numbers inside Boltz-2; G: geometry of the structure it predicts; Q: contacts of probe ligand fragments'],
        ['Combination', 'ESM-2 and Boltz-2 meet at each residue, in the small head; each group is added alone and all three together'],
        ['Target', 'Residues that contact Type 3 or Allosteric ligands, ranked on sequence clusters held out of training']]
K.table(s, X0, 1.35, [3.3, 8.79], rows, size=13.5, aligns=['l', 'l'], bold_first_col=True, name='AddsTable', row_pad=0.13)
K.callout(s, None, '', [B('ESM-2 and Boltz-2 stay frozen'), '; only the small head is trained, one residue at a time.'], kind='green')
K.notes(s, 'Đóng góp của bài, không so sánh với paper khác: (1) tham chiếu chuỗi là ESM2 (ESM-2 đóng băng + đầu nhỏ); '
           '(2) Boltz-2 dùng như bộ trích đặc trưng đóng băng, không huấn luyện; (3) ba nhóm số lấy từ Boltz-2: S (số bên trong mô hình), G (hình học của cấu trúc mô hình dự đoán), '
           'Q (tần suất chạm của mảnh ligand thăm dò); (4) kết hợp ở mức từng residue trong đầu nhỏ; mỗi nhóm thêm riêng và cả ba cùng nhau. Không tuyên bố tính mới.')

# ---------------------------------------------------------------- two questions
s = slide_('Two questions on held-out sequence clusters')
qs = [('Question 1', 'How well do frozen ESM-2 embeddings with a small trained head rank these residues?', 'Answered by the scores of ESM2 next to the random level'),
      ('Question 2', 'How does the ranking change when the head also receives frozen Boltz-2 features: S, summaries of its single and pair '
                     'representations computed without a ligand; G, geometry of its predicted structure without a ligand (apo); and Q, contact frequencies of probe '
                     'ligand fragments, each group alone and all three together?', 'Declared comparisons C1 to C4')]
for i, (h_, t_, c_) in enumerate(qs):
    x = X0 + i * 6.15
    K.rect(s, x, 1.4, 5.9, 4.4, fill=BLUE_T, name='QCard%d' % i)
    K.rect(s, x, 1.4, 5.9, 0.05, fill=NAVY, name='QBar%d' % i)
    K.tb(s, x + 0.2, 1.55, 5.5, 3.7, [P(h_, size=22, b=True, color=NAVY, after=0.12), P(t_, size=18)], scale=False, name='QText%d' % i)
    K.tb(s, x + 0.2, 5.2, 5.5, 0.4, [P(c_, size=13, b=True, color=GREEN)], scale=False, name='QTag%d' % i)
K.callout(s, None, '', ['A ', B('residue-level ranking'), ' is scored for every residue of every protein, out of fold.'], kind='blue')
K.notes(s, 'Hai câu hỏi cuối Introduction. Apo structure = cấu trúc Boltz-2 dựng không có ligand. Probe ligand fragments = các mảnh ligand nhỏ cố định, '
           'Boltz-2 dựng cùng kinase để xem mảnh nằm ở đâu. Câu hỏi 1 trả lời bằng điểm của ESM2 cạnh mức ngẫu nhiên; câu hỏi 2 bằng C1 đến C4.')

# ================================================================ 2. MATERIALS AND METHODS
divider(2, 'Materials and Methods', ['From Kincore tables to residue labels, and the five folds',
                                     'The reference model, what Boltz-2 is, and the groups that are added',
                                     'Declared comparisons, measures, limits and the training recipe'],
        'Mục lớn 2: Materials and Methods của manuscript. Các subsection theo thứ tự của manuscript.')

# ---------------------------------------------------------------- from Kincore to labels
s = slide_('From Kincore tables to residue labels')
steps = [('Kincore tables', 'human and non-human kinase chains, downloaded 2026-11-21'),
         ('835 mmCIF files', 'structure files of the entries with a Type 3 or Allosteric ligand'),
         ('831 give contacts', '1,471 ligand rows; in 3 files the ligand was not found, in 1 no residue was within 4.0 Å'),
         ('Mapped to UniProt', '12 of 13,912 contact residues (0.09%) could not be mapped'),
         ('Merged by protein', '117 proteins, 90,570 residues, 2,597 positive')]
fw, fg = 2.1, 0.4975
for i, (a_, b_) in enumerate(steps):
    x = X0 + i * (fw + fg)
    K.box(s, x, 1.45, fw, 2.1, [P(a_, size=16, b=True, color=NAVY, after=0.06), P(b_, size=13, color=MUTED)], name='Step%d' % i,
          anchor='t')
    if i < len(steps) - 1:
        K.arrow(s, x + fw + 0.04, 2.5, x + fw + fg - 0.04, 2.5)
K.tb(s, X0, 3.85, 12.0, 1.55, [
    P('A residue is positive for a ligand when any of its heavy atoms lies within 4.0 Å of any heavy atom of the ligand (first model of the file, '
      'hydrogens removed, the alternative location of highest occupancy).', size=14, bullet=True, after=0.08),
    P('A position of a protein is positive when it is a contact residue in at least one chain of at least one entry; the two classes are merged.',
      size=14, bullet=True, after=0.08),
    P('No ligand is excluded: ions and crystallisation additives are kept.', size=14, bullet=True)], scale=False, name='LabelRules')
K.callout(s, None, '', ['A positive residue means ', B('some molecule sat there in the crystal'),
                         '; a negative residue means only that none was seen.'], kind='amber')
K.notes(s, 'Quy trình nhãn: bảng Kincore (tải 2026-11-21) → 835 file mmCIF từ RCSB (tải 2026-11-21, SHA-256 từng file) → 831 file cho tiếp xúc, 1.471 hàng ligand '
           '(3 file không tìm thấy ligand: 3Q6U, 4IWD, 7C2W; 1 file không có residue trong 4 Å) → ánh xạ sang vị trí UniProt bằng alignment của người nộp, hoặc alignment '
           'cục bộ BLOSUM62 nếu độ giống dưới 0,9 → gộp theo protein. Nguồn: tools/b3_labels.py, c1_merge_by_protein.py, c1_validation_2026-11-24.txt.')

# ---------------------------------------------------------------- Table 1
h1, r1 = TABLES[1]
s = slide_('Composition of the labelled data by ligand class')
rows = [h1] + r1
K.table(s, X0, 1.4, [3.6, 1.7, 1.9, 1.7, 2.3], rows, size=14, aligns=['l', 'r', 'r', 'r', 'r'], bold_first_col=True, name='Table1',
        row_pad=0.14, bold_rows=(len(rows) - 1,))
K.tb(s, X0, 3.35, 12.0, 1.95, [
    P('Of the entries, 23 carry both classes; 18 proteins have both; 45 residues are positive for both.', size=14, bullet=True, after=0.08),
    P('The 117 proteins are 79 human proteins and 38 proteins from 21 other species; 23 of them are longer than 1,022 residues.', size=14,
      bullet=True, after=0.08),
    P('Ligand row: one ligand in one chain of one entry; an entry is one PDB structure.', size=13, color=MUTED, i=True, bullet=True)],
     scale=False, name='T1Notes')
K.callout(s, None, '', [B('Allosteric ligands give 104 of the 117 proteins and 2,018 of the 2,597 positive residues'),
                         '; Type 3 gives 31 proteins and 624 residues.'], kind='amber')
K.notes(s, 'Bảng 1 của manuscript, đọc trực tiếp từ file: entry, hàng ligand, protein và residue dương theo lớp Kincore. Hợp của hai lớp khớp bảng nhãn cho cả 117 protein. '
           'Nhãn lệch về Allosteric; Allosteric tính mọi phân tử nhỏ nên gồm cả chất phụ gia kết tinh. Con số theo loài: 79 Homo sapiens và 38 từ 21 loài (9 chuột, 4 Arabidopsis, '
           '3 Mycobacterium tuberculosis, 3 chuột cống...).')

# ---------------------------------------------------------------- folds
h2, r2 = TABLES[2]
s = slide_('Five folds built from sequence clusters')
K.tb(s, X0, 1.3, 5.0, 3.9, [
    P('The 117 sequences were searched against each other with MMseqs2, a fast sequence-search program.', size=14, bullet=True, after=0.08),
    P('Two proteins are linked when a hit has identity of at least 0.30 and coverage of at least 0.8 on both sequences.', size=14,
      bullet=True, after=0.08),
    P('Single linkage gives 81 clusters: 63 hold one protein; the largest holds 11 proteins and 690 (26.6%) of the positives.', size=14,
      bullet=True, after=0.08),
    P('Clusters are packed into five folds without random numbers; the largest cluster alone is fold 0.', size=14, bullet=True, after=0.08),
    P('For each test fold, a validation part with about 20% of the remaining positives is packed from whole clusters.', size=14, bullet=True)],
     scale=False, name='FoldText')
rows = [h2] + r2
rows = [[c for c in row] for row in rows]
rows[0] = ['Fold', 'Clusters', 'Proteins', 'Residues', 'Positive', 'Rate', 'Valid.', 'Train']
K.table(s, 5.85, 1.35, [0.75, 0.95, 0.95, 1.1, 0.95, 0.75, 0.7, 0.7], rows, size=12, aligns=['c'] + ['r'] * 7, name='Table2', row_pad=0.1)
K.tb(s, 5.85, 4.55, 6.85, 0.75, [P('Proteins, residues and positives are those of the test part; Valid. and Train are the proteins used when that fold is '
                                    'the test part. Rate: positive residues divided by residues.', size=11.5, i=True, color=MUTED)],
     scale=False, name='T2Note')
K.callout(s, None, '', [B('Fold 0 is one cluster with 27% of the positives'),
                         ' (positive rate 0.167, against 0.018 to 0.025 in the other folds); no cluster lies in two parts of a fold.'],
          kind='amber')
K.notes(s, 'MMseqs2 easy-search, độ nhạy 7,5, E-value 1e-3, tối đa 1.000 chuỗi đích, phiên bản 8cc5ce367b56. Liên kết đơn (single linkage) → 81 cụm. Chia fold bằng cách xếp tham lam '
           'theo số dương giảm dần, không dùng số ngẫu nhiên; validation của mỗi fold là nhóm cụm có số dương gần 20% phần còn lại. Bảng 2 đọc từ manuscript. '
           'Giới hạn của cách chia: 109/117 protein vẫn có họ hàng vùng kinase ở cụm khác (nói ở slide Limits).')

# ---------------------------------------------------------------- reference model
s = slide_('The reference model: ESM2')
K.rect(s, X0, 1.35, 5.4, 4.45, fill=BLUE_T, name='RefCard')
K.tb(s, X0 + 0.2, 1.45, 5.0, 4.2, [
    P('ESM2: a small head on frozen ESM-2', size=18, b=True, color=NAVY, after=0.1),
    P('ESM-2 reads the whole sequence once and gives 1,280 numbers for each residue.', size=14.5, bullet=True, after=0.08),
    P('A small head, trained on our labels, turns the 1,280 numbers of one residue into one score.', size=14.5, bullet=True, after=0.08),
    P('The head looks at one residue at a time; it never sees other residues or other proteins.', size=14.5, bullet=True, after=0.08),
    P('ESM-2 itself is frozen: its weights never change.', size=14.5, bullet=True)], scale=False, name='RefText')
steps = [('ESM-2 650M, frozen', '1,280 numbers per residue'), ('Linear 1,280 to 64', '81,984 parameters'),
         ('LayerNorm (rescales the 64 numbers)', '128 parameters'), ('Linear 64 to 64, then GELU (a smooth non-linearity)', '4,160 parameters'),
         ('Linear 64 to 1, then sigmoid', '65 parameters; the score of the residue')]
x0, y0, bw, bh, gap = 6.5, 1.35, 6.2, 0.62, 0.2
K.tb(s, x0, y0 - 0.02, bw, 0.34, [P('The head, step by step, for one residue', size=15, b=True, color=NAVY)], scale=False, name='ESMHead')
yy = y0 + 0.4
for i, (a_, b_) in enumerate(steps):
    K.box(s, x0, yy, bw, bh, [P(a_ + '  ·  ' + b_, size=13, b=(i == 0), color=INK)], name='ESMStep%d' % i,
          fill=BLUE_T if i == 0 else 'FFFFFF')
    if i < len(steps) - 1:
        K.arrow(s, x0 + bw / 2, yy + bh + 0.02, x0 + bw / 2, yy + bh + gap - 0.02)
    yy += bh + gap
K.tb(s, x0, yy - 0.05, bw, 0.4, [P('Total 86,337 parameters; no dropout.', size=13, b=True, color=GREEN, align='c')], scale=False, name='ESMTotal')
K.callout(s, None, '', ['ESM2 scores each residue ', B('alone'), ': its score depends neither on other residues nor on the other proteins in the batch.'],
          kind='blue')
K.notes(s, 'ESM2 (Main-noSGQ trong file dự án): ESM-2 650M (esm2_t33_650M_UR50D) lấy lớp cuối sau layer norm, 1.280 số mỗi residue, lưu float16; chuỗi dài hơn 1.022 residue '
           'đọc theo cửa sổ 1.022, bước 511, lấy trung bình các cửa sổ phủ residue. Đầu: Linear 1.280→64 (81.984 tham số), LayerNorm (128), Linear 64→64 (4.160), GELU, '
           'Linear 64→1 (65), tổng 86.337; lớp cuối cộng sigmoid là một hồi quy logistic huấn luyện cùng các lớp trước. Phương trình 1 đến 4 của manuscript.')

# ---------------------------------------------------------------- Boltz-2 intro 1: structure prediction
s = slide_('From sequence to shape: predicting a protein structure')
flow = [('Amino-acid sequence', 'a chain of residues; a residue is one amino acid'), ('Folded protein', 'the chain folds into a 3D shape')]
fw, fg = 4.6, 1.2
for i, (a_, b_) in enumerate(flow):
    x = X0 + 0.8 + i * (fw + fg)
    K.box(s, x, 1.4, fw, 1.35, [P(a_, size=17, b=True, color=NAVY, after=0.05), P(b_, size=13, color=MUTED)], name='SFlow%d' % i)
K.arrow(s, X0 + 0.8 + fw + 0.05, 2.08, X0 + 0.8 + fw + fg - 0.05, 2.08)
cards = [('Why the shape matters', 'The 3D shape decides which small molecules can stick to the protein and where.', BLUE_T, NAVY),
         ('Structure prediction', 'A model that guesses the 3D shape of a protein from its sequence alone, without a new experiment.', GREEN_T, GREEN),
         ('Where the models learn', 'They are trained on structures that experiments have already solved, collected in the Protein Data Bank (PDB).',
          AMBER_T, AMBER)]
for i, (h_, t_, tint, bar) in enumerate(cards):
    x = X0 + i * (3.85 + 0.27)
    K.rect(s, x, 3.1, 3.85, 2.5, fill=tint, name='SCard%d' % i)
    K.rect(s, x, 3.1, 3.85, 0.05, fill=bar, name='SCardBar%d' % i)
    K.tb(s, x + 0.15, 3.22, 3.55, 2.3, [P(h_, size=17, b=True, color=bar, after=0.06), P(t_, size=15)], scale=False, name='SCardText%d' % i)
K.callout(s, None, '', [B('Boltz-2 is such a model'), ', and it was trained on structures from the PDB.'], kind='blue')
K.notes(s, 'Slide giới thiệu cho người nghe chưa biết gì về mô hình dự đoán cấu trúc. Protein là chuỗi amino acid (mỗi amino acid trong chuỗi gọi là một residue); chuỗi gập thành hình 3D, '
           'hình 3D quyết định phân tử nhỏ nào bám vào được và bám ở đâu. Mô hình dự đoán cấu trúc đoán hình 3D từ chuỗi, học từ các cấu trúc đã giải bằng thực nghiệm trong Protein Data Bank (PDB). '
           'Boltz-2 được huấn luyện trên cấu trúc PDB (phần dữ liệu của preprint).')

# ---------------------------------------------------------------- Boltz-2 intro 2: co-folding
s = slide_('Co-folding: the protein and a small molecule together')
bx_ = [(0.62, 2.7, 'Protein sequence', 'the chain of residues'), (3.9, 2.7, 'Ligand', 'a small molecule such as a drug or ADP'),
       (7.25, 2.4, 'Co-folding model', 'Boltz-2'), (10.25, 2.46, 'Complex', 'the 3D structure: where the ligand sits')]
for k_, (x, w_, a_, b_) in enumerate(bx_):
    K.box(s, x, 1.4, w_, 1.35, [P(a_, size=16, b=True, color=NAVY, after=0.05), P(b_, size=12.5, color=MUTED)], name='CFlow%d' % k_)
K.tb(s, 3.32, 1.7, 0.55, 0.6, [P('+', size=28, b=True, color=NAVY, align='c')], scale=False, name='CPlus', check=False)
K.arrow(s, 6.65, 2.08, 7.2, 2.08)
K.arrow(s, 9.7, 2.08, 10.2, 2.08)
cards = [('Ligand', 'A small molecule that binds a protein. Drugs are ligands; so is ADP, the molecule left when ATP gives up a phosphate.', BLUE_T, NAVY),
         ('Co-folding model', 'Predicts the structure of the protein and of the ligand together, so it can place the ligand on the protein.', GREEN_T, GREEN),
         ('Binding affinity', 'How tightly a ligand binds. Boltz-2 can also predict it; we do not use this output.', AMBER_T, AMBER)]
for i, (h_, t_, tint, bar) in enumerate(cards):
    x = X0 + i * (3.85 + 0.27)
    K.rect(s, x, 3.1, 3.85, 2.5, fill=tint, name='CCard%d' % i)
    K.rect(s, x, 3.1, 3.85, 0.05, fill=bar, name='CCardBar%d' % i)
    K.tb(s, x + 0.15, 3.22, 3.55, 2.3, [P(h_, size=17, b=True, color=bar, after=0.06), P(t_, size=15)], scale=False, name='CCardText%d' % i)
K.callout(s, None, '', ['We ask Boltz-2 where ', B('small probe fragments would sit on each kinase'), '; the labelled ligands are never given to it.'], kind='green')
K.notes(s, 'Co-folding = dự đoán cùng lúc cấu trúc của protein và của phân tử nhỏ (ligand) gắn vào nó. Ligand là phân tử nhỏ gắn vào protein; thuốc là ligand, ADP cũng vậy '
           '(ADP là phân tử còn lại khi ATP nhả một nhóm phosphate). Boltz-2 còn dự đoán ái lực gắn (độ chặt của liên kết), nhưng bài không dùng đầu ra này. '
           'Mình dùng Boltz-2 để xem các mảnh ligand nhỏ thăm dò nằm ở đâu trên mỗi kinase; ligand của cấu trúc có nhãn không bao giờ được đưa vào.')

# ---------------------------------------------------------------- Boltz-2 example (CDK2 pilot)
s = slide_('Example: Boltz-2 on one kinase, CDK2', subtitle='Measured in a pilot run on the server: 298 residues, single sequence, no alignment')
K.rect(s, X0, 1.6, 5.3, 3.0, fill=BLUE_T, name='InCard')
K.tb(s, X0 + 0.18, 1.72, 4.95, 2.8, [
    P('Input', size=19, b=True, color=NAVY, after=0.06),
    P('protein A: CDK2, 298 residues', size=16, after=0.03),
    P('%s' % 'MENFQKVEKIGEGTYGVVYKARNK...', size=14, color=MUTED, i=True, after=0.08),
    P('Run 1: the protein alone (apo: without a ligand)', size=16, bullet=True, after=0.04),
    P('Run 2: the protein with ADP and indole, an illustrative fragment', size=16, bullet=True)], scale=False, name='InText')
K.arrow(s, X0 + 5.35, 3.1, X0 + 5.8, 3.1)
K.box(s, X0 + 5.85, 2.4, 1.45, 1.4, [P('Boltz-2', size=16, b=True, color=NAVY)], name='ExModel')
K.arrow(s, X0 + 7.35, 3.1, X0 + 7.8, 3.1)
K.rect(s, X0 + 7.85, 1.6, 4.24, 3.0, fill=GREEN_T, name='OutCard')
K.tb(s, X0 + 8.0, 1.72, 3.95, 2.8, [
    P('Output', size=19, b=True, color=GREEN, after=0.06),
    P('structure files, one for each sample', size=16, bullet=True, after=0.04),
    P('confidence scores', size=16, bullet=True, after=0.04),
    P('s and z (run 1, on request)', size=16, bullet=True)], scale=False, name='OutText')
K.callout(s, None, '', ['One protein in, ', B('numbers and structures out'), ': the 298 residues of CDK2 give s with 298 rows and z with 298 × 298 cells.'], kind='blue')
K.notes(s, 'Ví dụ thật từ lần chạy thử (experiments/m3_notes.md): CDK2 (P24941, 298 residue), msa: empty (chuỗi đơn), GPU RTX 4060 Ti 16 GB. Lần 1 chỉ protein (apo, 1 mẫu, --write_embeddings): 115,0 giây, '
           'đỉnh GPU 3.766 MiB, ra s (1, 298, 384) và z (1, 298, 298, 128), pLDDT trung bình 0,911, pTM 0,943. Lần 2 protein + ADP + indole (mảnh minh hoạ, không phải mảnh được chọn), 10 mẫu: 164,0 giây, '
           'đỉnh 4.710 MiB, ipTM 0,92 và 0,89 cho hai mẫu đầu. pLDDT là độ tin cậy cấu trúc ở từng residue (0 đến 1); pTM và ipTM là độ tin cậy của cả cấu trúc và của vị trí ligand so với protein.')

# ---------------------------------------------------------------- Boltz-2 intro 3: s and z
s = slide_('What Boltz-2 holds inside: s and z', subtitle='Schematic for a protein of five residues; a vector is a list of numbers')
K.tb(s, X0, 1.4, 5.4, 0.7, [P('s: one list of 384 numbers for each residue', size=16, b=True, color=NAVY)], scale=False, name='SHead')
for r_ in range(5):
    y = 2.05 + r_ * 0.52
    K.rect(s, X0, y, 0.7, 0.42, fill=BLUE_T, line_color=NAVY, name='SRes%d' % r_)
    K.tb(s, X0, y, 0.7, 0.42, [P('R%d' % (r_ + 1), size=12.5, b=True, color=NAVY, align='c')], scale=False, anchor='m', name='SResT%d' % r_,
         check=False, ok_overlap=True)
    K.rect(s, X0 + 0.85, y, 4.2, 0.42, fill=AMBER_T, line_color=AMBER, name='SBar%d' % r_)
    K.tb(s, X0 + 0.85, y, 4.2, 0.42, [P('384 numbers', size=12.5, color=AMBER, align='c')], scale=False, anchor='m', name='SBarT%d' % r_,
         check=False, ok_overlap=True)
K.tb(s, X0, 4.75, 5.4, 1.3, [P('What the model has worked out about that residue, given the whole sequence around it.', size=14)], scale=False, name='SCap')
gx, gy, cs_ = 7.35, 2.05, 0.62
K.tb(s, 6.75, 1.4, 6.0, 0.7, [P('z: one list of 128 numbers for each pair of residues', size=16, b=True, color=NAVY)], scale=False, name='ZHead')
for r_ in range(5):
    K.tb(s, gx - 0.5, gy + r_ * cs_, 0.45, cs_, [P('R%d' % (r_ + 1), size=12, b=True, color=NAVY, align='r')], scale=False, anchor='m',
         name='ZRow%d' % r_, check=False, ok_overlap=True)
    K.tb(s, gx + r_ * cs_, gy - 0.4, cs_, 0.38, [P('R%d' % (r_ + 1), size=12, b=True, color=NAVY, align='c')], scale=False, anchor='m',
         name='ZCol%d' % r_, check=False, ok_overlap=True)
    for c_ in range(5):
        hot = (r_ == 1 and c_ == 3)
        K.rect(s, gx + c_ * cs_, gy + r_ * cs_, cs_, cs_, fill=AMBER_T if hot else 'FFFFFF', line_color=AMBER if hot else GREY_L,
               name='ZCell%d%d' % (r_, c_))
K.tb(s, gx + 3 * cs_, gy + 1 * cs_ + 0.03, cs_, cs_ - 0.06, [P('128', size=11, color=AMBER, align='c', b=True)], scale=False, anchor='m',
     name='ZHot', check=False, ok_overlap=True)
K.tb(s, 6.75, 5.2, 6.0, 0.9, [P('Highlighted: the list for the pair (R2, R4). What the model has worked out about how two residues relate, for example '
                                  'whether they are close in the 3D shape.', size=13.5)], scale=False, name='ZCap')
K.callout(s, None, 'Where they come from', ['s and z are the output of the ', B('Pairformer'), ', the central block of Boltz-2: it updates s and z together over several passes (recycling), and we read them at its end.'], kind='blue')
K.notes(s, 'Có: s và z chính là đầu ra của Pairformer, khối trung tâm của Boltz-2 (đọc từ mã boltz2.py: forward trả về s và z sau thân Pairformer và sau các vòng recycle). Bên trong Boltz-2 có hai thứ mình đọc: s là biểu diễn đơn, mỗi residue một danh sách 384 số (vector là danh sách số); z là biểu diễn cặp, mỗi cặp residue một danh sách 128 số. '
           'Hình là sơ đồ cho protein 5 residue: s có 5 hàng, z có bảng 5×5. s mô tả điều mô hình hiểu về từng residue trong ngữ cảnh cả chuỗi; z mô tả điều mô hình hiểu về quan hệ giữa hai residue '
           '(ví dụ chúng có gần nhau trong hình 3D không). Kích thước 384 và 128 đã đọc từ lần chạy Boltz-2 trên CDK2 (298 residue).')

# ---------------------------------------------------------------- Boltz-2 intro 4: from z to numbers per residue
s = slide_('From the table z to numbers for each residue', subtitle='Schematic for a protein of five residues; residue R3 as the example')
gx, gy, cs_ = 1.25, 1.95, 0.72
for r_ in range(5):
    K.tb(s, gx - 0.5, gy + r_ * cs_, 0.45, cs_, [P('R%d' % (r_ + 1), size=12.5, b=True, color=NAVY, align='r')], scale=False, anchor='m',
         name='YRow%d' % r_, check=False, ok_overlap=True)
    K.tb(s, gx + r_ * cs_, gy - 0.4, cs_, 0.38, [P('R%d' % (r_ + 1), size=12.5, b=True, color=NAVY, align='c')], scale=False, anchor='m',
         name='YCol%d' % r_, check=False, ok_overlap=True)
    for c_ in range(5):
        if r_ == 2 and c_ == 2:
            fillc, linec = NAVY, NAVY
        elif r_ == 2:
            fillc, linec = AMBER_T, AMBER
        elif c_ == 2:
            fillc, linec = GREEN_T, GREEN
        else:
            fillc, linec = 'FFFFFF', GREY_L
        K.rect(s, gx + c_ * cs_, gy + r_ * cs_, cs_, cs_, fill=fillc, line_color=linec, name='YCell%d%d' % (r_, c_))
rows = [['For residue R3', 'Taken from z', 'Numbers'],
        ['Mean of its row', 'average of the 5 lists in row R3', '128'],
        ['Mean of its column', 'average of the 5 lists in column R3', '128'],
        ['Diagonal entry', 'the list of the pair (R3, R3)', '128'],
        ['Summary of z', 'the three lists joined', '384']]
K.table(s, 5.35, 1.6, [2.3, 3.4, 1.55], rows, size=13, aligns=['l', 'l', 'r'], bold_first_col=True, name='ZSumTable', row_pad=0.1,
        bold_rows=(4,))
K.tb(s, 5.35, 4.1, 7.35, 1.4, [
    P('Group S for residue R3 = the 384 numbers of s plus the 384 numbers of this summary: 768 numbers.', size=14.5, bullet=True, after=0.08),
    P('Orange: the row of R3; green: its column; dark blue: the diagonal entry.', size=13, color=MUTED, i=True, bullet=True)],
     scale=False, name='ZSumText')
K.callout(s, None, '', ['Every residue gets its own ', B('fixed-length list of numbers'), ', whatever the length of the protein.'], kind='green')
K.notes(s, 'Bảng z có một danh sách 128 số cho mỗi cặp residue nên kích thước phụ thuộc độ dài protein. Để mỗi residue có một danh sách độ dài cố định, với residue i mình lấy trung bình hàng i '
           '(128 số), trung bình cột i (128 số) và phần tử đường chéo (i, i) (128 số), ghép lại thành 384 số. Nhóm S của residue i gồm 384 số của s cộng 384 số tóm tắt này, tổng 768 số. '
           'Đây là cách tóm tắt mặc định trong thiết kế; SVD là cách khác chưa dùng.')

# ---------------------------------------------------------------- Boltz-2 intro 5: how we use it
s = slide_('How we use Boltz-2: read its numbers, never train it')
cards = [('What we read from it', 'The numbers s and z (group S), the structure it predicts without a ligand (group G), and the structures it '
                                  'predicts with probe fragments (group Q).', GREEN_T, GREEN),
         ('What we do not do', 'Train or fine-tune it, use its affinity output, or give it any ligand of the labelled structures.', AMBER_T, AMBER),
         ('Frozen', 'Its weights never change: it is run once per protein and its numbers are stored. The small head reads them next to the ESM-2 '
                    'embedding of the same residue.', BLUE_T, NAVY)]
for i, (h_, t_, tint, bar) in enumerate(cards):
    x = X0 + i * (3.85 + 0.27)
    K.rect(s, x, 1.4, 3.85, 3.9, fill=tint, name='UCard%d' % i)
    K.rect(s, x, 1.4, 3.85, 0.05, fill=bar, name='UCardBar%d' % i)
    K.tb(s, x + 0.15, 1.52, 3.55, 3.7, [P(h_, size=18, b=True, color=bar, after=0.08), P(t_, size=16)], scale=False, name='UCardText%d' % i)
K.callout(s, None, '', [B('Boltz-2 and ESM-2 never see each other'), ': each reads the sequence once; their numbers meet at each residue, in the small head.'],
          kind='blue')
K.notes(s, 'Cách dùng Boltz-2: chỉ đọc số. Đọc s và z (nhóm S), cấu trúc dự đoán không ligand (nhóm G), cấu trúc dự đoán khi có mảnh ligand thăm dò (nhóm Q). Không huấn luyện hay tinh chỉnh, '
           'không dùng đầu ra ái lực, không đưa ligand của cấu trúc có nhãn vào. "Đóng băng" nghĩa là trọng số không đổi; chạy một lần mỗi protein và lưu số. '
           'ESM-2 và Boltz-2 không thấy nhau; số của chúng gặp nhau ở từng residue trong đầu nhỏ.')

# ---------------------------------------------------------------- framework
s = slide_('Framework: frozen extractors and a small trained head')
cols = [('1  Extract once per protein', 'Frozen', AMBER_T, AMBER,
         ['ESM-2 650M reads the sequence: E, 1,280 numbers per residue',
          'Boltz-2 without a ligand: S (768 numbers per residue) and G (a few geometry numbers per residue)',
          'Boltz-2 with probe fragments, alone and with ADP: Q (4 numbers per residue)',
          'One file per protein is stored, so nothing is computed twice']),
        ('2  Train the head per fold', 'Trained', BLUE_T, NAVY,
         ['Input of each residue: E, plus the groups that the model uses',
          'A small head, from 86,337 parameters (ESM2) upward',
          'Weighted cross-entropy; early stopping on the validation clusters',
          'Five folds, one seed; seconds per fold on the stored features']),
        ('3  Score the test proteins', 'Out of fold', GREEN_T, GREEN,
         ['The trained head scores every residue of the test proteins of its fold',
          'Every protein is scored once, by a model that did not see its cluster',
          'The scores of the five fold models are pooled for the measures'])]
cw_, cg_ = 3.7, 0.495
for i, (h_, tag_, tint, bar, items) in enumerate(cols):
    x = X0 + i * (cw_ + cg_)
    K.rect(s, x, 1.35, cw_, 4.3, fill=tint, name='FCol%d' % i)
    K.rect(s, x, 1.35, cw_, 0.05, fill=bar, name='FBar%d' % i)
    K.tb(s, x + 0.15, 1.45, cw_ - 0.3, 0.45, [P(h_, size=17, b=True, color=bar)], scale=False, name='FHead%d' % i)
    K.tb(s, x + 0.15, 1.95, cw_ - 0.3, 3.2, [P(t_, size=14, bullet=True, after=0.1) for t_ in items], scale=False, name='FItems%d' % i)
    K.tb(s, x + 0.15, 5.2, cw_ - 0.3, 0.35, [P(tag_, size=12.5, b=True, color=bar)], scale=False, name='FTag%d' % i, check=False)
    if i < 2:
        K.arrow(s, x + cw_ + 0.04, 3.5, x + cw_ + cg_ - 0.04, 3.5)
K.callout(s, None, '', ['Only stage 2 learns; ', B('the two large models are used as they are'), ' and stay frozen.'], kind='green')
K.notes(s, 'Khung của mô hình, ba giai đoạn: (1) trích đặc trưng một lần cho mỗi protein và lưu một file mỗi protein; ESM-2 cho E, Boltz-2 không ligand cho S và G, '
           'Boltz-2 với mảnh ligand cho Q; (2) huấn luyện đầu nhỏ theo fold trên đặc trưng đã lưu; (3) chấm các protein test của fold đó. '
           'Giai đoạn 1 đã chạy cho ESM-2; phần Boltz-2 mới ở mức thiết kế. Đầu nhỏ có 86.337 tham số ở ESM2; số tham số của các mô hình có nhóm Boltz-2 ghi ở slide sau.')

# ---------------------------------------------------------------- the three groups (key slide)
s = slide_('What the Boltz-2 groups add: S, G and Q')
K.box(s, X0, 3.0, 1.9, 1.2, [P('Kinase sequence', size=14, b=True, color=NAVY), P('one UniProt chain', size=11.5, color=MUTED)], name='SeqBox')
rowsB = [('E: ESM-2, frozen', '1,280 numbers per residue (already in ESM2)', 'FFFFFF', NAVY),
         ('S: numbers inside Boltz-2', 'output: 768 numbers per residue = s (384) + summary of the pair table z (384); run without a ligand', AMBER_T, AMBER),
         ('G: structure predicted by Boltz-2', 'output: a few geometry numbers per residue (list not fixed): confidence, neighbours, solvent exposure, distance to ATP-pocket anchors; same run as S', AMBER_T, AMBER),
         ('Q: Boltz-2 with probe fragments', 'output: 4 numbers per residue = mean and maximum over three fragments, for the fragment alone and with ADP in the ATP pocket', AMBER_T, AMBER)]
bx, bw_, bh_ = 3.55, 5.6, 1.05
ys = [1.35, 2.65, 3.95, 5.25]
busL, busR = 3.05, 9.75
K.rect(s, busL - 0.01, ys[0] + bh_ / 2, 0.02, ys[-1] - ys[0], fill=MUTED, name='BusL')
K.rect(s, busR - 0.01, ys[0] + bh_ / 2, 0.02, ys[-1] - ys[0], fill=MUTED, name='BusR')
K.arrow(s, X0 + 1.95, 3.6, busL, 3.6, color=MUTED, weight=1.2)
for (a_, b_, fillc, linec), y in zip(rowsB, ys):
    K.box(s, bx, y, bw_, bh_, [P(a_, size=14, b=True, color=linec, align='l'), P(b_, size=11.5, color=INK, align='l')], fill=fillc,
          line_color=linec, align='l', name='Grp' + a_[:1])
    K.arrow(s, busL, y + bh_ / 2, bx - 0.05, y + bh_ / 2, color=MUTED, weight=1.2)
    K.line(s, bx + bw_ + 0.05, y + bh_ / 2, busR - bx - bw_ - 0.05, color=MUTED, weight=1.2)
K.arrow(s, busR, 3.6, 10.25, 3.6, color=MUTED, weight=1.2)
K.box(s, 10.3, 3.0, 2.4, 1.2, [P('Small trained head', size=14, b=True, color=NAVY), P('score of each residue', size=11.5, color=MUTED)], name='HeadBox')
K.tb(s, X0, 6.4, 12.0, 0.62, [P('S and G come from the same Boltz-2 run without a ligand. Orange boxes are the information added by the experiments; all of it is computed once, frozen, and uses no label.', size=12.5,
                                i=True, color=MUTED)], scale=False, name='GrpNote')
K.notes(s, 'Đây là slide chính về điểm khác biệt của các thí nghiệm sắp chạy. E là embedding ESM-2 đã có trong ESM2. S: biểu diễn đơn s của Boltz-2 (384 số mỗi residue) và tóm tắt '
           'của biểu diễn cặp z (128 số mỗi cặp): với residue i lấy trung bình hàng i, trung bình cột i và phần tử đường chéo, ghép thành 384 số; kích thước 384 và 128 đã đọc từ lần chạy '
           'trên CDK2 (298 residue, số token bằng số residue). G: hình học của cấu trúc apo Boltz-2 dựng không ligand (độ tin cậy pLDDT, số hàng xóm, độ lộ dung môi, khoảng cách tới điểm '
           'neo của khe ATP tìm bằng mẫu chuỗi, vị trí tương đối); danh sách G cuối cùng chưa chốt (slot M2). Q: tần suất chạm của mảnh ligand thăm dò. Tất cả đóng băng, tính một lần, '
           'không dùng nhãn, không dùng ligand hay toạ độ của cấu trúc có nhãn.')

# ---------------------------------------------------------------- Group Q purpose
s = slide_('Group Q: why probe a kinase with small fragments')
steps = [('1  Place a fragment', 'A fragment is a small piece of a drug-like molecule. Boltz-2 places it on the kinase, where it fits best.'),
         ('2  Block the ATP pocket', 'Alone, a fragment tends to sit in the ATP pocket. With ADP already in that pocket, it is pushed to other places. '
                                      'CAFE reports 11.7% of samples outside the ATP pocket without ADP and 85.0% with it.'),
         ('3  Count the landings', 'For each residue, count how often a fragment lands next to it, alone and with ADP, and summarise over the fragments: four numbers per residue (next slide).')]
for i, (h_, t_) in enumerate(steps):
    x = X0 + i * (3.85 + 0.27)
    K.rect(s, x, 1.4, 3.85, 2.6, fill=BLUE_T if i != 1 else AMBER_T, name='PCard%d' % i)
    K.rect(s, x, 1.4, 3.85, 0.05, fill=NAVY if i != 1 else AMBER, name='PBarQ%d' % i)
    K.tb(s, x + 0.15, 1.52, 3.55, 2.45, [P(h_, size=17, b=True, color=NAVY if i != 1 else AMBER, after=0.07), P(t_, size=15)], scale=False,
         name='PTextQ%d' % i)
    if i < 2:
        K.arrow(s, x + 3.88, 2.7, x + 4.1, 2.7)
K.tb(s, X0, 4.25, 12.0, 1.7, [
    P('Why we do it: our labels mark residues next to ligands that sit outside the ATP pocket. Fragments that keep landing outside the ATP pocket give each '
      'residue numbers about such places, which the small head can read next to the ESM-2 embedding.', size=15.5, bullet=True, after=0.1),
    P('The probes are not the labelled ligands: the same small fragments are used for every kinase.', size=15.5, bullet=True)], scale=False, name='QWhy')
K.callout(s, None, '', ['Whether these numbers help the ranking is ', B('what the model ESM2+Q measures'), '; nothing is assumed in advance.'], kind='amber')
K.notes(s, 'Mục đích nhóm Q cho người nghe lần đầu. Mảnh ligand (fragment) là phần nhỏ của một phân tử giống thuốc; Boltz-2 đặt mảnh lên kinase. Không chặn gì thì mảnh hay nằm trong khe ATP; '
           'khi ADP đã chiếm khe ATP, mảnh bị đẩy sang chỗ khác (CAFE báo khoảng 11,7% mẫu nằm ngoài khe ATP khi không chặn và 85,0% khi có ADP; số này lấy từ toàn văn CAFE đã đọc trước đó, '
           'không nằm trong manuscript). Với mỗi residue đếm tần suất mảnh rơi cạnh nó: một số mỗi residue. Mục đích: nhãn của mình là residue cạnh ligand ở ngoài khe ATP, nên các số này nói về những chỗ như vậy '
           'và đầu nhỏ có thể đọc chúng cạnh embedding ESM-2. Số này có giúp xếp hạng hay không là điều mô hình ESM2+Q đo, không đoán trước.')

# ---------------------------------------------------------------- group Q
s = slide_('Group Q: how the contact frequencies are computed', subtitle='Made-up numbers in the table, for illustration only')
K.tb(s, X0, 1.5, 5.6, 4.0, [
    P('For each of three fragments, Boltz-2 builds the kinase together with the fragment in two conditions: the fragment alone, and with ADP '
      '(the molecule left when ATP gives up a phosphate) placed first in the ATP pocket. Three structure samples are drawn for each.', size=13.5, bullet=True, after=0.08),
    P('Frequency of a residue = the share of the three samples in which a heavy atom of the residue lies within 4.0 Å of a heavy atom of the fragment.',
      size=13.5, bullet=True, after=0.08),
    P('Over the three fragments the frequencies are summarised by their mean and their maximum: four numbers per residue.', size=13.5,
      bullet=True, after=0.08),
    P('The idea of blocking the ATP pocket to divert a fragment to other sites follows CAFE.', size=13.5, bullet=True)], scale=False, name='QSteps')
ex = {'A': (3, 2), 'B': (1, 0), 'C': (0, 1)}      # fragment: contacts in 3 samples (alone, with ADP) for one made-up residue
def freq(k): return k / 3.0
alone = [freq(v[0]) for v in ex.values()]
adp = [freq(v[1]) for v in ex.values()]
rows = [['Made-up residue', 'Fragment alone', 'With ADP']]
for (k, v) in ex.items():
    rows.append(['Fragment %s' % k, '%d of 3 samples: %.2f' % (v[0], freq(v[0])), '%d of 3 samples: %.2f' % (v[1], freq(v[1]))])
rows.append(['Mean over fragments', '%.2f' % (sum(alone) / 3), '%.2f' % (sum(adp) / 3)])
rows.append(['Maximum over fragments', '%.2f' % max(alone), '%.2f' % max(adp)])
K.table(s, 6.5, 1.5, [2.4, 2.0, 1.8], rows, size=12.5, aligns=['l', 'r', 'r'], bold_first_col=True, name='QExample', row_pad=0.1,
        bold_rows=(4, 5))
q_vec = (sum(alone) / 3, max(alone), sum(adp) / 3, max(adp))
K.tb(s, 6.5, 4.05, 6.2, 1.75, [
    P('The four numbers of this residue: q = (%.2f, %.2f, %.2f, %.2f)' % q_vec, size=14.5, b=True, color=NAVY, after=0.06),
    P('Four = two conditions (fragment alone, with ADP) × two summaries (mean, maximum).', size=13.5, after=0.05),
    P('The mean says how often the fragments land next to the residue on average; the maximum says whether any one fragment lands there often.',
      size=13.5, color=MUTED, i=True)], scale=False, name='QFour')
K.callout(s, None, '', ['Kept out so the answer cannot leak: ', B('the fragments are the same for every protein'),
                         ', are not cut from any labelled ligand, are not chosen by Boltz-2 confidence, and no constraint uses labelled residues.'],
          kind='amber')
K.notes(s, 'Nhóm Q: mỗi protein chạy Boltz-2 cùng mỗi mảnh ở hai điều kiện (mảnh một mình; ADP chặn khe ATP trước), ba mẫu cấu trúc mỗi điều kiện. Tần suất = tỉ lệ mẫu (trong 3) mà nguyên tử nặng '
           'của residue cách nguyên tử nặng của mảnh trong 4,0 Å. Gộp qua ba mảnh bằng trung bình và lớn nhất → bốn số mỗi residue. Bảng ví dụ dùng số bịa để minh hoạ cách tính, '
           'trung bình và lớn nhất được tính trong script. Danh sách mảnh, nguồn MSA, các thiết lập Boltz-2 chưa chốt (slot M1, M2). Ý chặn khe ATP theo CAFE (Purnomo, Sun, Head-Gordon).')

# ---------------------------------------------------------------- how groups enter the head
s = slide_('How the groups are added to give the score of a residue', subtitle='Data flow for one residue i; every row ends in 64 numbers')
rows_ = [('E  ESM-2 embedding', '1,280 numbers', 'Linear to 64, LayerNorm', 'e_i: 64 numbers', BLUE_T, NAVY),
         ('S, part 1: single representation s', 's_i: 384 numbers', 'Linear to 32, LayerNorm, lift to 64', '64 numbers × gate g_1', AMBER_T, AMBER),
         ('S, part 2: summary of z', '384 numbers: from the pair table', 'Linear to 32, LayerNorm, lift to 64', '64 numbers × gate g_2', AMBER_T, AMBER),
         ('G  geometry', 'G features of residue i', 'Linear to 64', '64 numbers', AMBER_T, AMBER),
         ('Q  probe-fragment contacts', 'q_i: 4 numbers', 'Linear 4 to 64', '64 numbers', AMBER_T, AMBER)]
ys = [1.4, 2.2, 3.0, 3.8, 4.6]
bh = 0.62
for (name_, inp, mp, outv, fillc, linec), y in zip(rows_, ys):
    K.box(s, X0, y, 2.9, bh, [P(name_, size=12, b=True, color=linec, align='l'), P(inp, size=11, color=INK, align='l')], fill=fillc,
          line_color=linec, align='l', name='In' + name_[:1] + str(y))
    K.arrow(s, X0 + 2.93, y + bh / 2, X0 + 3.2, y + bh / 2, color=MUTED, weight=1.2)
    K.box(s, X0 + 3.23, y, 2.75, bh, [P(mp, size=12, color=INK)], fill='FFFFFF', line_color=GREY_L, name='Map' + name_[:1] + str(y))
    K.arrow(s, X0 + 6.01, y + bh / 2, X0 + 6.28, y + bh / 2, color=MUTED, weight=1.2)
    K.box(s, X0 + 6.31, y, 1.85, bh, [P(outv, size=12, b=True, color=linec)], fill=fillc, line_color=linec, name='Vec' + name_[:1] + str(y))
    K.line(s, X0 + 8.19, y + bh / 2, 0.45, color=MUTED, weight=1.2)
busx = X0 + 8.64
K.rect(s, busx - 0.01, ys[0] + bh / 2, 0.02, ys[-1] - ys[0], fill=MUTED, name='Bus')
midy = (ys[0] + ys[-1]) / 2 + bh / 2
K.arrow(s, busx, midy, 9.65, midy, color=MUTED, weight=1.4)
K.box(s, 9.7, midy - 0.35, 3.0, 0.7, [P('Add the rows: h_i', size=14, b=True, color=NAVY), P('64 numbers', size=11.5, color=MUTED)], name='AddBox')
K.arrow(s, 11.2, midy + 0.37, 11.2, midy + 0.75)
K.box(s, 9.7, midy + 0.78, 3.0, 0.7, [P('Head', size=14, b=True, color=NAVY), P('Linear 64 to 64, GELU, Linear 64 to 1', size=11.5, color=MUTED)],
      name='HeadBox2')
K.arrow(s, 11.2, midy + 1.5, 11.2, midy + 1.88)
K.box(s, 9.7, midy + 1.91, 3.0, 0.75, [P('Sigmoid: score of residue i', size=13.5, b=True, color=GREEN), P('one number from 0 to 1', size=11.5, color=MUTED)],
      fill=GREEN_T, line_color=GREEN, name='ScoreBox')
K.tb(s, X0, 5.3, 8.9, 1.15, [
    P('What "× gate" means: all 64 numbers of the row are multiplied by one number g between 0 and 1; near 0 the row is turned down, near 1 it is kept. '
      'Each residue gets its own g, computed from e_i and the two S rows after they are cut to 32 numbers each.', size=12.5, after=0.06),
    P('Why 64 numbers: rows can only be added if they have the same length, and 64 is the length of the E row. G and Q have no gate; they are added as they are.',
      size=12.5)], scale=False, name='RowsOn')
K.callout(s, None, '', ['Every group is first turned into ', B('64 numbers'), ', so the groups can simply be added; the head then reads one vector per residue.'],
          kind='blue')
K.notes(s, 'Sơ đồ luồng cho một residue i (phương trình 6 của manuscript). Hàng E: embedding ESM-2 (1.280 số) qua Linear xuống 64 và LayerNorm thành e_i. Hai hàng S: biểu diễn đơn s_i (384 số) và tóm tắt '
           'của bảng cặp z (384 số), mỗi hàng qua Linear xuống 32, LayerNorm, rồi nâng lên 64 và nhân với một cổng (g_1, g_2: hai số từ 0 đến 1 tính cho từng residue từ e và hai hàng S). '
           'Hàng G: các đặc trưng hình học qua một Linear tới 64. Hàng Q: 4 số tiếp xúc qua Linear 4→64. Mọi hàng đều ra 64 số nên cộng được thành h_i; rồi đầu (Linear 64→64, GELU, Linear 64→1) và sigmoid '
           'cho điểm của residue. Số tham số thêm so với ESM2 (86.337): ESM2+S 115.587 (thêm 29.250); ESM2+Q 86.657 (thêm 320); ESM2+G và ESM2+SGQ chưa đếm vì danh sách G chưa chốt '
           '(bảng ma trận mô hình có cột tham số). Protein không có đặc trưng Boltz-2 nhận cờ và các hàng Boltz-2 bằng 0. Đây là thiết kế; chưa có code cho các nhánh này.')

# ---------------------------------------------------------------- declared comparisons
s = slide_('Four comparisons declared in advance')
rows = [['Id', 'Compared', 'What it asks', 'Serves'],
        ['C1', 'ESM2+SGQ against ESM2', 'Does adding all three Boltz-2 groups change the ranking?', 'Question 2'],
        ['C2', 'ESM2+S against ESM2', 'Does group S alone change the ranking?', 'Question 2'],
        ['C3', 'ESM2+G against ESM2', 'Does group G alone change the ranking?', 'Question 2'],
        ['C4', 'ESM2+Q against ESM2', 'Does group Q alone change the ranking?', 'Question 2']]
K.table(s, X0, 1.35, [0.7, 3.5, 6.0, 1.89], rows, size=13.5, aligns=['l', 'l', 'l', 'l'], bold_first_col=True, name='CompTable', row_pad=0.13)
K.tb(s, X0, 4.0, 12.0, 0.9, [
    P('Reported first, in this order; models are compared by placing their scores side by side. Every other comparison is exploratory.',
      size=13.5, after=0.06),
    P('Question 1 has no declared comparison: it is answered by the scores of ESM2 next to the random level of each measure.', size=13.5)],
     scale=False, name='CompNotes')
K.callout(s, None, '', ['No test and no interval: ', B('four comparisons, no adjustment for their number'), ', because nothing is tested.'], kind='amber')
K.notes(s, 'Bốn so sánh khai báo (manuscript, mục Scores and declared comparisons): C1 ESM2+SGQ so với ESM2; C2 đến C4 từng nhóm S, G, Q so với ESM2. Câu hỏi 1 không có so sánh khai báo, '
           'trả lời bằng điểm của ESM2 cạnh mức ngẫu nhiên. Các điều khiển nhiễu, xáo, tắt không có trong bài. Không khoảng tin cậy, không kiểm định, nên không hiệu chỉnh theo số so sánh.')


# ---------------------------------------------------------------- model matrix
s = slide_('Model matrix: what each model adds')
rows = [['Model', 'ESM-2', 'S', 'G', 'Q', 'Parameters', 'What it adds', 'Status'],
        ['ESM2', 'yes', '–', '–', '–', '86,337', 'sequence context from the frozen language model', 'measured'],
        ['ESM2+S', 'yes', 'yes', '–', '–', '115,587', 'Boltz-2 single and pair summaries, no ligand', 'not run'],
        ['ESM2+G', 'yes', '–', 'yes', '–', 'to be counted', 'geometry of the predicted apo structure', 'not run'],
        ['ESM2+Q', 'yes', '–', '–', 'yes', '86,657', 'probe-fragment contact frequencies', 'not run'],
        ['ESM2+SGQ', 'yes', 'yes', 'yes', 'yes', 'to be counted', 'all three groups together', 'not run']]
K.table(s, X0, 1.35, [1.9, 0.85, 0.6, 0.6, 0.6, 1.45, 4.3, 1.79], rows, size=12.5, aligns=['l', 'c', 'c', 'c', 'c', 'r', 'l', 'l'],
        bold_first_col=True, name='MatrixTable', row_pad=0.12)
K.tb(s, X0, 4.7, 12.0, 0.6, [P('Input of every model with ESM-2: the frozen embedding, 1,280 numbers per residue; the head and the training recipe are the same, '
                               'so the models differ only in the groups that are switched on.', size=13.5)], scale=False, name='MatrixNote')
K.callout(s, None, '', ['Each model adds ', B('Boltz-2 numbers to ESM2'), ': one group at a time (C2 to C4), then all three (C1).'],
          kind='green')
K.notes(s, 'Ma trận mô hình dùng tên của manuscript (tên làm việc trong file dự án: Main-noSGQ, Main-noGQ, Main-noSQ, Main-noSG, Main). ESM2 đã đo trong E0; '
           'bốn mô hình có Boltz-2 chưa chạy. Số tham số của ESM2+G và ESM2+SGQ phụ thuộc danh sách G chưa chốt. Không có điều khiển nhiễu hay xáo trong bài; '
           'đây là giới hạn: chênh lệch có thể đến từ đầu vào và tham số thêm, không nhất thiết từ thông tin của nhóm.')

# ---------------------------------------------------------------- measures
s = slide_('Measures: what is averaged and what is counted')
rows = [['Measure', 'Averaged or pooled over', 'What it summarises'],
        ['Macro AUPR over proteins', 'the 117 proteins', 'average precision of the residues of one protein, then the mean over proteins'],
        ['Macro AUPR over clusters', 'the 81 clusters', 'mean over the proteins of a cluster, then the mean over clusters'],
        ['Micro AUPR', 'all 90,570 residues pooled', 'average precision of the pooled residues; dominated by long proteins'],
        ['AUROC', 'all residues pooled', 'chance that a positive residue scores above a negative one; ties get their average rank'],
        ['Micro AUPR inside each fold, and without fold 0', 'the residues of one fold, or of folds 1 to 4',
         'the pooled scores come from five fold models whose scales may differ']]
K.table(s, X0, 1.35, [3.4, 3.2, 5.49], rows, size=13, aligns=['l', 'l', 'l'], bold_first_col=True, name='MeasureTable', row_pad=0.11)
K.tb(s, X0, 4.95, 12.0, 0.7, [P('Average precision: the step-form area under the precision-recall curve, as in scikit-learn, with tied scores treated as one threshold. '
                                'All measures are threshold-free: no cut-off on the score is chosen.', size=13, color=MUTED, i=True)],
     scale=False, name='MeasureNote')
K.callout(s, None, '', ['The unit is ', B('one residue'), ': a score is right for one residue and can be wrong for another in the same protein.'],
          kind='blue')
K.notes(s, 'Định nghĩa các thước đo (đọc từ tools/report_metrics.py). Macro theo protein: trung bình AP của 117 protein; macro theo cụm: trung bình trong cụm rồi giữa 81 cụm; '
           'micro: gộp 90.570 residue; AUROC gộp, hạng trung bình cho điểm bằng nhau. Micro gộp điểm của năm mô hình fold nên có thêm micro theo từng fold và micro bỏ fold 0. '
           'Mức ngẫu nhiên của từng thước sẽ nêu một lần ở đầu mục Results.')

# ---------------------------------------------------------------- worked example
scores = [0.92, 0.85, 0.71, 0.64, 0.52, 0.40, 0.31, 0.12]
labels = [0, 1, 0, 1, 0, 0, 0, 0]
P_ = sum(labels)
tp = 0
ap = 0.0
for rank, y in enumerate(labels, 1):
    if y:
        tp += 1
        ap += tp / rank
ap /= P_
pairs = [(i, j) for i in range(8) if labels[i] for j in range(8) if not labels[j]]
auroc = sum(1.0 for i, j in pairs if scores[i] > scores[j]) / len(pairs)
rand_ap = P_ / 8.0
s = slide_('Worked example of the pooled scores', subtitle='Made-up numbers for eight residues of one protein; the scores below are computed from them')
rows = [['Rank', 'Residue', 'Score', 'Label']] + [[str(i + 1), 'r%d' % (i + 1), '%.2f' % scores[i], 'positive' if labels[i] else 'negative']
                                                   for i in range(8)]
K.table(s, X0, 1.55, [0.8, 1.2, 1.1, 1.4], rows, size=13, aligns=['c', 'c', 'r', 'l'], name='ExTable', row_pad=0.09, bold_rows=(2, 4))
K.tb(s, 5.6, 1.55, 7.1, 3.6, [
    P('Average precision: at each positive residue take the precision of the residues ranked so far, then average. Positives at ranks 2 and 4 give '
      '(1/2 + 2/4) / 2 = %.2f.' % ap, size=13.5, bullet=True, after=0.09),
    P('AUROC: of the %d pairs of one positive and one negative residue, the positive scores higher in %d: %.2f.' % (
        len(pairs), int(round(auroc * len(pairs))), auroc), size=13.5, bullet=True, after=0.09),
    P('The pair (r1, r2) is wrong: the negative r1 scores above the positive r2. The pair (r2, r3) is right. The same model is right for one pair '
      'and wrong for another.', size=13.5, bullet=True, after=0.09),
    P('Chance level of average precision here is the positive rate, 2 / 8 = %.2f.' % rand_ap, size=13.5, bullet=True)], scale=False, name='ExText')
K.callout(s, None, '', ['A pooled score counts ', B('residues, not proteins'), ', so proteins with many residues weigh more; macro scores give every protein '
                                                                                 'or cluster one vote.'], kind='green')
K.notes(s, 'Ví dụ bịa để dạy cách tính, không phải số đo. Tám residue, hai dương ở hạng 2 và 4: AP = (1/2 + 2/4)/2 = 0,50; AUROC = (5 + 4)/12 = 0,75 (r2 thắng 5 trong 6 âm, r4 thắng 4 trong 6). '
           'Mức ngẫu nhiên của AP bằng tỉ lệ dương 2/8 = 0,25. Số trên slide được script tính từ bảng ví dụ.')

# ---------------------------------------------------------------- limits
s = slide_('Limits that the design cannot remove')
rows = [['Limit', 'Where it comes from', 'What it means for reading the scores'],
        ['One seed, no interval, no test', 'Design: one training seed (2026)', 'The spread between training runs is unknown; scores are only placed side by side'],
        ['Relatives across folds', '109 of 117 proteins have a kinase-domain relative in another cluster', 'The folds do not separate kinase families'],
        ['Memorisation', 'Boltz-2 was trained on PDB structures; the labels come from such structures',
         'A gain from its features cannot be separated from memorisation'],
        ['No control for a group', 'No noise or shuffle control is run', 'A difference may come from the added inputs and parameters, not from the information in a group'],
        ['Meaning of the label', 'Any molecule counts, including additives; Allosteric gives 104 of 117 proteins', 'A positive residue is not a proven drug pocket'],
        ['Species', '38 of the 117 proteins are not human', 'Not directly comparable with the human-only studies']]
K.table(s, X0, 1.35, [2.6, 4.5, 4.99], rows, size=12, aligns=['l', 'l', 'l'], bold_first_col=True, name='LimitTable', row_pad=0.09)
K.notes(s, 'Các giới hạn nói một lần ở đây. 109/117 protein còn họ hàng vùng kinase (identity ≥ 0,30 trên đoạn ≥ 150 residue) ở cụm khác; cách chia tách chuỗi đầy đủ, không tách vùng kinase. '
           'Boltz-2 đã huấn luyện trên cấu trúc PDB (xác nhận từ phần dữ liệu của preprint). Điều khiển nhiễu/xáo đã bỏ khỏi bài theo ý tác giả. Nhãn Allosteric tính mọi phân tử nhỏ.')

# ---------------------------------------------------------------- status
s = slide_('What is measured and what is still open')
rows = [['Item', 'Status'],
        ['Labels, clusters, folds', 'Done; counts recomputed from the project files'],
        ['ESM2', 'Run once on the server (one seed, five folds)'],
        ['Boltz-2 groups S, G and Q', 'Not computed'],
        ['Fragment table, Boltz-2 settings, list of G features, rate of switching off Boltz-2 terms', 'Open (slots M1 to M3 of the Methods)'],
        ['Code of the head with the groups (equation 6) and its parameter counts', 'Not written'],
        ['ESM2+S, ESM2+G, ESM2+Q and ESM2+SGQ', 'Not measured']]
K.table(s, X0, 1.35, [7.4, 4.69], rows, size=13.5, aligns=['l', 'l'], bold_first_col=False, name='StatusTable', row_pad=0.13)
K.callout(s, None, '', ['Next: compute the three Boltz-2 groups, then train the four models with the ', B('same head and recipe as ESM2'), '.'], kind='green')
K.notes(s, 'Trạng thái: nhãn, cụm, fold xong; ESM2 đã chạy (E0). Chưa tính S, G, Q; còn các slot M1 (bảng mảnh, độ giống hoá học với ligand có nhãn), '
           'M2 (thiết lập Boltz-2, danh sách G, số protein không có đặc trưng Boltz-2), M3 (số tham số, tỉ lệ tắt nhóm Boltz-2). Chưa có code cho phương trình 6. '
           'Kết quả của các mô hình có Boltz-2 chưa đo; không đoán trước hướng kết quả.')

# ---------------------------------------------------------------- training recipe
s = slide_('Training recipe: one seed, early stopping')
rows = [['Setting', 'Value'],
        ['Loss', 'Binary cross-entropy; positive residues weighted by negatives divided by positives of the training part'],
        ['Optimiser', 'AdamW (a gradient-based optimiser), learning rate 1e-3, weight decay 1e-2'],
        ['Batch', 'Eight proteins; their residues are concatenated'],
        ['Epochs', 'At most 100; training proteins reshuffled every epoch'],
        ['Early stopping', 'Stop when the AUPR on the validation proteins has not improved for 10 epochs; the best epoch scores the test proteins'],
        ['Seed', 'One seed (2026), set at the start of each fold'],
        ['Hardware', 'One server, NVIDIA GeForce RTX 4060 Ti; embedding of the 117 proteins took 11 seconds, one fold about 1 to 3 seconds']]
K.table(s, X0, 1.35, [2.2, 9.89], rows, size=13.5, aligns=['l', 'l'], bold_first_col=True, name='RecipeTable', row_pad=0.11)
K.callout(s, None, '', ['Every protein is scored once, ', B('by a model that saw neither its cluster in training nor in validation'), '.'], kind='green')
K.notes(s, 'Công thức huấn luyện đọc từ tools/e0_train.py: BCE có trọng số lớp dương (w+ = số âm / số dương của phần train), AdamW lr 1e-3, weight decay 1e-2, '
           'batch 8 protein nối residue, tối đa 100 epoch, dừng sớm theo AUPR validation (kiên nhẫn 10), seed 2026 đầu mỗi fold. Phần cứng và phiên bản: torch 2.5.1 (CUDA 12.1), '
           'transformers 4.48.1, numpy 2.3.4, scikit-learn 1.7.2, trọng số đọc offline.')

# ---------------------------------------------------------------- references backup
REFS = ['Modi V, Dunbrack RL. Kincore. Nucleic Acids Research (2021)',
        'Riedlová K et al. Predicting and decoding allosteric binding sites. J Chem Theory Comput (2026)',
        'Gatlin W et al. Decoding the allosteric grammar of protein kinases. Protein Science (2026)',
        'Parikh V et al. Explainable AI reveals the allosteric blind spot. Cell Rep Phys Sci (2026)',
        'Purnomo J, Sun K, Head-Gordon T. CAFE. bioRxiv (2026)',
        'Škrinjar P et al. Evaluating generalization in protein-ligand cofolding methods. Nat Struct Mol Biol (2026)',
        'Portnoi T et al. zPocket. arXiv:2610.17696 (2026)',
        'Passaro S et al. Boltz-2. bioRxiv (2025)',
        'Lin Z et al. Evolutionary-scale prediction of atomic-level protein structure. Science (2023)',
        'Gazizov A et al. AF2BIND. Nature Methods (2026)']
s = slide_('Backup: sources of the reported numbers', tag='Backup')
K.tb(s, X0, 1.35, 12.0, 5.3, [P(r, size=13, after=0.1) for r in REFS], scale=False, name='Refs')
K.notes(s, 'Nguồn đánh số khớp manuscript (mục References, 1 đến 10); siêu dữ liệu đã khớp Crossref hoặc arXiv ngày 2026-11-24. Chỉ bài 1, 2, 3, 5 (toàn văn) và 8, 10 (toàn văn/ phần dữ liệu) '
           'đã đọc ngoài abstract; các bài khác mức abstract.')

K.check_overlaps()
prs.save(OUT)
print('saved', OUT, 'slides', len(prs.slides))
if K.ISSUES:
    print('ISSUES (%d):' % len(K.ISSUES))
    for i in K.ISSUES:
        print('  ', i)
else:
    print('no layout issues found by the checker')
