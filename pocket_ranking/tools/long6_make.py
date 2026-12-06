"""Sinh a2_long6.py, a3_long6.py, a1_long6.py, b1_long6.py tu a2_newlig_check.py, a3_newlig_site.py, a1_curate_label.py, b1_reference_pockets.py
bang thay chuoi co dem so lan xuat hien (moi thay the phai dung dung so lan, neu khong thi dung). Khong sua file goc.
Chay: python -X utf8 pocket_ranking/tools/long6_make.py   (viet 2026-12-02, quy tac: pocket_ranking/11_rules_independent_test_long_2026-12-02.md)"""
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
HEAD_OLD = "HERE = pathlib.Path(__file__).resolve().parent\n"
HEAD_NEW = HEAD_OLD + "sys.path.insert(0, str(HERE))\nfrom long6_common import MODE, N, patch_preamble   # ban sao long6: doi tap protein, xem long6_common.py\n"
PRE_OLD = '_src = C1.read_text(encoding="utf-8").split("\\nP = {}")[0]\n'
PRE_NEW = '_src = patch_preamble(C1.read_text(encoding="utf-8").split("\\nP = {}")[0])\n'
OUT_OLD = 'OUT = HERE.parent / "results"\n'
OUT_NEW = 'OUT = HERE.parent / "results_long6" / MODE\n'


def sub(t, old, new, n=1, name=""):
    assert t.count(old) == n, (name, t.count(old), old[:70])
    return t.replace(old, new)


def common(t, name):
    t = sub(t, HEAD_OLD, HEAD_NEW, name=name)
    if "a3_" not in name and "b2_" not in name and "b3_" not in name:   # a3 toma el preamble de a2; b2 y b3 no tienen preamble
        t = sub(t, PRE_OLD, PRE_NEW, name=name)
    return sub(t, OUT_OLD, OUT_NEW, name=name)


def gen(src, dst, edits):
    t = (HERE / src).read_text(encoding="utf-8")
    assert "\r\n" not in t
    t = common(t, src)
    for old, new, *n in edits:
        t = sub(t, old, new, n[0] if n else 1, name=src)
    t = '"""GENERADO por long6_make.py desde %s; no sua tay. Doi tap protein: long6_common.py."""\n' % src + t
    (HERE / dst).write_bytes(t.encode("utf-8"))
    print("written", dst, len(t))


# a2: chi dung lam thu vien cho a3 (kincore_codes, druglike, WATER, preamble)
gen("a2_newlig_check.py", "a2_long6.py", [])

gen("a3_newlig_site.py", "a3_long6.py", [
    ("import a2_newlig_check as A2", "import a2_long6 as A2"),
    ('open(DS / "c1_protein_labels_typeIV58.tsv", encoding="utf-8"), delimiter="\\t"):\n        p = {int(x) for x in r["pos_drug"].split(",") if x}\n        if p:',
     'open(DS / "c1_protein_labels_typeIV.tsv", encoding="utf-8"), delimiter="\\t"):\n        p = {int(x) for x in r["pos_drug"].split(",") if x}\n        if p and r["uniprot"] in KEEP58:'),
])

gen("a1_curate_label.py", "a1_long6.py", [
    ("assert len(KEEP58) == 58 and len(seqs) == 58, (len(KEEP58), len(seqs))", "assert len(KEEP58) == N and len(seqs) == N, (len(KEEP58), len(seqs))"),
    # ligand_positions: la bang 68 loc theo tap
    ('for r in csv.DictReader(open(DS / "c1_ligand_positions_typeIV58.tsv", encoding="utf-8"), delimiter="\\t"):\n        if usable is not None',
     'for r in csv.DictReader(open(DS / "c1_ligand_positions_typeIV.tsv", encoding="utf-8"), delimiter="\\t"):\n        if r["uniprot"] not in KEEP58:\n            continue\n        if usable is not None'),
    ('    c1 = {r["uniprot"]: r for r in csv.DictReader(open(DS / "c1_protein_labels_typeIV58.tsv", encoding="utf-8"), delimiter="\\t")}\n    sp = {r["uniprot"]: r for r in csv.DictReader(open(DS / "c4_split_k5_human58.tsv", encoding="utf-8"), delimiter="\\t")}\n    cand,',
     '    c1 = {r["uniprot"]: r for r in csv.DictReader(open(DS / "c1_protein_labels_typeIV.tsv", encoding="utf-8"), delimiter="\\t") if r["uniprot"] in KEEP58}\n'
     '    sp = {r["uniprot"]: r for r in csv.DictReader(open(DS / "c4_split_k5_human58.tsv", encoding="utf-8"), delimiter="\\t")}\n'
     '    sp = {u: sp.get(u, {"cluster_id": "-", "outer_fold": "-"}) for u in c1}   # los seis no estan en el split de los 58\n    cand,'),
    ('    if usable is None:\n        assert tot["pos"] == 985 and tot["proteins"] == 44, (',
     '    if usable is None:\n        assert MODE != "58" or (tot["pos"] == 985 and tot["proteins"] == 44), ('),
    ('        assert tot["pos"] <= 985 and tot["proteins"] <= 44, (', '        assert MODE != "58" or (tot["pos"] <= 985 and tot["proteins"] <= 44), ('),
    # selftest no se usa en long6 (los numeros 985/44 son de los 58)
])

gen("b1_reference_pockets.py", "b1_long6.py", [
    ('    d = DS.parent / "pocket_ranking" / "results"\n', '    d = OUT\n'),
    ('open(DS / "c1_ligand_positions_typeIV58.tsv", encoding="utf-8"), delimiter="\\t"):\n        ref[', 'open(DS / "c1_ligand_positions_typeIV.tsv", encoding="utf-8"), delimiter="\\t"):\n        ref['),
    ('        assert same >= 800, ("qua it ban sao Allosteric duoc so khop", same)', '        assert same >= (800 if MODE == "58" else 20), ("qua it ban sao Allosteric duoc so khop", same)'),
])

gen("b2_atp_core.py", "b2_long6.py", [])

gen("b3_pack_inputs.py", "b3_long6.py", [
    ('key=r["cluster"], extra=r["length"]', 'key=r["uniprot"], extra=r["length"]'),   # cada protein es su propio cluster (T3 de las reglas)
])
