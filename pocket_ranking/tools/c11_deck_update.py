"""C11: ban cap nhat cua deck 15 slide (sua slide 4, 6, 11, 15 cho khop speaking note).

  python -I -X utf8 pocket_ranking/tools/c11_deck_update.py <url anh panels> [--selftest]
Vao : presentation/deck_2026-12-01 (ban sao nguyen goc cua deck, khong sua), results/c3_aurka_slide_2026-12-01_v3.html
Ra  : presentation/deck_2026-12-01_v2/project/
"""
import pathlib, shutil, sys

BASE = pathlib.Path(__file__).resolve().parent.parent
SRC = BASE / "presentation" / "deck_2026-12-01" / "project"
OUT = BASE / "presentation" / "deck_2026-12-01_v2" / "project"
FIXES = {   # slide: (cau cu, cau moi)
    "intro": ("and 30 of the 36 entries for that pocket come from studies of the AURKA–TPX2 interaction.",
              "and 30 of its 36 entries (ligands of 15+ heavy atoms) come from studies of the AURKA–TPX2 interaction."),
    "question": ("It is the reference and is removed from the candidates.",
                 "It is the starting point; the candidate that matches it is removed."),
    "eval-reference": ("with 985 positives and 119 reference distal pockets.",
                       "with 984 positives (985 before the 3.0 Å filter) and 119 reference distal pockets."),
}
COVER = [   # phu de va note cua trang bia cho khop noi dung deck
    ("the move from residues to pockets, and first results</p>",
     "the move from residues to pockets, and a first Aurora kinase A figure</p>"),
    ("This is a short report in two parts. Part 1 gives the abstract, a brief introduction and the framework before and after the change. Part 2 explains why the direction changed: the new question, the concept, and three reasons.",
     "This is a short report in two parts, followed by a figure for Aurora kinase A. Part 1 gives the problem, the abstract, a brief introduction and the framework of our model. Part 2 explains why the direction changed: the new central question and five changes in how we evaluate the model."),
]


def main():
    url = sys.argv[1]
    assert url.startswith("/_blob/"), url
    slide = (BASE / "results" / "c3_aurka_slide_2026-12-01_v3.html").read_text(encoding="utf-8")
    assert slide.count('src="__BLOB__"') == 1 and len(slide.split("<aside>")[1].split("</aside>")[0]) <= 4000
    for a, b in ((">Prediction, not counted (#rank)<", ">Not counted, #rank<"), (">Prediction, counted<", ">Counted<")):
        assert slide.count(a) == 1, a          # chu giai nam muc phai vua be ngang 1664 px
        slide = slide.replace(a, b)
    a = '<p class="source">Pocket 2 over three seeds: Jaccard ≥ 0.25 in 1 (DeepCoF-MCNN) and 3 (ESM2+Probe+MCNN); counted one-to-one in 0 and 2.</p>'
    assert slide.count(a) == 1                 # dong cuoi slide: rut con mot dong
    slide = slide.replace(a, '<p class="source">Pocket 2, 3 seeds: J ≥ 0.25 in 1 (DeepCoF-MCNN), 3 (ESM2+Probe+MCNN); counted one-to-one in 0, 2.</p>')
    new = {"aurka-figure": slide.replace('src="__BLOB__"', f'src="{url}"')}
    for sid, (a, b) in FIXES.items():
        text = (SRC / "slides" / f"{sid}.html").read_text(encoding="utf-8")
        assert text.count(a) == 1, (sid, text.count(a))
        new[sid] = text.replace(a, b)
    text = (SRC / "slides" / "cover.html").read_text(encoding="utf-8")
    for a, b in COVER:
        assert text.count(a) == 1, ("cover", a)
        text = text.replace(a, b)
    new["cover"] = text
    assert len(list((SRC / "slides").glob("*.html"))) == 15 and (SRC / "deck.css").stat().st_size > 0
    print("selftest ok: 15 slide, 5 slide can sua deu tim thay dung cau cu")
    if "--selftest" in sys.argv:
        return
    shutil.copytree(SRC, OUT, dirs_exist_ok=True)
    for sid, text in new.items():
        (OUT / "slides" / f"{sid}.html").write_text(text, encoding="utf-8", newline="\n")
    print("wrote", OUT)


if __name__ == "__main__":
    main()
