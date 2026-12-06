"""Remove the blank line between the sentences of one paragraph in the Abstract and the Introduction of manuscript.md (one claim stays on one physical line; a blank line now marks only a paragraph break).
A paragraph starts at the claims listed in BREAK_ABSTRACT and BREAK_INTRO; every other blank line between two text lines of these two sections is removed. No sentence is changed, so claims.csv is not touched.
  python -I -X utf8 tidy_paragraphs.py
"""
import pathlib, re
MS = pathlib.Path(__file__).resolve().parent.parent / "manuscript.md"
BREAK_ABSTRACT = ["C002", "C004", "C146", "C133", "C007"]   # paragraph starts after the first one (objective and question)
BREAK_INTRO = ["C014", "C016", "C019", "C022", "C152", "C156", "C023", "C024", "C026"]


def tidy(lines, breaks):
    out, pend = [], False
    for l in lines:
        if not l.strip():
            pend = True
            continue
        starts = any(f"[claim:{c}]" in l for c in breaks) or l.startswith("We ask three questions")
        if out and (starts or l.startswith(("#", "|", "<p", "-"))) :
            out.append("")
        elif out and pend and not out[-1].startswith(("#", "|")) and l.startswith(("#", "|")):
            out.append("")
        out.append(l)
        pend = False
    return out


ms = MS.read_bytes().decode("utf-8").split("\n")
a, i, e = ms.index("## Abstract"), ms.index("## 1 Introduction"), ms.index("## 2 Materials and Methods")
new = (ms[:a + 1] + [""] + tidy(ms[a + 1:i], BREAK_ABSTRACT) + [""] + [ms[i], ""] + tidy(ms[i + 1:e], BREAK_INTRO) + [""] + ms[e:])
MS.write_bytes("\n".join(new).encode("utf-8"))
print(len(ms), "->", len(new), "lines")
