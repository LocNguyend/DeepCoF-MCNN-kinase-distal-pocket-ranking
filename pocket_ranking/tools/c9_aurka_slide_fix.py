"""C9: ban sua cua slide va hinh SVG AURKA — ghi ca hai cach dem pocket 2 theo seed.

  python -I -X utf8 pocket_ranking/tools/c9_aurka_slide_fix.py [--selftest]
Vao : results/c3_aurka_slide_2026-12-01.html, c3_aurka_figure_2026-12-01.svg (khong ghi de), c6_all_kinases_2026-12-01.json
Ra  : cung ten them hau to _v2
--selftest va lan chay that deu tinh lai so seed (nguong Jaccard va quy tac mot-doi-mot) tu du lieu.
Hinh ve (cau truc, c3_aurka_panels svg) va vi tri nhan khong doi.
"""
import json, pathlib, re, sys
from xml.etree import ElementTree as ET

RES = pathlib.Path(__file__).resolve().parent.parent / "results"
SRC = RES / "c3_aurka_slide_2026-12-01.html"
OUT = RES / "c3_aurka_slide_2026-12-01_v2.html"
SUMMARY = ("Pocket 2 over three seeds: Jaccard ≥ 0.25 in 1 (DeepCoF-MCNN) and 3 (ESM2+Probe+MCNN); "
           "counted one-to-one in 0 and 2.")
OLD_SUMMARY = ("Across three seeds, pocket 2 is recovered by DeepCoF-MCNN in 1 and by ESM2+Probe+MCNN in 3 "
               "(Jaccard ≥ 0.25).")
# (cau cu, cau moi, so lan phai gap)
FIXES = [
    ("Pocket 2: rank 1 of 1, Jaccard 0.26 (5 of 14 residues), counted for pocket 3.",
     "#1 of 1 reaches pocket 2 (Jaccard 0.26, 5 of 14 residues) but is counted for pocket 3 (0.40).", 1),
    ("and pocket 3 (the reference pocket next to ATP, thin grey ring).",
     "and pocket 3 (another reference pocket, thin grey ring); both are in tier T1, next to the ATP site.", 1),
    ("DeepCoF-MCNN and ESM2+Probe+MCNN return a single pocket for AURKA,",
     "With seed 2026, DeepCoF-MCNN and ESM2+Probe+MCNN each return a single pocket for AURKA,", 1),
    ("is at least 0.25 after unknown residues are removed.",
     "is at least 0.25 after unknown residues are removed, and each predicted pocket is counted for one reference pocket only.", 1),
    (OLD_SUMMARY, SUMMARY, 2),
]


def check():
    a = json.loads((RES / "c6_all_kinases_2026-12-01.json").read_text(encoding="utf-8"))["O14965"]
    unk = set(a["unk"])
    ref = {r[0]: set(r[2]) - unk for r in a["refs"]}
    jac = lambda x, y: len(x & y) / len(x | y)
    for model, over, counted in (("DeepCoF-MCNN", 1, 0), ("ESM2+Probe+MCNN", 3, 2)):
        got = [0, 0]
        for seed in ("s2026", "s2027", "s2028"):
            cand = [p for p in a["m"][f"{model} {seed}"]["pk"] if p[1] > 0]
            got[0] += any(jac(set(p[5]) - unk, ref["O14965_p2"]) >= 0.25 for p in cand)
            got[1] += any(p[3] == "O14965_p2" for p in cand)
            if seed == "s2026":
                assert len(cand) == 1, (model, len(cand))
        assert got == [over, counted], (model, got)
    p = a["m"]["DeepCoF-MCNN s2026"]["pk"][0]
    x = set(p[5]) - unk
    assert (p[1], p[3], p[4], len(x & ref["O14965_p2"]), f"{jac(x, ref['O14965_p2']):.2f}") == (1, "O14965_p3", "0.400", 5, "0.26")
    tiers = {r[0]: r[1] for r in a["refs"]}
    assert tiers["O14965_p2"] == tiers["O14965_p3"] == "T1"
    print("selftest ok: pocket 2 dat nguong 1/3 va 3/3 seed, duoc tinh 0/3 va 2/3; pocket 2 va 3 deu T1")


SVG_SRC = RES / "c3_aurka_figure_2026-12-01.svg"
SVG_OUT = RES / "c3_aurka_figure_2026-12-01_v2.svg"
SVG_TEXT = [   # (chu cu cua mot the <text>, chu moi)
    ("Pocket 2: rank 1 of 1, Jaccard 0.26", "#1 reaches pocket 2: Jaccard 0.26"),
    ("Counted for pocket 3 (Jaccard 0.40)", "but is counted for pocket 3 (0.40)"),
    ("Pocket 3, reference (next to ATP)", "Pocket 3, reference (11 residues)"),
]
SVG_NOTES = [  # thay hai dong ghi chu cu bang bon dong, phan nam duoi bi day xuong
    "Overlap with pocket 2 of Jaccard ≥ 0.25 over three seeds: DeepCoF-MCNN 1 of 3 (0.26, 0.20, 0.09), ESM2+Probe+MCNN 3 of 3 (0.33, 0.41, 0.26), P2Rank none.",
    "Counted for pocket 2, when each prediction counts for one reference pocket only: DeepCoF-MCNN 0 of 3 seeds, ESM2+Probe+MCNN 2 of 3.",
    "With seed 2026 each MCNN model returns a single pocket for AURKA, so rank 1 is the only rank. Seeds 2027 and 2028 are not drawn.",
    "Reference pockets are known sites from experimental structures, used only to check predictions. Pockets 2 and 3 are both in tier T1, next to the ATP site.",
]
LINE, PUSH, HEIGHT = 32, 64, 1012


def fix_svg():
    s = SVG_SRC.read_text(encoding="utf-8")
    for old, new in SVG_TEXT:
        assert s.count(f">{old}</text>") == 1, old
        s = s.replace(f">{old}</text>", f">{new}</text>")
    lines = s.split("\n")
    at = [i for i, x in enumerate(lines) if ">Pocket 2 recovered (Jaccard" in x or ">the 9 P2Rank pockets" in x]
    assert len(at) == 2 and at[1] == at[0] + 1, at
    attrs = lines[at[0]].split(">")[0]
    top = float(re.search(r' y="([\d.]+)"', attrs).group(1))
    notes = [re.sub(r' y="[\d.]+"', f' y="{top + LINE * k:.1f}"', attrs) + f">{t}</text>" for k, t in enumerate(SVG_NOTES)]
    down = lambda m: f' {m[1]}="{float(m[2]) + PUSH:.1f}"'
    tail = [re.sub(r' (y|cy)="([\d.]+)"', down, x) for x in lines[at[1] + 1:]]
    s = "\n".join(lines[:at[0]] + notes + tail)
    n = s.count(str(HEIGHT))
    s = s.replace(f"0 0 1840 {HEIGHT}", f"0 0 1840 {HEIGHT + PUSH}").replace(f'height="{HEIGHT}"', f'height="{HEIGHT + PUSH}"')
    assert n >= 3 and s.count(str(HEIGHT + PUSH)) == n, (n, s.count(str(HEIGHT + PUSH)))
    ET.fromstring(s.encode("utf-8"))
    return s


def main():
    check()
    html = SRC.read_text(encoding="utf-8")
    for old, new, n in FIXES:
        assert html.count(old) == n, (old, html.count(old))
        html = html.replace(old, new)
    svg = fix_svg()
    if "--selftest" in sys.argv:
        return
    OUT.write_text(html, encoding="utf-8", newline="\n")
    SVG_OUT.write_text(svg, encoding="utf-8", newline="\n")
    print("wrote", OUT, OUT.stat().st_size, "bytes")
    print("wrote", SVG_OUT, SVG_OUT.stat().st_size, "bytes")


if __name__ == "__main__":
    main()
