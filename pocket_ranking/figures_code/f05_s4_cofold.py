"""Figure S4: co-folding of seven ligands with AURKA by Boltz-2 (Table 13), parsed from experiments/results/aurka_cofold_report_2026-11-28.txt.
A: share of the contact residues of each sample that lies in the second pocket (fracT); B: ipTM of each sample; C: whether the declared rule places the ligand
in the second pocket (fracT >= 0.5 in at least 2 of the 3 samples).  Rows are the seven ligands, columns are the three samples of the ligand alone (c0) and of the
ligand with ADP (c1).  --selftest: every row of the report is a row of Table 13 in manuscript.md, and the rule recomputed from fracT gives the 'placed' column.
  python -X utf8 figures_code/f05_s4_cofold.py --selftest
  python -X utf8 figures_code/f05_s4_cofold.py
"""
import argparse, pathlib, re, sys
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import f05_common as K  # noqa: E402
from f05_common import Fig, INK, GREY, ROOT  # noqa: E402

SRC = ROOT / "experiments" / "results" / "aurka_cofold_report_2026-11-28.txt"
W, H = 1400, 820
ROLE = {"positive": ("Positive", "#1c1c1c"), "negative (ATP cleft)": ("Negative, ATP cleft", "#1c1c1c"), "negative (decoy)": ("Negative, decoy", "#1c1c1c")}


def load():
    rows = []
    for ln in SRC.read_text(encoding="utf-8").splitlines():
        m = re.match(r"^(\w{3})\s+(positive|negative \([^)]*\))\s+(c[01])\s+([\d., ]+?)\s{2,}([\d., ]+?)\s{2,}([\d., ]+?)\s{2,}(YES|no)\s*$", ln)
        if m:
            g = lambda s: [float(x) for x in s.split(",")]
            rows.append(dict(lig=m[1], role=m[2], cond=m[3], fracT=g(m[4]), fracA=g(m[5]), ipTM=g(m[6]), placed=m[7] == "YES", raw=(m[4].strip(), m[6].strip())))
    return rows


def rule(v): return sum(x >= 0.5 for x in v) >= 2


def shade(v, lo, hi, base=(0, 114, 178)):
    t = max(0.0, min(1.0, (v - lo) / (hi - lo)))
    return "#%02x%02x%02x" % tuple(int(255 - (255 - c) * t) for c in base), t


def build():
    rows = load(); ligs = []
    for r in rows:
        if r["lig"] not in ligs: ligs.append(r["lig"])
    f = Fig(); CW, RH = 56, 66
    LX = 30; AX = 335; BX = AX + 6 * CW + 12 + 64; CX = BX + 6 * CW + 12 + 64; top = 192
    ypos = {l: top + i * RH + (14 if i >= 5 else 0) + (14 if i >= 6 else 0) for i, l in enumerate(ligs)}
    # panel titles and column headers
    for x0, letter, t1, t2 in ((AX, "A", "Share of contact residues", "in the second pocket"), (BX, "B", "ipTM", "interface confidence")):
        f.text(x0, 50, letter, 26, True, "start", INK); f.text(x0 + 30, 50, t1, 20, True, "start", INK, maxw=420); f.text(x0 + 30, 76, t2, 20, False, "start", GREY, maxw=420)
        f.text(x0 + 1.5 * CW, 128, "c0: alone", 20, False, "middle", INK, maxw=170); f.text(x0 + 6 * CW - 1.5 * CW + 12, 128, "c1: with ADP", 20, False, "middle", INK, maxw=170)
        f.line(x0 + 2, 142, x0 + 3 * CW - 2, 142, INK, 2); f.line(x0 + 3 * CW + 14, 142, x0 + 6 * CW + 10, 142, INK, 2)
    f.text(CX, 50, "C", 26, True, "start", INK); f.text(CX + 30, 50, "Rule", 20, True, "start", INK, maxw=220); f.text(CX + 30, 76, "placed in pocket", 20, False, "start", GREY, maxw=220)
    f.text(CX + 30, 128, "c0", 20, False, "middle", INK); f.text(CX + 30 + 90, 128, "c1", 20, False, "middle", INK)
    prev_role = None
    for r in rows:
        y = ypos[r["lig"]]
        if r["cond"] == "c0":
            f.text(LX, y + 7, r["lig"], 20, True, "start", INK)
            f.text(LX + 76, y + 7, ROLE[r["role"]][0], 20, False, "start", GREY, maxw=225)
        off = 0 if r["cond"] == "c0" else 3 * CW + 12
        for j in range(3):
            for x0, key, lo, hi, base in ((AX, "fracT", 0.0, 1.0, (0, 114, 178)), (BX, "ipTM", 0.5, 1.0, (0, 122, 90))):
                v = r[key][j]; col, t = shade(v, lo, hi, base)
                f.rect(x0 + off + j * CW + 1.5, y - RH / 2 + 4, CW - 3, RH - 8, fill=col, stroke="#c9d1da", sw=1.5, rx=5)
                f.text(x0 + off + j * CW + CW / 2, y + 7, ("%.2f" % v) if key == "fracT" else ("%.2f" % v), 20, False, "middle", "#ffffff" if t > 0.55 else INK, maxw=CW)
        cx = CX + 30 + (0 if r["cond"] == "c0" else 90)
        if r["placed"]: f.circ(cx, y, 15, fill=INK)
        else: f.circ(cx, y, 15, fill="#ffffff", stroke=INK, sw=3)
    # separators between roles
    for yy in (top + 4 * RH + RH // 2 + 7, top + 5 * RH + RH // 2 + 21):
        f.line(LX, yy, CX + 150, yy, "#cfd6de", 1.5)
    ybot = top + 7 * RH + 28 + 12
    f.circ(LX + 12, ybot + 40, 12, fill=INK); f.text(LX + 34, ybot + 47, "placed in the second pocket", 20, False, "start", INK, maxw=330)
    f.circ(LX + 420, ybot + 40, 12, fill="#ffffff", stroke=INK, sw=3); f.text(LX + 442, ybot + 47, "not placed", 20, False, "start", INK, maxw=200)
    return f, rows


def check():
    f, rows = build()
    assert len(rows) == 14 and len({r["lig"] for r in rows}) == 7, len(rows)
    m = K.MANU.read_text(encoding="utf-8")
    for r in rows:
        assert r["raw"][0] in m and r["raw"][1] in m, r
        assert rule(r["fracT"]) == r["placed"], r
    txt = K.finish(f, W, H, "x", None, False)
    return f, txt, rows


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true"); ap.add_argument("--force", action="store_true"); a = ap.parse_args()
    f, txt, rows = check()
    if a.selftest: print("selftest OK: 14 rows of 7 ligands equal Table 13 of manuscript.md, the rule recomputed from fracT equals the placed column, %d text items, smallest font %d px" % (len(f.sizes), min(f.sizes))); return
    prov = dict(figure="S4, co-folding of seven ligands with AURKA", script=pathlib.Path(__file__).name, inputs={"aurka_cofold_report_2026-11-28.txt": dict(path=K.rel(SRC), sha256=K.sha(SRC)), "manuscript.md (read only)": dict(path=K.rel(K.MANU), sha256=K.sha(K.MANU))},
                notes=["values parsed from the report; the three cells of a ligand and condition are the three Boltz-2 samples of seed 2026", "rule: fracT >= 0.5 in at least 2 of 3 samples", "ibuprofen (decoy) is placed in the second pocket in both conditions"])
    K.write(txt, W, H, "s4_cofold_aurka", prov, a.force)


if __name__ == "__main__":
    main()
