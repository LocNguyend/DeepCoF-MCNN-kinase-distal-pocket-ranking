"""Figure S8 (was S4), version 3 (Loc, 2026-12-08): co-folding of seven ligands with AURKA by Boltz-2 (Table 13) in two rows, so that a ligand that falls in another reference pocket
(for example pocket 3) is visible and not drawn as an empty cell.
Row 1, shares of the contact residues: A in the second pocket (pocket 2, fracT), B in any of the reference pockets 2 to 7 (fracU; Table 13 "Share in any reference pocket outside the
ATP pocket"), C in the ATP pocket alone (fracA, the ATP pocket without the residues it shares with pocket 2, 53 residues; grey as the ATP residues of Figure 3).
Row 2: D ipTM, E the declared rule (fracT >= 0.5 in at least 2 of the 3 samples places the ligand in the second pocket).
Sources: experiments/results/aurka_cofold_report_2026-11-28.txt (ipTM, placed) and results_s1/x10_cofold_shares_2026-12-08.tsv (fracT, fracA, fracU of the 42 samples).
--selftest: the 14 rows equal Table 13 of manuscript.md in the four number columns (second pocket, any reference pocket, ATP pocket alone, ipTM) and in Placed, fracU >= fracT in every
sample, and the rule recomputed from fracT gives Placed.  New files: figures_out/s4_cofold_aurka_v3.*  (versions 1 and 2 stay).
  python -X utf8 figures_code/f05_s4_cofold_v3.py --selftest
  python -X utf8 figures_code/f05_s4_cofold_v3.py
"""
import argparse, csv, pathlib, sys
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import f05_common as K  # noqa: E402
import f05_s4_cofold as V1  # noqa: E402
import f05_s4_cofold_v2 as V2  # noqa: E402
from f05_common import Fig, INK, GREY  # noqa: E402

W, H = 1400, 1490
CW, RH = 54, 66
LX, AX = 30, 300
GAP = 32
PW = 6 * CW + 12
BX, CX = AX + PW + GAP, AX + 2 * (PW + GAP)
DY = 700  # offset of row 2


def load():
    rows = V2.load(); fu = {}
    for r in csv.DictReader(V2.TSV.open(encoding="utf-8"), delimiter="\t"):
        fu.setdefault((r["lig"], r["cond"]), {})[int(r["sample"])] = float(r["fracU"])
    for r in rows: r["fu"] = [fu[(r["lig"], r["cond"])][j] for j in range(3)]
    return rows


def header(f, x0, y0, letter, t1, t2):
    f.text(x0, y0 + 50, letter, 26, True, "start", INK); f.text(x0 + 30, y0 + 50, t1, 20, True, "start", INK, maxw=PW - 8); f.text(x0 + 30, y0 + 76, t2, 20, False, "start", GREY, maxw=PW - 8)
    f.text(x0 + 1.5 * CW, y0 + 128, "c0: alone", 20, False, "middle", INK, maxw=150); f.text(x0 + 6 * CW - 1.5 * CW + 12, y0 + 128, "c1: with ADP", 20, False, "middle", INK, maxw=150)
    f.line(x0 + 2, y0 + 142, x0 + 3 * CW - 2, y0 + 142, INK, 2); f.line(x0 + 3 * CW + 14, y0 + 142, x0 + 6 * CW + 10, y0 + 142, INK, 2)


def cells(f, rows, ypos, x0, key, lo, hi, base):
    for r in rows:
        y = ypos[r["lig"]]; off = 0 if r["cond"] == "c0" else 3 * CW + 12
        for j in range(3):
            v = r[key][j]; col, t = V1.shade(v, lo, hi, base)
            f.rect(x0 + off + j * CW + 1.5, y - RH / 2 + 4, CW - 3, RH - 8, fill=col, stroke="#c9d1da", sw=1.5, rx=5)
            f.text(x0 + off + j * CW + CW / 2, y + 7, "%.2f" % v, 20, False, "middle", "#ffffff" if t > 0.55 else INK, maxw=CW - 3)


def labels(f, rows, ypos):
    for r in rows:
        if r["cond"] == "c0":
            y = ypos[r["lig"]]; f.text(LX, y + 7, r["lig"], 20, True, "start", INK); f.text(LX + 62, y + 7, V1.ROLE[r["role"]][0], 20, False, "start", GREY, maxw=205)


def separators(f, ypos0):
    for yy in (ypos0 + 4 * RH + RH // 2 + 7, ypos0 + 5 * RH + RH // 2 + 21): f.line(LX, yy, W - 10, yy, "#cfd6de", 1.5)


def build():
    rows = load(); ligs = []
    for r in rows:
        if r["lig"] not in ligs: ligs.append(r["lig"])
    f = Fig(); top = 192
    y1 = {l: top + i * RH + (14 if i >= 5 else 0) + (14 if i >= 6 else 0) for i, l in enumerate(ligs)}
    y2 = {l: v + DY for l, v in y1.items()}
    header(f, AX, 0, "A", "Share of contact residues", "in the second pocket")
    header(f, BX, 0, "B", "Share of contact residues", "in the pockets 2 to 7")
    header(f, CX, 0, "C", "Share of contact residues", "in the ATP pocket alone")
    header(f, AX, DY, "D", "ipTM", "interface confidence")
    cells(f, rows, y1, AX, "ft", 0.0, 1.0, (0, 114, 178)); cells(f, rows, y1, BX, "fu", 0.0, 1.0, (0, 114, 178)); cells(f, rows, y1, CX, "fa", 0.0, 1.0, (90, 90, 90))
    cells(f, rows, y2, AX, "ipTM", 0.5, 1.0, (0, 122, 90))
    labels(f, rows, y1); labels(f, rows, y2); separators(f, top); separators(f, top + DY)
    # E: rule
    f.text(BX, DY + 50, "E", 26, True, "start", INK); f.text(BX + 30, DY + 50, "Rule", 20, True, "start", INK, maxw=PW - 30); f.text(BX + 30, DY + 76, "placed in the second pocket", 20, False, "start", GREY, maxw=PW - 30)
    c0x, c1x = BX + 70, BX + 70 + 110
    f.text(c0x, DY + 128, "c0", 20, False, "middle", INK); f.text(c1x, DY + 128, "c1", 20, False, "middle", INK)
    for r in rows:
        cx = c0x if r["cond"] == "c0" else c1x; y = y2[r["lig"]]
        if r["placed"]: f.circ(cx, y, 15, fill=INK)
        else: f.circ(cx, y, 15, fill="#ffffff", stroke=INK, sw=3)
    ybot = top + DY + 7 * RH + 40
    f.circ(LX + 12, ybot + 40, 12, fill=INK); f.text(LX + 34, ybot + 47, "placed in the second pocket", 20, False, "start", INK, maxw=330)
    f.circ(LX + 420, ybot + 40, 12, fill="#ffffff", stroke=INK, sw=3); f.text(LX + 442, ybot + 47, "not placed", 20, False, "start", INK, maxw=200)
    return f, rows


def check():
    f, rows = build()
    assert len(rows) == 14 and len({r["lig"] for r in rows}) == 7, len(rows)
    t13 = V2.table13(K.MANU.read_text(encoding="utf-8")); assert len(t13) == 14, len(t13)
    trip = lambda v: ", ".join("%.2f" % x for x in v)
    for r in rows:
        c = t13[(r["lig"], r["cond"])]
        assert c[3] == trip(r["ft"]), (r["lig"], r["cond"], c[3], r["ft"])
        assert c[4] == trip(r["fu"]), (r["lig"], r["cond"], c[4], r["fu"])
        assert c[5] == trip(r["fa"]), (r["lig"], r["cond"], c[5], r["fa"])
        assert c[6] == ", ".join("%.3f" % x for x in r["ipTM"]), (r["lig"], r["cond"], c[6])
        assert (c[7] == "yes") == r["placed"] == V1.rule(r["fracT"]), r
        assert all(u >= t - 1e-9 for u, t in zip(r["fu"], r["ft"])), r
    txt = K.finish(f, W, H, "x", None, False)
    return f, txt, rows


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true"); ap.add_argument("--force", action="store_true"); a = ap.parse_args()
    f, txt, rows = check()
    if a.selftest:
        print("selftest OK: 14 rows of 7 ligands equal Table 13 of manuscript.md (second pocket, pockets 2 to 7, ATP pocket alone, ipTM, Placed), union >= pocket 2 in all 42 samples, %d text items, smallest font %d px" % (len(f.sizes), min(f.sizes))); return
    prov = dict(figure="S8, co-folding of seven ligands with AURKA, version 3 (two rows; B share in pockets 2 to 7, C share in the ATP pocket alone)", script=pathlib.Path(__file__).name,
                inputs={"aurka_cofold_report_2026-11-28.txt": dict(path=K.rel(V1.SRC), sha256=K.sha(V1.SRC)), "x10_cofold_shares_2026-12-08.tsv": dict(path=K.rel(V2.TSV), sha256=K.sha(V2.TSV)), "manuscript.md (read only)": dict(path=K.rel(K.MANU), sha256=K.sha(K.MANU))},
                notes=["fracT = pocket 2, fracU = union of reference pockets 2 to 7, fracA = ATP pocket without the residues shared with pocket 2 (53 residues)", "pockets overlap, so shares of different pockets do not add up", "the three cells of a ligand and condition are the three Boltz-2 samples of seed 2026", "rule: fracT >= 0.5 in at least 2 of 3 samples", "panel C is grey as the ATP pocket residues of Figure 3"])
    K.write(txt, W, H, "s4_cofold_aurka_v3", prov, a.force)


if __name__ == "__main__":
    main()
