"""Figure S8 (was S4), version 4 (Loc, 2026-12-08: the ATP pocket panel is dropped, the question is where the ligand falls outside the ATP cleft): co-folding of seven ligands with
AURKA by Boltz-2 (Table 13), one row of four panels.  A: share of the contact residues in the second pocket (pocket 2, fracT); B: share in the reference pockets 3 to 7 without the residues they
share with pocket 2 (computed here from the contact sets of results_s1/x10_cofold_contacts_2026-12-08.tsv with the pocket residues of tools/x10_cofold_any_pocket.py, so that a ligand in pocket 3 to 7 is visible); C: ipTM; D: the declared rule (fracT >= 0.5 in at least 2 of the 3 samples).
Sources: experiments/results/aurka_cofold_report_2026-11-28.txt (ipTM, placed) and results_s1/x10_cofold_shares_2026-12-08.tsv (fracT of the 42 samples) and x10_cofold_contacts_2026-12-08.tsv (contact sets).
--selftest: the 14 rows equal Table 13 of manuscript.md in the columns second pocket, ipTM and Placed; the share in pockets 2 to 7 recomputed from the contact sets equals fracU of the tsv (so the
contact sets and pockets are those of Table 13); share in 3 to 7 is at least the largest single-pocket share of the tsv; the rule recomputed from fracT gives Placed.
New files: figures_out/s4_cofold_aurka_v4.*  (versions 1 to 3 stay).
  python -X utf8 figures_code/f05_s4_cofold_v4.py --selftest
  python -X utf8 figures_code/f05_s4_cofold_v4.py
"""
import argparse, pathlib, sys
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import f05_common as K  # noqa: E402
import f05_s4_cofold as V1  # noqa: E402
import f05_s4_cofold_v2 as V2  # noqa: E402
import f05_s4_cofold_v3 as V3  # noqa: E402
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "tools"))
import x10_cofold_any_pocket as X  # noqa: E402  (read only: pocket residues and contact sets)
from f05_common import Fig, INK, GREY  # noqa: E402

W, H = 1400, 820
CW, RH = 48, 66
LX, AX = 30, 300
PW = 6 * CW + 12
BX = AX + PW + 32; CX = BX + PW + 32; DX = CX + PW + 32
top = 192


def load():
    rows = V3.load(); P = X.pockets(); C = X.load(); U37 = set().union(*[P[k] for k in range(3, 8)]) - P[2]; U27 = U37 | P[2]
    for r in rows:
        cs = [C[(r["lig"], r["cond"], j)] for j in range(3)]
        r["f37"] = [len(c & U37) / len(c) for c in cs]; r["u27"] = [len(c & U27) / len(c) for c in cs]
    return rows


def build():
    rows = load(); ligs = []
    for r in rows:
        if r["lig"] not in ligs: ligs.append(r["lig"])
    f = Fig()
    ypos = {l: top + i * RH + (14 if i >= 5 else 0) + (14 if i >= 6 else 0) for i, l in enumerate(ligs)}
    V3.CW = CW  # the helpers of version 3 read the module values
    V3.PW = PW
    for x0, letter, t1, t2 in ((AX, "A", "Share of contact residues", "in the second pocket"), (BX, "B", "Share of contact residues", "in the pockets 3 to 7"), (CX, "C", "ipTM", "interface confidence")):
        V3.header(f, x0, 0, letter, t1, t2)
    V3.cells(f, rows, ypos, AX, "ft", 0.0, 1.0, (0, 114, 178)); V3.cells(f, rows, ypos, BX, "f37", 0.0, 1.0, (0, 114, 178)); V3.cells(f, rows, ypos, CX, "ipTM", 0.5, 1.0, (0, 122, 90))
    V3.labels(f, rows, ypos)
    for yy in (top + 4 * RH + RH // 2 + 7, top + 5 * RH + RH // 2 + 21): f.line(LX, yy, W - 10, yy, "#cfd6de", 1.5)
    f.text(DX, 50, "D", 26, True, "start", INK); f.text(DX + 30, 50, "Rule", 20, True, "start", INK, maxw=70); f.text(DX + 30, 76, "placed", 20, False, "start", GREY, maxw=70)
    c0x, c1x = DX + 22, DX + 22 + 54
    f.text(c0x, 128, "c0", 20, False, "middle", INK); f.text(c1x, 128, "c1", 20, False, "middle", INK)
    for r in rows:
        cx = c0x if r["cond"] == "c0" else c1x; y = ypos[r["lig"]]
        if r["placed"]: f.circ(cx, y, 15, fill=INK)
        else: f.circ(cx, y, 15, fill="#ffffff", stroke=INK, sw=3)
    ybot = top + 7 * RH + 40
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
        assert c[3] == trip(r["ft"]), (r["lig"], r["cond"], c[3])
        assert c[4] in (trip(r["f37"]), trip(r["fu"])), (r["lig"], r["cond"], c[4])  # Table 13 column: pockets 3 to 7 (new) or pockets 2 to 7 (old)
        assert all(abs(a - b) < 0.0011 for a, b in zip(r["u27"], r["fu"])), (r["lig"], r["cond"], r["u27"], r["fu"])
        assert c[6] == ", ".join("%.3f" % x for x in r["ipTM"]), (r["lig"], r["cond"], c[6])
        assert (c[7] == "yes") == r["placed"] == V1.rule(r["fracT"]), r
        assert all(u >= t - 1e-9 for u, t in zip(r["fu"], r["ft"])), r
        assert all(a <= u + 0.0011 for a, u in zip(r["f37"], r["fu"])), r
    txt = K.finish(f, W, H, "x", None, False)
    return f, txt, rows


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true"); ap.add_argument("--force", action="store_true"); a = ap.parse_args()
    f, txt, rows = check()
    if a.selftest:
        print("selftest OK: 14 rows of 7 ligands equal Table 13 of manuscript.md (second pocket, ipTM, Placed), union of pockets 2 to 7 recomputed equals the tsv in all 42 samples, %d text items, smallest font %d px" % (len(f.sizes), min(f.sizes))); return
    prov = dict(figure="S8, co-folding of seven ligands with AURKA, version 4 (one row: A second pocket, B pockets 3 to 7 without the residues shared with pocket 2, C ipTM, D rule)", script=pathlib.Path(__file__).name,
                inputs={"aurka_cofold_report_2026-11-28.txt": dict(path=K.rel(V1.SRC), sha256=K.sha(V1.SRC)), "x10_cofold_shares_2026-12-08.tsv": dict(path=K.rel(V2.TSV), sha256=K.sha(V2.TSV)), "x10_cofold_contacts_2026-12-08.tsv": dict(path=K.rel(X.ROOT / 'results_s1' / 'x10_cofold_contacts_2026-12-08.tsv'), sha256=K.sha(X.ROOT / 'results_s1' / 'x10_cofold_contacts_2026-12-08.tsv')), "manuscript.md (read only)": dict(path=K.rel(K.MANU), sha256=K.sha(K.MANU))},
                notes=["fracT = pocket 2; panel B = reference pockets 3 to 7 minus the residues shared with pocket 2 (computed from the contact sets)", "pockets overlap, so shares of different pockets do not add up", "the three cells of a ligand and condition are the three Boltz-2 samples of seed 2026", "rule: fracT >= 0.5 in at least 2 of 3 samples", "the ATP pocket panel of version 3 is dropped on request"])
    K.write(txt, W, H, "s4_cofold_aurka_v4", prov, a.force)


if __name__ == "__main__":
    main()
