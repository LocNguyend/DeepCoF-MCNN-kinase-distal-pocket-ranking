"""Figure S8 (was S4), version 2 (Loc, 2026-12-08): co-folding of seven ligands with AURKA by Boltz-2 (Table 13), with a new panel B, the share of the contact
residues that lies in the ATP pocket alone (the ATP pocket without the residues it shares with the second pocket, 53 residues; Table 13 column "Share in the ATP pocket alone").
A: share in the second pocket (fracT); B: share in the ATP pocket alone (fracA, grey as the ATP pocket residues of Figure 3); C: ipTM; D: whether the declared rule places the
ligand in the second pocket (fracT >= 0.5 in at least 2 of the 3 samples).  Rows are the seven ligands, columns are the three samples of the ligand alone (c0) and with ADP (c1).
Sources: experiments/results/aurka_cofold_report_2026-11-28.txt (fracT, ipTM, placed) and results_s1/x10_cofold_shares_2026-12-08.tsv (fracA, 42 samples).
--selftest: 14 rows equal Table 13 of manuscript.md (second-pocket share, ATP-pocket-alone share, ipTM, Placed), fracT/fracA of the report equal the tsv to 0.011,
and the rule recomputed from fracT gives the placed column.  New files: figures_out/s4_cofold_aurka_v2.*  (the first version stays).
  python -X utf8 figures_code/f05_s4_cofold_v2.py --selftest
  python -X utf8 figures_code/f05_s4_cofold_v2.py
"""
import argparse, csv, pathlib, sys
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import f05_common as K  # noqa: E402
import f05_s4_cofold as V1  # noqa: E402
from f05_common import Fig, INK, GREY, ROOT  # noqa: E402

TSV = ROOT / "pocket_ranking" / "results_s1" / "x10_cofold_shares_2026-12-08.tsv"
W, H = 1400, 820


def load():
    rows = V1.load(); sh = {}
    for r in csv.DictReader(TSV.open(encoding="utf-8"), delimiter="\t"):
        sh.setdefault((r["lig"], r["cond"]), {})[int(r["sample"])] = r
    for r in rows:
        s = sh[(r["lig"], r["cond"])]; assert sorted(s) == [0, 1, 2], (r["lig"], r["cond"])
        r["fa"] = [float(s[j]["fracA"]) for j in range(3)]; r["ft"] = [float(s[j]["fracT"]) for j in range(3)]
    return rows


def build():
    rows = load(); ligs = []
    for r in rows:
        if r["lig"] not in ligs: ligs.append(r["lig"])
    f = Fig(); CW, RH = 48, 66
    LX = 30; AX = 300; BX = AX + 6 * CW + 12 + 32; CX = BX + 6 * CW + 12 + 32; DX = CX + 6 * CW + 12 + 32; top = 192
    ypos = {l: top + i * RH + (14 if i >= 5 else 0) + (14 if i >= 6 else 0) for i, l in enumerate(ligs)}
    panels = ((AX, "A", "Share of contact residues", "in the second pocket"), (BX, "B", "Share of contact residues", "in the ATP pocket alone"), (CX, "C", "ipTM", "interface confidence"))
    for x0, letter, t1, t2 in panels:
        f.text(x0, 50, letter, 26, True, "start", INK); f.text(x0 + 30, 50, t1, 20, True, "start", INK, maxw=285); f.text(x0 + 30, 76, t2, 20, False, "start", GREY, maxw=285)
        f.text(x0 + 1.5 * CW, 128, "c0: alone", 20, False, "middle", INK, maxw=140); f.text(x0 + 6 * CW - 1.5 * CW + 12, 128, "c1: with ADP", 20, False, "middle", INK, maxw=140)
        f.line(x0 + 2, 142, x0 + 3 * CW - 2, 142, INK, 2); f.line(x0 + 3 * CW + 14, 142, x0 + 6 * CW + 10, 142, INK, 2)
    f.text(DX, 50, "D", 26, True, "start", INK); f.text(DX + 30, 50, "Rule", 20, True, "start", INK, maxw=70); f.text(DX + 30, 76, "placed", 20, False, "start", GREY, maxw=70)
    c0x, c1x = DX + 22, DX + 22 + 54
    f.text(c0x, 128, "c0", 20, False, "middle", INK); f.text(c1x, 128, "c1", 20, False, "middle", INK)
    spec = ((AX, "ft", 0.0, 1.0, (0, 114, 178)), (BX, "fa", 0.0, 1.0, (90, 90, 90)), (CX, "ipTM", 0.5, 1.0, (0, 122, 90)))
    for r in rows:
        y = ypos[r["lig"]]
        if r["cond"] == "c0":
            f.text(LX, y + 7, r["lig"], 20, True, "start", INK)
            f.text(LX + 62, y + 7, V1.ROLE[r["role"]][0], 20, False, "start", GREY, maxw=205)
        off = 0 if r["cond"] == "c0" else 3 * CW + 12
        for j in range(3):
            for x0, key, lo, hi, base in spec:
                v = r[key][j]; col, t = V1.shade(v, lo, hi, base)
                f.rect(x0 + off + j * CW + 1.5, y - RH / 2 + 4, CW - 3, RH - 8, fill=col, stroke="#c9d1da", sw=1.5, rx=5)
                f.text(x0 + off + j * CW + CW / 2, y + 7, "%.2f" % v, 20, False, "middle", "#ffffff" if t > 0.55 else INK, maxw=CW - 3)
        cx = c0x if r["cond"] == "c0" else c1x
        if r["placed"]: f.circ(cx, y, 15, fill=INK)
        else: f.circ(cx, y, 15, fill="#ffffff", stroke=INK, sw=3)
    for yy in (top + 4 * RH + RH // 2 + 7, top + 5 * RH + RH // 2 + 21):
        f.line(LX, yy, W - 10, yy, "#cfd6de", 1.5)
    ybot = top + 7 * RH + 28 + 12
    f.circ(LX + 12, ybot + 40, 12, fill=INK); f.text(LX + 34, ybot + 47, "placed in the second pocket", 20, False, "start", INK, maxw=330)
    f.circ(LX + 420, ybot + 40, 12, fill="#ffffff", stroke=INK, sw=3); f.text(LX + 442, ybot + 47, "not placed", 20, False, "start", INK, maxw=200)
    return f, rows


def table13(m):
    out = {}
    for ln in m.splitlines():
        c = [x.strip() for x in ln.strip().strip("|").split("|")]
        if len(c) == 8 and c[2] in ("c0", "c1") and c[0].isalnum(): out[(c[0], c[2])] = c
    return out


def check():
    f, rows = build()
    assert len(rows) == 14 and len({r["lig"] for r in rows}) == 7, len(rows)
    t13 = table13(K.MANU.read_text(encoding="utf-8")); assert len(t13) == 14, len(t13)
    trip = lambda v: ", ".join("%.2f" % x for x in v)
    for r in rows:
        c = t13[(r["lig"], r["cond"])]
        assert c[3] == trip(r["ft"]) == trip(r["fracT"]), (r["lig"], r["cond"], c[3], r["ft"])
        assert c[5] == trip(r["fa"]), (r["lig"], r["cond"], c[5], r["fa"])
        assert c[6] == ", ".join("%.3f" % x for x in r["ipTM"]), (r["lig"], r["cond"], c[6])
        assert (c[7] == "yes") == r["placed"] == V1.rule(r["fracT"]), r
        assert all(abs(a - b) <= 0.011 for a, b in zip(r["fa"] + r["ft"], r["fracA"] + r["fracT"])), r
    txt = K.finish(f, W, H, "x", None, False)
    return f, txt, rows


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true"); ap.add_argument("--force", action="store_true"); a = ap.parse_args()
    f, txt, rows = check()
    if a.selftest:
        print("selftest OK: 14 rows of 7 ligands equal Table 13 of manuscript.md (second pocket, ATP pocket alone, ipTM, Placed), the rule recomputed from fracT equals Placed, %d text items, smallest font %d px" % (len(f.sizes), min(f.sizes))); return
    prov = dict(figure="S8, co-folding of seven ligands with AURKA, version 2 (panel B: share in the ATP pocket alone)", script=pathlib.Path(__file__).name,
                inputs={"aurka_cofold_report_2026-11-28.txt": dict(path=K.rel(V1.SRC), sha256=K.sha(V1.SRC)), "x10_cofold_shares_2026-12-08.tsv": dict(path=K.rel(TSV), sha256=K.sha(TSV)), "manuscript.md (read only)": dict(path=K.rel(K.MANU), sha256=K.sha(K.MANU))},
                notes=["fracT, ipTM, placed from the report; fracA (ATP pocket without the residues it shares with pocket 2, 53 residues) from the tsv", "the three cells of a ligand and condition are the three Boltz-2 samples of seed 2026", "rule: fracT >= 0.5 in at least 2 of 3 samples", "panel B is grey as the ATP pocket residues of Figure 3"])
    K.write(txt, W, H, "s4_cofold_aurka_v2", prov, a.force)


if __name__ == "__main__":
    main()
