"""K12 (2026-12-05): bang tung kinase tu k12_per_kinase.tsv (do k12_label_scenarios.py eval sinh ra). Quy tac: 14_rules_label_scenarios_2026-12-05.md.
  python -I -X utf8 k12_per_kinase.py <k12_per_kinase.tsv> <ra.md> | --selftest
Moi o: bon chu so = so lan trung o Top-1, Top-3, Top-5, Top-10 (baseline 0/1; mo hinh dem qua ba seed, 0-3), dang 'H -> K1'.
Kiem: K2 giong het K1 o moi dong (du doan S5.1 doc tu so lieu, khong gia dinh)."""
import collections, csv, sys

COLS = (("P2", "pub", "P2Rank"), ("c0", "pub", "c0"), ("c1", "pub", "c1"), ("Q", "pub", "Probe (pub)"), ("DC", "pub", "DeepCoF (pub)"),
        ("Q", "S1", "Probe (S1)"), ("DC", "S1", "DeepCoF (S1)"))
TRAINED = (("Q", "K1", "Probe (K1)"), ("DC", "K1", "DeepCoF (K1)"), ("Q", "K2", "Probe (K2)"), ("DC", "K2", "DeepCoF (K2)"))


def table(rows):
    """rows: dict tu tsv -> {way: {(uniprot, gene): {(scen, method, predset): [h1,h3,h5,h10]}}} va so ref."""
    acc = collections.defaultdict(lambda: collections.defaultdict(lambda: collections.defaultdict(lambda: [0, 0, 0, 0])))
    nref = collections.defaultdict(dict)
    for r in rows:
        k = (r["uniprot"], r["gene"])
        v = acc[r["way"]][k][(r["scen"], r["method"], r["predset"])]
        for i, c in enumerate(("h1", "h3", "h5", "h10")):
            v[i] += int(r[c])
        nref[k][r["scen"]] = (r["n_ref"], r["ref_tiers"])
    return acc, nref


def render(acc, nref, cols=COLS):
    """K2 phai giong K1 o cac cot COLS (assert). Cot TRAINED (buoc 2) khong assert: mo hinh huan luyen tren K2 khac K1 that."""
    M = []
    for way, wname in (("SL", "single linkage 8 A"), ("DP", "density peaks 8 A")):
        kins = sorted(set(acc[way]) | {k for k in nref}, key=lambda k: k[1])
        M += ["", f"## {wname}", "", "| Kinase | Ref H (tang) | Ref K1 (tang) | " + " | ".join(c[2] for c in cols) + " |",
              "|---|---|---|" + "---|" * len(cols)]
        for k in kins:
            d = acc[way].get(k, {})
            for m, ps, _ in COLS:
                assert d.get(("K2", m, ps)) == d.get(("K1", m, ps)), (way, k, m, ps)
            cell = lambda s, m, ps: "".join(map(str, d[(s, m, ps)])) if (s, m, ps) in d else "-"
            hr = nref[k].get("H", ("0", ""))
            kr = nref[k].get("K1", ("0", ""))
            M.append(f"| {k[1]} ({k[0]}) | {hr[0]} ({hr[1]}) | {kr[0]} ({kr[1]}) | " +
                     " | ".join(f"{cell('H', m, ps)} → {cell('K1', m, ps)}" for m, ps, _ in cols) + " |")
    return M


def selftest():
    base = dict(way="SL", uniprot="U1", gene="G1", predset="pub", seed="-", n_ref="1", ref_tiers="1")
    rows = [dict(base, scen=s, method="P2", h1="0", h3="1", h5="1", h10="1") for s in ("H", "K1", "K2")]
    rows += [dict(base, scen=s, method="Q", seed=sd, h1="0", h3=str(int(sd == "2027")), h5="1", h10="1") for s in ("H", "K1", "K2") for sd in ("2026", "2027", "2028")]
    acc, nref = table(rows)
    assert acc["SL"][("U1", "G1")][("H", "Q", "pub")] == [0, 1, 3, 3]
    out = render(acc, nref)
    assert any("0111 → 0111" in l and "0133 → 0133" in l for l in out), out
    tr = rows + [dict(base, scen=s, method="DC", predset=p, seed="2026", h1="0", h3=str(int(p == "K2")), h5="1", h10="1") for s in ("H", "K1", "K2") for p in ("K1", "K2")]
    out = render(*table(tr), COLS + TRAINED)                  # K2-trained khac K1-trained: khong duoc assert
    assert any("0011 → 0011 | - → - | 0111 → 0111" in l for l in out), out
    bad = rows + [dict(base, scen="K2", method="c0", h1="1", h3="1", h5="1", h10="1")]
    try:
        render(*table(bad))
    except AssertionError:
        print("selftest ok: dem qua seed, dinh dang o, va bat duoc K2 khac K1")
        return
    raise AssertionError("khong bat duoc K2 khac K1")


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        selftest()
    else:
        acc, nref = table(list(csv.DictReader(open(sys.argv[1], encoding="utf-8"), delimiter="\t")))
        cols = COLS + TRAINED if "trained" in sys.argv else COLS
        M =["# K12 — hit theo tung kinase (2026-12-05)", "", __doc__.split("\n")[2], "Ref: so reference pocket T1-T3 cua kinase va tang cua chung (1/2/3).",
             "pub = experiments/pred; S1 = experiments/pred_single. K2 giong het K1 o moi o (da assert)."] + (
            ["K1/K2 = experiments/pred_k12 (mo hinh huan luyen lai tren nhan K1/K2); o cua chung cung la 'ref H → ref K1' (ref K2 = ref K1)."] if cols != COLS else []) + render(acc, nref, cols)
        open(sys.argv[2], "w", encoding="utf-8", newline="\n").write("\n".join(M) + "\n")
        print(f"{len(M)} dong -> {sys.argv[2]}")
