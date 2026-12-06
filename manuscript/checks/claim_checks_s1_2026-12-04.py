"""Checks of the numbers that the manuscript states about the single label, the folds and AURKA, recomputed from the stored files of
pocket_ranking/s1_data/ (labels, splits) - nothing is typed by hand. needles() returns the strings that must stand in the working file;
s1_splice.py marks a new claim line "verified" when it holds one of them.
  python -X utf8 checks/claim_checks_s1_2026-12-04.py            recompute and look every needle up in manuscript_tagged.md
  python -X utf8 checks/claim_checks_s1_2026-12-04.py --selftest recompute from the stored files and check the known counts (984, 17,699, 18,683, 35 clusters, folds)
"""
import collections, pathlib, random, sys

MS = pathlib.Path(__file__).resolve().parent.parent
DATA = MS.parent / "pocket_ranking" / "s1_data"
TAG = MS / "manuscript_tagged.md"
POCKET2 = "166,169-170,175,178-179,182-183,199-203,206"


def spans(s):
    o = set()
    for p in s.split(","):
        if p:
            a, _, b = p.partition("-")
            o |= set(range(int(a), int(b or a) + 1))
    return o


def labels():
    out = {}
    for l in (DATA / "s1_labels_single_2026-12-04.tsv").read_text(encoding="utf-8").splitlines()[1:]:
        u, n, pos, keep = l.split("\t")
        out[u] = (int(n), spans(pos), spans(keep))
    return out


def split(name):
    return [l.split("\t") for l in (DATA / name).read_text(encoding="utf-8").splitlines()[1:]]


def chain_stats(lab, draws=200, seed=2026):
    """Share of positives with another positive within w residues, observed and under random placement among the scored residues (seed 2026), and the share of runs of one residue."""
    def frac(d, w):
        hit = tot = 0
        for ps in d.values():
            s = set(ps)
            tot += len(ps)
            hit += sum(any((p + k) in s for k in range(-w, w + 1) if k) for p in ps)
        return hit / tot
    obs = {u: sorted(v[1]) for u, v in lab.items()}
    rnd, e4, e16 = random.Random(seed), 0, 0
    for _ in range(draws):
        d = {u: sorted(rnd.sample(sorted(v[2]), len(v[1]))) for u, v in lab.items()}
        e4 += frac(d, 4)
        e16 += frac(d, 16)
    runs = []
    for ps in obs.values():
        r = 1
        for a, b in zip(ps, ps[1:]):
            if b == a + 1:
                r += 1
            else:
                runs.append(r)
                r = 1
        runs.append(r)
    return frac(obs, 4), e4 / draws, frac(obs, 16), e16 / draws, len(runs), sum(r == 1 for r in runs) / len(runs)


def facts():
    lab = labels()
    sp = split("s1_split_single_2026-12-04.tsv")
    pos = sum(len(v[1]) for v in lab.values())
    kept = sum(len(v[2]) for v in lab.values())
    total = sum(v[0] for v in lab.values())
    assert all(v[1] <= v[2] for v in lab.values()), "a positive residue that is not kept"
    cl = collections.Counter(r[1] for r in sp)
    big = max(cl, key=cl.get)
    bigpos = sum(len(lab[r[0]][1]) for r in sp if r[1] == big)
    ak = lab["O14965"]
    p2 = spans(POCKET2)
    fold = {}
    for f in range(5):
        t = [r for r in sp if r[2] == str(f)]
        fold[f] = (len({r[1] for r in t}), len(t), sum(len(lab[r[0]][2]) for r in t), sum(len(lab[r[0]][1]) for r in t))
    val = [(sum(r[3 + f] == "validation" for r in sp), sum(len(lab[r[0]][1]) for r in sp if r[3 + f] == "validation")) for f in range(5)]
    return dict(n=len(lab), pos=pos, kept=kept, total=total, neg=kept - pos, clusters=len(cl), single=sum(v == 1 for v in cl.values()), big=cl[big], bigpos=bigpos,
                fold=fold, val=val, aurka=(ak[0], len(ak[1]), len(ak[2]), len(ak[2]) - len(ak[1]), ak[0] - len(ak[2])), p2=(len(p2), p2 <= ak[1]), long=sum(v[0] > 1022 for v in lab.values()))


def needles():
    return base_needles() + extra_needles()


def base_needles():
    f = facts()
    c4, e4, c16, e16, nruns, one = chain_stats(labels())
    return [f"{f['pos']} residues are positive", f"{f['neg']:,} negative", f"{f['kept']:,}", f"{f['total']:,} residues in {f['clusters']} sequence clusters",
            f"largest holds {f['big']} proteins and {f['bigpos']} ({100 * f['bigpos'] / f['pos']:.1f}%)", f"{f['single']} hold one protein",
            f"{100 * c4:.1f}%", f"{100 * e4:.1f}%", f"{100 * c16:.1f}%", f"{100 * e16:.1f}%", f"{100 * one:.1f}% of the {nruns} runs",
            f"{f['aurka'][1]} positive, {f['aurka'][3]} negative and {f['aurka'][4]} unknown", f"so that {f['aurka'][2]} residues are scored",
            f"the other four folds hold {f['fold'][1][0]}, {f['fold'][2][0]}, {f['fold'][3][0]} and {f['fold'][4][0]} clusters",
            f"holds {min(v[0] for v in f['val'])} to {max(v[0] for v in f['val'])} proteins and {min(v[1] for v in f['val'])} to {max(v[1] for v in f['val'])} positives, and the test part of fold 1 holds {f['fold'][1][1]} proteins and {f['fold'][1][3]} positives"]


SCORES = MS.parent / "pocket_ranking" / "results_s1" / "s1_test_scores_2026-12-04.md"
MINUS = chr(0x2212)


def scores():
    """model -> [(mean, sd)] over the five test measures, from the stored score file."""
    out = {}
    for l in SCORES.read_text(encoding="utf-8").splitlines():
        if l.startswith("| ") and "seeds)" in l:
            c = [x.strip() for x in l.strip("|").split("|")]
            out[c[0].replace(" (3 seeds)", "")] = [tuple(float(v) for v in x.split(" ± ")) for x in c[1:]]
    return out


def compare():
    """The four declared comparisons: the differences from ESM2+MCNN in the five measures, as the text writes them, and whether each is larger than the larger SD of the two models."""
    sc, res = scores(), {}
    for name, m in (("C1", "DeepCoF-MCNN"), ("C2", "ESM2+Pairformer+MCNN"), ("C3", "ESM2+Geometry+MCNN"), ("C4", "ESM2+Probe+MCNN")):
        d = [round(a[0] - b[0], 4) for a, b in zip(sc[m], sc["ESM2+MCNN"])]
        big = [abs(a[0] - b[0]) > max(a[1], b[1]) for a, b in zip(sc[m], sc["ESM2+MCNN"])]
        txt = [("+" if x >= 0 else MINUS) + f"{abs(x):.4f}" for x in d]
        res[name] = (", ".join(txt[:4]) + " and " + txt[4], big)
    return res


def nine():
    """Counts of the nine combinations (supplementary tables S1 to S9), sequence-cluster split, and of the change from sequence to domain split, from the generator of the tables."""
    import importlib.util
    spec = importlib.util.spec_from_file_location("mk", MS / "checks" / "s1_make_tables.py")
    mk = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mk)
    t3 = []
    for _, rows in mk.d6_blocks():
        d = {}
        for r in rows[2:]:
            c = [x.strip() for x in r.strip("|").split("|")]
            d[(c[0], c[1])] = float(c[4])
        t3.append(d)
    def cnt(a, b, sa="seq", sb="-"):
        up = sum(d[(a, sa)] > d[(b, sb)] for d in t3)
        dn = sum(d[(a, sa)] < d[(b, sb)] for d in t3)
        return up, dn
    out = {}
    for m in ("DeepCoF-MCNN", "ESM2+Probe+MCNN"):
        out[m] = dict(adp=cnt(m, "Probe-only c1"), rnd=cnt(m, "diem ngau nhien"), p2=cnt(m, "P2Rank"), dom=cnt(m, m, "dom", "seq"))
    return out


LONG6 = MS.parent / "pocket_ranking" / "results_long6_s1" / "long6_counts.tsv"
X5L6 = MS.parent / "pocket_ranking" / "results_meanshift" / "x5_long6_counts_2026-12-07.tsv"   # the same rows with mean-shift (construction ms) added


def long6():
    """Six long kinases (results_long6_s1/long6_counts.tsv): kinases matched at Top-3 by density peaks per seed, and candidates per kinase (mean, SD over three seeds) for the two models."""
    import statistics
    rows = [dict(zip("construction method seed name n_kinase h1 h3 h5 h10 cand".split(), l.split(chr(9)))) for l in X5L6.read_text(encoding="utf-8").splitlines()[1:] if l]
    def sel(c, m, col):
        return [int(r[col]) for r in rows if r["construction"] == c and r["method"] == m]
    ms = lambda v: f"{statistics.mean(v) / 6:.1f} ± {statistics.stdev(v) / 6:.1f}"
    return dict(dc_ms_top3=sel("ms", "DC", "h3"), q_ms_top3=sel("ms", "Q", "h3"), cand_ms=(ms(sel("ms", "Q", "cand")), ms(sel("ms", "DC", "cand"))), dc_top3=sel("dp", "DC", "h3"), q_top3=sel("dp", "Q", "h3"), cand_dp=(ms(sel("dp", "Q", "cand")), ms(sel("dp", "DC", "cand"))), cand_sl=(ms(sel("sl", "Q", "cand")), ms(sel("sl", "DC", "cand"))),
                n=len({r["n_kinase"] for r in rows}), t3=[int(r["h3"]) for r in rows if r["method"] == "P2"])


def extra_needles():
    c, n = compare(), nine()
    d, q = n["DeepCoF-MCNN"], n["ESM2+Probe+MCNN"]
    sc = scores()
    mlp, mcnn = sc["ESM2+MLP"], sc["ESM2+MCNN"]
    dif = [abs(a[0] - b[0]) for a, b in zip(mcnn, mlp)]
    return [f"C1, DeepCoF-MCNN against ESM2+MCNN: {c['C1'][0]}", f"C2, ESM2+Pairformer+MCNN against ESM2+MCNN: {c['C2'][0]}", f"C3, ESM2+Geometry+MCNN against ESM2+MCNN: {c['C3'][0]}",
            f"C4, ESM2+Probe+MCNN against ESM2+MCNN: {c['C4'][0]}",
            f"in {d['adp'][0]} and a lower one in {d['adp'][1]}, ESM2+Probe+MCNN had a lower one in all {q['adp'][1]}, and both models were above random residue scores in all {min(d['rnd'][0], q['rnd'][0])}",
            f"DeepCoF-MCNN was above in {d['p2'][0]} and below in {d['p2'][1]}, and ESM2+Probe+MCNN was below in all {q['p2'][1]}",
            f"by {min(dif):.4f} to {max(dif):.4f} in absolute value"] + long6_needles()


def long6_needles():
    l = long6()
    return [f"Mean-shift gave {l['cand_ms'][0]} candidates per kinase for ESM2+Probe+MCNN and {l['cand_ms'][1]} for DeepCoF-MCNN, density peaks {l['cand_dp'][0]} and {l['cand_dp'][1]}, and single linkage {l['cand_sl'][0][:3]} and {l['cand_sl'][1][:3]}",
            f"for ESM2+Probe+MCNN ({l['q_ms_top3'][0]}, {l['q_ms_top3'][1]} and {l['q_ms_top3'][2]} kinases in the seeds 2026, 2027 and 2028)",
            f"that is {l['q_top3'][0]}, {l['q_top3'][1]} and {l['q_top3'][2]} of the six kinases for ESM2+Probe+MCNN and {l['dc_top3'][0]}, {l['dc_top3'][1]} and {l['dc_top3'][2]} for DeepCoF-MCNN"]


def selftest():
    f = facts()
    assert (f["n"], f["pos"], f["neg"], f["kept"], f["total"], f["clusters"]) == (44, 984, 17699, 18683, 25673, 35), f
    assert f["fold"] == {0: (1, 8, 2696, 451), 1: (4, 4, 1485, 31), 2: (8, 9, 3580, 151), 3: (12, 13, 5960, 182), 4: (10, 10, 4962, 169)}, f["fold"]
    assert [v[0] for v in f["val"]] == [7, 8, 7, 6, 7] and [v[1] for v in f["val"]] == [107, 143, 96, 93, 93], f["val"]
    assert f["aurka"] == (403, 54, 258, 204, 145) and f["p2"] == (14, True) and f["long"] == 4 and (f["single"], f["big"], f["bigpos"]) == (32, 8, 451), f
    c4, e4, c16, e16, nruns, one = chain_stats(labels(), draws=20)
    assert abs(c4 - 0.9197) < 1e-3 and abs(c16 - 0.9787) < 1e-3 and nruns == 552 and abs(one - 0.6051) < 1e-3 and 0.5 < e4 < 0.6 and 0.8 < e16 < 0.87
    c = compare()
    assert c["C1"][1] == [True] * 5 and c["C2"][1] == [True] * 5 and c["C3"][1] == [True, False, False, True, False] and c["C4"][1] == [True, True, False, True, False], c
    assert c["C4"][0].endswith(MINUS + "0.0552") and c["C1"][0].startswith("+0.0581, +0.0612"), c
    n = nine()
    assert n["DeepCoF-MCNN"]["adp"] == (2, 7) and n["ESM2+Probe+MCNN"]["adp"] == (0, 9) and n["DeepCoF-MCNN"]["p2"] == (3, 6) and n["DeepCoF-MCNN"]["dom"] == (4, 5) and n["ESM2+Probe+MCNN"]["dom"] == (8, 1), n
    assert len(extra_needles()) == 10 and long6()["dc_ms_top3"] == [1, 1, 1] and long6()["q_ms_top3"] == [1, 1, 2] and long6()["cand_ms"] == ("5.7 ± 0.3", "5.1 ± 0.8") and long6()["dc_top3"] == [2, 0, 1] and long6()["q_top3"] == [1, 1, 1] and long6()["cand_dp"] == ("4.3 ± 0.1", "4.7 ± 0.3") and long6()["cand_sl"][0].startswith("1.0") and long6()["cand_sl"][1].startswith("0.9")
    assert spans("1-3,5") == {1, 2, 3, 5}
    print("selftest ok: 44 proteins, 984 positive, 17,699 negative, 18,683 scored, 35 clusters, folds, validation parts, AURKA 403/54/258/204/145 with the 14 residues of the second pocket among its positives")


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        selftest()
    else:
        text = TAG.read_text(encoding="utf-8")
        miss = [n for n in needles() if n not in text]
        print("needles:", len(needles()), "missing:", miss or "none")
        sys.exit(1 if miss else 0)
