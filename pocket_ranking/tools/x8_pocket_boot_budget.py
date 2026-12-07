"""X8 (2026-12-07): bootstrap theo cum kinase va so ung vien cho ket qua xep hang pocket, tu x6_per_kinase.tsv. Quy tac: pocket_ranking/26_rules_review_q1_extra_analyses_2026-12-07.md (muc B va C).
Resample cum co hoan lai (cum cua kinase, 1000 lan, seed 2026), cung resample cho moi seed va moi phuong phap; moi lan resample tinh hit rate cua tung seed roi lay trung binh ba seed; khoang = phan vi 2,5 va 97,5.
Chenh lech voi DeepCoF-MCNN (DC) tinh tren cung resample. Tang T1..T3: chi tinh tren cac kinase co reference pocket o tang do. So ung vien duoc dua ra o Top-k = trung binh min(k, so ung vien cua kinase).
  --selftest   (local)   du lieu tong hop: khoang chua gia tri goc, hit rate dung, so ung vien
  run          (server)  python -I -X utf8 tools/x8_pocket_boot_budget.py run  (doc pocket_ranking_out/x6/x6_per_kinase.tsv, ghi pocket_ranking_out/x6/x8_pocket.tsv)"""
import collections, os, random, statistics, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))
BOOT, BSEED = 1000, 2026
TAB, NL = chr(9), chr(10)
KS10 = tuple(range(1, 11))
METRICS = [f"h{k}" for k in KS10] + [f"{t}_h{k}" for t in ("T1", "T2", "T3") for k in (3, 10)]


def read(path):
    L = open(path, encoding="utf-8").read().splitlines(); head = L[0].split(TAB)
    return [dict(zip(head, l.split(TAB))) for l in L[1:] if l]


def groups(rows):
    """-> {(split, method): {seed: {kinase: row}}}"""
    g = collections.defaultdict(lambda: collections.defaultdict(dict))
    for r in rows: g[(r["split"], r["method"])][r["seed"]][r["kinase"]] = r
    return g


def rate(runs, metric, kin):
    """media sobre seeds de la tasa de la metrica en los kinasas 'kin' (lista, con repeticion); tier NA se omite."""
    vals = []
    for seed, d in runs.items():
        x = [int(d[u][metric]) for u in kin if d[u][metric] != "NA"]
        vals.append(sum(x) / len(x) if x else float("nan"))
    return vals


def boot(g, split, B=BOOT, seed=BSEED):
    keys = sorted(m for (s, m) in g if s == split)
    ref = g[(split, keys[0])]; kin_all = sorted(next(iter(ref.values())))
    clu = {u: next(iter(ref.values()))[u]["cluster"] for u in kin_all}
    members = collections.defaultdict(list)
    for u in kin_all: members[clu[u]].append(u)
    cl = sorted(members); rnd = random.Random(seed)
    draws = {(m, k): np.zeros(B) for m in keys for k in METRICS}
    for b in range(B):
        kin = [u for c in (rnd.choice(cl) for _ in cl) for u in members[c]]
        for m in keys:
            for k in METRICS:
                v = [x for x in rate(g[(split, m)], k, kin) if x == x]
                draws[(m, k)][b] = sum(v) / len(v) if v else np.nan
    out = []
    for m in keys:
        runs = g[(split, m)]
        for k in METRICS:
            per = [x for x in rate(runs, k, kin_all) if x == x]
            if not per: continue
            d = draws[(m, k)]; lo, hi = np.nanpercentile(d, [2.5, 97.5])
            row = [split, m, k, f"{statistics.mean(per):.4f}", f"{statistics.stdev(per):.4f}" if len(per) > 1 else "NA", f"{lo:.4f}", f"{hi:.4f}"]
            if m != "DC" and (split, "DC") in g:
                dd = draws[(m, k)] - draws[("DC", k)]; dl, dh = np.nanpercentile(dd, [2.5, 97.5])
                dc = statistics.mean(x for x in rate(g[(split, "DC")], k, kin_all) if x == x)
                row += [f"{dc - statistics.mean(per):.4f}", f"{-dh:.4f}", f"{-dl:.4f}"]            # DC - m
            else: row += ["NA", "NA", "NA"]
            out.append(row)
    return out


def offered(g):
    """-> filas: split, method, k, media de min(k, n_cand) por kinase (media sobre seeds)."""
    out = []
    for (s, m), runs in sorted(g.items()):
        for k in KS10:
            v = [statistics.mean(min(k, int(r["n_cand"])) for r in d.values()) for d in runs.values()]
            out.append([s, m, f"offer{k}", f"{statistics.mean(v):.2f}", "NA", "NA", "NA", "NA", "NA", "NA"])
        v = [statistics.mean(int(r["n_cand"]) for r in d.values()) for d in runs.values()]
        out.append([s, m, "n_cand", f"{statistics.mean(v):.2f}", "NA", "NA", "NA", "NA", "NA", "NA"])
    return out


HEAD = ["split", "method", "metric", "mean", "sd_seeds", "ci_lo", "ci_hi", "DC_minus_method", "diff_lo", "diff_hi"]


def selftest():
    rnd = random.Random(3); rows = []
    for split in ("seq",):
        for m, p in (("DC", 0.6), ("P2", 0.3)):
            for sd in (("2026", "2027") if m == "DC" else ("-",)):
                for i in range(40):
                    h = [int(rnd.random() < p * min(1, 0.4 + 0.06 * k)) for k in KS10]
                    rows.append(dict(split=split, method=m, seed=sd, kinase=f"K{i}", cluster=f"c{i // 2}", n_cand="4", **{f"h{k}": str(h[k - 1]) for k in KS10},
                                     **{f"{t}_h{k}": ("NA" if t == "T3" else "1") for t in ("T1", "T2", "T3") for k in (3, 10)}))
    g = groups(rows); out = boot(g, "seq", B=200)
    o = {(r[1], r[2]): r for r in out}
    dc = o[("DC", "h3")]; assert float(dc[5]) <= float(dc[3]) <= float(dc[6]), dc
    assert ("DC", "T3_h3") not in o and o[("DC", "T1_h3")][3] == "1.0000"
    assert o[("P2", "h3")][4] == "NA" and o[("P2", "h3")][7] != "NA" and float(o[("P2", "h3")][7]) > 0
    off = {(r[1], r[2]): r for r in offered(g)}
    assert off[("DC", "offer10")][3] == "4.00" and off[("DC", "offer2")][3] == "2.00" and off[("DC", "n_cand")][3] == "4.00"
    print("selftest ok: intervalo contiene el valor, tier NA omitido, diferencia DC menos metodo, ofertas min(k, n_cand)")


def run():
    d = os.path.join(ROOT, "pocket_ranking_out", "x6")
    rows = read(os.path.join(d, "x6_per_kinase.tsv")); g = groups(rows); out = []
    for split in sorted({s for s, m in g}): out += boot(g, split)
    out += offered(g)
    open(os.path.join(d, "x8_pocket.tsv"), "w", encoding="utf-8", newline=NL).write(NL.join([TAB.join(HEAD)] + [TAB.join(r) for r in out]) + NL)
    print(f"ghi {len(out)} dong vao x8_pocket.tsv", flush=True)


if __name__ == "__main__":
    selftest() if "--selftest" in sys.argv else run() if "run" in sys.argv else print(__doc__)
