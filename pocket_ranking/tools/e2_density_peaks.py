"""E2 (2026-12-02): phu luc H cua pocket_ranking/05_rules_predicted_pocket_2026-12-01.md.

Gom predicted pocket bang DENSITY PEAKS (Rodriguez & Laio 2014) thay vi thanh phan lien thong,
doi dung mot thu so voi Q2: buoc gan residue vao cum. Hat giong 60, nguong 8 A, MINPOCK 4,
tran 10, trung binh 5 diem cao nhat, Jaccard 0,25, bootstrap 1000 seed 2026 — khong doi.
CACH GOM CHINH CUA BAI VAN LA Q2 (single-linkage 8 A); day chi la mot dong do ben.

CHAY TREN SERVER GPU:
  cd C:/jupyter/Luck/ATPbinding-botlz/boltz_e0
  python -I -X utf8 pocket_ranking_in/e2_density_peaks.py [--selftest] [--root <duong dan>]

Chi DOC experiments/ va external/. Ghi vao pocket_ranking_out/.
Dung lai ham cua c1_pocket_ranking.py (read_reference, read_apo, read_pred, read_q, run_method, fmt).
"""
import collections, pathlib, statistics, sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import c1_pocket_ranking as c1

STRATA = ("T1", "T2", "T3")


def dmin(A, B):
    """Khoang cach nho nhat giua nguyen tu nang cua hai residue, y nhu c1.components."""
    return float(np.sqrt(((A[:, None, :] - B[None, :, :]) ** 2).sum(-1)).min())


def dp_components(seeds, coords, sc, link):
    """H2: moi hat giong noi vao hat giong DIEM CAO HON gan nhat; neu khoang cach > link hoac khong co
    hat giong nao diem cao hon thi no la mot CUC DAI DIA PHUONG va mo pocket moi.
    -> (cac cum, so cuc dai dia phuong)"""
    seeds = [s for s in seeds if s in coords]
    order = sorted(seeds, key=lambda q: (-sc[q], q))     # tat dinh khi hoa diem: vi tri nho truoc
    parent = {}
    for i, s in enumerate(order):
        best, bd = None, float("inf")
        for t in order[:i]:                               # chi cac hat giong diem cao hon
            d = dmin(coords[s], coords[t])
            if d < bd:
                best, bd = t, d
        parent[s] = best if (best is not None and bd <= link) else None

    def root(s):
        while parent[s] is not None:
            s = parent[s]
        return s

    g = collections.defaultdict(set)
    for s in order:
        g[root(s)].add(s)
    return list(g.values()), sum(1 for s in order if parent[s] is None)


def make_pockets_dp(sc, coords, nseed, link=c1.LINK):
    """Q2.1 + H2 + Q3: giong c1.make_pockets nhung cum lay tu density peaks. -> ([pocket], n_peak)"""
    seeds = sorted(sc, key=lambda q: (-sc[q], q))[:nseed]
    comps, npeak = dp_components(seeds, coords, sc, link)
    out = []
    for comp in comps:
        if len(comp) < c1.MINPOCK:
            continue
        keep = sorted(comp, key=lambda q: (-sc[q], q))[:c1.CAP]
        top = sorted((sc[q] for q in keep), reverse=True)[:c1.TOPSC]
        out.append(dict(res=set(keep), score=sum(top) / len(top)))
    out.sort(key=lambda p: (-p["score"], -len(p["res"]), min(p["res"])))
    for i, p in enumerate(out, 1):
        p["rank"] = i
    return out, npeak


def rate(h):
    return sum(h.values()) / len(h) if h else float("nan")


def selftest():
    # mot day thang deu 3 A, diem giam dan -> moi hat giong co hang xom cao hon trong 8 A -> mot cum
    line = {i: np.array([[3.0 * i, 0.0, 0.0]]) for i in range(5)}
    sc = {i: 1.0 - 0.1 * i for i in line}
    comps, npk = dp_components(list(line), line, sc, 8.0)
    assert len(comps) == 1 and npk == 1, (comps, npk)

    # hai cuc dai trong CUNG mot thanh phan lien thong 8 A: single-linkage cho 1 cum, density peaks cho 2
    sc2 = {0: 0.9, 1: 0.5, 2: 0.3, 3: 0.6, 4: 0.8}
    comps2, npk2 = dp_components(list(line), line, sc2, 8.0)
    assert len(c1.components(list(line), line, 8.0)) == 1          # moc: cach gom cu
    assert len(comps2) == 2 and npk2 == 2, (comps2, npk2)
    assert comps2[0] | comps2[1] == {0, 1, 2, 3, 4} and not (comps2[0] & comps2[1])
    assert {0, 1} in comps2 and {2, 3, 4} in comps2, comps2        # 2 gan 3 (3 A) hon la gan 1

    # hai cum cach xa nhau van tach, va MINPOCK loc cum nho
    far = dict(line); far.update({9: np.array([[100.0, 0, 0]]), 10: np.array([[103.0, 0, 0]])})
    scf = dict(sc); scf.update({9: 0.95, 10: 0.4})
    comps3, npk3 = dp_components(list(far), far, scf, 8.0)
    assert len(comps3) == 2 and npk3 == 2
    pk, npk4 = make_pockets_dp(scf, far, 20)
    assert [sorted(p["res"]) for p in pk] == [[0, 1, 2, 3, 4]] and npk4 == 2   # cum {9,10} bi MINPOCK loai
    assert abs(pk[0]["score"] - (1.0 + 0.9 + 0.8 + 0.7 + 0.6) / 5) < 1e-9

    # tran 10 residue theo diem, giong Q3
    big = {i: np.array([[float(i), 0, 0]]) for i in range(1, 21)}
    pk2, _ = make_pockets_dp({i: 1.0 / i for i in big}, big, 20)
    assert len(pk2[0]["res"]) == c1.CAP and pk2[0]["res"] == set(range(1, c1.CAP + 1))
    print("selftest ok: dp_components (day thang, hai cuc dai trong mot thanh phan, cum xa), "
          "make_pockets_dp (MINPOCK, tran 10, trung binh top 5)")


def main():
    refs, atp, unk, clu, length = c1.read_reference()
    prot = sorted(refs)
    date = c1.newest("c0_inputs_*.tsv").stem.replace("c0_inputs_", "")
    c1.OUTD.mkdir(parents=True, exist_ok=True)
    coords = {u: c1.read_apo(u) for u in prot}

    runs, peaks = collections.defaultdict(dict), {}
    sources = []
    for cond in ("0", "1"):
        sources.append((f"Probe-only c{cond} (max)", {u: c1.read_q(u, cond, "max")[0] for u in prot}))
    for label, files in c1.MODELS.items():
        for fn in files:
            seed = fn.split("-")[-1] if fn.endswith(("7", "8")) else "s2026"
            sources.append((f"{label} [{seed}]", c1.read_pred(fn)))

    for name, sc in sources:
        pk_old = {u: c1.make_pockets(sc[u], coords[u], c1.NSEED) for u in prot}
        pk_new, npk = {}, []
        for u in prot:
            pk_new[u], n = make_pockets_dp(sc[u], coords[u], c1.NSEED)
            npk.append(n)
        peaks[name] = statistics.mean(npk)
        runs["Q2 single-linkage"][name] = c1.run_method(name, pk_old, refs, atp, unk, clu)
        runs["H density peaks"][name] = c1.run_method(name, pk_new, refs, atp, unk, clu)

    ways = ["Q2 single-linkage", "H density peaks"]
    names = [n for n, _ in sources]
    M = [f"# E2 — phu luc H: gom pocket bang density peaks ({date}, chay 2026-12-02)", "",
         f"Sinh boi 'pocket_ranking/tools/e2_density_peaks.py', root '{c1.ROOT}'.",
         f"Nguong 8 A, hat giong {c1.NSEED}, MINPOCK {c1.MINPOCK}, tran {c1.CAP}, trung binh {c1.TOPSC}, "
         f"Jaccard {c1.JAC}, bootstrap {c1.BOOT} seed {c1.BOOT_SEED} — khong doi.",
         "Cach gom chinh cua bai van la Q2 (single-linkage 8 A); day la mot dong do ben.", "",
         "| Phuong phap | Cach gom | Top-1 | Top-3 | Top-5 | Top-10 | Ung vien/kinase | Cuc dai/kinase |",
         "|---|---|---|---|---|---|---:|---:|"]
    for name in names:
        for w in ways:
            res = runs[w][name]
            M.append(f"| {name} | {w} | " + " | ".join(c1.fmt(res, k) for k in c1.KS) +
                     f" | {statistics.mean(res['n_cand']):.1f} | " +
                     (f"{peaks[name]:.1f} |" if w == ways[1] else "- |"))
    for t in STRATA:
        M += ["", f"## Tang {t}", "", "| Phuong phap | Cach gom | Top-1 | Top-3 | Top-5 | Top-10 |",
              "|---|---|---|---|---|---|"]
        for name in names:
            for w in ways:
                h = runs[w][name]["hits_t"][t]
                M.append(f"| {name} | {w} | " +
                         " | ".join(f"{rate(h[k]):.3f}" if h[k] else "-" for k in c1.KS) + " |")
    M += ["", "## Do phu reference pocket (so pocket thu hoi duoc / tong)", ""]
    r0 = runs[ways[0]][names[0]]
    tot = sum(r0["tot_ref"].values())
    M += ["| Phuong phap | Cach gom | " + " | ".join(f"Top-{k}" for k in c1.KS) + " |",
          "|---|---|" + "---|" * len(c1.KS)]
    for name in names:
        for w in ways:
            res = runs[w][name]
            M.append(f"| {name} | {w} | " + " | ".join(f"{res['cov'][k]}/{tot}" for k in c1.KS) + " |")
    M += ["", "Khong tuyen bo thang thua giua DeepCoF-MCNN va ESM2+Probe+MCNN tren tap nay (Q5).",
          "Cach gom chinh cua bai khong doi (phu luc H4)."]
    (c1.OUTD / f"e2_density_peaks_{date}.md").write_text("\n".join(M) + "\n", encoding="utf-8")
    print("\n".join(M))


if __name__ == "__main__":
    selftest() if "--selftest" in c1.ARGV else main()
