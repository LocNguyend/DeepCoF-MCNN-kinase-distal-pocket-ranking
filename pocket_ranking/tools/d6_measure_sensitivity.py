"""D6: thu cac cach do khac cho bang pocket (pocket_ranking/08_rules_measure_sensitivity_2026-12-01.md).
THAM DO SAU KHI DA THAY KET QUA; bang chinh van la quy tac da khai bao.

CHAY TREN SERVER, chi dung CPU, canh c1:
  cd C:/jupyter/Luck/ATPbinding-botlz/boltz_e0
  python -I -X utf8 pocket_ranking_in/d6_measure_sensitivity.py [--selftest]

3 cach gom (K1 da khai bao, K2 lien ket 5 A, K3 boc dan quanh dinh) x 3 cach cham (M1 Jaccard 0,25; M2 tam-tam
<= 8 A va <= 4 A). Dung lai make_pockets, drop_atp, run_method cua c1; M2 chi thay ham c1.assign.
Ra: pocket_ranking_out/d6/d6_tables.md va d6_per_run.tsv
"""
import csv, importlib.util, pathlib, statistics, sys

import numpy as np

ARGV = sys.argv
ROOT = pathlib.Path(ARGV[ARGV.index("--root") + 1] if "--root" in ARGV else "C:/jupyter/Luck/ATPbinding-botlz/boltz_e0")
HERE = pathlib.Path(__file__).resolve().parent
DRAWS, SEED = 20, 2026
SPLITS = (("cong bo", ""), ("gpuref", "gpuref-"), ("sach", "clean-"))
KNAME = {"K1": "K1 - lien ket 8 A (da khai bao)", "K2": "K2 - lien ket 5 A", "K3": "K3 - boc dan quanh dinh, 8 A"}
MATCH = (("M1 - Jaccard >= 0,25 (da khai bao)", None), ("M2 - tam-tam <= 8 A", 8.0), ("M2 - tam-tam <= 4 A", 4.0))


def load_c1():
    spec = importlib.util.spec_from_file_location("c1", HERE / "c1_pocket_ranking.py")
    c1 = importlib.util.module_from_spec(spec)
    sys.argv = ["c1", "--root", str(ROOT)]          # c1 doc --root luc import
    spec.loader.exec_module(c1)
    return c1


def peel(c1, sc, coords, nseed, link=8.0):
    """K3 -> cung dang voi c1.make_pockets."""
    seeds = [q for q in sorted(sc, key=lambda q: (-sc[q], q))[:nseed] if q in coords]

    def near(a, b):
        return float(np.sqrt(((coords[a][:, None, :] - coords[b][None, :, :]) ** 2).sum(-1)).min()) <= link

    used, nocenter, out = set(), set(), []
    while True:
        c = next((q for q in seeds if q not in used and q not in nocenter), None)
        if c is None:
            break
        group = [q for q in seeds if q not in used and (q == c or near(c, q))]
        if len(group) < c1.MINPOCK:
            nocenter.add(c)
            continue
        keep = sorted(group, key=lambda q: (-sc[q], q))[:c1.CAP]
        used |= set(keep)
        top = sorted((sc[q] for q in keep), reverse=True)[:c1.TOPSC]
        out.append(dict(res=set(keep), score=sum(top) / len(top)))
    out.sort(key=lambda p: (-p["score"], -len(p["res"]), min(p["res"])))
    for i, p in enumerate(out, 1):
        p["rank"] = i
    return out


def cluster(c1, k, sc, coords):
    if k == "K3":
        return peel(c1, sc, coords, c1.NSEED)
    return c1.make_pockets(sc, coords, c1.NSEED, link={"K1": c1.LINK, "K2": 5.0}[k])


def centroid(res, coords):
    return np.array([x for q in sorted(res) for x in coords.get(q, [])]).mean(0)


def center_assign(maxd):
    """M2: ghep mot-mot theo khoang cach tam-tam, cap gan nhat truoc -> {ref_id: (hang ung vien, khoang cach)}."""
    def assign(pockets, refs, unk, thr):
        pairs = []
        for p in pockets:
            for r in refs:
                d = float(np.linalg.norm(p["cen"] - r["cen"]))
                if d <= maxd:
                    pairs.append((d, p["crank"], p, r))
        pairs.sort(key=lambda x: (x[0], x[1]))
        used_p, used_r, out = set(), set(), {}
        for d, cr, p, r in pairs:
            if id(p) in used_p or r["id"] in used_r:
                continue
            used_p.add(id(p)); used_r.add(r["id"]); out[r["id"]] = (cr, d)
        return out
    return assign


def metrics(c1, res):
    n = len(res["hits"][1])
    m = {"cand": statistics.mean(res["n_cand"])}
    for k in c1.KS:
        m[f"top{k}"] = sum(res["hits"][k].values()) / n
    for k in (3, 10):
        h = res["hits_t"]["T3"][k]
        m[f"T3top{k}"] = sum(h.values()) / len(h)
    m["cov10"] = res["cov"][10]
    return m


def selftest_synthetic(c1):
    coords = {i: np.array([[3.0 * i, 0, 0]]) for i in range(1, 21)}
    sc = {i: 1.0 / i for i in coords}
    assert [len(p["res"]) for p in c1.make_pockets(sc, coords, 20)] == [10]          # mot chuoi noi lien = mot khoi
    pk = peel(c1, sc, coords, 20)
    assert [sorted(p["res"]) for p in pk] == [list(range(i, i + 4)) for i in (1, 5, 9, 13, 17)], pk
    p = [dict(cen=np.zeros(3), crank=1)]
    r = [dict(id="a", cen=np.array([3.0, 0, 0])), dict(id="b", cen=np.array([6.0, 0, 0]))]
    assert center_assign(4.0)(p, r, set(), 0) == {"a": (1, 3.0)}
    assert center_assign(2.0)(p, r, set(), 0) == {}


def run_all(c1, only_published_k1m1=False):
    refs, atp, unk, clu, length = c1.read_reference()
    prot = sorted(refs)
    coords = {u: c1.read_apo(u) for u in prot}
    for u in prot:
        for r in refs[u]:
            r["cen"] = centroid(r["res"], coords[u])
    jaccard_assign = c1.assign

    scores = []                                     # (phuong phap, split, ten lan chay, {u: {pos: diem}})
    for cond in ("0", "1"):
        scores.append((f"Probe-only c{cond}", "-", f"Probe-only c{cond} (max)",
                       {u: c1.read_q(u, cond, "max")[0] for u in prot}))
    for split, prefix in SPLITS[:1] if only_published_k1m1 else SPLITS:
        for label, files in c1.MODELS.items():
            for fn in files:
                seed = fn.rsplit("-", 1)[1] if fn.endswith(("7", "8")) else "s2026"
                scores.append((label, split, f"{label} [{seed}]", c1.read_pred(prefix + fn)))
    if not only_published_k1m1:
        rng = np.random.RandomState(SEED)
        for d in range(DRAWS):
            scores.append(("diem ngau nhien", "-", f"ngau nhien {d}",
                           {u: {q: float(v) for q, v in enumerate(rng.random_sample(length[u]), 1)} for u in prot}))
    p2 = {u: c1.read_p2rank(u) for u in prot}

    for k in ("K1",) if only_published_k1m1 else KNAME:
        pockets = [("P2Rank", "-", "P2Rank (hang goc)", p2)]
        pockets += [(m, s, n, {u: cluster(c1, k, sc[u], coords[u]) for u in prot}) for m, s, n, sc in scores]
        for _, _, _, pk in pockets:
            for u in prot:
                for p in pk[u]:
                    p["cen"] = centroid(p["res"], coords[u])
        for mname, maxd in MATCH[:1] if only_published_k1m1 else MATCH:
            c1.assign = jaccard_assign if maxd is None else center_assign(maxd)
            for method, split, name, pk in pockets:
                yield k, mname, method, split, name, c1.run_method(name, pk, refs, atp, unk, clu)   # Q4 giu Jaccard 0,25
        c1.assign = jaccard_assign


def selftest():
    c1 = load_c1()
    selftest_synthetic(c1)
    date = c1.newest("c0_inputs_*.tsv").stem.replace("c0_inputs_", "")
    lines = (c1.OUTD / f"c1_main_table_{date}.md").read_text(encoding="utf-8").splitlines()
    known = {}
    for line in lines:
        c = [x.strip() for x in line.strip().strip("|").split("|")]
        if line.startswith("| ") and len(c) == 6 and "[" in c[1] and c[0] not in known:
            known[c[0]] = c[1:5]
    got = {name: [c1.fmt(res, k) for k in c1.KS] for *_, name, res in run_all(c1, only_published_k1m1=True)}
    assert len(got) == 9 and all(known[n] == v for n, v in got.items()), (got, known)
    print(f"selftest ok: peel va center_assign tren du lieu gia; K1 x M1 dung lai du {len(got)} dong x 4 cutoff "
          f"(kem khoang bootstrap) cua c1_main_table_{date}.md")


def main():
    c1 = load_c1()
    out = c1.OUTD / "d6"
    out.mkdir(parents=True, exist_ok=True)
    rows = [dict(K=k, M=m, method=meth, split=split, run=name, **metrics(c1, res))
            for k, m, meth, split, name, res in run_all(c1)]
    with open(out / "d6_per_run.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
    cols = ("cand", "top1", "top3", "top5", "top10", "T3top3", "T3top10", "cov10")
    M = ["# D6 - cac cach do khac (tham do SAU KHI da thay ket qua; bang chinh van la K1 x M1)", "",
         f"Mau so 43 kinase, 114 reference pocket. Hai model: trung binh 3 seed. Diem ngau nhien: trung binh {DRAWS} lan boc, seed {SEED}.",
         "Khong co phep kiem thong ke nao duoc khai bao, nen khong tuyen bo thang thua.", ""]
    for k in KNAME:
        for mname, _ in MATCH:
            cell = [r for r in rows if r["K"] == k and r["M"] == mname]
            M += [f"## {KNAME[k]} | {mname}", "",
                  "| Phuong phap | Split | Ung vien/kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Pocket thu hoi Top-10 /114 |",
                  "|---|---|---:|---|---|---|---|---|---|---:|"]
            for key in dict.fromkeys((r["method"], r["split"]) for r in cell):
                g = [r for r in cell if (r["method"], r["split"]) == key]
                v = {c: statistics.mean(r[c] for r in g) for c in cols}
                M.append(f"| {key[0]} | {key[1]} | {v['cand']:.1f} | " + " | ".join(f"{v[c]:.3f}" for c in cols[1:-1]) +
                         f" | {v['cov10']:.1f} |")
            M.append("")
    (out / "d6_tables.md").write_text("\n".join(M), encoding="utf-8", newline="\n")
    print("\n".join(M))


if __name__ == "__main__":
    selftest() if "--selftest" in ARGV else main()
