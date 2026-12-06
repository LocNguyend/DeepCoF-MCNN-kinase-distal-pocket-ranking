"""E1 (2026-12-02): hai phep cua phu luc G cua pocket_ranking/05_rules_predicted_pocket_2026-12-01.md.

  G1 — thi hanh P6 o phia du doan: dem predicted pocket toan-unknown (res - unk rong) va tai tinh
       Top-k khi loai chung khoi danh sach ung vien. P6 da viet san dieu nay; c1 chua thi hanh.
  G2 — phep kiem do ben nguong lien ket 6 A. NGUONG CHINH VAN 8 A. Doi dung mot thu: link 8,0 -> 6,0.

CHAY TREN SERVER GPU:
  cd C:/jupyter/Luck/ATPbinding-botlz/boltz_e0
  python -I -X utf8 pocket_ranking_in/e1_link6_unknown.py [--selftest] [--root <duong dan>]

Chi DOC experiments/, external/ va pocket_ranking_out/c1_pockets_<date>.tsv. Ghi vao pocket_ranking_out/.
Dung lai nguyen ham cua c1_pocket_ranking.py (read_reference, read_apo, read_pred, read_q, read_p2rank,
make_pockets, run_method, fmt, boot_ci); khong chep lai logic hit nao.
"""
import collections, csv, pathlib, statistics, sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import c1_pocket_ranking as c1

LINK6 = 6.0
STRATA = ("T1", "T2", "T3")


def kinases(refs):
    """Mau so cua P5, giong run_method: kinase co >=1 reference pocket khong thuoc T0."""
    return {u for u in refs if any(r["stratum"] in STRATA for r in refs[u])}


def group(rows, kin=()):
    """rows cua run_method hoac dong cua c1_pockets_<date>.tsv -> {uniprot: [dict(rank, res, ref)]}.
    Bo dong rank == 'ATP' (do la ban ghi ATP pocket, khong phai ung vien)."""
    by = collections.defaultdict(list)
    for r in rows:
        if str(r["rank"]) == "ATP":
            continue
        res = {int(x) for x in str(r["residues"]).split(",") if x}
        by[r["uniprot"]].append(dict(rank=int(r["rank"]), res=res, ref=r["matched_ref"]))
    for v in by.values():
        v.sort(key=lambda p: p["rank"])
    for u in kin:                 # kinase khong co ung vien nao van o trong mau so, tinh la truot
        by.setdefault(u, [])
    return dict(by)


def all_unknown(p, unk_u):
    """P6: pocket chi gom residue unknown -> res - unk rong (va pocket khong rong)."""
    return bool(p["res"]) and not (p["res"] - unk_u)


def recount(by_u, refs, unk, drop):
    """Tai tinh Top-k tu ban ghi pocket. drop=True thi loai pocket toan-unknown roi don hang len.
    Hop le vi pocket toan-unknown khong bao gio khop reference nao (jac tra 0,0 khi ca hai tap rong),
    nen viec bo no khong doi mot ghep doi nao, chi doi hang.
    -> (hits{k:{u}}, hits_t{t:{k:{u}}}, n_cand[], n_drop)"""
    hits = {k: {} for k in c1.KS}
    hits_t = {t: {k: {} for k in c1.KS} for t in STRATA}
    n_cand, n_drop = [], 0
    for u in sorted(by_u):
        rows = by_u[u]
        keep = [p for p in rows if not (drop and all_unknown(p, unk[u]))]
        n_drop += len(rows) - len(keep)
        n_cand.append(len(keep))
        for i, p in enumerate(keep, 1):
            p["nrank"] = i
        for k in c1.KS:
            hits[k][u] = int(any(p["ref"] and p["nrank"] <= k for p in keep))
            for t in STRATA:
                ids = {r["id"] for r in refs[u] if r["stratum"] == t}
                if ids:
                    hits_t[t][k][u] = int(any(p["ref"] in ids and p["nrank"] <= k for p in keep))
    return hits, hits_t, n_cand, n_drop


def rate(h):
    return sum(h.values()) / len(h) if h else float("nan")


def unk_stats(by_u, unk):
    """-> (n_pocket, n_all_unknown, n_in_top3, n_in_top10, f_unk cua pocket hang 1)"""
    n = na = t3 = t10 = 0
    f1 = []
    for u, rows in by_u.items():
        n += len(rows)
        for p in rows:
            if all_unknown(p, unk[u]):
                na += 1
                t3 += int(p["rank"] <= 3)
                t10 += int(p["rank"] <= 10)
        top = [p for p in rows if p["rank"] == 1]
        if top:
            f1.append(len(top[0]["res"] & unk[u]) / len(top[0]["res"]))
    return n, na, t3, t10, (statistics.mean(f1) if f1 else float("nan"))


def selftest():
    refs = {"U": [dict(id="r1", stratum="T2", res={10, 11, 12}), dict(id="r2", stratum="T3", res={50, 51})]}
    unk = {"U": {90, 91, 92, 93}}
    by = {"U": [dict(rank=1, res={90, 91, 92, 93}, ref=""),            # toan unknown -> an mot hang
                dict(rank=2, res={10, 11, 12, 13}, ref="r1"),
                dict(rank=3, res={1, 2, 3, 4}, ref=""),
                dict(rank=4, res={50, 51, 52, 53}, ref="r2")]}
    h, ht, nc, nd = recount({u: [dict(p) for p in v] for u, v in by.items()}, refs, unk, drop=False)
    assert nd == 0 and nc == [4] and h[1]["U"] == 0 and h[3]["U"] == 1 and h[10]["U"] == 1
    assert ht["T2"][3]["U"] == 1 and ht["T3"][3]["U"] == 0 and ht["T3"][10]["U"] == 1
    h2, ht2, nc2, nd2 = recount({u: [dict(p) for p in v] for u, v in by.items()}, refs, unk, drop=True)
    assert nd2 == 1 and nc2 == [3], (nd2, nc2)
    assert h2[1]["U"] == 1, "pocket khop r1 len hang 1 sau khi bo pocket toan-unknown"
    assert ht2["T3"][3]["U"] == 1, "pocket khop r2 len hang 3"
    refs2 = dict(refs, V=[dict(id="r3", stratum="T2", res={7, 8})])
    unk2 = dict(unk, V=set())
    g = group([dict(rank="ATP", uniprot="V", residues="", matched_ref="atp_core")], kinases(refs2))
    assert g == {"U": [], "V": []}, g
    h3, ht3, nc3, _ = recount(g, refs2, unk2, drop=True)
    assert h3[10]["V"] == 0 and nc3 == [0, 0] and ht3["T2"][10]["V"] == 0, "kinase 0 ung vien van o mau so"
    assert kinases({"A": [dict(stratum="T0")], "B": [dict(stratum="T3")]}) == {"B"}
    n, na, t3, t10, f1 = unk_stats(by, unk)
    assert (n, na, t3, t10) == (4, 1, 1, 1) and abs(f1 - 1.0) < 1e-9
    assert group([dict(rank="ATP", uniprot="U", residues="", matched_ref="atp_core"),
                  dict(rank=1, uniprot="U", residues="5,6", matched_ref="")]) == {
        "U": [dict(rank=1, res={5, 6}, ref="")]}
    print("selftest ok: group bo dong ATP, all_unknown, recount (don hang + theo tang), unk_stats")


def main():
    refs, atp, unk, clu, length = c1.read_reference()
    prot = sorted(refs)
    kin = kinases(refs)
    date = c1.newest("c0_inputs_*.tsv").stem.replace("c0_inputs_", "")
    c1.OUTD.mkdir(parents=True, exist_ok=True)
    M = [f"# E1 — phu luc G: pocket toan-unknown va nguong lien ket 6 A ({date}, chay 2026-12-02)", "",
         f"Sinh boi 'pocket_ranking/tools/e1_link6_unknown.py', root '{c1.ROOT}'.",
         "Chi doc; nguong chinh cua bai van la 8 A (Q2.2). Jaccard 0,25, hat giong 60, tran 10, "
         f"bootstrap {c1.BOOT} lan seed {c1.BOOT_SEED} — khong doi."]

    # ---------------------------------------------------------------- G1 tren bang da co (8 A)
    pf = c1.OUTD / f"c1_pockets_{date}.tsv"
    raw = list(csv.DictReader(open(pf, encoding="utf-8"), delimiter="\t"))
    methods = []
    for r in raw:
        if r["method"] not in methods:
            methods.append(r["method"])
    M += ["", "## G1 — predicted pocket toan-unknown (bang da co, 8 A)", "",
          f"Nguon: '{pf.name}', {len(raw)} dong, {len(methods)} phuong phap.", "",
          "| Phuong phap | pocket | toan-unknown | trong Top-3 | trong Top-10 | f_unk pocket hang 1 |",
          "|---|---:|---:|---:|---:|---:|"]
    g1 = {}
    for m in methods:
        by_u = group([r for r in raw if r["method"] == m], kin)
        g1[m] = by_u
        n, na, t3, t10, f1 = unk_stats(by_u, unk)
        M.append(f"| {m} | {n} | {na} | {t3} | {t10} | {f1:.3f} |")

    M += ["", "### Top-k truoc va sau khi thi hanh P6 (loai pocket toan-unknown)", "",
          "| Phuong phap | " + " | ".join(f"Top-{k} truoc" for k in c1.KS) + " | " +
          " | ".join(f"Top-{k} sau" for k in c1.KS) + " | Ung vien truoc | Ung vien sau |",
          "|---|" + "---|" * (2 * len(c1.KS) + 2)]
    for m in methods:
        a = recount({u: [dict(p) for p in v] for u, v in g1[m].items()}, refs, unk, drop=False)
        b = recount({u: [dict(p) for p in v] for u, v in g1[m].items()}, refs, unk, drop=True)
        cells = [f"{rate(a[0][k]):.3f}" for k in c1.KS] + [f"{rate(b[0][k]):.3f}" for k in c1.KS]
        M.append(f"| {m} | " + " | ".join(cells) +
                 f" | {statistics.mean(a[2]):.1f} | {statistics.mean(b[2]):.1f} |")
    M += ["", "Tang T1/T2/T3 sau khi thi hanh P6:", "",
          "| Phuong phap | " + " | ".join(f"{t} Top-3" for t in STRATA) + " | " +
          " | ".join(f"{t} Top-10" for t in STRATA) + " |", "|---|" + "---|" * 6]
    for m in methods:
        b = recount({u: [dict(p) for p in v] for u, v in g1[m].items()}, refs, unk, drop=True)
        cells = [f"{rate(b[1][t][3]):.3f}" for t in STRATA] + [f"{rate(b[1][t][10]):.3f}" for t in STRATA]
        M.append(f"| {m} | " + " | ".join(cells) + " |")

    # ---------------------------------------------------------------- G2 link 6 A
    coords = {u: c1.read_apo(u) for u in prot}
    runs = collections.defaultdict(dict)        # runs[link][name] = ket qua run_method
    for cond in ("0", "1"):
        sc = {u: c1.read_q(u, cond, "max")[0] for u in prot}
        for link in (c1.LINK, LINK6):
            pk = {u: c1.make_pockets(sc[u], coords[u], c1.NSEED, link=link) for u in prot}
            runs[link][f"Probe-only c{cond} (max)"] = c1.run_method(
                f"Probe-only c{cond} (max)", pk, refs, atp, unk, clu)
    for label, files in c1.MODELS.items():
        for fn in files:
            sc = c1.read_pred(fn)
            seed = fn.split("-")[-1] if fn.endswith(("7", "8")) else "s2026"
            name = f"{label} [{seed}]"
            for link in (c1.LINK, LINK6):
                pk = {u: c1.make_pockets(sc[u], coords[u], c1.NSEED, link=link) for u in prot}
                runs[link][name] = c1.run_method(name, pk, refs, atp, unk, clu)

    names = list(runs[c1.LINK])
    M += ["", f"## G2 — nguong lien ket {c1.LINK:.0f} A (moc) so voi {LINK6:.0f} A (do ben)", "",
          "P2Rank khong qua buoc gom nen khong co o day. Khoang trong ngoac la cluster bootstrap.", "",
          "| Phuong phap | Link | Top-1 | Top-3 | Top-5 | Top-10 | Ung vien/kinase |",
          "|---|---:|---|---|---|---|---:|"]
    for name in names:
        for link in (c1.LINK, LINK6):
            res = runs[link][name]
            M.append(f"| {name} | {link:.0f} A | " + " | ".join(c1.fmt(res, k) for k in c1.KS) +
                     f" | {statistics.mean(res['n_cand']):.1f} |")
    for t in STRATA:
        M += ["", f"### Tang {t}", "", "| Phuong phap | Link | Top-1 | Top-3 | Top-5 | Top-10 |",
              "|---|---:|---|---|---|---|"]
        for name in names:
            for link in (c1.LINK, LINK6):
                h = runs[link][name]["hits_t"][t]
                M.append(f"| {name} | {link:.0f} A | " +
                         " | ".join(f"{rate(h[k]):.3f}" if h[k] else "-" for k in c1.KS) + " |")

    # G1 ap lai tren ban 6 A: nhieu pocket hon thi pocket toan-unknown co the nhieu hon
    M += ["", f"### G1 ap lai o {LINK6:.0f} A", "",
          "| Phuong phap | pocket | toan-unknown | trong Top-3 | Top-3 truoc | Top-3 sau | Ung vien sau |",
          "|---|---:|---:|---:|---|---|---:|"]
    for name in names:
        by_u = group(runs[LINK6][name]["rows"], kin)
        n, na, t3, _, _ = unk_stats(by_u, unk)
        a = recount({u: [dict(p) for p in v] for u, v in by_u.items()}, refs, unk, drop=False)
        b = recount({u: [dict(p) for p in v] for u, v in by_u.items()}, refs, unk, drop=True)
        M.append(f"| {name} | {n} | {na} | {t3} | {rate(a[0][3]):.3f} | {rate(b[0][3]):.3f} "
                 f"| {statistics.mean(b[2]):.1f} |")

    M += ["", "Khong tuyen bo thang thua giua DeepCoF-MCNN va ESM2+Probe+MCNN tren tap nay (Q5).",
          "Nguong chinh cua bai van la 8 A; 6 A chi la mot dong do ben (phu luc G2)."]
    (c1.OUTD / f"e1_link6_unknown_{date}.md").write_text("\n".join(M) + "\n", encoding="utf-8")
    print("\n".join(M))


if __name__ == "__main__":
    selftest() if "--selftest" in c1.ARGV else main()
