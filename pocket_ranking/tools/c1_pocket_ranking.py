"""C1 (giai doan C): gom predicted pocket, xep hang, khop voi reference pocket, ra BANG CHINH.

CHAY TREN SERVER GPU (cau truc apo Boltz-2, file diem out-of-fold va ket qua P2Rank chi co o do):
  cd C:/jupyter/Luck/ATPbinding-botlz/boltz_e0
  python -I -X utf8 pocket_ranking_in/c1_pocket_ranking.py [--selftest] [--root <duong dan>]

Thi hanh dung:
  - Q1-Q5 cua pocket_ranking/05_rules_predicted_pocket_2026-12-01.md (hat giong 60 residue, lien ket 8 A,
    pocket >= 4 residue, tran 10 residue, diem pocket = trung binh 5 diem cao nhat, P2Rank giu hang goc),
  - P4-P6 cua pocket_ranking/04_rules_pocket_2026-12-01.md (khop Jaccard >= 0,25 sau khi bo residue unknown,
    endpoint Top-3 per-kinase la chinh, mau so = kinase co >=1 ref_distal khong thuoc T0, bootstrap theo cum).

Chi DOC experiments/ va external/ cua server, khong sua gi o do; ghi vao pocket_ranking_out/.

Vao (upload tu may local vao pocket_ranking_in/): mot file duy nhat
  c0_inputs_<date>.tsv   ba bang cua giai doan A/B da dong goi boi pocket_ranking/tools/b3_pack_inputs.py
                         (ref = reference distal pocket + tang, atp = residue nen khe ATP frac 0,25,
                          unk = residue unknown + cum chuoi + chieu dai; vi tri nen thanh khoang)

Ra: pocket_ranking_out/c1_pockets_<date>.tsv, c1_main_table_<date>.md, c1_summary_<date>.txt
"""
import collections, csv, math, pathlib, random, statistics, sys

import numpy as np

ARGV = sys.argv
ROOT = pathlib.Path(ARGV[ARGV.index("--root") + 1] if "--root" in ARGV else "C:/jupyter/Luck/ATPbinding-botlz/boltz_e0")
IN = ROOT / "pocket_ranking_in"
OUTD = ROOT / "pocket_ranking_out"
APO = ROOT / "experiments/apo/structures"
PRED = ROOT / "experiments/pred"
QCON = ROOT / "experiments/q/contacts"
P2OUT = ROOT / "external/p2rank_out"

NSEED, NSEED_EXTRA = 60, (40, 100)          # Q2.1
LINK, LINK_CHECK = 8.0, (4.0, 5.0, 6.0, 10.0)   # Q2.2 va Q2.4
MINPOCK, CAP, TOPSC = 4, 10, 5              # Q2.3, Q3
JAC, JAC_EXTRA = 0.25, (0.1, 0.5)           # P4
KS = (1, 3, 5, 10)                          # P5
ATP_FRAC = 0.25                             # A2
BOOT, BOOT_SEED = 1000, 2026                # P5

MODELS = {"ESM2+Probe+MCNN": ["ESM2-MCNN+Q-p0.3", "ESM2-MCNN+Q-p0.3-s2027", "ESM2-MCNN+Q-p0.3-s2028"],
          "DeepCoF-MCNN": ["ESM2-MCNN+SGQ-p0.3", "ESM2-MCNN+SGQ-p0.3-s2027", "ESM2-MCNN+SGQ-p0.3-s2028"]}


# ---------------------------------------------------------------- doc du lieu
def newest(pat):
    c = [p for p in IN.glob(pat) if "only" not in p.name and "limit" not in p.name]
    assert c, f"khong co file {pat} trong {IN}"
    return max(c, key=lambda p: p.name)


def unpack(t):
    """'1-3,9' -> {1,2,3,9} (dang nen cua pocket_ranking/tools/b3_pack_inputs.py)"""
    out = set()
    for part in t.split(","):
        if not part:
            continue
        if "-" in part:
            a, b = part.split("-", 1)
            out |= set(range(int(a), int(b) + 1))
        else:
            out.add(int(part))
    return out


def read_reference():
    """c0_inputs_<date>.tsv (ba bang cua giai doan A/B da dong goi) -> refs, atp_core, unk, cluster, length"""
    refs, atp, unk, clu, length = collections.defaultdict(list), {}, {}, {}, {}
    for r in csv.DictReader(open(newest("c0_inputs_*.tsv"), encoding="utf-8"), delimiter="\t"):
        u, res = r["uniprot"], unpack(r["positions"])
        if r["kind"] == "ref":
            refs[u].append(dict(id=r["key"], res=res, stratum=r["extra"]))
        elif r["kind"] == "atp":
            assert abs(float(r["extra"]) - ATP_FRAC) < 1e-9, r["extra"]
            atp[u] = res
        else:
            unk[u], clu[u], length[u] = res, r["key"], int(r["extra"])
    assert set(refs) == set(atp) == set(unk), "ba bang khong cung tap protein"
    return dict(refs), atp, unk, clu, length


def read_apo(u):
    """-> {vi tri UniProt: mang toa do nguyen tu nang}. Cau truc apo giu chuoi day tu residue 1 nen
    label_seq_id = vi tri UniProt (xem docstring cua tools/ext_p2rank_to_pred.py tren server)."""
    names, out = [], collections.defaultdict(list)
    for line in open(APO / f"{u}.cif", encoding="utf-8"):
        if line.startswith("_atom_site."):
            names.append(line.strip()[len("_atom_site."):])
        elif names and line[:4] in ("ATOM", "HETA"):
            t = line.split()
            if len(t) != len(names):
                continue
            d = dict(zip(names, t))
            if d["type_symbol"] in ("H", "D") or d["label_seq_id"] in (".", "?"):
                continue
            out[int(d["label_seq_id"])].append((float(d["Cartn_x"]), float(d["Cartn_y"]), float(d["Cartn_z"])))
    return {k: np.array(v) for k, v in out.items()}


def read_pred(name):
    """experiments/pred/<name>.tsv -> {u: {pos: score}}"""
    out = collections.defaultdict(dict)
    for r in csv.DictReader(open(PRED / f"{name}.tsv", encoding="utf-8"), delimiter="\t"):
        out[r["uniprot"]][int(r["position"])] = float(r["score"])
    return dict(out)


def read_q(u, cond, agg):
    """Q1: diem residue cua baseline probe-only = max (hoac mean) f_fragment tren cac fragment co san."""
    per = collections.defaultdict(list)
    n = 0
    for f in sorted(QCON.glob(f"{u}_F*_c{cond}.tsv")):
        n += 1
        for r in csv.DictReader(open(f, encoding="utf-8"), delimiter="\t"):
            per[int(r["residue"])].append(float(r["f_fragment"]))
    f = max if agg == "max" else (lambda v: sum(v) / len(v))
    return {k: f(v) for k, v in per.items()}, n


def read_p2rank(u):
    """-> [dict(rank, res)] theo HANG GOC cua P2Rank, residue da cat con 10 theo diem residue cua no."""
    rs = {}
    for r in csv.DictReader(open(P2OUT / f"{u}.cif_residues.csv", encoding="utf-8", newline="")):
        k = {x.strip(): (v.strip() if v else "") for x, v in r.items()}
        rs[int(k["residue_label"])] = float(k["score"])
    out = []
    for r in csv.DictReader(open(P2OUT / f"{u}.cif_predictions.csv", encoding="utf-8", newline="")):
        k = {x.strip(): (v.strip() if v else "") for x, v in r.items()}
        res = {int(x.split("_")[1]) for x in k["residue_ids"].split() if "_" in x}
        res = set(sorted(res, key=lambda q: -rs.get(q, 0.0))[:CAP])
        out.append(dict(rank=int(k["rank"]), res=res, score=float(k["score"])))
    return sorted(out, key=lambda p: p["rank"])


# ---------------------------------------------------------------- gom pocket
def components(seeds, coords, link):
    """Q2.2-Q2.3: do thi tren hat giong, canh khi khoang cach nguyen tu nang <= link; -> cac thanh phan lien thong."""
    seeds = [s for s in seeds if s in coords]
    par = list(range(len(seeds)))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x

    for i in range(len(seeds)):
        A = coords[seeds[i]]
        for j in range(i + 1, len(seeds)):
            a, b = find(i), find(j)
            if a == b:
                continue
            B = coords[seeds[j]]
            if float(np.sqrt(((A[:, None, :] - B[None, :, :]) ** 2).sum(-1)).min()) <= link:
                par[a] = b
    g = collections.defaultdict(set)
    for i, s in enumerate(seeds):
        g[find(i)].add(s)
    return list(g.values())


def make_pockets(sc, coords, nseed, link=LINK):
    """Q2 + Q3 -> [dict(res, score, rank)] da xep hang."""
    seeds = sorted(sc, key=lambda q: (-sc[q], q))[:nseed]
    out = []
    for comp in components(seeds, coords, link):
        if len(comp) < MINPOCK:
            continue
        keep = sorted(comp, key=lambda q: (-sc[q], q))[:CAP]
        top = sorted((sc[q] for q in keep), reverse=True)[:TOPSC]
        out.append(dict(res=set(keep), score=sum(top) / len(top)))
    out.sort(key=lambda p: (-p["score"], -len(p["res"]), min(p["res"])))
    for i, p in enumerate(out, 1):
        p["rank"] = i
    return out


# ---------------------------------------------------------------- khop va cham diem
def jac(a, b, unk):
    """P4/P6: Jaccard sau khi bo residue unknown khoi CA HAI tap."""
    a, b = a - unk, b - unk
    return len(a & b) / len(a | b) if (a | b) else 0.0


def drop_atp(pockets, core, unk, thr):
    """Q4: bo DUNG MOT pocket khop tot nhat voi atp_core.
    P6: bo luon pocket chi gom residue unknown — no khong bao gio khop duoc reference nao (jac tra 0,0
    khi ca hai tap rong) nen de no lai la tinh no la truot, dung dieu P6 noi la khong tinh.
    -> (danh sach con lai da xep hang lai, hang goc da bo)."""
    best, bj = None, 0.0
    for p in pockets:
        v = jac(p["res"], core, unk)
        if v >= thr and v > bj:
            best, bj = p, v
    rest = [p for p in pockets if p is not best and p["res"] - unk]
    for i, p in enumerate(rest, 1):
        p["crank"] = i
    return rest, (best["rank"] if best else None), bj


def assign(pockets, refs, unk, thr):
    """P4: moi reference pocket duoc tinh mot lan, cap nao Jaccard cao nhat thi gan truoc.
    -> {ref_id: (hang trong danh sach ung vien, jaccard)}"""
    pairs = []
    for p in pockets:
        for r in refs:
            v = jac(p["res"], r["res"], unk)
            if v >= thr:
                pairs.append((v, p["crank"], p, r))
    pairs.sort(key=lambda x: (-x[0], x[1]))
    used_p, used_r, out = set(), set(), {}
    for v, cr, p, r in pairs:
        if id(p) in used_p or r["id"] in used_r:
            continue
        used_p.add(id(p)); used_r.add(r["id"]); out[r["id"]] = (cr, v)
    return out


def boot_ci(flags, clusters, n=BOOT, seed=BOOT_SEED):
    """Cluster bootstrap: lay lai cum co hoan, -> (thap, cao) phan vi 2,5 va 97,5."""
    by = collections.defaultdict(list)
    for u, f in flags.items():
        by[clusters[u]].append(f)
    keys = sorted(by)
    if not keys:
        return (float("nan"), float("nan"))
    rnd = random.Random(seed)
    vals = []
    for _ in range(n):
        s = [x for k in (rnd.choice(keys) for _ in keys) for x in by[k]]
        vals.append(sum(s) / len(s))
    vals.sort()
    return vals[int(0.025 * n)], vals[min(n - 1, int(0.975 * n))]


# ---------------------------------------------------------------- bang chinh
def run_method(name, pockets_by_u, refs, atp, unk, clu, thr=JAC):
    """-> dict ket qua cho mot phuong phap: hit rate theo k, do phu, hang goc cua ATP pocket, va ban ghi pocket."""
    kin = {u for u in refs if any(r["stratum"] in ("T1", "T2", "T3") for r in refs[u])}
    hits = {k: {} for k in KS}
    hits_t = {t: {k: {} for k in KS} for t in ("T1", "T2", "T3")}
    cov = {k: 0 for k in KS}
    cov_t = {t: {k: 0 for k in KS} for t in ("T1", "T2", "T3")}
    tot_ref = {t: 0 for t in ("T1", "T2", "T3")}
    atp_ranks, n_cand, rows = [], [], []
    for u in sorted(kin):
        use = [r for r in refs[u] if r["stratum"] in ("T1", "T2", "T3")]
        for r in use:
            tot_ref[r["stratum"]] += 1
        rest, arank, aj = drop_atp(pockets_by_u[u], atp[u], unk[u], thr)
        atp_ranks.append(arank)
        n_cand.append(len(rest))
        got = assign(rest, use, unk[u], thr)
        for k in KS:
            ok = [r for r in use if r["id"] in got and got[r["id"]][0] <= k]
            hits[k][u] = int(bool(ok))
            cov[k] += len(ok)
            for t in ("T1", "T2", "T3"):
                sub = [r for r in use if r["stratum"] == t]
                if sub:
                    hk = [r for r in sub if r["id"] in got and got[r["id"]][0] <= k]
                    hits_t[t][k][u] = int(bool(hk))
                    cov_t[t][k] += len(hk)
        for p in rest:
            m = [(rid, v) for rid, (cr, v) in got.items() if cr == p["crank"]]
            rows.append(dict(method=name, uniprot=u, rank=p["crank"], rank_raw=p["rank"], n_res=len(p["res"]),
                             score=f"{p['score']:.6f}", matched_ref=m[0][0] if m else "",
                             jaccard=f"{m[0][1]:.3f}" if m else "", residues=",".join(map(str, sorted(p["res"])))))
        rows.append(dict(method=name, uniprot=u, rank="ATP", rank_raw=arank if arank else "", n_res=len(atp[u]),
                         score="", matched_ref="atp_core", jaccard=f"{aj:.3f}" if arank else "", residues=""))
    return dict(name=name, kinases=sorted(kin), hits=hits, hits_t=hits_t, cov=cov, cov_t=cov_t,
                tot_ref=tot_ref, atp_ranks=atp_ranks, n_cand=n_cand, rows=rows, clu=clu)


def fmt(res, k):
    h = res["hits"][k]
    r = sum(h.values()) / len(h) if h else float("nan")
    lo, hi = boot_ci(h, res["clu"])
    return f"{r:.3f} [{lo:.3f}–{hi:.3f}]"


# ---------------------------------------------------------------- tu kiem
def selftest():
    coords = {1: np.array([[0.0, 0, 0]]), 2: np.array([[3.0, 0, 0]]), 3: np.array([[6.0, 0, 0]]),
              4: np.array([[9.0, 0, 0]]), 50: np.array([[100.0, 0, 0]]), 51: np.array([[103.0, 0, 0]]),
              52: np.array([[106.0, 0, 0]]), 53: np.array([[109.0, 0, 0]])}
    comp = components(list(coords), coords, 8.0)
    assert sorted(map(len, comp)) == [4, 4], comp            # hai cum cach nhau 91 A
    assert len(components(list(coords), coords, 2.0)) == 8    # duoi 3 A thi khong canh nao
    sc = {1: .9, 2: .8, 3: .7, 4: .6, 50: .5, 51: .4, 52: .3, 53: .2}
    pk = make_pockets(sc, coords, 8)
    assert [p["rank"] for p in pk] == [1, 2] and pk[0]["res"] == {1, 2, 3, 4}
    assert abs(pk[0]["score"] - (0.9 + 0.8 + 0.7 + 0.6) / 4) < 1e-9     # it hon 5 residue thi trung binh het
    assert len(make_pockets(sc, coords, 8, link=2.0)) == 0              # moi pocket duoi 4 residue
    big = {i: np.array([[float(i), 0, 0]]) for i in range(1, 21)}
    pk2 = make_pockets({i: 1.0 / i for i in big}, big, 20)
    assert len(pk2[0]["res"]) == CAP and pk2[0]["res"] == set(range(1, CAP + 1))   # tran 10 theo diem
    assert abs(jac({1, 2, 3}, {2, 3, 4}, set()) - 0.5) < 1e-9
    assert abs(jac({1, 2, 3}, {2, 3, 4}, {4}) - 2 / 3) < 1e-9            # bo unknown khoi ca hai tap
    assert jac({1}, {2}, set()) == 0.0
    ps = [dict(res={1, 2, 3}, score=9, rank=1), dict(res={7, 8, 9}, score=8, rank=2)]
    rest, ar, _ = drop_atp([dict(p) for p in ps], {1, 2, 3}, set(), 0.25)
    assert ar == 1 and len(rest) == 1 and rest[0]["crank"] == 1
    rest2, ar2, _ = drop_atp([dict(p) for p in ps], {40, 41}, set(), 0.25)
    assert ar2 is None and [p["crank"] for p in rest2] == [1, 2]
    ps3 = [dict(res={1, 2, 3}, score=9, rank=1), dict(res={7, 8, 9}, score=8, rank=2)]
    rest3, _, _ = drop_atp([dict(p) for p in ps3], {40, 41}, {1, 2, 3}, 0.25)      # P6
    assert [p["res"] for p in rest3] == [{7, 8, 9}] and rest3[0]["crank"] == 1
    g = assign(rest2, [dict(id="r1", res={7, 8, 9}), dict(id="r2", res={1, 2, 3})], set(), 0.25)
    assert g["r2"][0] == 1 and g["r1"][0] == 2
    lo, hi = boot_ci({"a": 1, "b": 1, "c": 1}, {"a": "c1", "b": "c2", "c": "c3"})
    assert lo == 1.0 and hi == 1.0
    lo, hi = boot_ci({"a": 1, "b": 0}, {"a": "c1", "b": "c2"})
    assert 0.0 <= lo <= hi <= 1.0
    print("selftest ok: components, make_pockets (tran 10, trung binh top 5), jac bo unknown, drop_atp (Q4 + P6), assign, bootstrap")


# ---------------------------------------------------------------- main
def main():
    refs, atp, unk, clu, length = read_reference()
    prot = sorted(refs)
    OUTD.mkdir(parents=True, exist_ok=True)
    date = newest("c0_inputs_*.tsv").stem.replace("c0_inputs_", "")
    coords = {}
    for u in prot:
        coords[u] = read_apo(u)
    note = [f"C1 giai doan C, {date}; root {ROOT}",
            f"{len(prot)} protein co reference pocket; cau truc apo doc duoc: {sum(1 for u in prot if coords[u])}",
            f"residue co toa do trung binh {statistics.mean(len(coords[u]) for u in prot):.0f}; "
            f"chieu dai UniProt trung binh {statistics.mean(length[u] for u in prot):.0f}"]

    # Q2.4: phep kiem nguong lien ket tren reference pocket (phia nhan, khong dung diem model)
    note.append("")
    note.append("Phep kiem Q2.4 — reference pocket co lien thong ben trong o cac nguong (chi phia nhan):")
    allref = [(u, r) for u in prot for r in refs[u]]
    for lk in sorted(set((LINK,) + LINK_CHECK)):
        ok = 0
        for u, r in allref:
            res = [q for q in r["res"] if q in coords[u]]
            ok += int(len(res) <= 1 or len(components(res, coords[u], lk)) == 1)
        note.append(f"  {lk:4.1f} A: {ok}/{len(allref)} = {ok / len(allref):.1%}")

    # ---- cac phuong phap
    results, extra = [], []
    pk_p2 = {u: [dict(p) for p in read_p2rank(u)] for u in prot}
    for p in (q for u in prot for q in pk_p2[u]):
        p.setdefault("score", 0.0)
    results.append(run_method("P2Rank (hang goc)", pk_p2, refs, atp, unk, clu))

    qn = {}
    for cond in ("0", "1"):
        sc_all = {}
        for u in prot:
            sc, n = read_q(u, cond, "max")
            sc_all[u] = sc
            qn[(u, cond)] = n
        pk = {u: make_pockets(sc_all[u], coords[u], NSEED) for u in prot}
        results.append(run_method(f"Probe-only c{cond} (max)", pk, refs, atp, unk, clu))
    note.append("")
    note.append("Fragment co san cho moi protein (Q1): " +
                ", ".join(f"c{c}: " + "/".join(str(qn[(u, c)]) for u in prot[:3]) + " ..." for c in ("0", "1")))
    miss = [f"{u} c{c} ({qn[(u, c)]}/3)" for u in prot for c in ("0", "1") if qn[(u, c)] < 3]
    note.append("Protein thieu fragment: " + (", ".join(miss) if miss else "khong co"))

    for label, files in MODELS.items():
        per_seed = []
        for fn in files:
            sc = read_pred(fn)
            pk = {u: make_pockets({q: v for q, v in sc[u].items()}, coords[u], NSEED) for u in prot}
            per_seed.append(run_method(f"{label} [{fn.split('-')[-1] if fn.endswith(('7', '8')) else 's2026'}]",
                                       pk, refs, atp, unk, clu))
        results.extend(per_seed)

    # ---- do ben: so hat giong khac va nguong Jaccard khac, cho hai model va probe-only c1
    for nseed in NSEED_EXTRA:
        for label, files in (("DeepCoF-MCNN", [MODELS["DeepCoF-MCNN"][0]]), ("ESM2+Probe+MCNN", [MODELS["ESM2+Probe+MCNN"][0]])):
            sc = read_pred(files[0])
            pk = {u: make_pockets(sc[u], coords[u], nseed) for u in prot}
            extra.append(run_method(f"{label} [hat giong {nseed}]", pk, refs, atp, unk, clu))
    for thr in JAC_EXTRA:
        sc = read_pred(MODELS["DeepCoF-MCNN"][0])
        pk = {u: make_pockets(sc[u], coords[u], NSEED) for u in prot}
        extra.append(run_method(f"DeepCoF-MCNN [Jaccard {thr}]", pk, refs, atp, unk, clu, thr=thr))

    # ---- ghi file
    rows = [r for res in results + extra for r in res["rows"]]
    with open(OUTD / f"c1_pockets_{date}.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(rows)

    r0 = results[0]
    M = [f"# Bang chinh giai doan C — pocket hit rate per-kinase ({date})", "",
         f"Mau so: kinase co >=1 reference distal pocket khong thuoc T0 va co ATP pocket xac dinh = "
         f"**{len(r0['kinases'])} kinase**. Reference pocket dung: T1 {r0['tot_ref']['T1']}, T2 {r0['tot_ref']['T2']}, "
         f"T3 {r0['tot_ref']['T3']}. Khoang trong ngoac la cluster bootstrap {BOOT} lan, seed {BOOT_SEED}.", "",
         "ATP pocket bi bo khoi danh sach ung vien theo Q4; hang goc cua no bao o bang cuoi.", "",
         "| Phuong phap | Top-1 | Top-3 | Top-5 | Top-10 | Ung vien/kinase |",
         "|---|---|---|---|---|---:|"]
    for res in results:
        M.append(f"| {res['name']} | " + " | ".join(fmt(res, k) for k in KS) +
                 f" | {statistics.mean(res['n_cand']):.1f} |")
    for t in ("T1", "T2", "T3"):
        M += ["", f"## Tang {t} ({ {'T1': 'ke khe ATP', 'T2': '5-10 A', 'T3': '>=10 A'}[t] }) — "
                  f"{r0['tot_ref'][t]} reference pocket tren "
                  f"{len([u for u in r0['kinases'] if any(r['stratum'] == t for r in refs[u])])} kinase", "",
              "| Phuong phap | Top-1 | Top-3 | Top-5 | Top-10 |", "|---|---|---|---|---|"]
        for res in results:
            cells = []
            for k in KS:
                h = res["hits_t"][t][k]
                cells.append(f"{sum(h.values()) / len(h):.3f}" if h else "-")
            M.append(f"| {res['name']} | " + " | ".join(cells) + " |")
    M += ["", "## Do phu reference pocket (so pocket thu hoi duoc / tong)", "",
          "| Phuong phap | " + " | ".join(f"Top-{k}" for k in KS) + " |", "|---|" + "---|" * len(KS)]
    tot = sum(r0["tot_ref"].values())
    for res in results:
        M.append(f"| {res['name']} | " + " | ".join(f"{res['cov'][k]}/{tot}" for k in KS) + " |")
    M += ["", "## Hang goc cua ATP pocket (Q4)", "",
          "| Phuong phap | Tim thay o bao nhieu kinase | Hang trung vi | Hang 1 |", "|---|---:|---:|---:|"]
    for res in results:
        got = [r for r in res["atp_ranks"] if r]
        M.append(f"| {res['name']} | {len(got)}/{len(res['atp_ranks'])} | "
                 f"{statistics.median(got) if got else float('nan'):.1f} | {sum(1 for r in got if r == 1)} |")
    M += ["", "## Do ben (cung mau so, cung quy tac)", "",
          "| Bien the | Top-1 | Top-3 | Top-5 | Top-10 |", "|---|---|---|---|---|"]
    for res in extra:
        M.append(f"| {res['name']} | " + " | ".join(fmt(res, k) for k in KS) + " |")
    M += ["", "Khong tuyen bo thang thua giua DeepCoF-MCNN va ESM2+Probe+MCNN tren tap nay (Q5).",
          "Khong dung con so nao cua package giao su."]
    (OUTD / f"c1_main_table_{date}.md").write_text("\n".join(M) + "\n", encoding="utf-8")
    (OUTD / f"c1_summary_{date}.txt").write_text("\n".join(note) + "\n", encoding="utf-8")
    print("\n".join(note))
    print()
    print("\n".join(M))
    return results          # de d2_leak_sensitivity.py tach theo nhom ma khong chep lai logic hit


if __name__ == "__main__":
    selftest() if "--selftest" in ARGV else main()
