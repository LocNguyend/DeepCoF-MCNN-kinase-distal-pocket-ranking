"""D3: dung SPLIT SACH o muc kinase domain, thi hanh dung S1-S4 cua
pocket_ranking/07_rules_split_clean_2026-12-01.md (viet truoc khi chay, 2026-12-01).

  python -I -X utf8 pocket_ranking/tools/d3_clean_split.py [--selftest]

Doi dung MOT thu so voi tools/c4_split_human58.py: nguon cum.
  cu  : MMseqs2 tren CHUOI DAY DU, identity >= 0,30, coverage >= 0,8 ca hai chieu  -> 45 cum
  moi : cap DOMAIN XUC TAC trong results/d1_pairs_<date>.tsv, identity >= 0,50, >= 150 cot -> cum sach
Cach xep fold, cach chon validation, 58 protein va nhan huan luyen deu giu nguyen.

Phep tu kiem (S2.4): chay dung ma nay voi CUM CU phai tai dung tung o cua
dataset_v2/c4_split_k5_human58.tsv. Khong qua thi ma dung split sai.
Khong ghi vao dataset_v2/. Ra: pocket_ranking/results/d3_split_k5_clean_<date>.tsv,
d3_clusters_clean_<date>.tsv, d3_split_summary_<date>.txt
"""
import csv, datetime, pathlib, sys
from collections import defaultdict

K = 5
T_ID, T_COLS = 0.50, 150
HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DS = ROOT / "dataset_v2"
OUT = HERE.parent / "results"


def proteins():
    """58 protein cua bai, voi so positive cua NHAN DA CONG BO (S1: khong doi nhan)."""
    sp = list(csv.DictReader(open(DS / "c4_split_k5_human58.tsv", encoding="utf-8"), delimiter="\t"))
    assert len(sp) == 58
    return [dict(uniprot=r["uniprot"], gene=r["gene"], length=int(r["length"]), positives=int(r["positives"])) for r in sp]


def clusters_old(ids):
    """Cum cu, doc thang tu dataset_v2/c4_clusters_human58.tsv (chi dung cho phep tu kiem)."""
    out = defaultdict(list)
    for r in csv.DictReader(open(DS / "c4_clusters_human58.tsv", encoding="utf-8"), delimiter="\t"):
        out[r["cluster_id"]].append(r["uniprot"])
    assert set().union(*out.values()) == set(ids)
    return [sorted(v) for v in out.values()]


def clusters_domain(ids):
    """Cum moi: single linkage tren cap domain xuc tac >= T_ID identity va >= T_COLS cot."""
    f = max(OUT.glob("d1_pairs_*.tsv"), key=lambda p: p.name)
    par = {u: u for u in ids}

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x

    kept = 0
    for r in csv.DictReader(open(f, encoding="utf-8"), delimiter="\t"):
        a, b = r["a"], r["b"]
        if a in par and b in par and float(r["identity"]) >= T_ID and int(r["cols"]) >= T_COLS:
            kept += 1
            par[find(a)] = find(b)
    g = defaultdict(list)
    for u in ids:
        g[find(u)].append(u)
    return [sorted(v) for v in g.values()], kept, f


def label(groups, prot):
    """Cum -> ban ghi moi protein, dat ten H001.. y het c4_split_human58.py (cum lon truoc, roi theo id)."""
    by = {r["uniprot"]: r for r in prot}
    groups = sorted(groups, key=lambda m: (-len(m), sorted(m)[0]))
    cl = []
    for i, m in enumerate(groups, 1):
        for u in sorted(m, key=lambda u: [r["uniprot"] for r in prot].index(u)):
            r = by[u]
            cl.append(dict(uniprot=u, gene=r["gene"], cluster_id=f"H{i:03d}", cluster_size=len(m),
                           length=r["length"], positives=r["positives"]))
    # giu dung thu tu dong cua c4: theo thu tu cum, trong cum theo thu tu file goc
    return cl


def pack(cids, info, bins, by_proteins=False):
    """Y NGUYEN ham pack cua tools/c4_split_human58.py."""
    a, b = (1, 0) if by_proteins else (0, 1)
    state = [[0, 0, []] for _ in range(bins)]
    for cid in sorted(cids, key=lambda c: (-info[c][a], -info[c][b], c)):
        j = min(range(bins), key=lambda k: (state[k][a], state[k][b], k))
        state[j][0] += info[cid][0]; state[j][1] += info[cid][1]; state[j][2].append(cid)
    return state


def build(cl):
    """-> fold_of, roles; y nguyen cach xep fold va chon validation cua c4_split_human58.py."""
    clusters = defaultdict(list)
    for r in cl:
        clusters[r["cluster_id"]].append(r)
    info = {cid: (sum(r["positives"] for r in m), len(m)) for cid, m in clusters.items()}
    outer = pack(list(clusters), info, K)
    fold_of = {cid: j for j, b in enumerate(outer) for cid in b[2]}
    roles = {j: {} for j in range(K)}
    for f in range(K):
        pool = [c for c in clusters if fold_of[c] != f]
        pool_pos = sum(info[c][0] for c in pool)
        pool_prot = sum(info[c][1] for c in pool)
        inner = pack(pool, info, K, by_proteins=True)
        v = min(range(K), key=lambda k: (abs(inner[k][0] - 0.2 * pool_pos) / pool_pos
                                         + abs(inner[k][1] - 0.2 * pool_prot) / pool_prot, k))
        for c in clusters:
            roles[f][c] = "test" if fold_of[c] == f else ("validation" if c in inner[v][2] else "train")
    return fold_of, roles, outer, info


def rows_of(cl, fold_of, roles):
    return [[r["uniprot"], r["gene"], r["cluster_id"], str(r["length"]), str(r["positives"]), str(fold_of[r["cluster_id"]])]
            + [roles[f][r["cluster_id"]] for f in range(K)] for r in cl]


def leak_pairs(fold_of, cl):
    """S2.1: cap cung cum domain >= 0,50 nhung khac outer_fold."""
    f = max(OUT.glob("d1_pairs_*.tsv"), key=lambda p: p.name)
    fo = {r["uniprot"]: fold_of[r["cluster_id"]] for r in cl}
    bad = []
    for r in csv.DictReader(open(f, encoding="utf-8"), delimiter="\t"):
        a, b = r["a"], r["b"]
        if a in fo and b in fo and float(r["identity"]) >= T_ID and int(r["cols"]) >= T_COLS and fo[a] != fo[b]:
            bad.append((a, b, float(r["identity"])))
    return bad


def selftest():
    prot = proteins()
    ids = [r["uniprot"] for r in prot]
    cl = label(clusters_old(ids), prot)
    fold_of, roles, outer, info = build(cl)
    got = {r[0]: r for r in rows_of(cl, fold_of, roles)}
    want = {r["uniprot"]: [r["uniprot"], r["gene"], r["cluster_id"], r["length"], r["positives"], r["outer_fold"]]
            + [r[f"role_f{f}"] for f in range(K)]
            for r in csv.DictReader(open(DS / "c4_split_k5_human58.tsv", encoding="utf-8"), delimiter="\t")}
    assert set(got) == set(want), "khac tap protein"
    bad = [u for u in want if got[u] != want[u]]
    assert not bad, f"{len(bad)} protein khac bang cu, vi du {bad[:3]}: {got[bad[0]]} != {want[bad[0]]}"
    # cum cu co 45 cum va con cap ro ri o muc domain (do la ly do ton tai cua D3)
    assert len({r['cluster_id'] for r in cl}) == 45, len({r['cluster_id'] for r in cl})
    assert len(leak_pairs(fold_of, cl)) == 5, len(leak_pairs(fold_of, cl))
    print("selftest ok: dung cum cu thi tai dung TUNG O cua c4_split_k5_human58.tsv (58 protein, 45 cum), "
          "va bang cu con 5 cap ro ri o muc domain 0,50")


def main():
    prot = proteins()
    ids = [r["uniprot"] for r in prot]
    groups, kept, f_pairs = clusters_domain(ids)
    cl = label(groups, prot)
    fold_of, roles, outer, info = build(cl)
    bad = leak_pairs(fold_of, cl)
    today = datetime.date.today().isoformat()
    OUT.mkdir(parents=True, exist_ok=True)
    with open(OUT / f"d3_clusters_clean_{today}.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t"); w.writerow(["uniprot", "gene", "cluster_id", "cluster_size", "length", "positives"])
        for r in cl:
            w.writerow([r[k] for k in ("uniprot", "gene", "cluster_id", "cluster_size", "length", "positives")])
    with open(OUT / f"d3_split_k5_clean_{today}.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["uniprot", "gene", "cluster_id", "length", "positives", "outer_fold"] + [f"role_f{f}" for f in range(K)])
        w.writerows(rows_of(cl, fold_of, roles))
    sizes = sorted((len(m) for m in groups), reverse=True)
    tot_pos = sum(r["positives"] for r in cl); tot_res = sum(r["length"] for r in cl)
    L = [f"D3 split sach o muc kinase domain, {today} (quy tac: pocket_ranking/07_rules_split_clean_2026-12-01.md)",
         f"Cum tu {f_pairs.name}: identity >= {T_ID}, >= {T_COLS} cot; canh giu lai {kept}; "
         f"{len(groups)} cum tren {len(cl)} protein (cum cu: 45), don le {sizes.count(1)}, lon nhat {sizes[:6]}",
         f"Tat ca: protein {len(cl)}, residue {tot_res}, positive {tot_pos}, ti le {tot_pos / tot_res:.4f}",
         "", "Fold (phan duoc cham diem): cum, protein, residue, positive, ti le"]
    ok3 = True
    for f in range(K):
        ms = [r for r in cl if fold_of[r["cluster_id"]] == f]
        res = sum(r["length"] for r in ms); pos = sum(r["positives"] for r in ms)
        L.append(f"  fold {f}: cum {len(outer[f][2])}, protein {len(ms)}, residue {res}, positive {pos}, ti le {pos / res:.4f}")
        ok3 &= len(ms) >= 5 and pos >= 0.05 * tot_pos
    L += ["", "Moi outer fold f: test / validation / train (protein, positive)"]
    ok2 = True
    for f in range(K):
        parts = {}
        for role in ("test", "validation", "train"):
            ms = [r for r in cl if roles[f][r["cluster_id"]] == role]
            parts[role] = (len(ms), sum(r["positives"] for r in ms))
        L.append(f"  f{f}: test {parts['test']}, validation {parts['validation']}, train {parts['train']}")
        ok2 &= sum(p[0] for p in parts.values()) == len(cl)
    L += ["", "Dieu kien nghiem thu cua S2:",
          f"  S2.1 cap ro ri o 0,50 khac fold: {len(bad)} " + ("(DAT)" if not bad else f"(HONG: {bad})"),
          f"  S2.2 moi protein dung mot vai tro, khong cum nao bi tach: {'DAT' if ok2 else 'HONG'}",
          f"  S2.3 moi fold >= 5 protein va >= 5% positive: {'DAT' if ok3 else 'HONG'}",
          "  S2.4 tu kiem hoi quy voi cum cu: chay --selftest",
          "", f"Bang: pocket_ranking/results/d3_split_k5_clean_{today}.tsv; dataset_v2/ khong bi ghi."]
    (OUT / f"d3_split_summary_{today}.txt").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    selftest() if "--selftest" in sys.argv else main()
