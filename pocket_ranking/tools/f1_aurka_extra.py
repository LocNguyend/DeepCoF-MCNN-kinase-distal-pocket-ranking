"""F1: ca AURKA, theo bang tham chieu H va so hieu pocket cua ban thao (28_rules Phu luc L2' va L5, viet truoc khi chay lan nay).
(1) M5 theo bang H: k residue diem cao nhat roi vao pocket nao (pocket 2-7 cua ban thao, duong khac, khe ATP khong duong, con lai) va ba muc ngau nhien;
(2) danh sach ung vien pocket cua AURKA (P2Rank va DeepCoF-MCNN 5 seed, mean-shift sigma 4 A, tau 0,3) kem pocket tham chieu khop, cho Figure 3.
Khong train model. Chay tren server tu thu muc boltz_e0, can pocket_ranking_in/f1_pocket_fixed_split.py, tools/f1_case_aurka.py:
  python -I -X utf8 pocket_ranking_in/f1_aurka_extra.py [--selftest]  -> case_aurka/f1_m5_aurka_H.md, f1_m5_aurka_H.tsv, f1_aurka_candidates.tsv"""
import csv, os, re, sys

KS = (10, 15, 20, 30, 50)
HR2P = {"Hr1": 4, "Hr2": 3, "Hr3": 2, "Hr4": 6, "Hr5": 7, "Hr6": 5}   # Hr cua bang H -> so pocket cua ban thao (s1_make_tables.py)
POCKETS = tuple(f"pocket {n}" for n in range(2, 8))
NAMES = POCKETS + ("duong khac", "khe ATP khong duong", "con lai")


def groups_h(keep, pos, refs, atp):
    """Nhom loai tru nhau tren residue duoc giu; uu tien pocket 2..7 roi duong khac, khe ATP khong duong, con lai."""
    keep, pos = set(keep), set(pos) & set(keep)
    byid = {r["id"].rsplit("_", 1)[1]: r["res"] for r in refs}
    g, left = {}, set(keep)
    for hid, num in sorted(HR2P.items(), key=lambda kv: kv[1]):
        g[f"pocket {num}"] = left & set(byid[hid]); left -= g[f"pocket {num}"]
    g["duong khac"] = left & pos; left -= g["duong khac"]
    g["khe ATP khong duong"] = left & set(atp); left -= g["khe ATP khong duong"]
    g["con lai"] = left
    assert sum(len(v) for v in g.values()) == len(keep) and all(not (g[a] & g[b]) for a in g for b in g if a < b)
    return g


def topk(scores, k):
    return {p for p, _ in sorted(scores.items(), key=lambda kv: (-kv[1], kv[0]))[:k]}


def compose(scores, g, pos, k):
    t = topk(scores, k)
    return {n: len(t & g[n]) for n in NAMES}, len(t & pos)


def subset_of_pos(g, pos):
    """Nhom pocket nam tron trong tap duong (moi muc co dieu kien chi co nghia cho cac nhom nay)."""
    return {n for n in POCKETS if g[n] and g[n] <= set(pos)}


def selftest():
    refs = [{"id": f"X_Hr{i}", "res": r} for i, r in enumerate([{1, 2}, {3, 4}, {5, 6}, {7}, {8, 9}, {10}], 1)]
    keep = set(range(1, 21)); pos = {5, 6, 7, 8, 9, 10, 11, 12}; atp = {3, 4, 13}
    g = groups_h(keep, pos, refs, atp)
    assert g["pocket 2"] == {5, 6} and g["pocket 3"] == {3, 4} and g["pocket 4"] == {1, 2} and g["pocket 5"] == {10}
    assert g["pocket 6"] == {7} and g["pocket 7"] == {8, 9} and g["duong khac"] == {11, 12} and g["khe ATP khong duong"] == {13}
    assert subset_of_pos(g, pos) == {"pocket 2", "pocket 5", "pocket 6", "pocket 7"}
    sc = {p: (1.0 if p in {5, 6, 11} else 0.0) for p in keep}
    c, m = compose(sc, g, pos, 3)
    assert c["pocket 2"] == 2 and c["duong khac"] == 1 and m == 3
    print("selftest ok: nhom theo bang H, tap con cua duong, top-k")


def main():
    cwd = os.getcwd(); sys.path.insert(0, os.path.join(cwd, "pocket_ranking_in")); sys.path.insert(0, os.path.join(cwd, "tools"))
    import f1_pocket_fixed_split as P
    import f1_case_aurka as F
    S1C, cs = F.S1C, F.cs
    d7 = P.load("d7_declared_checks", ["d7"]); x3 = P.load("x3_meanshift_pockets", ["x3"])
    c1 = d7.load_c1(); P.prep(c1, x3)
    c1.PRED = c1.ROOT / "experiments" / "pred_fixed"
    refs, atp, unk, clu, length = c1.read_reference()
    A = P.AURKA
    keep, pos, n_total = S1C.kept(); pos = set(pos) & set(keep)
    assert len(keep) == 258 and len(pos) == 54
    g = groups_h(keep, pos, refs[A], set(atp[A]) & set(keep)); sub = subset_of_pos(g, pos)
    pd = os.path.join(F.T.EXP, "pred_fixed_ext")
    oof = {s: S1C.restrict(cs.read_rows(os.path.join(pd, F.arm(s, "-case") + ".tsv"), {F.ACC})[F.ACC], keep) for s in F.SEEDS}
    sizes = {n: len(g[n]) for n in NAMES}
    tsv = ["seed\tk\t" + "\t".join(NAMES) + "\tduong_trong_topk"]
    per = {k: {n: [] for n in NAMES} for k in KS}; ms = {k: [] for k in KS}
    for s in F.SEEDS:
        for k in KS:
            c, m = compose(oof[s], g, pos, k)
            for n in NAMES: per[k][n].append(c[n])
            ms[k].append(m); tsv.append(f"{s}\t{k}\t" + "\t".join(str(c[n]) for n in NAMES) + f"\t{m}")
    def ms_(v): return f"{sum(v) / len(v):.1f} [{min(v)}-{max(v)}]"
    N, NP = len(keep), len(pos)
    L = ["# F1 - ca AURKA theo bang tham chieu H (so hieu pocket cua ban thao): k residue diem cao nhat roi vao pocket nao, va muc ngau nhien thu hai (2026-12-13)", "",
         f"Quy tac: Phu luc L va L2' cua 28_rules_fixed_split_70_15_15_2026-12-09.md. Diem wild type cua {len(F.SEEDS)} seed {F.SEEDS[0]}-{F.SEEDS[-1]}, {N} residue duoc giu, {NP} residue duong.",
         "Nhom loai tru nhau (uu tien theo thu tu; so residue, trong do so duong): " + ", ".join(f"{n} ({sizes[n]}, {len(g[n] & pos)})" for n in NAMES) + ".",
         "Pocket cua ban thao: 2 = Hr3, 3 = Hr2, 4 = Hr1, 5 = Hr6, 6 = Hr4, 7 = Hr5. Muc co dieu kien chi tinh cho nhom nam tron trong tap duong: " + ", ".join(sorted(sub)) + ".", "",
         "| k | nguon | " + " | ".join(NAMES) + " | duong trong top-k |", "|---|---|" + "---|" * (len(NAMES) + 1)]
    for k in KS:
        mm = sum(ms[k]) / len(ms[k])
        L.append(f"| {k} | quan sat, trung binh [nho nhat-lon nhat] | " + " | ".join(ms_(per[k][n]) for n in NAMES) + f" | {ms_(ms[k])} |")
        L.append(f"| {k} | ngau nhien khong dieu kien k x n / {N} | " + " | ".join(f"{k * sizes[n] / N:.2f}" for n in NAMES) + f" | {k * NP / N:.2f} |")
        L.append(f"| {k} | co dieu kien (k diem dau deu duong) k x n / {NP} | " + " | ".join(f"{k * sizes[n] / NP:.2f}" if n in sub else "-" for n in NAMES) + " | - |")
        L.append(f"| {k} | co dieu kien theo so duong quan sat m x n / {NP} | " + " | ".join(f"{mm * sizes[n] / NP:.2f}" if n in sub else "-" for n in NAMES) + " | - |")
    out = os.path.join(F.S1C.ROOT, "case_aurka")
    open(os.path.join(out, "f1_m5_aurka_H.md"), "w", encoding="utf-8", newline="\n").write("\n".join(L) + "\n")
    open(os.path.join(out, "f1_m5_aurka_H.tsv"), "w", encoding="utf-8", newline="\n").write("\n".join(tsv) + "\n")
    print("\n".join(L))
    # ung vien pocket cua AURKA, cho Figure 3: cung cach chay nhu f1_pocket_fixed_split.run
    R, At, U, C = ({A: d[A]} for d in (refs, atp, unk, clu)); coords = {A: c1.read_apo(A)}
    runs = [("P2Rank", "-", c1.run_method("P2Rank", {A: [dict(p) for p in c1.read_p2rank(A)]}, R, At, U, C))]
    for sd in F.SEEDS:
        sc = c1.read_pred(P.armn("SGQ", sd))
        runs.append(("DeepCoF-MCNN", str(sd), c1.run_method("DeepCoF-MCNN", P.pockets(c1, [A], coords, lambda u: sc[u]), R, At, U, C)))
    rows = [(m, s, r) for m, s, res in runs for r in res["rows"] if r["uniprot"] == A]
    keys = sorted({k for _, _, r in rows for k in r})
    lines = ["\t".join(["method", "seed"] + keys + ["pocket_bao"])]
    for m, s, r in rows:
        ref = r.get("matched_ref") or ""
        lines.append("\t".join([m, s] + [str(r.get(k, "")) for k in keys] + [str(HR2P.get((re.findall(r"Hr[0-9]+", ref) or [""])[0], ""))]))
    open(os.path.join(out, "f1_aurka_candidates.tsv"), "w", encoding="utf-8", newline="\n").write("\n".join(lines) + "\n")
    print("\n".join(lines[:12]))


if __name__ == "__main__":
    selftest() if sys.argv[1:] == ["--selftest"] else main()
