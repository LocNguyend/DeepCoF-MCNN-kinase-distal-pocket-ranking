"""F1: ca AURKA, k residue diem cao nhat roi vao pocket nao, va muc ngau nhien thu hai (M5) cho pocket 2, 3, 4 (28_rules Phu luc L, viet truoc khi chay).
Khong train model: doc diem wild type -case cua 5 seed (pred_fixed_ext/F1-ESM2-MCNN+SGQ-p0.3[-s<seed>]-case.tsv), chi 258 residue duoc giu.
Pocket 1 (khe ATP) va pocket 2 lay tu case_score.py; pocket 3 va 4 lay tu tools/c5_split_label_by_pocket.py O14965 (gom tui tren 194 entry, Jaccard >= 0,5, chay 2026-12-13).
Nhom loai tru nhau, uu tien theo thu tu: pocket 2, pocket 3, pocket 4, duong khac, khe ATP khong duong, con lai.
  python -I -X utf8 tools/f1_m5_aurka.py [--selftest]      (chay tren server, canh f1_case_aurka.py) -> case_aurka/f1_m5_aurka.md va f1_m5_aurka.tsv"""
import os, sys

KS = (10, 15, 20, 30, 50)
P3 = frozenset({128, 133, 152, 157, 159, 195, 197, 209})
P4 = frozenset({289, 290, 293, 296, 300, 301, 302, 303, 306})
NAMES = ("pocket 2", "pocket 3", "pocket 4", "duong khac", "khe ATP khong duong", "con lai")


def groups(keep, pos, p2, atp):
    """6 nhom loai tru nhau tren cac residue duoc giu; thu tu uu tien nhu NAMES."""
    keep, pos = set(keep), set(pos) & set(keep)
    g, left = {}, set(keep)
    for name, s in (("pocket 2", p2), ("pocket 3", P3), ("pocket 4", P4)):
        g[name] = left & set(s); left -= g[name]
    g["duong khac"] = left & pos; left -= g["duong khac"]
    g["khe ATP khong duong"] = left & set(atp); left -= g["khe ATP khong duong"]
    g["con lai"] = left
    assert sum(len(v) for v in g.values()) == len(keep) and all(not (g[a] & g[b]) for a in g for b in g if a < b)
    return g


def topk(scores, k):
    """k vi tri diem cao nhat; dong diem thi lay vi tri nho hon (nhu c6.topk)."""
    return {p for p, _ in sorted(scores.items(), key=lambda kv: (-kv[1], kv[0]))[:k]}


def compose(scores, g, pos, k):
    t = topk(scores, k)
    return {n: len(t & g[n]) for n in NAMES}, len(t & pos)


def refs(g, n_keep, n_pos, k, m):
    """Ba muc tham chieu cho tung nhom pocket: khong dieu kien, co dieu kien, co dieu kien theo m."""
    return {n: (k * len(g[n]) / n_keep, k * len(g[n]) / n_pos, m * len(g[n]) / n_pos) for n in ("pocket 2", "pocket 3", "pocket 4")}


def selftest():
    keep = set(range(1, 101)); p2 = {1, 2, 3}; atp = {3, 10, 11, 12}
    pos = {1, 2, 3, 20, 21, 22, 23}
    # P3 va P4 la hang cua AURKA: dung tap gia de kiem logic, nen thu thay hang
    global P3, P4
    old = P3, P4
    P3, P4 = frozenset({20, 21}), frozenset({22, 90})
    try:
        g = groups(keep, pos, p2, atp)
        assert g["pocket 2"] == {1, 2, 3} and g["pocket 3"] == {20, 21} and g["pocket 4"] == {22, 90}
        assert g["duong khac"] == {23} and g["khe ATP khong duong"] == {10, 11, 12} and len(g["con lai"]) == 100 - 3 - 2 - 2 - 1 - 3
        sc = {p: (1.0 if p in p2 else 0.0) for p in keep}   # model xep pocket 2 len dau
        c, m = compose(sc, g, pos, 3)
        assert c["pocket 2"] == 3 and m == 3
        sc = {p: (1.0 if p in P3 | P4 | {23} else 0.0) for p in keep}   # model xep cac duong ngoai pocket 2 len dau
        c, m = compose(sc, g, pos, 5)
        assert c["pocket 2"] == 0 and c["pocket 3"] == 2 and c["pocket 4"] == 2 and c["duong khac"] == 1 and m == 5 - 1   # 90 khong duong
        r = refs(g, 100, 7, 10, 4)
        assert abs(r["pocket 2"][0] - 0.3) < 1e-9 and abs(r["pocket 2"][1] - 10 * 3 / 7) < 1e-9 and abs(r["pocket 2"][2] - 4 * 3 / 7) < 1e-9
        # hai pocket chong nhau: residue chung tinh vao pocket dung truoc
        g2 = groups({1, 2, 3, 4}, {1, 2, 3, 4}, {1, 2}, {2, 3})
        assert g2["pocket 2"] == {1, 2} and g2["khe ATP khong duong"] == set() and g2["duong khac"] == {3, 4} - P3 - P4
    finally:
        P3, P4 = old
    assert len(P3) == 8 and len(P4) == 9 and not (P3 & P4)
    print("selftest ok: nhom loai tru nhau, top-k, ba muc tham chieu")


def main():
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import f1_case_aurka as F
    S1C, cs = F.S1C, F.cs
    keep, pos, n_total = S1C.kept(); pos = set(pos) & set(keep)
    atp = cs.ATP & set(keep)
    assert cs.TARGET <= pos and len(keep) == 258 and len(pos) == 54, (len(keep), len(pos))
    g = groups(keep, pos, cs.TARGET, atp)
    pd = os.path.join(F.T.EXP, "pred_fixed_ext")
    oof = {s: S1C.restrict(cs.read_rows(os.path.join(pd, F.arm(s, "-case") + ".tsv"), {F.ACC})[F.ACC], keep) for s in F.SEEDS}
    assert all(len(v) == len(keep) for v in oof.values())
    sizes = {nm: len(g[nm]) for nm in NAMES}
    tsv = ["seed\tk\t" + "\t".join(NAMES) + "\tduong_trong_topk"]
    per = {k: {nm: [] for nm in NAMES} for k in KS}; ms = {k: [] for k in KS}
    for s in F.SEEDS:
        for k in KS:
            c, m = compose(oof[s], g, pos, k)
            for nm in NAMES: per[k][nm].append(c[nm])
            ms[k].append(m)
            tsv.append(f"{s}\t{k}\t" + "\t".join(str(c[nm]) for nm in NAMES) + f"\t{m}")
    def ms_(v): return f"{sum(v) / len(v):.1f} [{min(v)}-{max(v)}]"
    L = [f"# F1 - ca AURKA: k residue diem cao nhat roi vao pocket nao, va muc ngau nhien thu hai (2026-12-13)", "",
         f"Quy tac: Phu luc L cua 28_rules_fixed_split_70_15_15_2026-12-09.md. Diem wild type cua {len(F.SEEDS)} seed {F.SEEDS[0]}-{F.SEEDS[-1]}, {len(keep)} residue duoc giu, {len(pos)} residue duong.",
         "Nhom loai tru nhau (uu tien theo thu tu): " + ", ".join(f"{nm} ({sizes[nm]})" for nm in NAMES) + ".", "",
         "| k | nguon | " + " | ".join(NAMES) + " | duong trong top-k |", "|---|---|" + "---|" * (len(NAMES) + 1)]
    for k in KS:
        mm = sum(ms[k]) / len(ms[k]); r = refs(g, len(keep), len(pos), k, mm)
        L.append(f"| {k} | quan sat, trung binh [nho nhat-lon nhat] | " + " | ".join(ms_(per[k][nm]) for nm in NAMES) + f" | {ms_(ms[k])} |")
        L.append(f"| {k} | ngau nhien khong dieu kien k x n / {len(keep)} | " + " | ".join(f"{k * sizes[nm] / len(keep):.2f}" for nm in NAMES) + f" | {k * len(pos) / len(keep):.2f} |")
        L.append(f"| {k} | co dieu kien (k diem dau deu duong) k x n / {len(pos)} | " + " | ".join(f"{r[nm][1]:.2f}" if nm in r else "-" for nm in NAMES) + " | - |")
        L.append(f"| {k} | co dieu kien theo so duong quan sat m x n / {len(pos)} | " + " | ".join(f"{r[nm][2]:.2f}" if nm in r else "-" for nm in NAMES) + " | - |")
    L += ["", "Hai nhom pocket dung chung residue duoc tinh vao nhom dung truoc theo thu tu uu tien (vi du 195 thuoc ca khe ATP va pocket 3 tinh vao pocket 3). Muc co dieu kien chi tinh cho pocket 2, 3, 4 vi chi nhom do nam tron trong tap duong."]
    out = os.path.join(F.S1C.ROOT, "case_aurka")
    open(os.path.join(out, "f1_m5_aurka.md"), "w", encoding="utf-8", newline="\n").write("\n".join(L) + "\n")
    open(os.path.join(out, "f1_m5_aurka.tsv"), "w", encoding="utf-8", newline="\n").write("\n".join(tsv) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    selftest() if sys.argv[1:] == ["--selftest"] else main()
