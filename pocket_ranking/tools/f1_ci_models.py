"""F1: khoang tin cay 95% (bootstrap theo cum test, 10.000 lan, seed 2026, seed long trong) cua macro AUPR tung model Table 3 va hieu Pairformer - ESM2+MCNN, Geometry - ESM2+MCNN
(28_rules Phu luc L5': viet truoc khi chay, theo yeu cau cua phien manuscript-qa; cung ham boot_cluster va cung diem pred_fixed_ext nhu f1_score_fixed_split.py). Khong train.
Chay tren server tu thu muc tools/ cua goc du an:  python -I -X utf8 f1_ci_models.py [--selftest] [--out FILE]"""
import os, statistics, sys
import f1_score_fixed_split as G

PAIRS = (("ESM2+Pairformer+MCNN", "ESM2+MCNN"), ("ESM2+Geometry+MCNN", "ESM2+MCNN"), ("DeepCoF-MCNN", "ESM2+MCNN"), ("ESM2+Probe+MCNN", "ESM2+MCNN"), ("DeepCoF-MCNN", "ESM2+Probe+MCNN"))
NAMES = (("mlp", "", "ESM2+MLP"), ("mcnn", "", "ESM2+MCNN"), ("mcnn", "S", "ESM2+Pairformer+MCNN"), ("mcnn", "G", "ESM2+Geometry+MCNN"), ("mcnn", "Q", "ESM2+Probe+MCNN"), ("mcnn", "SGQ", "DeepCoF-MCNN"))


def selftest():
    units = ["a", "b", "c"]; cl = {"a": "1", "b": "2", "c": "3"}
    one = [{u: 0.5 for u in units}]; zero = [{u: 0.0 for u in units}]
    assert G.boot_cluster(one, zero, units, cl, n=300) == (0.5, 0.5, 0.5)
    vary = [{"a": 0.2, "b": 0.4, "c": 0.6}]
    o, lo, hi = G.boot_cluster(vary, zero, units, cl, n=500); assert abs(o - 0.4) < 1e-9 and lo <= o <= hi and lo < hi
    print("selftest ok: CI cua gia tri khong doi la mot diem, CI chua gia tri quan sat")


def main():
    if "--selftest" in sys.argv: return selftest()
    rm = G.mod("rm", "report_metrics.py"); F = G.mod("f1t", "f1_train_fixed_split.py"); S = F.S
    length, pos, keep, _ = S.load(split=None); role = F.roles()
    cluster = {r["uniprot"]: r["cluster_id"] for r in S.tsv(os.path.join(S.DS, F.SPLIT))}
    units = sorted(u for u in role if role[u] == "test"); assert len(units) == 7
    L_ = {u: length[u] for u in units}; pd = os.path.join(S.EXP, "pred_fixed_ext"); J = S.job; seeds = [2026 + i for i in range(5)]
    PP = {}
    for n, g, label in NAMES:
        PP[label] = [G.per_protein(rm, units, pos, keep, rm.load_pred(os.path.join(pd, F.arm(J(n, g, s)) + ".tsv"), L_)) for s in seeds]
    zero = [{u: 0.0 for u in units}]
    out = ["# F1 - khoang tin cay bootstrap theo cum test (7 cum, 10000 lan, seed 2026; seed long trong) (2026-12-13)", "",
           "Quy tac: 28_rules Phu luc L5'. Diem pred_fixed_ext, 5 seed 2026-2030; macro AUPR theo cum = theo protein (moi cum mot kinase test). Khoang la khoang cua trung binh 7 cum khi lay mau lai cum co hoan lai; chi phan anh bien thien giua 7 kinase, khong phan anh bien thien giua seed.", "",
           "## Macro AUPR cua tung model", "", "| model | macro AUPR (trung binh 5 seed) | 95% |", "|---|---|---|"]
    for n, g, label in NAMES:
        o, lo, hi = G.boot_cluster(PP[label], zero, units, cluster); out.append(f"| {label} | {o:.4f} | {lo:.4f} den {hi:.4f} |")
    out += ["", "## Hieu macro AUPR", "", "| hieu | quan sat | 95% | chua 0 |", "|---|---|---|---|"]
    for x, y in PAIRS:
        o, lo, hi = G.boot_cluster(PP[x], PP[y], units, cluster); out.append(f"| {x} - {y} | {o:+.4f} | {lo:+.4f} den {hi:+.4f} | {'co' if lo <= 0 <= hi else 'khong'} |")
    txt = "\n".join(out) + "\n"
    if "--out" in sys.argv: open(sys.argv[sys.argv.index("--out") + 1], "w", encoding="utf-8", newline="\n").write(txt)
    print(txt)


if __name__ == "__main__":
    main()
