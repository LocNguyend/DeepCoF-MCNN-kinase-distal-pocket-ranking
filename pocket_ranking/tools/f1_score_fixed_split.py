"""F1: cham RESIDUE tren 7 kinase test cua split co dinh 70/15/15 (28_rules Phu luc G): bang cac model (Table 3), G3, S2 (bootstrap theo cum), xao nhom Boltz-2 (Table 5), S+Q (M9), luoi cua so/rong chon theo validation.
Dung lai report_metrics.avg_precision/auroc; chi tinh tren residue duoc giu (duong + am), residue unknown bi loai. Muc ngau nhien: 200 lan boc diem deu, seed 2026, tren nhan test.
Doc experiments/pred_fixed_ext/F1-<arm>.tsv (diem test, giong pred_fixed/ theo G4) va logs_fixed_ext/. Khong train, khong doc nhan cua tap khac.
  python -I -X utf8 f1_score_fixed_split.py [--out FILE]      (chay tu thu muc tools/ cua goc du an tren server)
  python -I -X utf8 f1_score_fixed_split.py --selftest"""
import argparse, importlib.util, json, math, os, random, statistics, sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
DRAWS, SEED, BOOT = 200, 2026, 10000
COLS = ["macro AUPR by cluster", "macro AUPR by protein", "micro AUPR", "AUROC"]


def mod(name, f):
    # report_metrics.py nam o tools/ cua goc du an (hai cap tren thu muc nay khi chay tu repo)
    p = next(q for q in (os.path.join(HERE, f), os.path.join(HERE, "..", "..", "tools", f)) if os.path.exists(q))
    spec = importlib.util.spec_from_file_location(name, p); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


def sd(v): return statistics.stdev(v) if len(v) > 1 else 0.0
def ms(v): return f"{statistics.mean(v):.4f} ± {sd(v):.4f}"


def flat(units, pos, keep, pred):
    y, s = [], []
    for u in units:
        for p in sorted(keep[u]): y.append(1 if p in pos[u] else 0); s.append(pred[u][p - 1])
    return y, s


def per_protein(rm, units, pos, keep, pred): return {u: rm.avg_precision(*flat([u], pos, keep, pred)) for u in units}


def cells(rm, units, pos, keep, cluster, pred):
    per = per_protein(rm, units, pos, keep, pred); by = defaultdict(list)
    for u in units: by[cluster[u]].append(per[u])
    y, s = flat(units, pos, keep, pred)
    return [sum(sum(v) / len(v) for v in by.values()) / len(by), sum(per.values()) / len(per), rm.avg_precision(y, s), rm.auroc(y, s)]


def random_draws(rm, units, length, pos, keep, cluster, draws=DRAWS):
    rnd = random.Random(SEED)
    return [cells(rm, units, pos, keep, cluster, {u: [rnd.random() for _ in range(length[u])] for u in units}) for _ in range(draws)]


def boot_cluster(a, b, units, cluster, n=BOOT, seed=SEED):
    """a, b: lista cac {u: AP} (moi seed); resample CUM (co hoan lai). -> (hieu quan sat, thap, cao) cua macro AUPR theo cum (a - b)."""
    cl = sorted({cluster[u] for u in units}); members = {c: [u for u in units if cluster[u] == c] for c in cl}
    f = lambda ps, c: statistics.mean(statistics.mean(p[u] for u in members[c]) for p in ps)
    stat = lambda cs: statistics.mean(f(a, c) - f(b, c) for c in cs)
    rnd = random.Random(seed); v = sorted(stat([rnd.choice(cl) for _ in cl]) for _ in range(n))
    return stat(cl), v[int(0.025 * n)], v[min(n - 1, int(0.975 * n))]


def select(rows):
    """Quy tac cu cua e2_summary/s1_sets: cau hinh co validation trung binh cao nhat chi duoc chon neu hon mac dinh nhieu hon do lech chuan (n-1) cua mac dinh qua cac seed. rows: [(key, [val per seed])]; key dau tien la mac dinh."""
    base = rows[0]; mb, sb = statistics.mean(base[1]), sd(base[1])
    best = max(rows, key=lambda r: statistics.mean(r[1]))
    return (best if statistics.mean(best[1]) - mb > sb else base), best, mb, sb


def selftest():
    rm = mod("rm", "report_metrics.py")
    units = ["a", "b", "c"]; cluster = {"a": "1", "b": "1", "c": "2"}; length = {u: 20 for u in units}
    pos = {"a": {3, 4}, "b": {5}, "c": {1, 2, 9}}; keep = {u: set(range(1, 21)) - ({20} if u == "a" else set()) for u in units}
    perfect = {u: [1.0 if (i + 1) in pos[u] else 0.0 for i in range(20)] for u in units}
    assert all(abs(x - 1) < 1e-9 for x in cells(rm, units, pos, keep, cluster, perfect))
    junk = {u: [x if (i + 1) in keep[u] else 9.0 for i, x in enumerate(perfect[u])] for u in units}   # residue unknown (a, 20) diem bat ky khong doi ket qua
    assert cells(rm, units, pos, keep, cluster, junk) == cells(rm, units, pos, keep, cluster, perfect)
    inv = {u: [1 - x for x in perfect[u]] for u in units}; assert cells(rm, units, pos, keep, cluster, inv)[3] < 1e-9
    r = random_draws(rm, units, length, pos, keep, cluster, draws=300); assert abs(statistics.mean(x[2] for x in r) - 6 / 59) < 0.1 and abs(statistics.mean(x[3] for x in r) - 0.5) < 0.05
    pa = [per_protein(rm, units, pos, keep, perfect)]; pb = [per_protein(rm, units, pos, keep, inv)]
    o, lo, hi = boot_cluster(pa, pb, units, cluster, n=500); assert o > 0.5 and lo <= o <= hi and boot_cluster(pa, pb, units, cluster, n=500) == (o, lo, hi)
    z = boot_cluster(pa, pa, units, cluster, n=200); assert z == (0.0, 0.0, 0.0)
    ch, best, mb, sb = select([("d", [0.10, 0.12, 0.11]), ("x", [0.20, 0.21, 0.19])]); assert ch[0] == "x" and best[0] == "x"
    ch, _, _, _ = select([("d", [0.10, 0.12, 0.11]), ("x", [0.115, 0.12, 0.11])]); assert ch[0] == "d", "chi chon khi hon mac dinh nhieu hon do lech chuan"
    print("selftest ok: diem hoan hao = 1, unknown khong anh huong, diem dao AUROC 0, muc ngau nhien, bootstrap tat dinh, quy tac chon")


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--out"); ap.add_argument("--selftest", action="store_true"); a = ap.parse_args()
    if a.selftest: return selftest()
    rm = mod("rm", "report_metrics.py"); F = mod("f1t", "f1_train_fixed_split.py"); S = F.S
    length, pos, keep, _ = S.load(split=None); role = F.roles()
    cluster = {r["uniprot"]: r["cluster_id"] for r in S.tsv(os.path.join(S.DS, F.SPLIT))}
    units = sorted(u for u in role if role[u] == "test"); assert len(units) == 7
    L_ = {u: length[u] for u in units}; pd = os.path.join(S.EXP, "pred_fixed_ext")
    rd = lambda arm: rm.load_pred(os.path.join(pd, arm + ".tsv"), L_)
    nm = lambda j: F.arm(j)
    seeds = [2026 + i for i in range(5)]; J = S.job
    nP, nK = sum(1 for u in units for p in keep[u] if p in pos[u]), sum(len(keep[u]) for u in units)
    out = [f"# F1 - cham residue tren {len(units)} kinase test ({len({cluster[u] for u in units})} cum), {nK} residue duoc giu, {nP} duong ({nP / nK:.2%}); unknown bi loai (2026-12-09)", "",
           "Quy tac: 28_rules Phu luc G. Diem cua pred_fixed_ext (trung pred_fixed theo G4). Trung binh ± do lech chuan mau qua seed; muc ngau nhien = 200 lan boc diem deu tren nhan test.", ""]
    names = (("mlp", "", "ESM2+MLP"), ("mcnn", "", "ESM2+MCNN"), ("mcnn", "S", "ESM2+Pairformer+MCNN"), ("mcnn", "G", "ESM2+Geometry+MCNN"), ("mcnn", "Q", "ESM2+Probe+MCNN"), ("mcnn", "SGQ", "DeepCoF-MCNN"))
    C, PP = {}, {}   # cells, AP theo protein, moi label mot danh sach theo seed
    def arm_runs(label, mk):
        preds = [rd(nm(mk(sd))) for sd in seeds]; C[label] = [cells(rm, units, pos, keep, cluster, p) for p in preds]; PP[label] = [per_protein(rm, units, pos, keep, p) for p in preds]
    for n, g, label in names: arm_runs(label, lambda sd, n=n, g=g: J(n, g, sd))
    rnd = random_draws(rm, units, length, pos, keep, cluster); rmean = [statistics.mean(x[i] for x in rnd) for i in range(4)]
    perm = cells(rm, units, pos, keep, cluster, rd(nm(J("mcnn", "SGQ", 2026, True))))
    out += ["## Table 3: model tren kinase test", "", "| model | " + " | ".join(COLS) + " |", "|---" * (len(COLS) + 1) + "|"]
    for n, g, label in names: out.append(f"| {label} (5 seeds) | " + " | ".join(ms([r[i] for r in C[label]]) for i in range(4)) + " |")
    out.append("| DeepCoF-MCNN, labels permuted (seed 2026) | " + " | ".join(f"{v:.4f}" for v in perm) + " |")
    ed = os.path.join(S.EXP, "pred")
    for label, stem in (("LBS-pLM (published)", "ext_LBS-pLM"), ("P2Rank (published, probability)", "ext_P2Rank")):
        out.append(f"| {label} | " + " | ".join(f"{v:.4f}" for v in cells(rm, units, pos, keep, cluster, rm.load_pred(os.path.join(ed, stem + ".tsv"), L_))) + " |")
    out.append(f"| random scores (mean of {DRAWS} draws) | " + " | ".join(f"{v:.4f}" for v in rmean) + " |")
    lo = [sorted(x[i] for x in rnd)[int(0.025 * DRAWS)] for i in range(4)]; hi = [sorted(x[i] for x in rnd)[int(0.975 * DRAWS) - 1] for i in range(4)]
    out += ["", "## G3: doi chung hoan vi nhan so voi 200 lan boc ngau nhien tren nhan test (khoang 2,5% - 97,5%)", "", "| thuoc do | hoan vi | ngau nhien (khoang) | trong khoang |", "|---|---|---|---|"]
    ok = True
    for i, c in enumerate(COLS):
        inside = lo[i] <= perm[i] <= hi[i]; ok &= inside; out.append(f"| {c} | {perm[i]:.4f} | {lo[i]:.4f} - {hi[i]:.4f} | {'co' if inside else 'KHONG'} |")
    out.append(f"\nG3: **{'DAT' if ok else 'KHONG DAT'}**.")
    # S2, Table 5, M9
    arm_runs("shuf S", lambda sd: J("mcnn", "SGQ", sd, shuf="S")); arm_runs("shuf G", lambda sd: J("mcnn", "SGQ", sd, shuf="G")); arm_runs("shuf Q", lambda sd: J("mcnn", "SGQ", sd, shuf="Q"))
    arm_runs("shuf SGQ", lambda sd: J("mcnn", "SGQ", sd, shuf="SGQ")); arm_runs("size control (ESM2+MCNN, 5 windows)", lambda sd: J("mcnn", "", sd, windows=S.SIZE_W)); arm_runs("ESM2+S+Q+MCNN", lambda sd: J("mcnn", "SQ", sd))
    out += ["", "## Table 5 va M9: xao nhom Boltz-2, doi chung kich thuoc, S+Q", "", "| model | " + " | ".join(COLS) + " |", "|---" * (len(COLS) + 1) + "|"]
    for label in ("DeepCoF-MCNN", "shuf S", "shuf G", "shuf Q", "shuf SGQ", "ESM2+MCNN", "size control (ESM2+MCNN, 5 windows)", "ESM2+S+Q+MCNN"):
        out.append(f"| {label} (5 seeds) | " + " | ".join(ms([r[i] for r in C[label]]) for i in range(4)) + " |")
    out += ["", f"## S2 va hieu macro AUPR theo cum (bootstrap theo cum test, {BOOT} lan, seed {SEED}; seed long trong; {len({cluster[u] for u in units})} cum)", "", "| hieu | quan sat | 95% | chua 0 |", "|---|---|---|---|"]
    def d(x, y):
        o, l, h = boot_cluster(PP[x], PP[y], units, cluster); out.append(f"| {x} - {y} | {o:+.4f} | {l:+.4f} den {h:+.4f} | {'co' if l <= 0 <= h else 'khong'} |"); return o, l, h
    s2 = d("DeepCoF-MCNN", "ESM2+MCNN")
    sh = [d(x, "DeepCoF-MCNN") for x in ("shuf S", "shuf G", "shuf Q", "shuf SGQ")]
    d("size control (ESM2+MCNN, 5 windows)", "ESM2+MCNN"); d("ESM2+Probe+MCNN", "ESM2+MCNN"); d("ESM2+S+Q+MCNN", "DeepCoF-MCNN"); d("ESM2+S+Q+MCNN", "ESM2+MCNN")
    out.append(f"\nS2 (Boltz-2 co gia tri cong them o muc residue): khoang cua DeepCoF-MCNN - ESM2+MCNN {'khong chua 0' if s2[1] > 0 or s2[2] < 0 else 'chua 0'}; "
               f"{sum(1 for x in sh if x[0] < 0)}/4 lan xao thap hon model day du (theo chieu): **{'DAT' if (s2[1] > 0 and all(x[0] < 0 for x in sh)) else 'KHONG DAT'}**.")
    # grid
    def val(arm): return json.load(open(os.path.join(S.EXP, "logs_fixed_ext", arm + ".json"), encoding="utf-8"))
    cfgs = [(S.WINDOWS0, 0)] + [c for c in S.FAMILY if c != (S.WINDOWS0, 0)]
    rows = [((w, f), [val(nm(J("mcnn", "SGQ", s, windows=w, filters=f)))["best_validation_aupr"] for s in S.SEEDS]) for w, f in cfgs]
    chosen, best, mb, sb = select(rows)
    out += ["", f"## Luoi cua so/rong (DeepCoF-MCNN, seed {S.SEEDS}), chon theo validation moi", "", "| windows | filters | parameters | validation AUPR | macro AUPR by cluster | micro AUPR | AUROC |", "|---|---|---|---|---|---|---|"]
    for (w, f), v in rows:
        arms = [nm(J("mcnn", "SGQ", s, windows=w, filters=f)) for s in S.SEEDS]; t = [cells(rm, units, pos, keep, cluster, rd(a)) for a in arms]
        out.append(f"| {','.join(map(str, w))} | {f or 1280} | {val(arms[0])['parameters']} | {ms(v)} | {ms([x[0] for x in t])} | {ms([x[2] for x in t])} | {ms([x[3] for x in t])} |")
    out += ["", f"mac dinh (4,8,16; 1280): validation {mb:.4f}, do lech chuan {sb:.4f}; cao nhat: windows {best[0][0]} filters {best[0][1] or 1280} ({statistics.mean(best[1]):.4f}); "
            f"{sum(1 for r in rows if statistics.mean(r[1]) - mb > sb)} cau hinh hon mac dinh qua do lech chuan; chon: windows {chosen[0][0]} filters {chosen[0][1] or 1280} "
            f"({'cao nhat' if chosen is best and chosen is not rows[0] else 'giu mac dinh'})."]
    txt = "\n".join(out) + "\n"
    if a.out: open(a.out, "w", encoding="utf-8", newline="\n").write(txt)
    print(txt)


if __name__ == "__main__":
    main()
