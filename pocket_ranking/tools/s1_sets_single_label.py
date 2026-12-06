"""S1: bang cua so/do rong (chon MCNN tu validation), doi chung xao tron nhom Boltz-2 va doi chung kich thuoc tren nhan duy nhat, viet 2026-12-04.
Doc experiments/logs_single/<arm>.json (validation) va experiments/pred_single/<arm>.tsv (test, qua s1_score_single_label.cells) do s1_train_single_label.py `all`, `grid`, `shuf` ghi.
Quy tac chon la quy tac cu cua tools/e2_summary.py select, khong doi: cau hinh co validation trung binh cao nhat chi duoc chon neu hon cau hinh mac dinh (cua so 4,8,16, rong 1280)
nhieu hon do lech chuan (n - 1) cua mac dinh qua 3 seed; khong thi giu mac dinh. Test khong tham gia chon.
Cot test: macro AUPR theo cum, macro AUPR theo protein, micro AUPR, micro AUPR khong fold 0, AUROC (trung binh ± do lech chuan mau qua 3 seed).

  python -I -X utf8 s1_sets_single_label.py family|shuf [--out FILE]      (chay tu thu muc tools/ cua goc du an tren server)
  python -I -X utf8 s1_sets_single_label.py --selftest"""
import argparse, importlib.util, json, math, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))


def mod(name, f):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, f)); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


T, SC = mod("s1t", "s1_train_single_label.py"), mod("s1s", "s1_score_single_label.py")


def sd(v): return math.sqrt(sum((x - sum(v) / len(v)) ** 2 for x in v) / (len(v) - 1))
def ms(v): return f"{sum(v) / len(v):.4f} ± {sd(v):.4f}"


def fam_arm(w, f, seed): return T.arm_name(**T.job("mcnn", "SGQ", seed, windows=w, filters=f))
def label(w, f): return f"{','.join(map(str, w))} · {f or 1280}"


def select(val):
    """val(arm) -> (mean validation AUPR over folds, parameters). Tra ve (bang, cau hinh chon)."""
    rows = [(w, f or 1280, val(fam_arm(w, f, T.SEEDS[0]))[1], [val(fam_arm(w, f, s))[0] for s in T.SEEDS]) for w, f in T.FAMILY]
    base = next(r for r in rows if r[0] == T.WINDOWS0 and r[1] == 1280)
    mb, sb = sum(base[3]) / 3, sd(base[3])
    best = max(rows, key=lambda r: sum(r[3]) / 3)
    chosen = best if sum(best[3]) / 3 - mb > sb else base
    L = [f"Choice of the MCNN setting from validation AUPR, DeepCoF-MCNN, single label, {len(rows)} settings, seeds {T.SEEDS}", "",
         "| windows | filters | parameters | validation AUPR per seed (mean of 5 folds) | mean | SD |", "|---|---|---|---|---|---|"]
    for w, f, p, per in rows:
        L.append(f"| {','.join(map(str, w))} | {f} | {p} | " + " / ".join(f"{x:.4f}" for x in per) + f" | {sum(per) / 3:.4f} | {sd(per):.4f} |")
    n_above = sum(1 for r in rows if sum(r[3]) / 3 - mb > sb)
    L += ["", f"default (windows 4,8,16, filters 1280): mean {mb:.4f}, SD over seeds {sb:.4f}; highest mean: windows {best[0]} filters {best[1]}, {sum(best[3]) / 3:.4f}, gain over default {sum(best[3]) / 3 - mb:+.4f}",
          f"{n_above} of {len(rows)} settings beat the default by more than its SD (with this many settings some do by chance alone)",
          f"rule: the highest setting is chosen only if the gain is larger than the SD of the default; chosen: windows {chosen[0]} filters {chosen[1]} "
          f"({'highest mean' if chosen is best and chosen is not base else 'default kept'})"]
    return "\n".join(L) + "\n", chosen


def row(arms, val, test, name):
    """Mot dong: tham so, validation, 5 cot test, trung binh ± SD qua cac arm (moi arm mot seed)."""
    vs = [val(a)[0] for a in arms]; ts = [test(a) for a in arms]
    return f"| {name} | {val(arms[0])[1]} | {ms(vs)} | " + " | ".join(ms([t[i] for t in ts]) for i in range(5)) + " |"


HEAD = ["| {} | parameters | validation AUPR | " + " | ".join(SC.COLS) + " |", "|---|---|---|" + "---|" * len(SC.COLS)]
NAMES = {("mlp", ""): "ESM2+MLP", ("mcnn", ""): "ESM2+MCNN", ("mcnn", "Q"): "ESM2+Probe+MCNN", ("mcnn", "S"): "ESM2+Pairformer+MCNN", ("mcnn", "G"): "ESM2+Geometry+MCNN", ("mcnn", "SGQ"): "DeepCoF-MCNN"}


def family_tables(val, test):
    sel, chosen = select(val)
    L = [f"Validation and test scores side by side, single label, mean ± SD (n - 1) over seeds {T.SEEDS}",
         "Validation AUPR is not on the same proteins or positive rate as test, so the two levels are not comparable; only the order within a column is. The choice of a setting uses validation only.", "",
         "DeepCoF-MCNN, MCNN settings", ""] + [HEAD[0].format("windows · filters"), HEAD[1]]
    for w, f in T.FAMILY:
        tag = (" (default)" if (w, f) == (T.WINDOWS0, 0) else "") + (" ← chosen by the validation rule" if chosen[:2] == (w, f or 1280) else "")
        L.append(row([fam_arm(w, f, s) for s in T.SEEDS], val, test, label(w, f) + tag))
    L += ["", "The six models at the default MCNN setting", "", HEAD[0].format("model"), HEAD[1]]
    for (net, g), name in NAMES.items():
        L.append(row([T.arm_name(**T.job(net, g, s)) for s in T.SEEDS], val, test, name))
    return sel + "\n" + "\n".join(L) + "\n"


def shuf_table(val, test):
    L = [f"Shuffled Boltz-2 groups and size control, single label, mean ± SD (n - 1) over seeds {T.SEEDS}; DeepCoF-MCNN with the stored features of another protein for the groups named", "",
         HEAD[0].format("model"), HEAD[1], row([T.arm_name(**T.job("mcnn", "SGQ", s)) for s in T.SEEDS], val, test, "DeepCoF-MCNN")]
    for g in T.SHUF:
        L.append(row([T.arm_name(**T.job("mcnn", "SGQ", s, shuf=g)) for s in T.SEEDS], val, test, f"DeepCoF-MCNN, {g} shuffled"))
    L.append(row([T.arm_name(**T.job("mcnn", "", s)) for s in T.SEEDS], val, test, "ESM2+MCNN"))
    L.append(row([T.arm_name(**T.job("mcnn", "", s, windows=T.SIZE_W)) for s in T.SEEDS], val, test, f"ESM2+MCNN, windows {','.join(map(str, T.SIZE_W))} (size control)"))
    return "\n".join(L) + "\n"


def files(exp):
    rm = SC.mod("rm", os.path.join(HERE, "report_metrics.py")); lab = SC.labels(T); length = lab[0]
    def val(arm):
        j = json.load(open(os.path.join(exp, "logs_single", arm + ".json"), encoding="utf-8"))
        assert set(j["folds"]) == {str(f) for f in range(5)}, arm
        return sum(f["best_validation_aupr"] for f in j["folds"].values()) / 5, j["folds"]["0"]["parameters"]
    def test(arm): return SC.cells(rm, lab, rm.load_pred(os.path.join(exp, "pred_single", arm + ".tsv"), length))
    return val, test


def selftest():
    # cau hinh i co validation 0.10 + 0.01 i o moi seed, test 0.5 + 0.01 i
    idx = {fam_arm(w, f, s): i for i, (w, f) in enumerate(T.FAMILY) for s in T.SEEDS}
    val = lambda a: (0.10 + 0.01 * idx.get(a, 0), 100 + idx.get(a, 0))
    test = lambda a: [0.5 + 0.01 * idx.get(a, 0)] * 5
    t = family_tables(val, test)
    assert t.count("← chosen by the validation rule") == 1 and "(default)" in t
    best = T.FAMILY[18]; assert f"chosen: windows {best[0]} filters {best[1] or 1280} (highest mean)" in t, t   # SD cua mac dinh = 0 nen cau hinh i = 18 thang
    jit = lambda a: (0.10 + 0.03 * (1 if "-s2027" in a else 2 if "-s2028" in a else 0), 7)   # moi cau hinh cung validation, SD cua mac dinh 0.03 > chenh lech 0
    s2, c2 = select(jit); assert c2[:2] == (T.WINDOWS0, 1280) and "default kept" in s2, s2
    st = shuf_table(lambda a: (0.2, 250307), lambda a: [0.1, 0.2, 0.3, 0.4, 0.5]); assert st.count("\n| ") == 1 + 1 + 4 + 1 + 1 and "shuffled" in st and "0.5000 ± 0.0000" in st
    assert ms([1.0, 3.0]) == "2.0000 ± 1.4142"
    print("selftest ok: quy tac chon, danh dau cau hinh chon, giu mac dinh khi chenh lech nho hon SD, so dong cua hai bang")


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("mode", nargs="?", choices=["family", "shuf"]); ap.add_argument("--out"); ap.add_argument("--selftest", action="store_true"); a = ap.parse_args()
    if a.selftest: return selftest()
    if not a.mode: sys.exit(__doc__)
    val, test = files(T.EXP)
    txt = (family_tables if a.mode == "family" else shuf_table)(val, test)
    if a.out: open(a.out, "w", encoding="utf-8", newline="").write(txt)
    print(txt)


if __name__ == "__main__":
    main()
