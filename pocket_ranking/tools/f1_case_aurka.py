"""F1: ca AURKA (O14965) voi cac dang dot bien, cham bang MOT model DeepCoF-MCNN cua split co dinh 70/15/15 (28_rules Phu luc J).
Khong doi quy tac cham: dung lai nguyen s1_case_single_label.report (-> case_score.report, c6_score_case: A top-k tui 2, B AUROC tui 2 so voi khe ATP, C Jaccard dot bien so voi wild type;
chuoi xep hang chi gom 258 residue duoc giu; tui 2 = 14 residue; khe ATP cat theo residue duoc giu). Chi doi nguon diem: pred_fixed_ext/F1-ESM2-MCNN+SGQ-p0.3[-s<seed>]-case.tsv va _extra.tsv, 5 seed 2026-2030,
do `f1_train_fixed_split.py one --net mcnn --groups SGQ --seed <s> --extra-dir case_aurka --tag -case --skip O14965_D274N,O14965_D274N_C290A_C393A`.
Kiem 1: diem AURKA cua lan chay -case so voi lan chay chinh cung seed (pred_fixed_ext/F1-ESM2-MCNN+SGQ-p0.3[-s<seed>].tsv): cung file hay khong, do lech lon nhat.
  python -I -X utf8 tools/f1_case_aurka.py [--selftest]        (chay tren server, canh s1_case_single_label.py va case_score.py) -> case_aurka/f1_case_report.txt"""
import csv, hashlib, importlib.util, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
SEEDS = tuple(2026 + i for i in range(5))


def mod(name, f):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, f)); m = importlib.util.module_from_spec(spec); sys.path.insert(0, HERE); spec.loader.exec_module(m)
    return m


S1C, F = mod("s1c", "s1_case_single_label.py"), mod("f1t", "f1_train_fixed_split.py")
cs, T = S1C.cs, S1C.T
cs.SEEDS = S1C.SEEDS = SEEDS   # report cua case_score doc SEEDS tu module: 5 seed thay cho 3
ACC = S1C.ACC


def arm(seed, tag=""): return F.arm(T.job("mcnn", "SGQ", seed)) + tag


def selftest():
    S1C.selftest()
    assert arm(2026, "-case") == "F1-ESM2-MCNN+SGQ-p0.3-case" and arm(2028) == "F1-ESM2-MCNN+SGQ-p0.3-s2028" and arm(2030, "-case") == "F1-ESM2-MCNN+SGQ-p0.3-s2030-case"
    assert cs.SEEDS == S1C.SEEDS == SEEDS and len(SEEDS) == 5
    print("selftest ok: S1C.selftest, ten arm, 5 seed")


def main():
    k, pos, n = S1C.kept()
    pd = os.path.join(T.EXP, "pred_fixed_ext"); out = os.path.join(S1C.ROOT, "case_aurka")
    forms = {r["id"]: r["form"] for r in csv.DictReader(open(os.path.join(out, "mutants.tsv"), encoding="utf-8"), delimiter="\t") if r["id"] not in cs.SKIP}
    assert len(forms) == 17, len(forms)   # wild type chay lai va 16 dot bien
    oof, extra, same, diff = {}, {}, {}, {}
    for s in SEEDS:
        f, main_f = os.path.join(pd, arm(s, "-case") + ".tsv"), os.path.join(pd, arm(s) + ".tsv")
        same[s] = hashlib.sha256(open(f, "rb").read()).hexdigest() == hashlib.sha256(open(main_f, "rb").read()).hexdigest()
        a, b = cs.read_rows(f, {ACC})[ACC], cs.read_rows(main_f, {ACC})[ACC]
        diff[s] = max(abs(a[p] - b[p]) for p in a)
        oof[s] = S1C.restrict(a, k)
        ex = cs.read_rows(os.path.join(pd, arm(s, "-case") + "_extra.tsv"))
        assert set(ex) == set(forms), (s, sorted(set(forms) ^ set(ex))[:3])
        extra[s] = {i: S1C.restrict(v, k) for i, v in ex.items()}
    t = "Left out, no G feature: " + ", ".join(cs.SKIP) + f" (the run has {len(forms) - 1} mutants and the wild type run again)\n\n" + S1C.report(k, n, oof, extra, forms, same, diff)
    open(os.path.join(out, "f1_case_report.txt"), "w", encoding="utf-8", newline="\n").write(t)
    print(t)


if __name__ == "__main__":
    selftest() if sys.argv[1:] == ["--selftest"] else main()
