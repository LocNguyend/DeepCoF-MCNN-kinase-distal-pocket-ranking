"""S1: ca nghien cuu AURKA (O14965) cham tren cac du doan huan luyen bang nhan duy nhat, viet 2026-12-04, theo tools/case_score.py, m5_null_aurka.py, case_compare_models.py.
Quy tac cham (c6_score_case.py: top-k cua tui 2, AP, AUROC tui 2 so voi khe ATP, Jaccard dot bien so voi wild type) va hai tap residue da khai bao (tui 2: 14 residue, khe ATP) KHONG doi.
Chi doi mot thu, theo nhan duy nhat: chuoi xep hang chi gom residue duoc giu (positive hoac negative) cua AURKA - 258 trong 403, residue unknown bi loai khoi moi so do (L2). Ca 14 residue
cua tui 2 deu la positive cua nhan moi; tap khe ATP bi cat con phan duoc giu. Muc ngau nhien: k x 14 / 258.

CHAY TREN SERVER (CPU), canh c6_score_case.py, case_score.py, m5_null_aurka.py, case_compare_models.py (tools/), can case_aurka/ va experiments/pred_single/:
  python -I -X utf8 tools/s1_case_single_label.py report|null|compare           -> case_aurka/s1_case_report.txt | s1_m5_null_report.txt | s1_model_compare.txt
  python -I -X utf8 tools/s1_case_single_label.py --selftest
Cac arm cua `report` va `null` la S1-ESM2-MCNN+SGQ-p0.3[-s<seed>]-case (+ _extra.tsv), do `s1_train_single_label.py case --extra-dir case_aurka --arm-tag -case --groups SGQ --seed <seed> --skip O14965_D274N,O14965_D274N_C290A_C393A`.
Kiem 1: diem out-of-fold cua arm case so voi arm chinh cung seed (cung file hay khong, va do lech lon nhat)."""
import csv, hashlib, importlib.util, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))
ACC = "O14965"


def mod(name, f):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, f)); m = importlib.util.module_from_spec(spec); sys.path.insert(0, HERE); spec.loader.exec_module(m)
    return m


T = mod("s1t", "s1_train_single_label.py")
cs, m5, cc = mod("cs", "case_score.py"), mod("m5", "m5_null_aurka.py"), mod("cc", "case_compare_models.py")
c6, SEEDS, TARGET = cs.c6, cs.SEEDS, cs.TARGET


def kept():
    length, pos, keep, split = T.load()
    return sorted(keep[ACC]), pos[ACC], length[ACC]


def restrict(scores, keep):
    ks = set(keep)
    return {p: v for p, v in scores.items() if p in ks}


def arm(seed, case=True): return T.arm_name(**T.job("mcnn", "SGQ", seed)) + ("-case" if case else "")


def report(keep, n_total, oof, extra, forms, same, diff):
    """cs.report tren chuoi chi gom residue duoc giu: khe ATP cat con phan duoc giu; them dong do lech lon nhat cua kiem 1."""
    old = cs.ATP
    cs.ATP = old & set(keep)
    try:
        assert TARGET <= set(keep), sorted(TARGET - set(keep))
        head = [f"Single label: the {len(keep)} scored residues of AURKA (positive or negative) of {n_total}; unknown residues are not ranked or counted. ATP cleft set cut to the scored residues: {len(cs.ATP)} of {len(old)}.",
                "CONTROL 1 (max |score difference|, case run against the main run of the same seed): " + ", ".join(f"seed {s}: {diff[s]:.2e}" for s in SEEDS), ""]
        return "\n".join(head) + "\n" + cs.report(oof, extra, forms, same)
    finally:
        cs.ATP = old


def null_report(keep, pos, oof):
    return m5.report(oof, pos & set(keep), len(keep))


def selftest():
    c6.selftest(); cs.selftest(); m5.selftest(); cc.selftest()
    length, pos, keep, split = T.load()
    k, p, n = kept()
    assert n == 403 and len(k) == 258 and len(p) == 54 and p <= set(k) and TARGET <= p, (n, len(k), len(p))
    assert restrict({1: 0.1, 2: 0.2, 3: 0.3}, [1, 3]) == {1: 0.1, 3: 0.3}
    # mo hinh hoan hao tren chuoi duoc giu: tui 2 xep dau, nen 14/14 o k >= 14, AUROC so voi khe ATP = 1 (tru residue chung)
    good = {q: (1.0 if q in TARGET else 0.0) for q in k}
    forms = {f"{ACC}_WT": "WT"}
    oof = {s: dict(good) for s in SEEDS}; extra = {s: {f"{ACC}_WT": dict(good)} for s in SEEDS}
    n_atp = len(cs.ATP)
    t = report(k, n, oof, extra, forms, {s: True for s in SEEDS}, {s: 0.0 for s in SEEDS})
    assert "pocket 2 (14 residues)" in t and "B AUROC 1.000" in t and "403; unknown" in t, t
    nl = null_report(k, p, oof)
    assert "54 positive residues" in nl and "k x 14 / 258" in nl and "k x 14 / 54" in nl, nl
    assert len(cs.ATP) == n_atp, "report phai tra lai tap ATP nguyen ven"
    print("selftest ok: 4 script goc; AURKA 403 / 258 duoc giu / 54 positive, tui 2 nam trong positive; bao cao tren residue duoc giu, tap ATP duoc tra lai nguyen ven")


def main(what):
    k, pos, n = kept()
    pred_single = os.path.join(T.EXP, "pred_single"); out = os.path.join(ROOT, "case_aurka")
    if what == "report":
        forms = {r["id"]: r["form"] for r in csv.DictReader(open(os.path.join(out, "mutants.tsv"), encoding="utf-8"), delimiter="\t") if r["id"] not in cs.SKIP}
        assert len(forms) == 17, len(forms)
        oof, extra, same, diff = {}, {}, {}, {}
        for s in SEEDS:
            f, earlier = os.path.join(pred_single, arm(s) + ".tsv"), os.path.join(pred_single, arm(s, False) + ".tsv")
            same[s] = hashlib.sha256(open(f, "rb").read()).hexdigest() == hashlib.sha256(open(earlier, "rb").read()).hexdigest()
            a, b = cs.read_rows(f, {ACC})[ACC], cs.read_rows(earlier, {ACC})[ACC]
            diff[s] = max(abs(a[p] - b[p]) for p in a)
            oof[s] = restrict(a, k)
            ex = cs.read_rows(os.path.join(pred_single, arm(s) + "_extra.tsv"))
            assert set(ex) == set(forms), (s, sorted(set(forms) ^ set(ex))[:3])
            extra[s] = {i: restrict(v, k) for i, v in ex.items()}
        t = "Left out, no G feature: " + ", ".join(cs.SKIP) + f" (the run has {len(forms) - 1} mutants and the wild type run again)\n\n" + report(k, n, oof, extra, forms, same, diff)
        name = "s1_case_report.txt"
    elif what == "null":
        oof = {s: restrict(cs.read_rows(os.path.join(pred_single, arm(s) + ".tsv"), {ACC})[ACC], k) for s in SEEDS}
        assert all(len(v) == len(k) for v in oof.values())
        t, name = null_report(k, pos, oof), "s1_m5_null_report.txt"
    else:
        def read_aurka(path):
            rows = {p: v for p, v in cs.read_rows(path, {ACC})[ACC].items()}
            assert sorted(rows) == list(range(1, n + 1)), (path, len(rows))
            return restrict(rows, k)
        cc.read_aurka, cc.N = read_aurka, len(k)
        files = [(name, str(s), os.path.join(pred_single, T.arm_name(net, g, s) + ".tsv")) for (net, g), name in
                 {("mlp", ""): "ESM2+MLP", ("mcnn", ""): "ESM2+MCNN", ("mcnn", "S"): "ESM2+Pairformer+MCNN", ("mcnn", "G"): "ESM2+Geometry+MCNN", ("mcnn", "Q"): "ESM2+Probe+MCNN", ("mcnn", "SGQ"): "DeepCoF-MCNN"}.items() for s in SEEDS]
        files += [(name, "-", os.path.join(T.EXP, "pred", stem + ".tsv")) for name, stem in cc.EXT]
        t, name = cc.report(files), "s1_model_compare.txt"
    open(os.path.join(out, name), "w", encoding="utf-8", newline="").write(t)
    print(t)


if __name__ == "__main__":
    if "--selftest" in sys.argv: selftest()
    else:
        w = [a for a in sys.argv[1:] if a in ("report", "null", "compare")]
        assert len(w) == 1, __doc__
        main(w[0])
