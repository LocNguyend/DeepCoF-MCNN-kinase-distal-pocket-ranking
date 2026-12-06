"""Two summaries (see 19_ke_hoach_3_seed_va_mcnn.md).
  seeds MD [MD ...] : mean and sample standard deviation (n - 1) over several score files written by e1_score_typeIV58.py, one file per seed; also the micro AUPR of every seed.
  select            : the MCNN setting (windows, filters; the family of e2_run_all.FAMILY) for DeepCoF-MCNN chosen from VALIDATION only: mean over folds of the best validation AUPR, then mean and SD over seeds.
                      Rule fixed before any grid run: the setting with the highest mean is chosen if its mean beats that of the default (windows 4,8,16, filters 1280) by more than the
                      SD of the default over seeds; else the default is kept. Test scores play no part and are not read.
  both              : validation and test side by side for every setting of the family and for the six models (needs e2_run_all.py score first); marks the setting chosen by the rule.
Run   : python -I -X utf8 tools/e2_summary.py seeds a.md b.md c.md | select | both | --selftest        (writes experiments/results/e2_*.md and e3_*.md and prints it)"""
import datetime, importlib.util, json, math, os, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "experiments", "results")
LOGS = os.path.join(HERE, "..", "experiments", "logs")
spec = importlib.util.spec_from_file_location("ra", os.path.join(HERE, "e2_run_all.py")); ra = importlib.util.module_from_spec(spec); spec.loader.exec_module(ra)


def sd(v): return math.sqrt(sum((x - sum(v) / len(v)) ** 2 for x in v) / (len(v) - 1))


def read_scores(text):
    lines = [l.strip() for l in text.splitlines() if l.startswith("| ")]
    head = [c.strip() for c in lines[0].strip("|").split("|")]
    rows = {}
    for l in lines[1:]:  # the separator line starts with "|-", not "| ", so it is not in lines
        c = [x.strip() for x in l.strip("|").split("|")]
        rows[c[0]] = [float(x) for x in c[1:]]
        assert len(rows[c[0]]) == len(head) - 1
    return head, rows


def seeds_table(texts):
    parts = [read_scores(t) for t in texts]
    assert all(p[0] == parts[0][0] and list(p[1]) == list(parts[0][1]) for p in parts), "score files differ in columns or models"
    head, names = parts[0][0], list(parts[0][1])
    lines = [f"Mean and standard deviation (n - 1) over {len(parts)} seeds, tools/e2_summary.py, {datetime.date.today().isoformat()}", "",
             "| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    for n in names:
        cols = zip(*[p[1][n] for p in parts])
        lines.append(f"| {n} | " + " | ".join(f"{sum(c) / len(c):.4f} ± {sd(list(c)):.4f}" for c in cols) + " |")
    i = head.index("micro AUPR") - 1
    lines += ["", "micro AUPR of every seed (files in the order given)", "", "| model | " + " | ".join(f"file {k + 1}" for k in range(len(parts))) + " |", "|" + "---|" * (len(parts) + 1)]
    lines += [f"| {n} | " + " | ".join(f"{p[1][n][i]:.4f}" for p in parts) + " |" for n in names]
    return "\n".join(lines) + "\n"


def select_table(logs_dir, grid=None):
    grid = grid or ra.FAMILY  # (windows, filters); filters 0 = no projection (block width 1280)
    rows = []
    for w, f_ in grid:
        per = []
        for s in ra.SEEDS_ALL:
            j = json.load(open(os.path.join(logs_dir, ra.arm_name("mcnn", "SGQ", w, s, f_) + ".json"), encoding="utf-8"))
            # a log written before the trainer had --windows and --filters lacks those keys: the defaults 4,8,16 and 1280 were then in force
            assert j["seed"] == s and tuple(j.get("windows", (4, 8, 16))) == w and j["groups"] == "SGQ" and j.get("filters", 1280) == (f_ or 1280), (w, f_, s)
            per.append(sum(f["best_validation_aupr"] for f in j["folds"].values()) / len(j["folds"]))
        rows.append((w, f_ or 1280, j["folds"]["0"]["parameters"], per))
    base = next(r for r in rows if r[0] == (4, 8, 16) and r[1] == 1280)
    mb, sb = sum(base[3]) / 3, sd(base[3])
    best = max(rows, key=lambda r: sum(r[3]) / 3)
    chosen = best if sum(best[3]) / 3 - mb > sb else base
    lines = [f"Choice of the MCNN setting from validation AUPR, DeepCoF-MCNN, {len(rows)} settings, seeds {ra.SEEDS_ALL}, tools/e2_summary.py select, {datetime.date.today().isoformat()}", "",
             "| windows | filters | parameters | validation AUPR per seed (mean of 5 folds) | mean | SD |", "|---|---|---|---|---|---|"]
    for w, f_, p, per in rows:
        lines.append(f"| {','.join(map(str, w))} | {f_} | {p} | " + " / ".join(f"{x:.4f}" for x in per) + f" | {sum(per) / 3:.4f} | {sd(per):.4f} |")
    n_above = sum(1 for r in rows if sum(r[3]) / 3 - mb > sb)
    lines += ["", f"default (windows 4,8,16, filters 1280): mean {mb:.4f}, SD over seeds {sb:.4f}; highest mean: windows {best[0]} filters {best[1]}, {sum(best[3]) / 3:.4f}, gain over default {sum(best[3]) / 3 - mb:+.4f}",
              f"{n_above} of {len(rows)} settings beat the default by more than its SD (with this many settings some do by chance alone)",
              f"rule: the highest setting is chosen only if the gain is larger than the SD of the default; chosen: windows {chosen[0]} filters {chosen[1]} "
              f"({'highest mean' if chosen is best and chosen is not base else 'default kept'})"]
    return "\n".join(lines) + "\n", chosen


def ms(v): return f"{sum(v) / len(v):.4f} ± {sd(v):.4f}"


def both_tables(logs_dir, fam_texts, model_texts):
    """Validation and test next to each other, mean ± SD over the three seeds. Validation = the best validation AUPR of each fold (micro AUPR over the validation proteins of that fold, at the
    epoch that early stopping kept), averaged over the 5 folds; test = the scores of tools/e1_score_typeIV58.py. fam_texts: one score file per seed with rows named by cfg_label;
    model_texts: one score file per seed with the six models. The setting chosen by the rule (validation only) is marked; the test columns play no part in it."""
    def test(texts, name):
        rs = [read_scores(t) for t in texts]
        return [[r[1][name][r[0].index(c) - 1] for r in rs] for c in ("micro AUPR", "macro AUPR by cluster", "AUROC")]
    def val(arm_of):
        per, p = [], None
        for s in ra.SEEDS_ALL:
            j = json.load(open(os.path.join(logs_dir, arm_of(s) + ".json"), encoding="utf-8"))
            per.append(sum(f["best_validation_aupr"] for f in j["folds"].values()) / len(j["folds"])); p = j["folds"]["0"]["parameters"]
        return per, p
    _, chosen = select_table(logs_dir)
    head = ["| {} | parameters | validation AUPR | test micro AUPR | test macro AUPR by cluster | test AUROC |", "|---|---|---|---|---|---|"]
    lines = [f"Validation and test scores side by side, mean ± SD (n - 1) over seeds {ra.SEEDS_ALL}, tools/e2_summary.py both, {datetime.date.today().isoformat()}",
             "Validation AUPR is not on the same proteins or positive rate as test, so the two levels are not comparable; only the order within a column is. The choice of a setting uses validation only.", "",
             "DeepCoF-MCNN, MCNN settings (the only model whose MCNN parameters are varied)", ""] + [head[0].format("windows · filters"), head[1]]
    for w, f_ in ra.FAMILY:
        per, p = val(lambda s: ra.arm_name("mcnn", "SGQ", w, s, f_))
        mic, mac, auc = test(fam_texts, ra.cfg_label(w, f_))
        tag = (" (default)" if (w, f_) == ((4, 8, 16), 0) else "") + (" ← chosen by the validation rule" if chosen[:2] == (w, f_ or 1280) else "")
        lines.append(f"| {','.join(map(str, w))} · {f_ or 1280}{tag} | {p} | {ms(per)} | {ms(mic)} | {ms(mac)} | {ms(auc)} |")
    lines += ["", "The six models at the default MCNN setting", "", head[0].format("model"), head[1]]
    for (net, g), name in zip(ra.MODELS, ("ESM2+MLP", "ESM2+MCNN", "ESM2+Probe+MCNN", "ESM2+Pairformer+MCNN", "ESM2+Geometry+MCNN", "DeepCoF-MCNN")):
        per, p = val(lambda s: ra.arm_name(net, g, seed=s))
        mic, mac, auc = test(model_texts, name)
        lines.append(f"| {name} | {p} | {ms(per)} | {ms(mic)} | {ms(mac)} | {ms(auc)} |")
    return "\n".join(lines) + "\n"


def selftest():
    md = lambda a, b: f"x\n| model | micro AUPR | AUROC |\n|---|---|---|\n| A | {a} | {b} |\n| random | 0.5 | 0.5 |\n"
    t = seeds_table([md(0.10, 0.70), md(0.20, 0.80), md(0.30, 0.90)])
    assert "| A | 0.2000 ± 0.1000 | 0.8000 ± 0.1000 |" in t and "| random | 0.5000 ± 0.0000 | 0.5000 ± 0.0000 |" in t and "0.1000 | 0.2000 | 0.3000" in t, t
    def fake(per_cfg):  # per_cfg: {(w, filters): [mean validation per seed]}, written as logs with 5 identical folds
        dd = tempfile.mkdtemp()
        for (w, f_), per in per_cfg.items():
            for s, v in zip(ra.SEEDS_ALL, per):
                json.dump({"seed": s, "windows": list(w), "filters": f_ or 1280, "groups": "SGQ", "folds": {str(f): {"best_validation_aupr": v, "parameters": 1} for f in range(5)}},
                          open(os.path.join(dd, ra.arm_name("mcnn", "SGQ", w, s, f_) + ".json"), "w"))
        return dd
    g = [((4, 8, 16), 0), ((8, 16, 32), 128)]
    _, c = select_table(fake({g[0]: [0.10, 0.12, 0.11], g[1]: [0.20, 0.21, 0.22]}), g); assert c[:2] == ((8, 16, 32), 128)   # gain 0.10 > SD 0.01
    _, c = select_table(fake({g[0]: [0.10, 0.14, 0.12], g[1]: [0.13, 0.13, 0.13]}), g); assert c[:2] == ((4, 8, 16), 1280)    # gain 0.01 < SD 0.02
    lg = fake({c: [0.10 + 0.01 * i, 0.10 + 0.01 * i, 0.10 + 0.01 * i] for i, c in enumerate(ra.FAMILY)})  # setting i has validation 0.10 + 0.01 i in every seed
    for (net, g) in ra.MODELS:
        for s in ra.SEEDS_ALL:
            pj = os.path.join(lg, ra.arm_name(net, g, seed=s) + ".json")  # +SGQ at the default setting is the same arm as the default setting of the family: keep its log
            if not os.path.exists(pj): json.dump({"seed": s, "folds": {str(f): {"best_validation_aupr": 0.2, "parameters": 7} for f in range(5)}}, open(pj, "w"))
    def md_rows(names, v): return "| model | micro AUPR | macro AUPR by cluster | AUROC |\n|---|---|---|---|\n" + "".join(f"| {n} | {v} | {v + 0.1} | {v + 0.2} |\n" for n in names)
    famt = [md_rows([ra.cfg_label(w, f_) for w, f_ in ra.FAMILY], v) for v in (0.1, 0.2, 0.3)]
    modt = [md_rows(["ESM2+MLP", "ESM2+MCNN", "ESM2+Probe+MCNN", "ESM2+Pairformer+MCNN", "ESM2+Geometry+MCNN", "DeepCoF-MCNN"], v) for v in (0.1, 0.2, 0.3)]
    t = both_tables(lg, famt, modt)
    assert t.count("\n| ") == 1 + 19 + 1 + 6 and "| 0.2000 ± 0.1000 | 0.3000 ± 0.1000 | 0.4000 ± 0.1000 |" in t, t   # 19 settings + 6 models + two header rows
    assert t.count("← chosen by the validation rule") == 1 and "(default)" in t and "| 7 | 0.2000 ± 0.0000 |" in t and "| 1 | 0.1100 ± 0.0000 |" in t
    print("e2_summary selftest ok")


if __name__ == "__main__":
    a = sys.argv[1:]
    if a == ["--selftest"]: selftest()
    elif a and a[0] == "seeds" and len(a) >= 3:
        t = seeds_table([open(p, encoding="utf-8").read() for p in a[1:]]); open(os.path.join(OUT, f"e2_seed_summary_{datetime.date.today().isoformat()}{os.environ.get('E2_TAG', '')}.md"), "w", encoding="utf-8").write(t); print(t)
    elif a == ["both"]:
        import glob
        pick = lambda pat: sorted(glob.glob(os.path.join(OUT, pat)))[-1]
        fam = [open(pick(f"e1_scores_typeIV58_*_family_seed{s}.md"), encoding="utf-8").read() for s in ra.SEEDS_ALL]
        mod = [open(pick("e1_scores_typeIV58_*_all_models.md") if s == 2026 else pick(f"e1_scores_typeIV58_????-??-??_seed{s}.md"), encoding="utf-8").read() for s in ra.SEEDS_ALL]
        t = both_tables(LOGS, fam, mod); open(os.path.join(OUT, f"e3_valid_and_test_{datetime.date.today().isoformat()}.md"), "w", encoding="utf-8").write(t); print(t)
    elif a == ["select"]:
        t, c = select_table(LOGS); open(os.path.join(OUT, f"e3_mcnn_selection_{datetime.date.today().isoformat()}.md"), "w", encoding="utf-8").write(t); print(t)
    else: sys.exit(__doc__)
