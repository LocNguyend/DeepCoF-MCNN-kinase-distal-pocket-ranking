"""M4 of manuscript/review_q2/review_report.md: the two controls that the manuscript declared (C092, C394) and then listed as next measurements.
  (i) shuffle control: DeepCoF-MCNN trained and scored with one Boltz-2 group, and with all three, replaced by the stored features of another protein
      (tools/m4_shuffle_features.py writes the shuffled folders; the rule is fixed there). Four arms: shufS, shufG, shufQ, shufSGQ.
  (ii) size control: ESM2+MCNN with no Boltz-2 input at all, enlarged by two more windows to 249,729 parameters, next to the 250,307 of DeepCoF-MCNN.
Both at the same five folds and the same three seeds as Table 4, with everything else unchanged.

Steps (all in one run, resumable: an arm whose prediction file exists is skipped, and the shuffled folders are written once):
  shuffle -> train 15 arms -> score each seed with tools/e1_score_typeIV58.py -> mean and SD over the seeds with tools/e2_summary.py seeds
Output: experiments/results/e1_scores_typeIV58_<date>_m4_seed<seed>.md (one per seed) and the e2 summary of the three, printed at the end.

Run: python -I -X utf8 tools/m4_run.py [--dry]      from the folder that holds tools/ and experiments/ (log of each arm: experiments/logs/train_<arm>.log)
Nothing is chosen here and no test label is read by this script."""
import datetime, importlib.util, json, os, subprocess, sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
TOOLS = os.path.join(ROOT, "tools")
TRAINER = os.path.join(TOOLS, "e0_train_typeIV_h.py")
spec = importlib.util.spec_from_file_location("ra", os.path.join(TOOLS, "e2_run_all.py")); ra = importlib.util.module_from_spec(spec); spec.loader.exec_module(ra)
spec = importlib.util.spec_from_file_location("sh", os.path.join(TOOLS, "m4_shuffle_features.py")); sh = importlib.util.module_from_spec(spec); spec.loader.exec_module(sh)

SEEDS = (2026, 2027, 2028)
SHUF = ("S", "G", "Q", "SGQ")              # which groups are shuffled; the model is always DeepCoF-MCNN (groups SGQ)
SIZE_W = (4, 8, 16, 32, 64)                # ESM2+MCNN with no Boltz-2 input: 124,289 + 1280 x (33 + 65) = 249,729 parameters
MAIN_PARAMS, SIZE_PARAMS = 250307, 249729  # DeepCoF-MCNN (d_G = 5) and the size control


def pred(arm): return os.path.join("experiments", "pred", arm + ".tsv")


def shuf_arm(s, seed): return "ESM2-MCNN+SGQ-p0.3-shuf" + s + (f"-s{seed}" if seed != SEEDS[0] else "")


def jobs():
    """(arm, trainer arguments) for the 15 runs."""
    out = []
    for seed in SEEDS:
        for s in SHUF:
            arm = shuf_arm(s, seed)
            args = ["--net", "mcnn", "--groups", "SGQ", "--seed", str(seed), "--arm", arm]
            for g in "sgq":
                args += [f"--{g}-dir", os.path.join(ROOT, "experiments", "features", g + ("_shuf" if g.upper() in s else ""))]
            out.append((arm, args))
        arm = ra.arm_name("mcnn", "", SIZE_W, seed, 0)
        out.append((arm, ["--net", "mcnn", "--windows", ",".join(map(str, SIZE_W)), "--seed", str(seed), "--arm", arm]))
    return out


def rows(seed):
    """The rows of the score file of one seed: the two models of Table 4 that the controls are read against, then the five controls."""
    suf = "" if seed == SEEDS[0] else f"-s{seed}"
    return ([("DeepCoF-MCNN", pred("ESM2-MCNN+SGQ-p0.3" + suf))]
            + [(f"DeepCoF-MCNN-shuf{s}", pred(shuf_arm(s, seed))) for s in SHUF]
            + [("ESM2+MCNN", pred("ESM2-MCNN-p0.3" + suf)),
               (f"ESM2+MCNN-w{'_'.join(map(str, SIZE_W))}", pred(ra.arm_name("mcnn", "", SIZE_W, seed, 0)))])


def call(args, logname):
    with open(os.path.join(ROOT, "experiments", "logs", logname), "w", encoding="utf-8") as log:
        rc = subprocess.run(args, cwd=ROOT, env={**os.environ, **ENV}, stdout=log, stderr=subprocess.STDOUT).returncode
    if rc != 0:
        sys.exit(f"failed with return code {rc}; see experiments/logs/{logname}")


ENV = {}


def main(dry):
    length = sh.lengths()
    assert len(length) == 58, len(length)
    for g in sh.GROUPS:                      # the shuffled folders, written once
        d = os.path.join(sh.FEAT, g + "_shuf")
        n = len([f for f in os.listdir(d)]) if os.path.isdir(d) else 0
        if n == 0:
            print(f"writing {d}", flush=True)
            if not dry:
                m = sh.shuffle_group(g, length)
                print(f"  group {g}: {len(m)} proteins, derangement seed {sh.SEED}", flush=True)
        else:
            print(f"{d}: {n} files already there", flush=True)

    todo = [(a, args) for a, args in jobs() if not os.path.exists(os.path.join(ROOT, pred(a)))]
    print(f"{len(todo)} arms to train of {len(jobs())}", flush=True)
    for arm, args in todo:
        print(arm, flush=True)
        if dry: continue
        call([sys.executable, "-I", "-X", "utf8", TRAINER] + args, f"train_{arm}.log")
        got = json.load(open(os.path.join(ROOT, "experiments", "logs", arm + ".json"), encoding="utf-8"))
        assert got["arm"] == arm and got["seed"] == int(args[args.index("--seed") + 1]), (arm, got["arm"], got["seed"])
        p = {v["parameters"] for v in got["folds"].values()}
        want = SIZE_PARAMS if "shuf" not in arm else MAIN_PARAMS
        assert p == {want}, f"{arm}: {sorted(p)} parameters, expected {want}"

    files = []
    for seed in SEEDS:
        pairs = rows(seed)
        missing = [p for _, p in pairs if not os.path.exists(os.path.join(ROOT, p))]
        tag = f"_m4_seed{seed}"
        print(f"scoring seed {seed}: {len(pairs)} rows" + (f", {len(missing)} prediction files still missing" if missing else ""), flush=True)
        if dry: continue
        if missing: sys.exit(f"{len(missing)} prediction files missing, first: {missing[0]}")
        ENV["E1_TAG"] = tag
        call([sys.executable, "-I", "-X", "utf8", os.path.join(TOOLS, "e1_score_typeIV58.py")] + [f"{n}={p}" for n, p in pairs], f"score_m4_seed{seed}.log")
        files.append(f"e1_scores_typeIV58_{datetime.date.today().isoformat()}{tag}.md")
    if dry: return print("dry run only", flush=True)
    assert len(files) == len(SEEDS), files
    ENV.pop("E1_TAG", None)
    print(subprocess.run([sys.executable, "-I", "-X", "utf8", os.path.join(TOOLS, "e2_summary.py"), "seeds"]
                         + [os.path.join("experiments", "results", f) for f in files], cwd=ROOT, capture_output=True, text=True).stdout)
    print("done; copy experiments/results/e1_scores_typeIV58_*_m4_seed*.md and the e2 summary back to the project", flush=True)


if __name__ == "__main__":
    assert shuf_arm("Q", 2026) == "ESM2-MCNN+SGQ-p0.3-shufQ" and shuf_arm("SGQ", 2028) == "ESM2-MCNN+SGQ-p0.3-shufSGQ-s2028"
    assert ra.arm_name("mcnn", "", SIZE_W, 2027, 0) == "ESM2-MCNN-p0.3-w4_8_16_32_64-s2027"
    assert len(jobs()) == 15 and len({a for a, _ in jobs()}) == 15 and len(rows(2026)) == 7
    assert SIZE_PARAMS == 124289 + sum(1280 * k + 1280 for k in SIZE_W[3:])
    main("--dry" in sys.argv[1:])
