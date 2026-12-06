"""Runs e0_train_typeIV_h.py many times, one process per arm, resumable (an arm whose experiments/pred file exists is skipped), stops at the first failure.
  seeds : the six models (ESM2+MLP, ESM2+MCNN, +Q, +S, +G, +SGQ) for seeds 2027 and 2028 (seed 2026 was run on 2026-11-27)
  grid  : DeepCoF-MCNN for every window triple of GRID1 at seeds 2026, 2027, 2028 (the default windows 4,8,16 is the model of the seeds step)
  grid2 : DeepCoF-MCNN for every (number of windows 2..5, filters 64/128/256/1280) of GRID2 at the same seeds; settings already run in grid are skipped
  score : test scores (tools/e1_score_typeIV58.py) of every setting of the family, one file per seed, for the table of validation and test next to each other (e2_summary.py both)
Run   : python -I -X utf8 tools/e2_run_all.py seeds|grid|grid2|score [--dry]      from the folder that holds tools/ and experiments/ (log of each arm: experiments/logs/train_<arm>.log)
Test labels are never read here; nothing is chosen here (the choice from validation is tools/e2_summary.py select)."""
import json, os, subprocess, sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
TRAINER = os.path.join(ROOT, "tools", "e0_train_typeIV_h.py")
SEEDS_NEW, SEEDS_ALL = (2027, 2028), (2026, 2027, 2028)
WINDOWS = ((2, 4, 8), (4, 8, 16), (8, 16, 32), (16, 32, 64))
MODELS = (("mlp", ""), ("mcnn", ""), ("mcnn", "Q"), ("mcnn", "S"), ("mcnn", "G"), ("mcnn", "SGQ"))


def arm_name(net, groups, windows=(4, 8, 16), seed=2026, filters=0):  # the same rule as the default name in e0_train_typeIV_h.py (filters 0 or 1280 = no projection)
    a = ("ESM2-MCNN" + ("+" + groups if groups else "") if net == "mcnn" else "ESM2-MLP") + "-p0.3"
    if windows != (4, 8, 16): a += "-w" + "_".join(map(str, windows))
    if filters and filters != 1280: a += f"-f{filters}"
    if seed != 2026: a += f"-s{seed}"
    return a


def cfg_label(windows, filters): return "w" + "_".join(map(str, windows)) + "-f" + str(filters or 1280)  # row name of a setting in the score files


def n_windows(n): return tuple(4 * 2 ** j for j in range(n))  # 2 windows: 4,8; 3: 4,8,16; 4: 4,8,16,32; 5: 4,8,16,32,64


# the family of settings the choice is made in (19_ke_hoach_3_seed_va_mcnn.md section 2): grid 1 = four window triples, no projection; grid 2 = number of windows x filters
GRID1 = [(w, 0) for w in WINDOWS]
GRID2 = [(n_windows(n), f) for n in (2, 3, 4, 5) for f in (64, 128, 256, 0)]
FAMILY = GRID1 + [c for c in GRID2 if c not in GRID1]  # (windows, filters); filters 0 = block width 1280


def jobs(mode):
    if mode == "seeds":
        return [(n, g, (4, 8, 16), s, 0) for s in SEEDS_NEW for n, g in MODELS]
    return [("mcnn", "SGQ", w, s, f) for w, f in {"grid": GRID1, "grid2": GRID2}[mode] for s in SEEDS_ALL]


def score(dry):
    """Test scores of every setting of FAMILY, one e1_score_typeIV58.py run per seed (rows named by cfg_label); file e1_scores_typeIV58_<date>_family_seed<seed>.md."""
    for s in SEEDS_ALL:
        pairs = [(cfg_label(w, f), os.path.join("experiments", "pred", arm_name("mcnn", "SGQ", w, s, f) + ".tsv")) for w, f in FAMILY]
        missing = [p for _, p in pairs if not os.path.exists(os.path.join(ROOT, p))]
        if missing: sys.exit(f"{len(missing)} prediction files missing, first: {missing[0]}")
        print(f"seed {s}: {len(pairs)} settings", flush=True)
        if dry: continue
        with open(os.path.join(ROOT, "experiments", "logs", f"score_family_seed{s}.log"), "w", encoding="utf-8") as log:
            rc = subprocess.run([sys.executable, "-I", "-X", "utf8", os.path.join(ROOT, "tools", "e1_score_typeIV58.py")] + [f"{n}={p}" for n, p in pairs], cwd=ROOT,
                                env={**os.environ, "E1_TAG": f"_family_seed{s}"}, stdout=log, stderr=subprocess.STDOUT).returncode
        if rc != 0: sys.exit(f"scoring of seed {s} failed with return code {rc}; see experiments/logs/score_family_seed{s}.log")
    print("done", flush=True)


def main(mode, dry):
    if mode == "score": return score(dry)
    todo = []
    for net, groups, w, s, f in jobs(mode):
        arm = arm_name(net, groups, w, s, f)
        if os.path.exists(os.path.join(ROOT, "experiments", "pred", arm + ".tsv")): continue
        todo.append((arm, ["--net", net, "--groups", groups, "--windows", ",".join(map(str, w)), "--filters", str(f), "--seed", str(s), "--arm", arm]))
    print(f"{len(todo)} arms to run of {len(jobs(mode))}", flush=True)
    for arm, args in todo:
        print(arm, flush=True)
        if dry: continue
        with open(os.path.join(ROOT, "experiments", "logs", f"train_{arm}.log"), "w", encoding="utf-8") as log:
            rc = subprocess.run([sys.executable, "-I", "-X", "utf8", TRAINER] + args, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT).returncode
        if rc != 0: sys.exit(f"{arm} failed with return code {rc}; see experiments/logs/train_{arm}.log")
        got = json.load(open(os.path.join(ROOT, "experiments", "logs", arm + ".json"), encoding="utf-8"))
        assert got["arm"] == arm and got["seed"] == int(args[args.index("--seed") + 1]), (arm, got["arm"], got["seed"])
    print("done", flush=True)


if __name__ == "__main__":
    assert arm_name("mcnn", "SGQ") == "ESM2-MCNN+SGQ-p0.3" and arm_name("mlp", "", seed=2027) == "ESM2-MLP-p0.3-s2027"
    assert arm_name("mcnn", "SGQ", (8, 16, 32), 2028) == "ESM2-MCNN+SGQ-p0.3-w8_16_32-s2028"
    assert arm_name("mcnn", "SGQ", (4, 8, 16, 32), 2027, 128) == "ESM2-MCNN+SGQ-p0.3-w4_8_16_32-f128-s2027" and arm_name("mcnn", "SGQ", filters=1280) == "ESM2-MCNN+SGQ-p0.3"
    assert len(GRID1) == 4 and len(GRID2) == 16 and len(FAMILY) == 19 and len(set(FAMILY)) == 19 and n_windows(5) == (4, 8, 16, 32, 64)
    assert len(jobs("grid2")) == 48 and len(jobs("grid")) == 12
    assert cfg_label((4, 8, 16), 0) == "w4_8_16-f1280" and cfg_label((4, 8), 64) == "w4_8-f64"
    if len(sys.argv) < 2 or sys.argv[1] not in ("seeds", "grid", "grid2", "score"): sys.exit(__doc__)
    main(sys.argv[1], "--dry" in sys.argv)
