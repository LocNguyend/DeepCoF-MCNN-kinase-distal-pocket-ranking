"""R8b (revision plan, item 8, option 2): a second model trained on the T2 and T3 positives only, to be reported next to the normal one. A residue of a T2 or T3 pocket keeps its positive loss, a positive residue of
T1 or of no stratum gets weight 0 (its positive term is dropped; it is not turned into a negative), negatives keep weight 1, and the weights of the kept positives are scaled so that the total positive weight is the number of
positives of the training kinases, as in option 1 (r8_train.py). The network is the same as the arm of r2_train.py (a separate network, not a head that shares a trunk); optimizer, early stopping (validation AUPR on the usual label) and the five seeds do not change.
Arms mcnn_h, Q_h, SGQ_h = mcnn, Q, SGQ. Output: experiments/pred_r8b/R8B-<arm>-s<seed>.tsv (test), pred_r8b_val/, logs_r8b/*.json.
  python -I -X utf8 r8b_train.py selftest     python -I -X utf8 r8b_train.py run [--arms a,b] [--seeds 5] [--dry]"""
import argparse, importlib.util, json, os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def _load(name, fn):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, fn)); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


R8 = _load("r8t", "r8_train.py")
R2, F, S = R8.R2, R8.F, R8.S
ARMS = {"mcnn_h": "mcnn", "Q_h": "Q", "SGQ_h": "SGQ"}
KEEP = {"T1": 0.0, "T2": 1.0, "T3": 1.0, "none": 0.0}


def weights(units, length, pos, keep, strata):
    """{u: float32 (N,)}: 1 at negatives, KEEP[stratum] at positives, then the kept positives are scaled so that the total positive weight = number of positives."""
    w = {u: np.ones(length[u], np.float32) for u in units}; n = tot = 0.0
    for u in units:
        for p in sorted(pos[u] & keep[u]):
            w[u][p - 1] = KEEP[strata[(u, p)]]; n += 1; tot += w[u][p - 1]
    assert tot > 0; k = n / tot
    for u in units:
        for p in pos[u] & keep[u]: w[u][p - 1] *= k
    return w


def name(arm, sd): return f"R8B-{arm}-s{sd}"


def run(arms, n_seeds, dry=False):
    seeds = [2026 + i for i in range(n_seeds)]
    todo = [(a, sd) for a in arms for sd in seeds if not os.path.exists(os.path.join(S.EXP, "pred_r8b", name(a, sd) + ".tsv"))]
    print(f"{len(arms) * len(seeds)} runs, {len(todo)} to do", flush=True)
    if dry:
        for a, sd in todo: print(" ", name(a, sd))
        return
    B = S.base(); dev = "cuda" if F.torch.cuda.is_available() else "cpu"
    tables = S.load(split=None); role = F.roles(); feats, gfeat = S.load_features(tables[0], "")
    length, pos, keep, _ = tables; root = os.path.dirname(S.EXP.rstrip("/\\")); strata = R8.read_strata(root)
    tr = sorted(u for u in length if role[u] == "train"); w = weights(tr, length, pos, keep, strata)
    cnt = {t: sum(1 for u in tr for p in pos[u] & keep[u] if strata[(u, p)] == t) for t in KEEP}
    print("train positives by stratum", cnt, "| weight of a kept positive", round(sum(cnt.values()) / (cnt["T2"] + cnt["T3"]), 4), flush=True)
    cache = {}
    for a, sd in todo:
        net, groups, c, g3 = R2.ARMS[ARMS[a]]
        gf = cache.setdefault((c, g3), R2.transform(gfeat, c, g3)); val = {}
        sc, log = F.run1(B, tables, role, feats, name(a, sd), False, dev, net=net, groups=groups, gfeat=gf, p_off=0.2 if groups else 0.0, seed=sd, val_out=val, wpos=w)
        R2.put("pred_r8b", name(a, sd), sc); R2.put("pred_r8b_val", name(a, sd), val)
        log.update(arm=a, kept_strata=["T2", "T3"], positives_by_stratum=cnt); os.makedirs(os.path.join(S.EXP, "logs_r8b"), exist_ok=True)
        json.dump(log, open(os.path.join(S.EXP, "logs_r8b", name(a, sd) + ".json"), "w", encoding="utf-8"), indent=1)
        print("written", name(a, sd), "val AUPR", log["best_validation_aupr"], "epochs", log["epochs_run"], flush=True)


def selftest():
    length = {"A": 6, "B": 4}; pos = {"A": {1, 2, 3}, "B": {2}}; keep = {"A": {1, 2, 3, 4, 5, 6}, "B": {1, 2, 3, 4}}
    st = {("A", 1): "T1", ("A", 2): "T2", ("A", 3): "T3", ("B", 2): "none"}
    w = weights(["A", "B"], length, pos, keep, st)
    assert w["A"][0] == 0 and w["B"][1] == 0 and w["A"][3] == 1.0 and abs(w["A"][1] - 2.0) < 1e-6 and abs(w["A"][2] - 2.0) < 1e-6
    assert abs(sum(w[u][p - 1] for u in pos for p in pos[u]) - 4.0) < 1e-6
    print("selftest ok")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("cmd", choices=("selftest", "run")); ap.add_argument("--arms", default=",".join(ARMS)); ap.add_argument("--seeds", type=int, default=5); ap.add_argument("--dry", action="store_true")
    a = ap.parse_args()
    if a.cmd == "selftest": selftest()
    else:
        bad = [x for x in a.arms.split(",") if x not in ARMS]; assert not bad, bad
        run(a.arms.split(","), a.seeds, a.dry)
