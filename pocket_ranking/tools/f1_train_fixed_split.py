"""F1: huan luyen tren SPLIT CO DINH 70/15/15 (mot model mot luot, khong co fold). Quy tac: pocket_ranking/28_rules_fixed_split_70_15_15_2026-12-09.md.
Cung model, cong thuc, nhan S1, mat na unknown, dac trung nhu s1_train_single_label.py (nap Head/MCNN tu e0_train_typeIV_h(6).py canh no); chi doi: bang vai tro (s1_data/f1_split_70_15_15_2026-12-09.tsv, tao boi f1_make_split_70_15_15.py)
va khong co vong fold. Early stopping theo AUPR validation tren residue duoc giu; nhan test khong bao gio duoc doc o day. Diem chi duoc ghi cho kinase test.

  python -I -X utf8 f1_train_fixed_split.py selftest                  can torch (server)
  python -I -X utf8 f1_train_fixed_split.py all|models|shuf|sq|grid [--dry] [--seeds 5]   all: DeepCoF-MCNN (SGQ) va ESM2+Probe+MCNN (Q) x seed 2026.., + doi chung hoan vi nhan (DeepCoF-MCNN, 2026);
                                                                       models: ESM2+MLP, ESM2+MCNN, +Pairformer, +Geometry; shuf: xao nhom Boltz-2 va doi chung kich thuoc; sq: S+Q; grid: 18 cau hinh x 3 seed
  python -I -X utf8 f1_train_fixed_split.py one --net mcnn --groups SGQ [--seed 2026] [--label-perm]
  ... --extra-dir long6_case   chay lai cung 11 lan, them cham sau kinase dai (cua so 560) bang model da chon epoch; ghi vao pred_fixed_ext/ (khong ghi de pred_fixed/)
Ra: experiments/pred_fixed/F1-<arm>.tsv (uniprot, position, score; kinase test), experiments/logs_fixed/F1-<arm>.json. Khong ghi vao pred_single/."""
import argparse, csv, importlib.util, json, os, sys, time

import numpy as np

try:
    import torch
except ImportError:  # shortcut: chi selftest/train can torch; import de file doc duoc o may khong co torch
    torch = None

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("s1", os.path.join(HERE, "s1_train_single_label.py"))
S = importlib.util.module_from_spec(spec); spec.loader.exec_module(S)
SPLIT = "f1_split_70_15_15_2026-12-09.tsv"
AURKA = "O14965"


def roles(ds=S.DS):
    r = {x["uniprot"]: x["role"] for x in S.tsv(os.path.join(ds, SPLIT))}
    assert set(r.values()) == {"train", "validation", "test"} and AURKA in r and r[AURKA] == "test", "split khong hop le: AURKA phai o test"
    return r


def run1(B, tables, role, feats, arm, perm, device, net="mlp", groups="", gfeat=None, p_off=0.0, seed=2026, max_epochs=100, patience=10, quiet=False, windows=S.WINDOWS0, filters=None, extra=None):
    """Mot model tren train, early stopping tren validation, cham test. -> (scores {u: sigmoid} chi cho test, log).
    extra: {"units": {id: {"x", "g"}}} chuoi ngoai 44 protein (sau kinase dai, cua so 560), khong huan luyen; diem cua model da chon epoch -> extra["scores"]."""
    nn = torch.nn
    length, pos, keep, _ = tables
    assert net == "mcnn" or not groups, "groups can --net mcnn"
    X = {u: torch.from_numpy(np.asarray(feats[u])) for u in length}
    d_in = X[next(iter(X))].shape[1]
    need, gfeat = [k for g in groups for k in B.NEED[g]], gfeat or {}
    has = {u: all(k in gfeat.get(u, {}) for k in need) for u in length}
    if groups:
        assert any(has.values()), "khong protein nao co dac trung Boltz-2 cua nhom dang dung"
        for u in length:
            for k in need:
                if has[u]: assert len(gfeat[u][k]) == length[u], (u, k, len(gfeat[u][k]), length[u])
    d_g = next((gfeat[u]["gamma"].shape[1] for u in length if has[u]), 0) if "G" in groups else 6
    tr, va, te = ([u for u in sorted(length) if role[u] == x] for x in ("train", "validation", "test"))
    if extra:
        assert not (set(extra["units"]) & set(length)), "extra phai la id moi"
        for k, v in extra["units"].items():
            X[k] = torch.from_numpy(np.asarray(v["x"])); gfeat[k] = v["g"]; has[k] = all(n in v["g"] for n in need)
            assert not groups or has[k], f"extra {k} thieu dac trung nhom dang dung"
            for n in (need if groups else []): assert len(v["g"][n]) == len(X[k]), (k, n)
    assert tr and va and te and not (set(tr) & set(te)) and not (set(va) & set(te)) and not (set(tr) & set(va))
    prng = np.random.RandomState(seed) if perm else None
    YK = {u: S.labels_vec(u, length, pos, keep, prng) for u in tr + va}  # nhan test khong bao gio duoc doc
    Y = {u: v[0] for u, v in YK.items()}; KP = {u: v[1] for u, v in YK.items()}
    torch.manual_seed(seed); np.random.seed(seed)
    mgen = np.random.RandomState(seed + 200)
    model = (B.MCNN(d_in, groups, d_g, windows=windows, filters=filters) if net == "mcnn" else B.Head(d_in)).to(device)
    npos = sum(float(Y[u][KP[u]].sum()) for u in tr); nneg = sum(int(KP[u].sum()) for u in tr) - npos
    loss_fn = nn.BCEWithLogitsLoss(pos_weight=torch.tensor(nneg / npos, device=device), reduction="none")
    opt = torch.optim.AdamW(model.parameters(), lr=1e-3, weight_decay=1e-2)
    gen = np.random.RandomState(seed + 100)
    best, best_state, best_ep, t0 = -1.0, None, 0, time.time()

    def batch(units, train=False):
        L = max(len(X[u]) for u in units)
        xb = torch.zeros(len(units), L, d_in); mk = torch.zeros(len(units), L, dtype=torch.bool)
        yb = torch.zeros(len(units), L); kb = torch.zeros(len(units), L)
        for i, u in enumerate(units):
            n = len(X[u]); xb[i, :n] = X[u].float(); mk[i, :n] = True
            if u in Y: yb[i, :n] = torch.from_numpy(Y[u]); kb[i, :n] = torch.from_numpy(KP[u].astype(np.float32))
        kw = {}
        if groups:
            for k in need:
                t = torch.zeros(len(units), L, d_g if k == "gamma" else B.WIDTH[k])
                for i, u in enumerate(units):
                    if has[u]: t[i, :len(X[u])] = torch.from_numpy(np.asarray(gfeat[u][k], dtype=np.float32))
                kw[k] = t.to(device)
            hv = np.array([1.0 if has[u] else 0.0 for u in units], dtype=np.float32)
            if train and p_off > 0: hv = hv * (mgen.rand(len(units)) >= p_off)
            kw["have"] = torch.from_numpy(hv.astype(np.float32)).to(device)
        return xb.to(device), mk.to(device), yb.to(device), kb.to(device), kw

    def predict(units):
        model.eval(); out = {}
        with torch.no_grad():
            for u in units:
                xb, mk, _, _, kw = batch([u]); out[u] = model(xb, mk, **kw)[0].cpu().numpy()
        return out

    for ep in range(1, max_epochs + 1):
        model.train(); order = list(tr); gen.shuffle(order)
        for k in range(0, len(order), 8):
            xb, mk, yb, kb, kw = batch(order[k:k + 8], train=True)
            opt.zero_grad(); loss = (loss_fn(model(xb, mk, **kw), yb) * kb).sum() / kb.sum(); loss.backward(); opt.step()
        pv = predict(va)
        v = B.aupr(np.concatenate([Y[u][KP[u]] for u in va]), np.concatenate([pv[u][KP[u]] for u in va]))
        if v > best:
            best, best_ep = v, ep
            best_state = {k_: t.detach().clone() for k_, t in model.state_dict().items()}
        elif ep - best_ep >= patience:
            break
    model.load_state_dict(best_state)
    pt = predict(te)
    scores = {u: 1.0 / (1.0 + np.exp(-pt[u])) for u in te}
    if extra: extra["scores"] = {k: 1.0 / (1.0 + np.exp(-v)) for k, v in predict(list(extra["units"])).items()}
    log = {"arm": arm, "seed": seed, "label_perm": perm, "dropout": B.DROPOUT, "net": net, "windows": list(windows), "groups": groups, "p_off": p_off if groups else 0.0,
           "train": len(tr), "validation": len(va), "test": len(te), "test_units": te, "epochs_run": ep, "best_epoch": best_ep, "best_validation_aupr": round(best, 4),
           "parameters": B.n_params(model), "seconds": round(time.time() - t0, 1), "missing_boltz": sorted(u for u in length if not has[u]) if groups else []}
    if not quiet: print(f"{arm}: epochs {ep}, best {best_ep}, validation AUPR {best:.3f}, {time.time() - t0:.0f}s", flush=True)
    return scores, log


def write(scores, log, arm, sub="", extra=None):
    """sub="" -> pred_fixed/logs_fixed; sub="_ext" (chay lai co extra) -> pred_fixed_ext/logs_fixed_ext, khong ghi de."""
    for d in ("pred_fixed" + sub, "logs_fixed" + sub): os.makedirs(os.path.join(S.EXP, d), exist_ok=True)
    if extra:
        with open(os.path.join(S.EXP, "pred_fixed" + sub, f"{arm}_extra.tsv"), "w", encoding="utf-8", newline="") as o:
            w = csv.writer(o, delimiter="\t", lineterminator="\n"); w.writerow(["uniprot", "position", "score"])
            for k in sorted(extra["scores"]):
                for i, v in enumerate(extra["scores"][k], 1): w.writerow([k, i, f"{float(v):.8f}"])
    with open(os.path.join(S.EXP, "pred_fixed" + sub, f"{arm}.tsv"), "w", encoding="utf-8", newline="") as o:
        w = csv.writer(o, delimiter="\t", lineterminator="\n"); w.writerow(["uniprot", "position", "score"])
        for u in sorted(scores):
            for i, s in enumerate(scores[u], 1): w.writerow([u, i, f"{float(s):.8f}"])
    json.dump(log, open(os.path.join(S.EXP, "logs_fixed" + sub, f"{arm}.json"), "w", encoding="utf-8"), indent=1)


def arm(j): return S.arm_name(**j).replace("S1-", "F1-", 1)


def schedule(n_seeds, mode="all"):
    """all: DeepCoF-MCNN va ESM2+Probe+MCNN + doi chung hoan vi (11 arm, ten giu nguyen); models: ESM2+MLP, ESM2+MCNN, +Pairformer(S), +Geometry(G); shuf: xao nhom Boltz-2 S, G, Q, SGQ va doi chung
    kich thuoc 5 cua so; sq: ESM2+S+Q+MCNN (M9 file 26); grid: 18 cau hinh cua so/rong khac mac dinh, 3 seed dau (nhu S1)."""
    seeds = [2026 + i for i in range(n_seeds)]; J = S.job
    if mode == "all": return [J("mcnn", g, sd) for g in ("SGQ", "Q") for sd in seeds] + [J("mcnn", "SGQ", 2026, True)]
    if mode == "models": return [J(n, g, sd) for n, g in (("mlp", ""), ("mcnn", ""), ("mcnn", "S"), ("mcnn", "G")) for sd in seeds]
    if mode == "shuf": return [j for sd in seeds for j in [J("mcnn", "SGQ", sd, shuf=x) for x in S.SHUF] + [J("mcnn", "", sd, windows=S.SIZE_W)]]
    if mode == "sq": return [J("mcnn", "SQ", sd) for sd in seeds]
    if mode == "grid": return [J("mcnn", "SGQ", sd, windows=w, filters=f) for w, f in S.FAMILY for sd in S.SEEDS if (w, f) != (S.WINDOWS0, 0)]
    raise ValueError(mode)


def train(jobs, dry=False, extra_dir="", tag="", skip=()):
    B = S.base(); dev = "cuda" if torch.cuda.is_available() else "cpu"; sub = "_ext" if extra_dir else ""
    todo = [(j, arm(j) + tag) for j in jobs if not os.path.exists(os.path.join(S.EXP, "pred_fixed" + sub, arm(j) + tag + ".tsv"))]   # tag: ten khac cho lan chay co extra khac (vd. -case)
    print(f"{len(jobs)} arm, con {len(todo)} chua co file; device {dev}")
    if dry:
        for _, n in todo: print(" ", n)
        return
    tables = S.load(split=None); role = roles(); cache = {}
    for j, name in todo:
        feats, gfeat = cache.setdefault(j["shuf"], S.load_features(tables[0], j["shuf"]))
        extra = S.load_extra(extra_dir, AURKA, j["groups"], skip) if extra_dir and not j["shuf"] else None   # xao tron chi co cho 44 protein: khong cham sau kinase dai
        scores, log = run1(B, tables, role, feats, name, j["perm"], dev, net=j["net"], groups=j["groups"], gfeat=gfeat, p_off=0.2 if j["groups"] else 0.0, seed=j["seed"],
                           windows=j["windows"], filters=(j["filters"] if j["filters"] and j["filters"] != 1280 else None), extra=extra)
        if log["missing_boltz"]: print("protein khong co dac trung Boltz-2:", log["missing_boltz"])
        write(scores, log, name, sub, extra); print("written", name, flush=True)


def selftest():
    assert torch is not None, "torch can cho selftest"
    length, pos, keep, _ = S.load(split=None)
    role = roles()
    assert len(role) == 44 and sorted(role.values()).count("test") == 7 and sorted(role.values()).count("validation") == 6 and sorted(role.values()).count("train") == 31
    assert set(role) == set(length) and sum(len(pos[u]) for u in length) == 984 and sum(len(keep[u]) for u in length) == 18683
    B, dev = S.base(), "cuda" if torch.cuda.is_available() else "cpu"
    r = np.random.RandomState(0); feats = {}
    for u, L in length.items():
        x = r.normal(size=(L, 32)).astype(np.float32)
        for i in pos[u]: x[i - 1, :3] += 2.0
        feats[u] = x
    tab = (length, pos, keep, None); kw = dict(device=dev, max_epochs=30, patience=5, quiet=True)
    te = sorted(u for u in role if role[u] == "test")
    sc, lg = run1(B, tab, role, feats, "planted", False, **kw)
    assert sorted(sc) == te and AURKA in sc and all(len(sc[u]) == length[u] for u in sc), "diem chi cho kinase test, du moi residue"
    yk = np.concatenate([S.labels_vec(u, length, pos, keep)[0][S.labels_vec(u, length, pos, keep)[1]] for u in te])
    sk = np.concatenate([sc[u][S.labels_vec(u, length, pos, keep)[1]] for u in te])
    ap = B.aupr(yk, sk); assert ap > 0.4, f"phai hoc duoc tin hieu gieo san, AUPR test {ap:.3f}"
    _, lp = run1(B, tab, role, feats, "perm", True, **kw)
    assert lp["best_validation_aupr"] < 0.15, f"hoan vi nhan phai o muc ngau nhien, validation {lp['best_validation_aupr']}"
    sc2, _ = run1(B, tab, role, feats, "planted2", False, **kw)
    assert all(np.allclose(sc[u], sc2[u], atol=1e-6) for u in sc), "cung seed phai ra cung diem"
    pos_t = {u: (set(range(1, length[u] + 1)) if u in te else pos[u]) for u in length}   # doi nhan test: diem khong duoc doi
    sc3, _ = run1(B, (length, pos_t, keep, None), role, feats, "planted3", False, **kw)
    assert all(np.allclose(sc[u], sc3[u], atol=1e-6) for u in sc), "doi nhan o kinase test lam diem doi"
    pos_u = {u: set(pos[u]) | {i for i in range(1, length[u] + 1) if i not in keep[u]} for u in length}
    sc4, _ = run1(B, (length, pos_u, keep, None), role, feats, "planted4", False, **kw)
    assert all(np.allclose(sc[u], sc4[u], atol=1e-6) for u in sc), "doi nhan o residue unknown lam diem doi"
    ex = {"units": {"copy": {"x": feats[te[0]], "g": {}}}}   # chuoi extra la ban sao cua mot kinase test phai co dung diem cua kinase do
    sce, _ = run1(B, tab, role, feats, "planted_ex", False, extra=ex, **kw)
    assert np.allclose(ex["scores"]["copy"], sce[te[0]], atol=1e-6) and all(np.allclose(sc[u], sce[u], atol=1e-6) for u in sc), "extra lam doi diem hoac sai diem"
    gq = {u: {"q": (r.rand(length[u], 4) * 0.2).astype(np.float32)} for u in length}
    scq, lq = run1(B, tab, role, feats, "q", False, net="mcnn", groups="Q", gfeat=gq, p_off=0.2, device=dev, max_epochs=2, patience=2, quiet=True)
    scw, _ = run1(B, tab, role, feats, "w", False, net="mcnn", device=dev, max_epochs=2, patience=2, quiet=True, windows=(4, 8), filters=64); assert sorted(scw) == te   # cua so va rong khac mac dinh chay duoc
    assert sorted(scq) == te and all(np.isfinite(v).all() for v in scq.values()) and lq["missing_boltz"] == []
    gsq = {u: {k: (r.rand(length[u], B.WIDTH[k]) * 0.2).astype(np.float32) for k in ("s", "zeta", "q")} for u in length}   # S+Q (M9): hai nhom, khong G
    scs, _ = run1(B, tab, role, feats, "sq", False, net="mcnn", groups="SQ", gfeat=gsq, p_off=0.2, device=dev, max_epochs=2, patience=2, quiet=True); assert sorted(scs) == te
    J = S.job
    assert arm(J("mcnn", "SGQ")) == "F1-ESM2-MCNN+SGQ-p0.3" and arm(J("mcnn", "Q", 2028)) == "F1-ESM2-MCNN+Q-p0.3-s2028" and arm(J("mcnn", "SGQ", 2026, True)) == "F1-ESM2-MCNN+SGQ-p0.3-LabelPerm"
    sizes = {m: len(schedule(5, m)) for m in ("all", "models", "shuf", "sq", "grid")}
    assert sizes == {"all": 11, "models": 20, "shuf": 25, "sq": 5, "grid": 54}, sizes
    names = [arm(j) for m in sizes for j in schedule(5, m)]; assert len(set(names)) == len(names) == 115, len(set(names))   # khong trung ten giua cac che do
    print(f"selftest ok (AUPR gieo san tren test {ap:.3f}, validation hoan vi {lp['best_validation_aupr']:.3f})")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["selftest", "all", "models", "shuf", "sq", "grid", "one"]); ap.add_argument("--seeds", type=int, default=5); ap.add_argument("--dry", action="store_true")
    ap.add_argument("--net", choices=["mlp", "mcnn"], default="mcnn"); ap.add_argument("--groups", default=""); ap.add_argument("--seed", type=int, default=2026); ap.add_argument("--label-perm", action="store_true")
    ap.add_argument("--extra-dir", default="", help="sau kinase dai: thu muc long6_case; ghi vao pred_fixed_ext/")
    ap.add_argument("--tag", default="", help="them vao ten arm (vd. -case)"); ap.add_argument("--skip", default="", help="id extra bo qua, cach nhau dau phay")
    a = ap.parse_args()
    if a.mode == "selftest": selftest()
    elif a.mode == "one": train([S.job(a.net, "".join(sorted(set(a.groups.upper()), key="SGQ".find)), a.seed, a.label_perm)], a.dry, a.extra_dir, a.tag, tuple(filter(None, a.skip.split(","))))
    else: train(schedule(a.seeds, a.mode), a.dry, a.extra_dir, a.tag, tuple(filter(None, a.skip.split(","))))
