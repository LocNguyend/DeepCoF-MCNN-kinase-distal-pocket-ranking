"""GENERADO por s1_long6_make_trainer.py desde s1_train_single_label.py; no sua tay."""
"""S1: huan luyen lai cac mo hinh voi MOT nhan (duong/am), viet 2026-12-04 theo pocket_ranking/12_rules_single_label_2026-12-04.md.
Khong sua file nao co san. Mo hinh (Head, MCNN), cong thuc (AdamW 1e-3, wd 1e-2, batch 8, 100 epoch, patience 10, dropout 0,3, cua so 4/8/16) lay nguyen tu
e0_train_typeIV_h.py (hoac h6) dat canh file nay, du lieu doc tu s1_data/ canh thu muc tools/; chi doi: 44 protein, nhan theo L1, residue unknown bi che khoi loss, pos_weight, AUPR validation (L2).
Residue unknown van nam trong chuoi dau vao (embedding, dac trung Boltz-2, cua so tich chap doc ca chuoi).

  python -I -X utf8 s1_train_single_label.py build [--a5 FILE] [--c4 FILE]   dung s1_data/s1_labels_single_*.tsv va s1_split_single_*.tsv (may nao cung chay duoc, khong can torch)
  python -I -X utf8 s1_train_single_label.py selftest                        can torch va hai file tren
  python -I -X utf8 s1_train_single_label.py all [--dry]                     6 mo hinh x 3 seed + 1 doi chung hoan vi nhan, co the chay tiep (bo qua arm da co file)
  python -I -X utf8 s1_train_single_label.py one --net mcnn --groups SGQ [--seed 2026] [--label-perm] [--windows 4,8,16] [--filters 0] [--shuf SGQ] [--domain]
  python -I -X utf8 s1_train_single_label.py grid|shuf|domain [--dry]       window/width grid (54 arm), shuffled Boltz-2 groups + size control (15 arm), domain-cluster split (6 arm)
  python -I -X utf8 s1_train_single_label.py build-domain [--d3 FILE]       s1_split_domain_*.tsv: cum domain va fold ngoai cua d3_split_k5_clean, validation chon lai bang quy tac pack tren 44 protein
  python -I -X utf8 s1_train_single_label.py case --extra-dir DIR --arm-tag NAME [--seed 2026] [--skip ID,ID]    DeepCoF-MCNN cham them chuoi extra (dot bien AURKA), khong huan luyen tren chung
Ra: experiments/pred_single/<arm>.tsv (uniprot, position, score; moi residue cua 44 protein) va experiments/logs_single/<arm>.json. Duong dan tinh tu thu muc chua tools/.
Test labels khong duoc doc o day. shortcut: chon validation va fold nhu quy tac cu (L3), khong toi uu."""
import argparse, csv, importlib.util, json, os, sys, time

import numpy as np

try:
    import torch
except ImportError:  # shortcut: build chay khong can torch; huan luyen thi can
    torch = None

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))
DS, EXP = os.path.join(ROOT, "s1_data"), os.path.join(ROOT, "experiments")  # DS: hai file nhan va split moi, thu muc rieng, khong dung vao dataset_v2/
C4 = next((p for p in (os.path.join(ROOT, "dataset_v2", "c4_split_k5_human58.tsv"), os.path.join(ROOT, "..", "dataset_v2", "c4_split_k5_human58.tsv")) if os.path.exists(p)), None)
LABELS, SPLIT, SPLIT_DOM = "s1_labels_single_2026-12-04.tsv", "s1_split_single_2026-12-04.tsv", "s1_split_domain_2026-12-04.tsv"
EXPECT = dict(proteins=44, pos=984, neg=17699, kept=18683)  # 12_rules L1; build dung neu lech
K = 5
WINDOWS0 = (4, 8, 16)
MODELS = (("mlp", ""), ("mcnn", ""), ("mcnn", "S"), ("mcnn", "G"), ("mcnn", "Q"), ("mcnn", "SGQ"))
SEEDS = (2026, 2027, 2028)


def rng(s):
    """'37-48,86-419' -> {37..48, 86..419} (so thu tu UniProt tu 1)."""
    out = set()
    for t in filter(None, s.split(",")):
        a, _, b = t.partition("-")
        out |= set(range(int(a), int(b or a) + 1))
    return out


def tsv(path): return list(csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"))


def pack(info, cids, bins):
    """Quy tac c4_split_human58.py cho bin validation: can bang protein truoc, roi duong; khong so ngau nhien."""
    state = [[0, 0, []] for _ in range(bins)]
    for c in sorted(cids, key=lambda c: (-info[c][1], -info[c][0], c)):
        j = min(range(bins), key=lambda k: (state[k][1], state[k][0], k))
        state[j][0] += info[c][0]; state[j][1] += info[c][1]; state[j][2].append(c)
    return state


def make_split(rows):
    """rows: [{uniprot, cluster, fold, npos}]. Giu cum va fold ngoai; chon lai validation theo quy tac cu tren cac protein con lai (L3)."""
    cl = {}
    for r in rows:
        cl.setdefault(r["cluster"], []).append(r)
    fold_of = {}
    for c, m in cl.items():
        assert len({r["fold"] for r in m}) == 1, c
        fold_of[c] = int(m[0]["fold"])
    info = {c: (sum(r["npos"] for r in m), len(m)) for c, m in cl.items()}
    roles = {f: {} for f in range(K)}
    for f in range(K):
        pool = [c for c in cl if fold_of[c] != f]
        assert any(fold_of[c] == f for c in cl), f"fold {f} khong con protein nao"
        pp, pn = sum(info[c][0] for c in pool), sum(info[c][1] for c in pool)
        inner = pack(info, pool, K)
        v = min(range(K), key=lambda k: (abs(inner[k][0] - 0.2 * pp) / pp + abs(inner[k][1] - 0.2 * pn) / pn, k))
        for c in cl:
            roles[f][c] = "test" if fold_of[c] == f else ("validation" if c in inner[v][2] else "train")
    return cl, fold_of, roles


def build(a5, c4, ds=DS):
    R = tsv(a5)
    rows, tot = [], dict(proteins=0, pos=0, kept=0)
    for r in R:
        p, k, n = rng(r["pos"]), rng(r["keep"]), int(r["length"])
        assert p <= k and k and max(k) <= n, r["uniprot"]
        rows.append(dict(uniprot=r["uniprot"], length=n, cluster=r["cluster"], fold=int(r["fold"]), pos=r["pos"], keep=r["keep"], npos=len(p)))
        tot["proteins"] += 1; tot["pos"] += len(p); tot["kept"] += len(k)
    tot["neg"] = tot["kept"] - tot["pos"]
    assert {k: tot[k] for k in EXPECT} == EXPECT, (tot, EXPECT)
    if c4:  # cum va fold ngoai phai la cua file da cong bo
        old = {r["uniprot"]: (r["cluster_id"], int(r["outer_fold"])) for r in tsv(c4)}
        assert all(old[r["uniprot"]] == (r["cluster"], r["fold"]) for r in rows), "cum hoac fold khac file split 58 protein"
    cl, fold_of, roles = make_split(rows)
    os.makedirs(ds, exist_ok=True)
    with open(os.path.join(ds, LABELS), "w", encoding="utf-8", newline="\n") as o:
        w = csv.writer(o, delimiter="\t", lineterminator="\n"); w.writerow(["uniprot", "length", "pos", "keep"])
        for r in rows: w.writerow([r["uniprot"], r["length"], r["pos"], r["keep"]])
    with open(os.path.join(ds, SPLIT), "w", encoding="utf-8", newline="\n") as o:
        w = csv.writer(o, delimiter="\t", lineterminator="\n"); w.writerow(["uniprot", "cluster_id", "outer_fold"] + [f"role_f{f}" for f in range(K)])
        for r in rows: w.writerow([r["uniprot"], r["cluster"], r["fold"]] + [roles[f][r["cluster"]] for f in range(K)])
    lines = [f"S1 nhan duy nhat: {tot['proteins']} protein, {len(cl)} cum, duong {tot['pos']}, am {tot['neg']}, residue duoc giu {tot['kept']} (ty le duong {tot['pos'] / tot['kept']:.4f})"]
    for f in range(K):
        parts = {ro: [r for r in rows if roles[f][r["cluster"]] == ro] for ro in ("test", "validation", "train")}
        lines.append(f"fold {f}: " + ", ".join(f"{ro} {len(m)} protein / {sum(x['npos'] for x in m)} duong" for ro, m in parts.items()))
    open(os.path.join(ds, SPLIT.replace(".tsv", "_summary.txt")), "w", encoding="utf-8", newline="\n").write("\n".join(lines) + "\n")
    print("\n".join(lines))


def build_domain(d3, ds=DS):
    """Cum domain va fold ngoai lay tu d3_split_k5_clean (split sach muc kinase domain); validation chon lai bang cung quy tac pack tren 44 protein va nhan moi."""
    length, pos, keep, _ = load(ds, split=None)
    D = {r["uniprot"]: (r["cluster_id"], int(r["outer_fold"])) for r in tsv(d3)}
    assert set(length) <= set(D), sorted(set(length) - set(D))
    rows = [dict(uniprot=u, cluster=D[u][0], fold=D[u][1], npos=len(pos[u])) for u in sorted(length)]
    cl, fold_of, roles = make_split(rows)
    with open(os.path.join(ds, SPLIT_DOM), "w", encoding="utf-8", newline="\n") as o:
        w = csv.writer(o, delimiter="\t", lineterminator="\n"); w.writerow(["uniprot", "cluster_id", "outer_fold"] + [f"role_f{f}" for f in range(K)])
        for r in rows: w.writerow([r["uniprot"], r["cluster"], r["fold"]] + [roles[f][r["cluster"]] for f in range(K)])
    lines = [f"S1 split domain: {len(rows)} protein, {len(cl)} cum domain (d3_split_k5_clean), duong {sum(r['npos'] for r in rows)}"]
    for f in range(K):
        parts = {ro: [r for r in rows if roles[f][r["cluster"]] == ro] for ro in ("test", "validation", "train")}
        lines.append(f"fold {f}: " + ", ".join(f"{ro} {len(m)} protein / {sum(x['npos'] for x in m)} duong" for ro, m in parts.items()))
    open(os.path.join(ds, SPLIT_DOM.replace(".tsv", "_summary.txt")), "w", encoding="utf-8", newline="\n").write("\n".join(lines) + "\n")
    print("\n".join(lines))


def load(ds=DS, split=SPLIT):
    L = tsv(os.path.join(ds, LABELS))
    length = {r["uniprot"]: int(r["length"]) for r in L}
    pos = {r["uniprot"]: rng(r["pos"]) for r in L}
    keep = {r["uniprot"]: rng(r["keep"]) for r in L}
    return length, pos, keep, (tsv(os.path.join(ds, split)) if split else None)


def labels_vec(u, length, pos, keep, prng=None):
    """y (0/1) va kp (True = residue duoc giu). Duong ngoai keep bi bo qua. Hoan vi nhan chi trong cac residue duoc giu."""
    y = np.zeros(length[u], np.float32); kp = np.zeros(length[u], bool)
    for i in keep[u]: kp[i - 1] = True
    for i in pos[u] & keep[u]: y[i - 1] = 1.0
    if prng is not None:
        idx = np.flatnonzero(kp); y[idx] = y[idx][prng.permutation(len(idx))]
    return y, kp


def base():
    """Module goc: Head, MCNN, aupr, NEED, WIDTH, DROPOUT. Ban 'h' truoc, roi 'h6' (chi them --extra-all-folds, mac dinh khong doi)."""
    for n in ("e0_train_typeIV_h.py", "e0_train_typeIV_h6.py"):
        p = os.path.join(HERE, n)
        if os.path.exists(p):
            spec = importlib.util.spec_from_file_location("e0base", p); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
            return m
    raise SystemExit("khong thay e0_train_typeIV_h.py hay e0_train_typeIV_h6.py canh file nay")


def run(B, tables, feats, arm, perm, device, net="mlp", groups="", gfeat=None, p_off=0.0, seed=2026, max_epochs=100, patience=10, quiet=False, windows=WINDOWS0, filters=None, extra=None):
    """extra: {"parent": uniprot, "units": {id: {"x": (N, d), "g": {nhom}}}} - chuoi khong thuoc 44 protein (vd dot bien), khong huan luyen, cham bang model cua fold co protein parent o phan test."""
    nn = torch.nn
    length, pos, keep, split = tables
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
    if extra:
        assert extra["parent"] in length and not (set(extra["units"]) & set(length)), "extra phai la id moi, parent la mot trong 44 protein"
        for k, v in extra["units"].items():
            X[k] = torch.from_numpy(np.asarray(v["x"])); gfeat[k] = v["g"]; has[k] = all(n in v["g"] for n in need)
            assert not groups or has[k], f"extra {k} thieu dac trung nhom dang dung"
            for n in (need if groups else []): assert len(v["g"][n]) == len(X[k]), (k, n)
        extra["scores"] = {}
        extra["per_fold"] = {}
    scores, log = {}, {"arm": arm, "seed": seed, "label_perm": perm, "dropout": B.DROPOUT, "net": net, "windows": list(windows), "filters": filters or d_in, "groups": groups, "p_off": p_off if groups else 0.0,
                       "missing_boltz": sorted(u for u in length if not has[u]) if groups else [], "folds": {}}
    for f in range(K):
        role = {r["uniprot"]: r[f"role_f{f}"] for r in split}
        tr, va, te = ([u for u in sorted(length) if role[u] == x] for x in ("train", "validation", "test"))
        prng = np.random.RandomState(seed + f) if perm else None
        YK = {u: labels_vec(u, length, pos, keep, prng) for u in tr + va}  # nhan test khong bao gio duoc doc
        Y = {u: v[0] for u, v in YK.items()}; KP = {u: v[1] for u, v in YK.items()}
        torch.manual_seed(seed); np.random.seed(seed)
        mgen = np.random.RandomState(seed + 200 + f)
        model = (B.MCNN(d_in, groups, d_g, windows=windows, filters=filters) if net == "mcnn" else B.Head(d_in)).to(device)
        npos = sum(float(Y[u][KP[u]].sum()) for u in tr); nneg = sum(int(KP[u].sum()) for u in tr) - npos  # chi residue duoc giu (L2)
        loss_fn = nn.BCEWithLogitsLoss(pos_weight=torch.tensor(nneg / npos, device=device), reduction="none")
        opt = torch.optim.AdamW(model.parameters(), lr=1e-3, weight_decay=1e-2)
        gen = np.random.RandomState(seed + 100 + f)
        best, best_state, best_ep, t0 = -1.0, None, 0, time.time()

        def batch(units, train=False):  # mk = vi tri that cua chuoi (dau vao mo hinh), kb = vi tri duoc giu (loss)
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
        for u in te: scores[u] = 1.0 / (1.0 + np.exp(-pt[u]))
        if extra and extra.get("all_folds"):   # h6: diem = trung binh sigmoid cua model cua tat ca cac fold da chay
            pf = {k: 1.0 / (1.0 + np.exp(-v)) for k, v in predict(list(extra["units"])).items()}
            extra.setdefault("per_fold", {})[f] = pf
            extra["scores"] = {k: np.mean([extra["per_fold"][g][k] for g in extra["per_fold"]], axis=0) for k in pf}
        elif extra and extra["parent"] in te:
            extra["scores"] = {k: 1.0 / (1.0 + np.exp(-v)) for k, v in predict(list(extra["units"])).items()}
        log["folds"][f] = {"train": len(tr), "validation": len(va), "test": len(te), "epochs_run": ep, "best_epoch": best_ep,
                           "best_validation_aupr": round(best, 4), "parameters": B.n_params(model), "seconds": round(time.time() - t0, 1)}
        if not quiet: print(f"{arm} fold {f}: epochs {ep}, best {best_ep}, validation AUPR {best:.3f}, {time.time() - t0:.0f}s", flush=True)
    assert set(scores) == set(length) and (not extra or set(extra["scores"]) == set(extra["units"]))
    return scores, log


def write(scores, log, arm):
    for d in ("pred_single", "logs_single"): os.makedirs(os.path.join(EXP, d), exist_ok=True)
    with open(os.path.join(EXP, "pred_single", f"{arm}.tsv"), "w", encoding="utf-8", newline="") as o:
        w = csv.writer(o, delimiter="\t", lineterminator="\n"); w.writerow(["uniprot", "position", "score"])
        for u in sorted(scores):
            for i, s in enumerate(scores[u], 1): w.writerow([u, i, f"{float(s):.8f}"])
    json.dump(log, open(os.path.join(EXP, "logs_single", f"{arm}.json"), "w", encoding="utf-8"), indent=1)


def arm_name(net, groups, seed=2026, perm=False, windows=WINDOWS0, filters=0, shuf="", domain=False):
    """Cung quy tac ten voi e2_run_all.arm_name va m4_run.shuf_arm: ...-p0.3[-w<cua so>][-f<rong>][-shuf<nhom>][-s<seed>][-LabelPerm]; S1- (split chuoi) hay S1D- (split domain)."""
    a = ("S1D-" if domain else "S1-") + ("ESM2-MCNN" + ("+" + groups if groups else "") if net == "mcnn" else "ESM2-MLP") + "-p0.3"
    if tuple(windows) != WINDOWS0: a += "-w" + "_".join(map(str, windows))
    if filters and filters != 1280: a += f"-f{filters}"
    if shuf: a += "-shuf" + shuf
    return a + (f"-s{seed}" if seed != 2026 else "") + ("-LabelPerm" if perm else "")


def job(net, groups="", seed=2026, perm=False, windows=WINDOWS0, filters=0, shuf="", domain=False):
    return dict(net=net, groups=groups, seed=seed, perm=perm, windows=tuple(windows), filters=filters, shuf=shuf, domain=domain)


def n_windows(n): return tuple(4 * 2 ** j for j in range(n))  # 2 cua so: 4,8; 3: 4,8,16; 4: 4,8,16,32; 5: 4,8,16,32,64
GRID1 = [(w, 0) for w in ((2, 4, 8), (4, 8, 16), (8, 16, 32), (16, 32, 64))]   # nhu e2_run_all.py
GRID2 = [(n_windows(n), f) for n in (2, 3, 4, 5) for f in (64, 128, 256, 0)]
FAMILY = GRID1 + [c for c in GRID2 if c not in GRID1]  # 19 cau hinh (cua so, filter); filter 0 = khong chieu, rong 1280
SHUF = ("S", "G", "Q", "SGQ"); SIZE_W = (4, 8, 16, 32, 64)  # nhu m4_run.py: xao tron nhom Boltz-2, va doi chung kich thuoc ESM2+MCNN 5 cua so


def schedule(mode="all"):
    if mode == "all":
        return [job(n, g, sd) for sd in SEEDS for n, g in MODELS] + [job("mcnn", "SGQ", 2026, True)]  # + doi chung hoan vi nhan, DeepCoF-MCNN seed 2026
    if mode == "grid": return [job("mcnn", "SGQ", sd, windows=w, filters=f) for w, f in FAMILY for sd in SEEDS if (w, f) != (WINDOWS0, 0)]  # cau hinh mac dinh la arm cua "all"
    if mode == "shuf": return [j for sd in SEEDS for j in [job("mcnn", "SGQ", sd, shuf=s) for s in SHUF] + [job("mcnn", "", sd, windows=SIZE_W)]]
    if mode == "domain": return [job("mcnn", g, sd, domain=True) for g in ("SGQ", "Q") for sd in SEEDS]  # nhu d4_retrain_clean.ARMS
    raise ValueError(mode)


def load_features(length, shuf=""):
    f = lambda *p: os.path.join(EXP, "features", *p)
    d = lambda g: g + ("_shuf" if g.upper() in shuf else "")  # thu muc da xao tron, do tools/m4_shuffle_features.py ghi
    feats = {u: np.load(f("esm2_650m", f"{u}.npy")) for u in length}
    for u, n in length.items(): assert feats[u].shape == (n, 1280), (u, feats[u].shape, n)
    g = {u: {} for u in length}  # thieu file thi protein khong co nhom do (have = 0) va log ghi lai
    for u in length:
        if os.path.exists(f(d("q"), f"{u}.npy")): g[u]["q"] = np.load(f(d("q"), f"{u}.npy"))
        if os.path.exists(f(d("g"), f"{u}.npy")): g[u]["gamma"] = np.load(f(d("g"), f"{u}.npy"))
        if os.path.exists(f(d("s"), f"{u}.npz")):
            z = np.load(f(d("s"), f"{u}.npz")); g[u]["s"], g[u]["zeta"] = z["s"], z["zeta"]
    return feats, g


def load_extra(extra_dir, parent, groups, skip=()):
    """Chuoi extra (dot bien) nhu e0_train_typeIV_h.py: <extra_dir>/mutants.tsv (cot id) va <extra_dir>/experiments/features/{esm2_650m,s,g,q}/<id>."""
    ids = [r["id"] for r in tsv(os.path.join(extra_dir, "mutants.tsv"))]
    assert set(skip) <= set(ids), skip
    fe, extra = os.path.join(extra_dir, "experiments", "features"), {"parent": parent, "units": {}}
    for k in ids:
        if k in skip: continue
        g = {}
        if "Q" in groups: g["q"] = np.load(os.path.join(fe, "q", f"{k}.npy"))
        if "G" in groups: g["gamma"] = np.load(os.path.join(fe, "g", f"{k}.npy"))
        if "S" in groups: z = np.load(os.path.join(fe, "s", f"{k}.npz")); g["s"], g["zeta"] = z["s"], z["zeta"]
        extra["units"][k] = {"x": np.load(os.path.join(fe, "esm2_650m", f"{k}.npy")), "g": g}
    return extra


def write_extra(extra_scores, arm, parent):
    with open(os.path.join(EXP, "pred_single", f"{arm}_extra.tsv"), "w", encoding="utf-8", newline="") as o:
        w = csv.writer(o, delimiter="\t", lineterminator="\n"); w.writerow(["uniprot", "position", "score", "parent"])
        for k in sorted(extra_scores):
            for i, s in enumerate(extra_scores[k], 1): w.writerow([k, i, f"{float(s):.8f}", parent])


def train(jobs, dry=False, extra_dir="", skip=(), parent="O14965", tag=""):
    B = base()
    dev = "cuda" if torch.cuda.is_available() else "cpu"
    names = [arm_name(**j) + tag for j in jobs]
    todo = [(j, n) for j, n in zip(jobs, names) if not os.path.exists(os.path.join(EXP, "pred_single", n + ".tsv"))]
    print(f"{len(jobs)} arm, con {len(todo)} chua co file; device {dev}")
    if dry:
        for _, n in todo: print(" ", n)
        return
    cache = {}
    for j, arm in todo:
        tables = cache.setdefault(("t", j["domain"]), load(split=SPLIT_DOM if j["domain"] else SPLIT))
        feats, gfeat = cache.setdefault(("f", j["shuf"]), load_features(tables[0], j["shuf"]))
        extra = load_extra(extra_dir, parent, j["groups"], skip) if extra_dir else None
        if extra: extra["all_folds"] = bool(globals().get("ALL_FOLDS"))
        scores, log = run(B, tables, feats, arm, j["perm"], dev, net=j["net"], groups=j["groups"], gfeat=gfeat, p_off=0.2 if j["groups"] else 0.0, seed=j["seed"],
                          windows=j["windows"], filters=(j["filters"] if j["filters"] and j["filters"] != 1280 else None), extra=extra)
        if log["missing_boltz"]: print("protein khong co dac trung Boltz-2:", log["missing_boltz"])
        write(scores, log, arm)
        if extra: write_extra(extra["scores"], arm, parent)
        if extra and extra.get("all_folds"):
            with open(os.path.join(EXP, "pred_single", f"{arm}_extra_folds.tsv"), "w", encoding="utf-8", newline="") as o:
                w = csv.writer(o, delimiter="\t", lineterminator="\n"); w.writerow(["uniprot", "fold", "position", "score"])
                for g, d in sorted(extra["per_fold"].items()):
                    for k in sorted(d):
                        for i, s in enumerate(d[k], 1): w.writerow([k, g, i, f"{float(s):.8f}"])
        print("written", arm, flush=True)


def selftest():
    # 1. cac ham thuan, khong can du lieu
    assert rng("37-48,86-88,90") == set(range(37, 49)) | {86, 87, 88, 90} and rng("") == set()
    rows = [dict(uniprot=f"P{i}", cluster=f"H{i % 7}", fold=i % 7 % K, npos=i % 5 + 1) for i in range(30)]
    for r in rows: r["fold"] = {"H0": 0, "H1": 1, "H2": 2, "H3": 3, "H4": 4, "H5": 0, "H6": 1}[r["cluster"]]
    cl, fold_of, roles = make_split(rows)
    for f in range(K):
        for c in cl: assert roles[f][c] in ("test", "validation", "train") and (roles[f][c] == "test") == (fold_of[c] == f)
        assert sum(roles[f][c] == "validation" for c in cl) >= 1
    # 2. nhan that: dung 984 / 17.699 / 18.683 / 44, duong nam trong phan duoc giu
    length, pos, keep, split = load()
    assert len(length) == 44 and sum(len(pos[u]) for u in length) == 984 and sum(len(keep[u]) for u in length) == 18683
    assert all(pos[u] <= keep[u] for u in length)
    for f in range(K):
        for ro in ("test", "validation", "train"): assert any(r[f"role_f{f}"] == ro for r in split)
        assert {r["uniprot"] for r in split if r[f"role_f{f}"] != "test"}.isdisjoint({r["uniprot"] for r in split if r[f"role_f{f}"] == "test"})
    rp = np.random.RandomState(0); u0 = sorted(length)[0]
    y, kp = labels_vec(u0, length, pos, keep); yp, kpp = labels_vec(u0, length, pos, keep, rp)
    assert y.sum() == yp.sum() == len(pos[u0]) and (kp == kpp).all() and (yp[~kp] == 0).all(), "hoan vi chi trong residue duoc giu"
    assert torch is not None, "torch can cho phan con lai cua selftest"
    # 3. mo hinh tren dac trung nhan tao: hoc duoc tin hieu, doi chung hoan vi ve muc ngau nhien, mat na dung
    B, dev = base(), "cuda" if torch.cuda.is_available() else "cpu"
    r = np.random.RandomState(0); feats = {}
    for u, L in length.items():
        x = r.normal(size=(L, 32)).astype(np.float32)
        for i in pos[u]: x[i - 1, :3] += 2.0
        feats[u] = x
    tab = (length, pos, keep, split)
    kw = dict(device=dev, max_epochs=30, patience=5, quiet=True)
    sc, log = run(B, tab, feats, "planted", False, **kw)
    yk = np.concatenate([labels_vec(u, length, pos, keep)[0][labels_vec(u, length, pos, keep)[1]] for u in sorted(sc)])
    sk = np.concatenate([sc[u][labels_vec(u, length, pos, keep)[1]] for u in sorted(sc)])
    ap = B.aupr(yk, sk); rate = yk.mean()
    assert ap > 0.4, f"phai hoc duoc tin hieu gieo san, AUPR {ap:.3f}"
    _, lp = run(B, tab, feats, "perm", True, **kw)
    vp = float(np.mean([v["best_validation_aupr"] for v in lp["folds"].values()]))
    assert vp < 0.15, f"nhan hoan vi phai o muc ngau nhien (ty le duong {rate:.3f}), validation {vp:.3f}"
    # residue unknown khong duoc anh huong gi: danh dau them duong NGOAI keep thi diem khong doi
    pos2 = {u: set(pos[u]) | {i for i in range(1, length[u] + 1) if i not in keep[u]} for u in length}
    sc2, _ = run(B, (length, pos2, keep, split), feats, "planted2", False, **kw)
    assert all(np.allclose(sc[u], sc2[u], atol=1e-6) for u in sc), "doi nhan o residue unknown lam diem doi"
    # dac trung o residue unknown van la dau vao: doi no thi diem cua cac residue khac (cung protein) phai doi
    feats3 = {u: v.copy() for u, v in feats.items()}
    for u in length:
        out = [i - 1 for i in range(1, length[u] + 1) if i not in keep[u]]
        if out: feats3[u][out] = r.normal(size=(len(out), 32)).astype(np.float32) * 3  # LayerNorm xoa moi dich hang so, nen phai la nhieu ngau nhien
    sc3, _ = run(B, tab, feats3, "planted3", False, net="mcnn", **kw)
    sc4, _ = run(B, tab, feats, "planted4", False, net="mcnn", **kw)
    assert any(not np.allclose(sc3[u], sc4[u], atol=1e-4) for u in sc3), "MCNN phai doc ca chuoi, ke ca residue unknown"
    # 4. nhom Boltz-2 va ten arm
    gq = {u: {"q": (r.rand(length[u], 4) * 0.2).astype(np.float32)} for u in length}
    scq, lq = run(B, tab, feats, "q", False, net="mcnn", groups="Q", gfeat=gq, p_off=0.2, device=dev, max_epochs=2, patience=2, quiet=True)
    assert set(scq) == set(length) and all(np.isfinite(v).all() for v in scq.values()) and lq["missing_boltz"] == []
    names = [arm_name(**j) for j in schedule()]
    assert len(names) == len(set(names)) == 19 and names[-1] == "S1-ESM2-MCNN+SGQ-p0.3-LabelPerm", names
    # 5. cua so, do rong, extra, xao tron, domain: ten arm va hanh vi
    allj = {m: schedule(m) for m in ("all", "grid", "shuf", "domain")}
    assert [len(v) for v in allj.values()] == [19, 54, 15, 6] and len(FAMILY) == 19 and len(set(FAMILY)) == 19
    every = [arm_name(**j) for v in allj.values() for j in v]
    assert len(every) == len(set(every)) == 94, "ten arm phai khac nhau giua cac che do"
    assert arm_name(**job("mcnn", "SGQ", 2028, windows=(8, 16, 32))) == "S1-ESM2-MCNN+SGQ-p0.3-w8_16_32-s2028"
    assert arm_name(**job("mcnn", "SGQ", 2027, windows=(4, 8, 16, 32), filters=128)) == "S1-ESM2-MCNN+SGQ-p0.3-w4_8_16_32-f128-s2027"
    assert arm_name(**job("mcnn", "SGQ", 2027, shuf="Q")) == "S1-ESM2-MCNN+SGQ-p0.3-shufQ-s2027" and arm_name(**job("mcnn", "Q", 2026, domain=True)) == "S1D-ESM2-MCNN+Q-p0.3"
    assert arm_name(**job("mcnn", "SGQ", filters=1280)) == arm_name(**job("mcnn", "SGQ")) == "S1-ESM2-MCNN+SGQ-p0.3"
    sw, lw = run(B, tab, feats, "w", False, net="mcnn", windows=(2, 4, 8), filters=8, **kw)
    assert lw["windows"] == [2, 4, 8] and lw["filters"] == 8 and set(sw) == set(length)
    pw = {v["parameters"] for v in lw["folds"].values()}; p0 = {v["parameters"] for v in run(B, tab, feats, "w0", False, net="mcnn", **kw)[1]["folds"].values()}
    assert len(pw) == len(p0) == 1 and pw != p0, (pw, p0)
    u3 = sorted(length)[3]; gq3 = {u: {"q": (r.rand(length[u], 4) * 0.2).astype(np.float32)} for u in length}
    ex = {"parent": u3, "units": {"copy": {"x": feats[u3], "g": gq3[u3]}}}
    sx, _ = run(B, tab, feats, "x", False, net="mcnn", groups="Q", gfeat=gq3, p_off=0.2, extra=ex, **kw)
    assert np.allclose(ex["scores"]["copy"], sx[u3], atol=1e-6), "chuoi extra la ban sao cua protein phai co diem cua protein o phan test"
    ex2 = {"parent": u3, "all_folds": True, "units": ex["units"]}   # h6: ca nam fold cham don vi extra
    run(B, tab, feats, "x2", False, net="mcnn", groups="Q", gfeat=gq3, p_off=0.2, extra=ex2, **kw)
    pf = ex2["per_fold"]
    assert sorted(pf) == [0, 1, 2, 3, 4] and np.allclose(ex2["scores"]["copy"], np.mean([pf[g]["copy"] for g in range(5)], axis=0), atol=1e-6), "diem all-folds phai la trung binh nam fold"
    assert sum(np.allclose(pf[g]["copy"], sx[u3], atol=1e-6) for g in range(5)) == 1, "dung mot fold (fold cua protein cha) phai cho diem cua protein cha o phan test"
    assert np.allclose(ex["scores"]["copy"], sx[u3], atol=1e-6), "che do mac dinh phai khong doi"
    # split domain: lap lai tu chinh nhan va cum cua split chuoi thi phai ra lai dung split chuoi
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        d3 = os.path.join(td, "d3.tsv")
        with open(d3, "w", encoding="utf-8", newline="") as o:
            w = csv.writer(o, delimiter="\t", lineterminator="\n"); w.writerow(["uniprot", "cluster_id", "outer_fold"])
            for r_ in split: w.writerow([r_["uniprot"], r_["cluster_id"], r_["outer_fold"]])
        import shutil; shutil.copy(os.path.join(DS, LABELS), os.path.join(td, LABELS))
        import contextlib, io
        with contextlib.redirect_stdout(io.StringIO()): build_domain(d3, td)
        assert open(os.path.join(td, SPLIT_DOM), "rb").read() == open(os.path.join(DS, SPLIT), "rb").read(), "build_domain voi cum cua split chuoi phai ra lai dung split chuoi"
    print(f"selftest ok (AUPR gieo san {ap:.3f}, ty le duong {rate:.3f}, validation hoan vi {vp:.3f})")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["build", "build-domain", "selftest", "all", "grid", "shuf", "domain", "one", "case"])
    ap.add_argument("--d3", default=os.path.join(HERE, "..", "results", "d3_split_k5_clean_2026-12-01.tsv"))
    ap.add_argument("--windows", default="4,8,16"); ap.add_argument("--filters", type=int, default=0); ap.add_argument("--shuf", default=""); ap.add_argument("--domain", action="store_true")
    ap.add_argument("--extra-dir", default=""); ap.add_argument("--arm-tag", default=""); ap.add_argument("--skip", default="")
    ap.add_argument("--a5", default=os.path.join(HERE, "..", "results", "a5_label_compact_2026-12-01.tsv"))
    ap.add_argument("--c4", default=C4)
    ap.add_argument("--net", choices=["mlp", "mcnn"], default="mcnn"); ap.add_argument("--groups", default="")
    ap.add_argument("--seed", type=int, default=2026); ap.add_argument("--label-perm", action="store_true"); ap.add_argument("--dry", action="store_true")
    ap.add_argument("--extra-all-folds", action="store_true", help="h6: cham chuoi extra bang trung binh model cua ca nam fold; can --extra-dir")
    a = ap.parse_args()
    assert not a.extra_all_folds or a.extra_dir, "--extra-all-folds can --extra-dir"
    ALL_FOLDS = a.extra_all_folds
    if a.mode == "build": build(a.a5, a.c4)
    elif a.mode == "selftest": selftest()
    elif a.mode == "build-domain": build_domain(a.d3)
    elif a.mode in ("all", "grid", "shuf", "domain"): train(schedule(a.mode), a.dry)
    else:
        j = job(a.net, "".join(sorted(set(a.groups.upper()), key="SGQ".find)), a.seed, a.label_perm, tuple(int(k) for k in a.windows.split(",")), a.filters, a.shuf.upper(), a.domain)
        if a.mode == "case": assert a.extra_dir and a.arm_tag, "case can --extra-dir va --arm-tag"
        train([j], a.dry, a.extra_dir, tuple(filter(None, a.skip.split(","))), tag=a.arm_tag)
