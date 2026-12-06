"""GENERADO por long6_make_trainer.py desde e0_train_typeIV.py; no sua tay."""
# COPY of e0_train.py for the Type-IV-only label (58 human proteins, the 68 minus the 10 longest, decision 2026-11-26; the split table holds the same 58), 2026-11-25, tables changed to 58 on 2026-11-26. Default arm name differs so pred/Main-noSGQ.tsv is never overwritten.
"""E0 trainer: arm Main-noSGQ (ESM-2 650M embeddings, Linear 1280->64 + LayerNorm + MLP 64->64->1) on the 5 outer folds, 1 seed.
Also arm Main-noSGQ-LabelPerm (--label-perm): the same model trained with the labels permuted inside every train/validation protein.
Per outer fold f (dataset_v2/c4_split_k5_human58.tsv, column role_f{f}): train on role train, early stopping on role validation (AUPR), score role test.
Recipe (07_model_design.md section 7): AdamW lr 1e-3, weight decay 1e-2, batches of 8 proteins, at most 100 epochs, early stopping on the
validation AUPR (patience 10), BCE with logits and pos_weight = negatives / positives of the train part, seed 2026 at the start of every fold.
Batches are padded to the longest protein with a mask: padded positions are zero before every convolution and are not scored, so a protein's score never depends on the
other proteins of its batch (--net mcnn reads neighbours along the chain; --net mlp scores each residue alone).
Input : experiments/features/esm2_650m/<uniprot>.npy (N x 1280, float16), made by tools/e0_embed.py.
Output: experiments/pred/<arm>.tsv (uniprot, position, score = sigmoid of the logit; out-of-fold, every residue of every protein),
        experiments/logs/<arm>.json (per fold: epochs run, best epoch, best validation AUPR, parameters, seconds).
Run   : <venv python> e0_train.py --arm Main-noSGQ [--label-perm] [--features DIR] [--device cuda]
        <venv python> e0_train.py --selftest      (synthetic features with a planted signal; no ESM-2 needed)
Needs torch and numpy (the project .venv has them); scikit-learn is used for the validation AUPR if present, else report_metrics.avg_precision.
Nothing is decided here beyond the recipe above; the threshold (F1 maximum on validation) is not computed because E0 reports threshold-free scores."""
import argparse, csv, json, os, sys, time
import importlib.util
import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F

HERE = os.path.dirname(os.path.abspath(__file__))
DS = os.path.join(HERE, "..", "dataset_v2")
EXP = os.path.join(HERE, "..", "experiments")
SEED = 2026

spec = importlib.util.spec_from_file_location("rm", os.path.join(HERE, "report_metrics.py"))
rm = importlib.util.module_from_spec(spec); spec.loader.exec_module(rm)
try:
    from sklearn.metrics import average_precision_score as _ap
    def aupr(y, s): return float(_ap(y, s))
except Exception:  # shortcut: slower pure-Python AUPR when scikit-learn is missing
    def aupr(y, s): return rm.avg_precision(list(map(int, y)), list(map(float, s)))


DROPOUT = 0.3   # decided by the author 2026-11-26 for every model of the study (16_model_design_mcnn.md, decision 7; changed from 0.1); after the GELU of the MLP head and of each convolution; no parameters


class Head(nn.Module):
    def __init__(self, d_in=1280, d=64, p=DROPOUT):
        super().__init__()
        self.proj = nn.Linear(d_in, d); self.ln = nn.LayerNorm(d)
        self.mlp = nn.Sequential(nn.Linear(d, d), nn.GELU(), nn.Dropout(p), nn.Linear(d, 1))

    def forward(self, x, mask=None):
        return self.mlp(self.ln(self.proj(x))).squeeze(-1)


class MCNN(nn.Module):
    """ESM2+MCNN and +S/G/Q/SGQ (16_model_design_mcnn.md, mixing B): no projection before the block, everything stays at width d_in (1280).
    h = LN(x) + Boltz-2 terms lifted to d_in (Eq. 8 at width d_in);  z = h + mean_k Dropout(GELU(DWConv_k(h))), k = 4, 8, 16;  head d_in -> 64 -> 1.
    DWConv = depthwise convolution (one filter per channel along the chain), the only way to keep 1280 channels with few parameters.
    groups: subset of "SGQ" (which Boltz-2 groups exist); have: (B,) 1 = Boltz-2 features present, 0 = missing flag, the groups are then switched off."""
    def __init__(self, d_in=1280, groups="", d_g=6, p=DROPOUT, windows=(4, 8, 16), filters=None):
        super().__init__()
        self.groups, self.windows = groups, windows
        d = filters or d_in  # filters = width of the block = number of depthwise filters; below d_in a Linear d_in -> filters follows LN(x) (the bottleneck of mixing A); None or d_in: no projection
        self.ln = nn.LayerNorm(d_in)
        self.proj = nn.Linear(d_in, d) if d != d_in else None
        if "S" in groups:
            self.V1, self.V2 = nn.Linear(384, 32), nn.Linear(384, 32)
            self.ln1, self.ln2 = nn.LayerNorm(32), nn.LayerNorm(32)
            self.U1, self.U2 = nn.Linear(32, d), nn.Linear(32, d)
            self.gate = nn.Linear(d + 64, 2)
        if "G" in groups: self.WG = nn.Linear(d_g, d)
        if "Q" in groups: self.WQ = nn.Linear(4, d)
        self.convs = nn.ModuleList(nn.Conv1d(d, d, k, groups=d) for k in windows)
        self.drop = nn.Dropout(p)
        self.mlp = nn.Sequential(nn.Linear(d, 64), nn.GELU(), nn.Dropout(p), nn.Linear(64, 1))

    def forward(self, x, mask, s=None, zeta=None, gamma=None, q=None, have=None):
        m = mask.unsqueeze(-1).to(x.dtype)
        on = m if have is None else m * have.view(-1, 1, 1).to(x.dtype)
        h = self.ln(x)
        if self.proj is not None: h = self.proj(h)
        if "S" in self.groups:
            st, zt = self.ln1(self.V1(s)), self.ln2(self.V2(zeta))
            g = torch.sigmoid(self.gate(torch.cat([h, st, zt], -1)))
            h = h + on * (g[..., :1] * self.U1(st) + g[..., 1:] * self.U2(zt))
        if "G" in self.groups: h = h + on * self.WG(gamma)
        if "Q" in self.groups: h = h + on * self.WQ(q)
        h = (h * m).transpose(1, 2)  # zeros outside each protein, so a window never reads another protein or padding
        u = sum(self.drop(F.gelu(c(F.pad(h, ((k - 1) // 2, k // 2))))) for k, c in zip(self.windows, self.convs)) / len(self.windows)
        return self.mlp((h + u).transpose(1, 2)).squeeze(-1)


def n_params(m): return sum(p.numel() for p in m.parameters())


def load_tables():
    c1 = list(csv.DictReader(open(os.path.join(DS, "c1_protein_labels_typeIV58.tsv"), encoding="utf-8"), delimiter="\t"))
    length = {r["uniprot"]: int(r["length"]) for r in c1}
    label = {r["uniprot"]: {int(i) for i in r["pos"].split(",") if i} for r in c1}
    split = list(csv.DictReader(open(os.path.join(DS, "c4_split_k5_human58.tsv"), encoding="utf-8"), delimiter="\t"))
    return length, label, split


def labels_vec(u, length, label, perm_rng=None):
    y = np.zeros(length[u], dtype=np.float32)
    for i in label[u]:
        y[i - 1] = 1.0
    if perm_rng is not None:
        perm_rng.shuffle(y)  # permutation inside the protein
    return y


NEED = {"S": ("s", "zeta"), "G": ("gamma",), "Q": ("q",)}
WIDTH = {"s": 384, "zeta": 384, "q": 4}


def run(features, arm, label_perm, device, max_epochs=100, patience=10, quiet=False, net="mlp", groups="", gfeat=None, p_off=0.0, seed=SEED, windows=(4, 8, 16), filters=None, extra=None):
    """seed: start of every random stream (default 2026); windows, filters: MCNN only (default 4,8,16 and None = width of the embedding, 1280).
    extra: {"parent": uniprot, "units": {id: {"x": embedding (N, d), "g": {group arrays as in gfeat}}}}: sequences that are not among the 58 (for example mutants of one protein). They are never trained
    on and have no label; each is scored by the model of the fold in which the protein "parent" is in the test part, and extra["scores"] receives {id: scores}.
    groups: subset of "SGQ" (MCNN only). gfeat[u] = {"s", "zeta", "gamma", "q": array (N, width)}. A protein that lacks an array of a group in use has have = 0, so its Boltz-2
    terms are zero (manuscript C080); in training have is also set to 0 for a whole protein with probability p_off (manuscript C086). Test labels are never used."""
    assert net == "mcnn" or not groups, "groups need --net mcnn"
    length, label, split = load_tables()
    X = {u: torch.from_numpy(np.asarray(features[u])) for u in length}
    d_in = X[next(iter(X))].shape[1]
    need, gfeat = [k for g in groups for k in NEED[g]], gfeat or {}
    has = {u: all(k in gfeat.get(u, {}) for k in need) for u in length}
    if groups:
        assert any(has.values()), "no protein has the features of the groups in use"
        for u in length:
            for k in need:
                if has[u]: assert len(gfeat[u][k]) == length[u], (u, k, len(gfeat[u][k]), length[u])
    d_g = next((gfeat[u]["gamma"].shape[1] for u in length if has[u]), 0) if "G" in groups else 6
    if extra:
        assert extra["parent"] in length and not (set(extra["units"]) & set(length)), "extra ids must be new and the parent one of the 58"
        for k, v in extra["units"].items():
            X[k] = torch.from_numpy(np.asarray(v["x"])); gfeat[k] = v["g"]; has[k] = all(n in v["g"] for n in need)
            assert not groups or has[k], f"extra unit {k} lacks the features of the groups in use"
            for n in (need if groups else []): assert len(v["g"][n]) == len(X[k]), (k, n)
        extra["scores"] = {}
    scores, log = {}, {"arm": arm, "seed": seed, "label_perm": label_perm, "dropout": DROPOUT, "net": net, "windows": list(windows), "filters": filters or d_in, "groups": groups, "p_off": p_off if groups else 0.0,
                       "missing_boltz": sorted(u for u in length if not has[u]) if groups else [], "folds": {}}
    for f in range(5):
        role = {r["uniprot"]: r[f"role_f{f}"] for r in split}
        tr = [u for u in length if role[u] == "train"]; va = [u for u in length if role[u] == "validation"]
        te = [u for u in length if role[u] == "test"]
        prng = np.random.RandomState(seed + f) if label_perm else None
        Y = {u: labels_vec(u, length, label, prng) for u in tr + va}  # test labels are never used here
        torch.manual_seed(seed); np.random.seed(seed)
        mgen = np.random.RandomState(seed + 200 + f)  # switches off the Boltz-2 terms of whole proteins in training
        model = (MCNN(d_in, groups, d_g, windows=windows, filters=filters) if net == "mcnn" else Head(d_in)).to(device)
        npos = sum(float(Y[u].sum()) for u in tr); nneg = sum(len(Y[u]) for u in tr) - npos
        loss_fn = nn.BCEWithLogitsLoss(pos_weight=torch.tensor(nneg / npos, device=device), reduction="none")  # averaged over real residues only
        opt = torch.optim.AdamW(model.parameters(), lr=1e-3, weight_decay=1e-2)
        gen = np.random.RandomState(seed + 100 + f)
        best, best_state, best_ep, t0 = -1.0, None, 0, time.time()

        def batch(units, train=False):  # padded batch: features, mask of real positions, labels (zeros for units without labels, i.e. test), Boltz-2 arrays and flags
            L = max(len(X[u]) for u in units)
            xb = torch.zeros(len(units), L, d_in); mk = torch.zeros(len(units), L, dtype=torch.bool); yb = torch.zeros(len(units), L)
            for i, u in enumerate(units):
                n = len(X[u]); xb[i, :n] = X[u].float(); mk[i, :n] = True
                if u in Y: yb[i, :n] = torch.from_numpy(Y[u])
            kw = {}
            if groups:
                for k in need:
                    t = torch.zeros(len(units), L, d_g if k == "gamma" else WIDTH[k])
                    for i, u in enumerate(units):
                        if has[u]: t[i, :len(X[u])] = torch.from_numpy(np.asarray(gfeat[u][k], dtype=np.float32))
                    kw[k] = t.to(device)
                hv = np.array([1.0 if has[u] else 0.0 for u in units], dtype=np.float32)
                if train and p_off > 0: hv = hv * (mgen.rand(len(units)) >= p_off)
                kw["have"] = torch.from_numpy(hv.astype(np.float32)).to(device)
            return xb.to(device), mk.to(device), yb.to(device), kw

        def predict(units):
            model.eval(); out = {}
            with torch.no_grad():
                for u in units:
                    xb, mk, _, kw = batch([u]); out[u] = model(xb, mk, **kw)[0].cpu().numpy()
            return out

        for ep in range(1, max_epochs + 1):
            model.train(); order = list(tr); gen.shuffle(order)
            for k in range(0, len(order), 8):
                b = order[k:k + 8]
                xb, mk, yb, kw = batch(b, train=True)
                opt.zero_grad(); loss = (loss_fn(model(xb, mk, **kw), yb) * mk).sum() / mk.sum(); loss.backward(); opt.step()
            pv = predict(va)
            v = aupr(np.concatenate([Y[u] for u in va]), np.concatenate([pv[u] for u in va]))
            if v > best:
                best, best_ep = v, ep
                best_state = {k_: t.detach().clone() for k_, t in model.state_dict().items()}
            elif ep - best_ep >= patience:
                break
        model.load_state_dict(best_state)
        pt = predict(te)
        for u in te:
            scores[u] = 1.0 / (1.0 + np.exp(-pt[u]))
        if extra and extra.get("all_folds"):   # h6: diem = trung binh sigmoid cua cac model cua tat ca cac fold da chay (M2)
            pf = {k: 1.0 / (1.0 + np.exp(-v)) for k, v in predict(list(extra["units"])).items()}
            extra.setdefault("per_fold", {})[f] = pf
            extra["scores"] = {k: np.mean([extra["per_fold"][g][k] for g in extra["per_fold"]], axis=0) for k in pf}
        elif extra and extra["parent"] in te:
            extra["scores"] = {k: 1.0 / (1.0 + np.exp(-v)) for k, v in predict(list(extra["units"])).items()}
        log["folds"][f] = {"train": len(tr), "validation": len(va), "test": len(te), "epochs_run": ep, "best_epoch": best_ep,
                           "best_validation_aupr": round(best, 4), "parameters": n_params(model), "seconds": round(time.time() - t0, 1)}
        if not quiet:
            print(f"fold {f}: epochs {ep}, best {best_ep}, validation AUPR {best:.3f}, {time.time() - t0:.0f}s", flush=True)
    assert set(scores) == set(length) and (not extra or set(extra["scores"]) == set(extra["units"]))
    return scores, log, length, label


def write(scores, log, arm):
    os.makedirs(os.path.join(EXP, "pred"), exist_ok=True); os.makedirs(os.path.join(EXP, "logs"), exist_ok=True)
    with open(os.path.join(EXP, "pred", f"{arm}.tsv"), "w", encoding="utf-8", newline="") as o:
        w = csv.writer(o, delimiter="\t"); w.writerow(["uniprot", "position", "score"])
        for u in sorted(scores):
            for i, s in enumerate(scores[u], 1):
                w.writerow([u, i, f"{float(s):.8f}"])
    json.dump(log, open(os.path.join(EXP, "logs", f"{arm}.json"), "w", encoding="utf-8"), indent=1)


def write_extra(extra_scores, arm, parent):
    """experiments/pred/<arm>_extra.tsv: id, position, score for the extra sequences (the test scores of the 58 proteins are in <arm>.tsv)."""
    with open(os.path.join(EXP, "pred", f"{arm}_extra.tsv"), "w", encoding="utf-8", newline="") as o:
        w = csv.writer(o, delimiter="\t"); w.writerow(["uniprot", "position", "score", "parent"])
        for k in sorted(extra_scores):
            for i, s in enumerate(extra_scores[k], 1):
                w.writerow([k, i, f"{float(s):.8f}", parent])


def selftest():
    assert n_params(Head(1280)) == 86337, n_params(Head(1280))  # equals the table in 07 (C1 / A0)
    length, label, _ = load_tables()
    rng = np.random.RandomState(0)
    feats = {}
    for u, L in length.items():
        x = rng.normal(size=(L, 32)).astype(np.float32)
        for i in label[u]:
            x[i - 1, :3] += 2.0  # planted signal on the positive residues
        feats[u] = x
    dev = "cuda" if torch.cuda.is_available() else "cpu"
    res, val = {}, {}
    for arm, perm in (("planted", False), ("planted-LabelPerm", True)):
        scores, log, length, label = run(feats, arm, perm, dev, max_epochs=30, patience=5, quiet=True)
        y = np.concatenate([[1 if (i + 1) in label[u] else 0 for i in range(length[u])] for u in sorted(scores)])
        s = np.concatenate([scores[u] for u in sorted(scores)])
        res[arm] = aupr(y, s)
        val[arm] = float(np.mean([v["best_validation_aupr"] for v in log["folds"].values()]))
    rate = sum(len(v) for v in label.values()) / sum(length.values())
    print("micro AUPR pooled over folds (true test labels): planted", round(res["planted"], 3), "| label-permuted", round(res["planted-LabelPerm"], 3),
          "| positive rate", round(rate, 3))
    print("mean best validation AUPR (validation labels are permuted for the label-permuted arm): planted", round(val["planted"], 3),
          "| label-permuted", round(val["planted-LabelPerm"], 3))
    assert res["planted"] > 0.4, "the model must learn the planted signal"
    # permuted labels cannot be learned: the validation AUPR (also permuted) must stay near the positive rate. The AUPR on TRUE test labels
    # of the label-permuted arm is only printed: an untrained network is a random projection and can pick up a strong planted shift by chance.
    assert val["planted-LabelPerm"] < 0.1, "permuted labels must stay near the positive rate on the permuted validation labels"
    # batching invariance: the score of a protein does not depend on the other proteins in the batch
    m = Head(32); m.eval(); a, b = torch.randn(7, 32), torch.randn(5, 32)
    with torch.no_grad():
        alone = m(a); together = m(torch.cat([a, b]))[:7]
    assert torch.allclose(alone, together, atol=1e-6)
    # dropout (DROPOUT) is active in train mode and silent in eval mode, and adds no parameter
    m.train(); assert not torch.allclose(m(a), m(a)), "dropout must act in train mode"
    m.eval(); assert torch.allclose(m(a), m(a)), "no dropout in eval mode"
    # --- MCNN (16_model_design_mcnn.md, mixing B) ---
    for g, n in (("", 124289), ("S", 236227), ("G", 133249), ("Q", 130689), ("SGQ", 251587)):  # G with d_G = 6
        assert n_params(MCNN(1280, g)) == n, (g, n_params(MCNN(1280, g)))
    def mk(n): return dict(x=torch.randn(1, n, 32), s=torch.randn(1, n, 384), zeta=torch.randn(1, n, 384), gamma=torch.randn(1, n, 6), q=torch.randn(1, n, 4))
    mc, mw = MCNN(32, "SGQ").eval(), MCNN(32).eval()
    A, B = mk(20), mk(33); ma = torch.ones(1, 20, dtype=torch.bool)
    pad = {k: torch.randn(2, 33, A[k].shape[-1]) * 5 for k in A}  # garbage in the padded positions
    for k in A: pad[k][0, :20] = A[k][0]; pad[k][1] = B[k][0]
    mp = torch.zeros(2, 33, dtype=torch.bool); mp[0, :20] = True; mp[1] = True
    with torch.no_grad():
        assert torch.allclose(mc(mask=mp, **pad)[0, :20], mc(mask=ma, **A)[0], atol=1e-5), "padding or another protein leaks into the score"
        off = torch.zeros(1); A2 = {k: (v if k == "x" else torch.randn_like(v)) for k, v in A.items()}
        assert torch.allclose(mc(mask=ma, have=off, **A), mc(mask=ma, have=off, **A2)), "missing flag does not switch the groups off"
        assert not torch.allclose(mc(mask=ma, **A), mc(mask=ma, **A2)), "the groups have no effect"
        x1 = torch.randn(1, 40, 32); x2 = x1.clone(); x2[0, 15] += 5 * torch.randn(32); m40 = torch.ones(1, 40, dtype=torch.bool)
        ch = ((mw(x1, m40) - mw(x2, m40))[0].abs() > 1e-9).nonzero().flatten().tolist()
        assert ch == list(range(7, 23)), ch  # window 16 pads 7 left, 8 right: input j reaches outputs j-8 .. j+7
        for w in ((8, 16, 32), (2, 4, 8)):  # parameters = everything but the convolutions (SGQ: 251587 - 39680) + sum over windows of (1280 k + 1280)
            assert n_params(MCNN(1280, "SGQ", windows=w)) == 211907 + sum(1280 * k + 1280 for k in w), w
        def expect(F_, w):  # SGQ at block width F_: LN(1280) + proj + S (V, LN, U, gate) + G (d_G = 6) + Q + convs + head
            return 2560 + (0 if F_ == 1280 else 1280 * F_ + F_) + 24640 + 128 + 2 * (32 * F_ + F_) + ((F_ + 64) * 2 + 2) + 7 * F_ + 5 * F_ + sum(F_ * k + F_ for k in w) + (F_ * 64 + 64 + 65)
        assert expect(1280, (4, 8, 16)) == 251587  # the formula reproduces the table
        for F_, w in ((1280, (4, 8, 16, 32)), (128, (4, 8)), (64, (4, 8, 16, 32, 64)), (256, (4, 8, 16))):
            assert n_params(MCNN(1280, "SGQ", windows=w, filters=F_)) == expect(F_, w), (F_, w)
        assert n_params(MCNN(1280, "SGQ", filters=1280)) == 251587
        mf = MCNN(32, "SGQ", filters=8).eval(); A8, ma8 = mk(20), torch.ones(1, 20, dtype=torch.bool)
        pad8 = {k: torch.randn(2, 33, A8[k].shape[-1]) * 5 for k in A8}
        for k in A8: pad8[k][0, :20] = A8[k][0]
        mp8 = torch.zeros(2, 33, dtype=torch.bool); mp8[0, :20] = True; mp8[1] = True
        assert torch.allclose(mf(mask=mp8, **pad8)[0, :20], mf(mask=ma8, **A8)[0], atol=1e-5), "padding leaks with a projection"
    mw.train(); assert not torch.allclose(mw(x1, m40), mw(x1, m40)), "dropout must act in train mode"
    scores, _, _, _ = run(feats, "planted-MCNN", False, dev, max_epochs=30, patience=5, quiet=True, net="mcnn")
    y = np.concatenate([[1 if (i + 1) in label[u] else 0 for i in range(length[u])] for u in sorted(scores)])
    r = aupr(y, np.concatenate([scores[u] for u in sorted(scores)])); print("MCNN planted micro AUPR", round(r, 3))
    assert r > 0.4, "MCNN must learn the planted signal"
    # --- groups wired into the training loop: a signal held ONLY by q must be learned by +Q and not by ESM2+MCNN; a protein without q is still scored ---
    rng2 = np.random.RandomState(1)
    noise = {u: rng2.normal(size=(L, 32)).astype(np.float32) for u, L in length.items()}
    gq = {u: {"q": (rng2.rand(L, 4) * 0.2 + np.array([[2.0 * ((i + 1) in label[u]), 0, 0, 0] for i in range(L)])).astype(np.float32)} for u, L in length.items()}
    def pooled(sc): return aupr(np.concatenate([[1 if (i + 1) in label[u] else 0 for i in range(length[u])] for u in sorted(sc)]), np.concatenate([sc[u] for u in sorted(sc)]))
    sq, lq, _, _ = run(noise, "planted-Q", False, dev, max_epochs=30, patience=5, quiet=True, net="mcnn", groups="Q", gfeat=gq, p_off=0.2)
    s0, _, _, _ = run(noise, "noise-MCNN", False, dev, max_epochs=30, patience=5, quiet=True, net="mcnn")
    aq, a0 = pooled(sq), pooled(s0)
    print("signal only in q: +Q micro AUPR", round(aq, 3), "| ESM2+MCNN", round(a0, 3))
    assert aq > 0.4 and a0 < 0.2 and lq["missing_boltz"] == [], "the group must carry a signal that the embedding does not hold"
    ex = {"parent": sorted(length)[3], "units": {"copy": {"x": noise[sorted(length)[3]], "g": gq[sorted(length)[3]]}}}  # a copy of one protein, scored as an extra unit
    sx, _, _, _ = run(noise, "extra", False, dev, max_epochs=30, patience=5, quiet=True, net="mcnn", groups="Q", gfeat=gq, p_off=0.2, extra=ex)
    assert np.allclose(ex["scores"]["copy"], sx[ex["parent"]], atol=1e-6) and np.allclose(sx[ex["parent"]], sq[ex["parent"]], atol=1e-6), "an extra unit must get the score of the same protein in the test part"
    ex2 = {"parent": ex["parent"], "all_folds": True, "units": ex["units"]}   # h6: ca nam fold cham don vi extra
    run(noise, "extra-all", False, dev, max_epochs=30, patience=5, quiet=True, net="mcnn", groups="Q", gfeat=gq, p_off=0.2, extra=ex2)
    pf = ex2["per_fold"]
    assert sorted(pf) == [0, 1, 2, 3, 4] and np.allclose(ex2["scores"]["copy"], np.mean([pf[g]["copy"] for g in range(5)], axis=0), atol=1e-6), "all-folds score must be the mean of the five folds"
    assert sum(np.allclose(pf[g]["copy"], sx[ex["parent"]], atol=1e-6) for g in range(5)) == 1, "exactly the fold of the parent must give the score of the parent in the test part"
    assert np.allclose(ex["scores"]["copy"], sx[ex["parent"]], atol=1e-6), "default mode must be unchanged"
    u0 = sorted(length)[0]; part = {u: g for u, g in gq.items() if u != u0}
    sm, lm, _, _ = run(noise, "q-missing", False, dev, max_epochs=2, patience=2, quiet=True, net="mcnn", groups="Q", gfeat=part, p_off=0.2)
    assert lm["missing_boltz"] == [u0] and set(sm) == set(length) and all(np.isfinite(v).all() for v in sm.values()), "a protein without q must still be scored"
    print("selftest ok")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--arm", default=None); ap.add_argument("--net", choices=["mlp", "mcnn"], default="mlp"); ap.add_argument("--label-perm", action="store_true")
    ap.add_argument("--features", default=os.path.join(EXP, "features", "esm2_650m")); ap.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--groups", default="", help="Boltz-2 groups added to the MCNN, a subset of SGQ (q is ready; s needs features/s, gamma needs features/g)")
    ap.add_argument("--p-off", type=float, default=0.2, help="probability of switching off the Boltz-2 terms of a whole protein in training (decided 2026-11-27)")
    for g in "sgq": ap.add_argument(f"--{g}-dir", default=os.path.join(EXP, "features", g))
    ap.add_argument("--seed", type=int, default=SEED, help="start of every random stream (default 2026)")
    ap.add_argument("--windows", default="4,8,16", help="MCNN: sizes of the parallel depthwise convolutions, comma separated")
    ap.add_argument("--filters", type=int, default=0, help="MCNN: width of the block (number of depthwise filters); 0 or 1280 = no projection, below 1280 = Linear 1280 -> filters first")
    ap.add_argument("--extra-dir", default="", help="folder with mutants.tsv (id column) and experiments/features/{esm2_650m,s,g,q}/<id> of sequences that are not among the 58; scored, never trained on")
    ap.add_argument("--extra-skip", default="", help="ids of mutants.tsv that are left out of the extra sequences, comma separated (for example those without a G feature)")
    ap.add_argument("--extra-parent", default="O14965", help="protein of the 58 whose fold decides which model scores the extra sequences (the fold in which it is in the test part)")
    ap.add_argument("--extra-all-folds", action="store_true", help="h6: score the extra sequences with the mean of the models of all five folds (not only the fold of --extra-parent); needs --extra-dir")
    a = ap.parse_args()
    assert not a.extra_all_folds or a.extra_dir, "--extra-all-folds needs --extra-dir"
    a.windows = tuple(int(k) for k in a.windows.split(",")); assert all(k >= 1 for k in a.windows) and 0 <= a.filters
    a.filters = a.filters if 0 < a.filters != 1280 else None
    assert a.net == "mcnn" or (a.windows, a.filters) == ((4, 8, 16), None), "--windows and --filters need --net mcnn"
    a.groups = "".join(sorted(set(a.groups.upper()), key="SGQ".find)); assert set(a.groups) <= set("SGQ"), a.groups
    if a.arm is None:  # the name carries the groups and the label-permuted arm, so that the file of another arm is never overwritten
        a.arm = ("ESM2-MCNN" + ("+" + a.groups if a.groups else "") if a.net == "mcnn" else "ESM2-MLP") + "-p0.3"
        if a.windows != (4, 8, 16): a.arm += "-w" + "_".join(map(str, a.windows))
        if a.filters: a.arm += f"-f{a.filters}"
        if a.seed != SEED: a.arm += f"-s{a.seed}"
        if a.label_perm: a.arm += "-LabelPerm"
    if a.selftest:
        selftest(); sys.exit(0)
    length, _, _ = load_tables()
    feats = {u: np.load(os.path.join(a.features, f"{u}.npy")) for u in length}
    for u, L in length.items():
        assert feats[u].shape == (L, 1280), (u, feats[u].shape, L)
    gfeat = {u: {} for u in length}  # a missing file leaves the protein without the group (flag have = 0), and the log lists it
    for u in length:
        if "Q" in a.groups and os.path.exists(os.path.join(a.q_dir, f"{u}.npy")): gfeat[u]["q"] = np.load(os.path.join(a.q_dir, f"{u}.npy"))
        if "G" in a.groups and os.path.exists(os.path.join(a.g_dir, f"{u}.npy")): gfeat[u]["gamma"] = np.load(os.path.join(a.g_dir, f"{u}.npy"))
        if "S" in a.groups and os.path.exists(os.path.join(a.s_dir, f"{u}.npz")):
            z = np.load(os.path.join(a.s_dir, f"{u}.npz")); gfeat[u]["s"], gfeat[u]["zeta"] = z["s"], z["zeta"]
    extra = None
    if a.extra_dir:
        skip = set(filter(None, a.extra_skip.split(",")))
        ids = [r["id"] for r in csv.DictReader(open(os.path.join(a.extra_dir, "mutants.tsv"), encoding="utf-8"), delimiter="\t") if r["id"] not in skip]
        assert skip <= {r["id"] for r in csv.DictReader(open(os.path.join(a.extra_dir, "mutants.tsv"), encoding="utf-8"), delimiter="\t")}, skip
        fe = os.path.join(a.extra_dir, "experiments", "features")
        extra = {"parent": a.extra_parent, "units": {}, "all_folds": a.extra_all_folds}
        for k in ids:
            g = {}
            if "Q" in a.groups: g["q"] = np.load(os.path.join(fe, "q", f"{k}.npy"))
            if "G" in a.groups: g["gamma"] = np.load(os.path.join(fe, "g", f"{k}.npy"))
            if "S" in a.groups: z = np.load(os.path.join(fe, "s", f"{k}.npz")); g["s"], g["zeta"] = z["s"], z["zeta"]
            extra["units"][k] = {"x": np.load(os.path.join(fe, "esm2_650m", f"{k}.npy")), "g": g}
    scores, log, _, _ = run(feats, a.arm, a.label_perm, a.device, net=a.net, groups=a.groups, gfeat=gfeat, p_off=a.p_off, seed=a.seed, windows=a.windows, filters=a.filters, extra=extra)
    if log["missing_boltz"]: print("proteins without Boltz-2 features:", log["missing_boltz"])
    write(scores, log, a.arm)
    if extra: write_extra(extra["scores"], a.arm, a.extra_parent); print("written", a.arm + "_extra", len(extra["scores"]), "extra sequences")
    if extra and extra.get("all_folds"):
        with open(os.path.join(EXP, "pred", f"{a.arm}_extra_folds.tsv"), "w", encoding="utf-8", newline="") as o:
            w = csv.writer(o, delimiter="\t"); w.writerow(["uniprot", "fold", "position", "score"])
            for g, d in sorted(extra["per_fold"].items()):
                for k in sorted(d):
                    for i, s in enumerate(d[k], 1): w.writerow([k, g, i, f"{float(s):.8f}"])
        print("written", a.arm + "_extra_folds")
    print("written", a.arm)
