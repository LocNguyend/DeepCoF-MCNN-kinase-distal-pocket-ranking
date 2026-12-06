"""E0 trainer: arm Main-noSGQ (ESM-2 650M embeddings, Linear 1280->64 + LayerNorm + MLP 64->64->1) on the 5 outer folds, 1 seed.
Also arm Main-noSGQ-LabelPerm (--label-perm): the same model trained with the labels permuted inside every train/validation protein.
Per outer fold f (dataset_v2/c4_split_k5.tsv, column role_f{f}): train on role train, early stopping on role validation (AUPR), score role test.
Recipe (07_model_design.md section 7): AdamW lr 1e-3, weight decay 1e-2, batches of 8 proteins, at most 100 epochs, early stopping on the
validation AUPR (patience 10), BCE with logits and pos_weight = negatives / positives of the train part, seed 2026 at the start of every fold.
Residues of a batch are concatenated: the model scores each residue alone, so this equals padded batches with a mask.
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


class Head(nn.Module):
    def __init__(self, d_in=1280, d=64):
        super().__init__()
        self.proj = nn.Linear(d_in, d); self.ln = nn.LayerNorm(d)
        self.mlp = nn.Sequential(nn.Linear(d, d), nn.GELU(), nn.Linear(d, 1))

    def forward(self, x):
        return self.mlp(self.ln(self.proj(x))).squeeze(-1)


def n_params(m): return sum(p.numel() for p in m.parameters())


def load_tables():
    c1 = list(csv.DictReader(open(os.path.join(DS, "c1_protein_labels.tsv"), encoding="utf-8"), delimiter="\t"))
    length = {r["uniprot"]: int(r["length"]) for r in c1}
    label = {r["uniprot"]: {int(i) for i in (r["pos_pre"] + "," + r["pos_post"]).split(",") if i} for r in c1}
    split = list(csv.DictReader(open(os.path.join(DS, "c4_split_k5.tsv"), encoding="utf-8"), delimiter="\t"))
    return length, label, split


def labels_vec(u, length, label, perm_rng=None):
    y = np.zeros(length[u], dtype=np.float32)
    for i in label[u]:
        y[i - 1] = 1.0
    if perm_rng is not None:
        perm_rng.shuffle(y)  # permutation inside the protein
    return y


def run(features, arm, label_perm, device, max_epochs=100, patience=10, quiet=False):
    length, label, split = load_tables()
    X = {u: torch.from_numpy(np.asarray(features[u])) for u in length}
    d_in = X[next(iter(X))].shape[1]
    scores, log = {}, {"arm": arm, "seed": SEED, "label_perm": label_perm, "folds": {}}
    for f in range(5):
        role = {r["uniprot"]: r[f"role_f{f}"] for r in split}
        tr = [u for u in length if role[u] == "train"]; va = [u for u in length if role[u] == "validation"]
        te = [u for u in length if role[u] == "test"]
        prng = np.random.RandomState(SEED + f) if label_perm else None
        Y = {u: labels_vec(u, length, label, prng) for u in tr + va}  # test labels are never used here
        torch.manual_seed(SEED); np.random.seed(SEED)
        model = Head(d_in).to(device)
        npos = sum(float(Y[u].sum()) for u in tr); nneg = sum(len(Y[u]) for u in tr) - npos
        loss_fn = nn.BCEWithLogitsLoss(pos_weight=torch.tensor(nneg / npos, device=device))
        opt = torch.optim.AdamW(model.parameters(), lr=1e-3, weight_decay=1e-2)
        gen = np.random.RandomState(SEED + 100 + f)
        best, best_state, best_ep, t0 = -1.0, None, 0, time.time()

        def predict(units):
            model.eval(); out = {}
            with torch.no_grad():
                for u in units:
                    out[u] = model(X[u].to(device, dtype=torch.float32)).cpu().numpy()
            return out

        for ep in range(1, max_epochs + 1):
            model.train(); order = list(tr); gen.shuffle(order)
            for k in range(0, len(order), 8):
                b = order[k:k + 8]
                xb = torch.cat([X[u] for u in b]).to(device, dtype=torch.float32)
                yb = torch.from_numpy(np.concatenate([Y[u] for u in b])).to(device)
                opt.zero_grad(); loss = loss_fn(model(xb), yb); loss.backward(); opt.step()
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
        log["folds"][f] = {"train": len(tr), "validation": len(va), "test": len(te), "epochs_run": ep, "best_epoch": best_ep,
                           "best_validation_aupr": round(best, 4), "parameters": n_params(model), "seconds": round(time.time() - t0, 1)}
        if not quiet:
            print(f"fold {f}: epochs {ep}, best {best_ep}, validation AUPR {best:.3f}, {time.time() - t0:.0f}s", flush=True)
    assert set(scores) == set(length)
    return scores, log, length, label


def write(scores, log, arm):
    os.makedirs(os.path.join(EXP, "pred"), exist_ok=True); os.makedirs(os.path.join(EXP, "logs"), exist_ok=True)
    with open(os.path.join(EXP, "pred", f"{arm}.tsv"), "w", encoding="utf-8", newline="") as o:
        w = csv.writer(o, delimiter="\t"); w.writerow(["uniprot", "position", "score"])
        for u in sorted(scores):
            for i, s in enumerate(scores[u], 1):
                w.writerow([u, i, f"{float(s):.8f}"])
    json.dump(log, open(os.path.join(EXP, "logs", f"{arm}.json"), "w", encoding="utf-8"), indent=1)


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
    print("selftest ok")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--arm", default="Main-noSGQ"); ap.add_argument("--label-perm", action="store_true")
    ap.add_argument("--features", default=os.path.join(EXP, "features", "esm2_650m")); ap.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        selftest(); sys.exit(0)
    length, _, _ = load_tables()
    feats = {u: np.load(os.path.join(a.features, f"{u}.npy")) for u in length}
    for u, L in length.items():
        assert feats[u].shape == (L, 1280), (u, feats[u].shape, L)
    scores, log, _, _ = run(feats, a.arm, a.label_perm, a.device)
    write(scores, log, a.arm)
    print("written", a.arm)
