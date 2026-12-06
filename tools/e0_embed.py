"""E0 features: ESM-2 650M last-layer residue embeddings of the 117 UniProt sequences (dataset_v2/c1_protein_labels.tsv), cached once.
Sequences longer than 1022 residues use sliding windows of 1022 residues with stride 511; the embedding of a residue is the mean over the
windows that cover it (07_model_design.md, section 6). The model sees the amino-acid sequence only: no label, no structure, no ligand.
Output: experiments/features/esm2_650m/<uniprot>.npy (N x 1280, float16) and manifest.tsv (uniprot, N, windows, sha256 of the file),
        manifest_meta.txt (model id, torch and transformers versions, date).
Run   : <python with torch + transformers> e0_embed.py [--model facebook/esm2_t33_650M_UR50D] [--out DIR] [--device cuda] [--limit N]
        python e0_embed.py --selftest            (windowing logic with a fake embedder; needs numpy only)
On the server set HF_HUB_OFFLINE=1 (the weights are in its Hugging Face cache).
The real model path ran on the server on 2026-11-24 (see experiments/E0_provenance.txt); the window logic has a selftest."""
import argparse, csv, hashlib, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DS = os.path.join(HERE, "..", "dataset_v2")
MAX_RES, STRIDE = 1022, 511


def windows(n):
    """Start/end (end exclusive) of the windows that cover residues 0..n-1."""
    if n <= MAX_RES:
        return [(0, n)]
    starts = list(range(0, n - MAX_RES + 1, STRIDE))
    if starts[-1] + MAX_RES < n:
        starts.append(n - MAX_RES)
    return [(s, min(s + MAX_RES, n)) for s in starts]


def embed_sequence(seq, embed_fn):
    """embed_fn(subsequence) -> array (len(subsequence), D); returns the mean over covering windows, float32."""
    n = len(seq)
    total = count = None
    for s, e in windows(n):
        h = np.asarray(embed_fn(seq[s:e]), dtype=np.float32)
        assert h.shape[0] == e - s, (h.shape, s, e)
        if total is None:
            total = np.zeros((n, h.shape[1]), dtype=np.float32); count = np.zeros(n, dtype=np.float32)
        total[s:e] += h; count[s:e] += 1
    assert (count > 0).all(), "a residue is not covered by any window"
    return total / count[:, None]


def selftest():
    for n in (1, 298, 1022, 1023, 1500, 7158):
        w = windows(n)
        cov = np.zeros(n, dtype=int)
        for s, e in w:
            assert 0 <= s < e <= n and e - s <= MAX_RES
            cov[s:e] += 1
        assert (cov > 0).all(), n
    # a position-wise embedder (the value depends only on the global residue index) must give back exactly itself after averaging windows
    seq = "A" * 2500
    glob = np.arange(2500, dtype=np.float32)[:, None] * np.ones((1, 4), dtype=np.float32)
    calls = []
    def fake(sub):
        # find the window by length and first-call order: windows are generated in order, so recompute offsets
        calls.append(len(sub)); s = windows(2500)[len(calls) - 1][0]
        return glob[s:s + len(sub)]
    out = embed_sequence(seq, fake)
    assert np.allclose(out, glob), "window averaging must reproduce a position-wise embedding"
    assert len(windows(2500)) == len(calls)
    print("selftest ok (windows:", {n: len(windows(n)) for n in (298, 1022, 1023, 2500, 7158)}, ")")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", default="facebook/esm2_t33_650M_UR50D")
    ap.add_argument("--out", default=os.path.join(HERE, "..", "experiments", "features", "esm2_650m"))
    ap.add_argument("--device", default="cuda"); ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        selftest(); sys.exit(0)
    import torch, transformers
    from transformers import AutoTokenizer, EsmModel
    tok = AutoTokenizer.from_pretrained(a.model)
    model = EsmModel.from_pretrained(a.model, add_pooling_layer=False).to(a.device).half().eval()

    def embed_fn(sub):
        enc = tok(sub, return_tensors="pt").to(a.device)  # adds <cls> and <eos>
        with torch.no_grad():
            h = model(**enc).last_hidden_state[0, 1:-1]
        assert h.shape[0] == len(sub), (h.shape, len(sub))
        return h.float().cpu().numpy()

    rows = list(csv.DictReader(open(os.path.join(DS, "c1_protein_labels.tsv"), encoding="utf-8"), delimiter="\t"))
    if a.limit:
        rows = rows[:a.limit]
    os.makedirs(a.out, exist_ok=True)
    man = []
    t0 = time.time()
    for k, r in enumerate(rows, 1):
        u, seq = r["uniprot"], r["sequence"]
        assert len(seq) == int(r["length"])
        path = os.path.join(a.out, f"{u}.npy")
        if not os.path.exists(path):
            np.save(path, embed_sequence(seq, embed_fn).astype(np.float16))
        man.append((u, len(seq), len(windows(len(seq))), hashlib.sha256(open(path, "rb").read()).hexdigest()))
        if k % 10 == 0:
            print(f"{k}/{len(rows)} proteins, {time.time() - t0:.0f}s", flush=True)
    with open(os.path.join(a.out, "manifest.tsv"), "w", encoding="utf-8", newline="") as o:
        w = csv.writer(o, delimiter="\t"); w.writerow(["uniprot", "length", "windows", "sha256"]); w.writerows(man)
    open(os.path.join(a.out, "manifest_meta.txt"), "w", encoding="utf-8").write(
        f"model {a.model}\ntorch {torch.__version__}\ntransformers {transformers.__version__}\nresidue embedding = last_hidden_state (final layer norm applied), float16\n"
        f"windows {MAX_RES}/{STRIDE}, mean over covering windows\ndate {time.strftime('%Y-%m-%d')}\n")
    print("done", len(man), "proteins,", f"{time.time() - t0:.0f}s")
