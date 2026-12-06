"""Boltz-2 apo runner for groups S and G (18_ke_hoach_chay_tat_ca_model.md, steps A0 to A2). Runs on the server (Windows). No label is read.
For each of the 58 proteins (dataset_v2/c1_protein_labels_typeIV58.tsv, full UniProt sequence, shortest first) it makes ONE input, protein chain A only, msa: empty, and
makes ONE 'boltz predict' call with 1 diffusion sample, seed 2026, --write_embeddings (one input per call: the 6-input batch of JAK2 ran over 6 hours, one input alone 28 min).
Group S (manuscript C073): s of Boltz-2 (N x 384) and zeta (N x 384) = for residue i the mean of z over row i, the mean over column i and the diagonal entry of z (3 x 128).
Kept per protein: experiments/features/s/<U>.npz (s, zeta; float32), experiments/apo/structures/<U>.cif and experiments/apo/plddt/<U>.npz (for group G).
Deleted: the raw z (up to 626 MiB) and every other output. Resumable: a protein whose three files exist is skipped. A failure is written to experiments/apo/s_qc.tsv and is
not retried within a run; that protein then gets the flag 'Boltz features missing'.
Run: <boltz_venv python> s_run.py [--only P24941,P12931] [--max-len N] [--timeout-min 180] [--dry]
     <boltz_venv python> s_run.py --check-npz PATH_TO_EMBEDDINGS_NPZ N      (summary of a real embeddings file)
     python s_run.py --selftest
shortcut: timeout kills the process tree with taskkill (Windows only); the token count must equal the sequence length, so a sequence with non-standard letters would fail visibly."""
import argparse, csv, os, shutil, subprocess, sys, tempfile, threading, time
import numpy as np

ROOT = "C:/jupyter/Luck/ATPbinding-botlz/boltz_e0"
CACHE = "C:/jupyter/Luck/ATPbinding-botlz/boltz2_weights"
BOLTZ = "C:/Users/b1607/boltz_venv/Scripts/boltz.exe"
A, FEAT = ROOT + "/experiments/apo", ROOT + "/experiments/features/s"
SEED = 2026
QC_HEAD = ["uniprot", "length", "status", "seconds", "peak_gpu_mib", "returncode", "n_tokens", "plddt_mean"]


def yaml_text(seq): return "version: 1\nsequences:\n  - protein:\n      id: A\n      sequence: " + seq + "\n      msa: empty\n"


def summarise(npz_path, n):
    d = np.load(npz_path)
    s, z = d["s"], d["z"]
    assert s.shape == (1, n, 384) and z.shape == (1, n, n, 128), (s.shape, z.shape, n)
    s, z = s[0].astype(np.float32), z[0]
    zeta = np.concatenate([z.mean(axis=1), z.mean(axis=0), z[np.arange(n), np.arange(n)]], axis=1).astype(np.float32)  # rows i, columns i, diagonal
    assert np.isfinite(s).all() and np.isfinite(zeta).all() and zeta.shape == (n, 384)
    return s, zeta


def paths(u): return FEAT + f"/{u}.npz", A + f"/structures/{u}.cif", A + f"/plddt/{u}.npz"


def done(u): return all(os.path.exists(p) for p in paths(u))


def gpu_used():
    try:
        o = subprocess.run(["nvidia-smi", "--query-gpu=memory.used", "--format=csv,noheader,nounits"], capture_output=True, text=True, timeout=10).stdout
        return int(o.strip().splitlines()[0])
    except Exception:
        return -1


def run_boltz(yaml, outdir, logpath, timeout_s):
    cmd = [BOLTZ, "predict", yaml, "--out_dir", outdir, "--cache", CACHE, "--accelerator", "gpu", "--devices", "1", "--diffusion_samples", "1",
           "--seed", str(SEED), "--no_kernels", "--output_format", "mmcif", "--write_embeddings", "--override"]
    peak, stop = [gpu_used()], threading.Event()

    def poll():
        while not stop.is_set():
            peak[0] = max(peak[0], gpu_used()); time.sleep(2)

    th = threading.Thread(target=poll, daemon=True); th.start()
    t0 = time.time()
    with open(logpath, "w", encoding="utf-8", errors="replace") as lg:
        p = subprocess.Popen(cmd, stdout=lg, stderr=subprocess.STDOUT)
        try:
            rc = p.wait(timeout=timeout_s)
        except subprocess.TimeoutExpired:
            subprocess.run(["taskkill", "/F", "/T", "/PID", str(p.pid)], capture_output=True)
            p.wait(); rc = "timeout"
    stop.set(); th.join()
    return rc, round(time.time() - t0, 1), peak[0]


def run_protein(u, seq, timeout_s):
    for d in (FEAT, A + "/structures", A + "/plddt", A + "/logs"): os.makedirs(d, exist_ok=True)
    work = A + "/work/" + u
    shutil.rmtree(work, ignore_errors=True); os.makedirs(work)
    yaml = f"{work}/{u}.yaml"
    open(yaml, "w", encoding="utf-8").write(yaml_text(seq))
    rc, sec, peak = run_boltz(yaml, work + "/out", f"{A}/logs/{u}.log", timeout_s)
    row = [u, len(seq), "", sec, peak, rc, "", ""]
    try:
        pdir = f"{work}/out/boltz_results_{u}/predictions/{u}"
        s, zeta = summarise(f"{pdir}/embeddings_{u}.npz", len(seq))
        pl = np.load(f"{pdir}/plddt_{u}_model_0.npz")
        plddt = pl[pl.files[0]].astype(np.float32).ravel()
        assert plddt.shape == (len(seq),) and np.isfinite(plddt).all(), plddt.shape
        f_npz, f_cif, f_pl = paths(u)
        shutil.copyfile(f"{pdir}/{u}_model_0.cif", f_cif)
        np.savez(f_pl, plddt=plddt)
        np.savez(f_npz, s=s, zeta=zeta)  # written last: its presence marks a finished protein together with the other two files
        row[2:3] = ["ok"]; row[6:8] = [len(s), round(float(plddt.mean()), 3)]
    except Exception as e:
        row[2] = ("failed: " + str(rc) + " " + type(e).__name__ + " " + str(e))[:200].replace("\t", " ").replace("\n", " ")
    shutil.rmtree(work, ignore_errors=True)
    return row


def append_qc(row):
    path = A + "/s_qc.tsv"
    new = not os.path.exists(path)
    with open(path, "a", encoding="utf-8", newline="") as o:
        w = csv.writer(o, delimiter="\t")
        if new: w.writerow(QC_HEAD)
        w.writerow(row)


def selftest():
    y = yaml_text("MKV")
    assert y.count("protein") == 1 and "ligand" not in y and "msa: empty" in y and "constraints" not in y, y
    n = 5
    z = np.zeros((1, n, n, 128), np.float32)
    for i in range(n):
        for j in range(n):
            z[0, i, j, :] = 10 * i + j  # known pattern
    s = np.random.RandomState(0).normal(size=(1, n, 384)).astype(np.float32)
    with tempfile.TemporaryDirectory() as d:
        np.savez(d + "/e.npz", s=s, z=z)
        s2, zeta = summarise(d + "/e.npz", n)
        assert np.allclose(s2, s[0]) and zeta.shape == (n, 384)
        for i in range(n):
            assert np.allclose(zeta[i, :128], 10 * i + 2)       # mean over j of 10 i + j, j = 0..4
            assert np.allclose(zeta[i, 128:256], 20 + i)        # mean over k of 10 k + i, k = 0..4
            assert np.allclose(zeta[i, 256:], 11 * i)           # diagonal 10 i + i
        try:
            summarise(d + "/e.npz", n + 1); raise SystemExit("a wrong length must fail")
        except AssertionError:
            pass
    print("selftest ok")


if __name__ == "__main__":
    if sys.argv[1:] == ["--selftest"]:
        selftest(); sys.exit()
    if sys.argv[1:2] == ["--check-npz"]:
        s, zeta = summarise(sys.argv[2], int(sys.argv[3]))
        print("s", s.shape, "zeta", zeta.shape, "s mean/std %.4f %.4f" % (s.mean(), s.std()), "zeta mean/std %.4f %.4f" % (zeta.mean(), zeta.std()), "max abs", float(max(abs(s).max(), abs(zeta).max())))
        sys.exit()
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default=""); ap.add_argument("--max-len", type=int, default=0)
    ap.add_argument("--timeout-min", type=float, default=180); ap.add_argument("--dry", action="store_true")
    a = ap.parse_args()
    seqs = {r["uniprot"]: r["sequence"] for r in csv.DictReader(open(ROOT + "/dataset_v2/c1_protein_labels_typeIV58.tsv", encoding="utf-8"), delimiter="\t")}
    assert len(seqs) == 58
    order = sorted(seqs, key=lambda u: (len(seqs[u]), u))
    if a.only: order = a.only.split(",")
    if a.max_len: order = [u for u in order if len(seqs[u]) <= a.max_len]
    order = [u for u in order if not done(u)]
    print(f"proteins to run {len(order)} of {len(seqs)}, samples 1, seed {SEED}", flush=True)
    if a.dry: sys.exit()
    for u in order:
        row = run_protein(u, seqs[u], a.timeout_min * 60)
        append_qc(row)
        print(u, len(seqs[u]), row[2], "seconds", row[3], "peak MiB", row[4], "plddt", row[7], flush=True)
