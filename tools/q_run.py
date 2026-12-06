"""Fragment-contact runner (table Q of the framework; 10_methodology_3d_fragments.md, sections 5.2 and 5.4). Runs on the server.
For each protein (UniProt, full sequence, shortest first) and each of the three chosen fragments (F1 indole, F2 3-hydroxypyridine, F3 4-methylpiperidine,
chosen 2026-11-24) it makes two inputs: c0 = protein A + fragment C; c1 = protein A + ADP B (CCD ADP) + fragment C. msa: empty (single sequence), 3 diffusion samples,
seed 2026, no pocket and no contact constraint (a constraint built from labels would leak). The six inputs of one protein go to ONE 'boltz predict' call on a
folder (M3c: batching saves about a third). Then tools/frag_contacts.py turns the structures into per-residue contact frequencies, the structures are deleted,
and only the small tables stay: experiments/q/contacts/<UNIPROT>_<F>_<cond>.tsv, one row per residue (f_fragment, f_adp or NA).
Resumable: an input whose contacts file exists is skipped. Failures (out of memory, timeout, no output) are written to experiments/q/q_qc.tsv with the cause and
are NOT retried automatically; the protein then gets the flag 'Boltz features missing' for that input. No length limit (user decision 2026-11-24).
Run: <boltz_venv python> q_run.py [--only P24941,P12931] [--max-len N] [--timeout-min 360] [--dry]
     python q_run.py --selftest
Output of the run order: shortest protein first, so a failure on a long one does not block the rest. Nothing here reads a label.
shortcut: one boltz call per protein (six inputs); a protein whose call times out loses all six; timeout kills the process tree with taskkill (Windows only)."""
import argparse, csv, os, shutil, subprocess, sys, tempfile, threading, time

ROOT = "C:/jupyter/Luck/ATPbinding-botlz/boltz_e0"
CACHE = "C:/jupyter/Luck/ATPbinding-botlz/boltz2_weights"
BOLTZ = "C:/Users/b1607/boltz_venv/Scripts/boltz.exe"
Q = ROOT + "/experiments/q"
FRAGS = {"F1": "c1ccc2[nH]ccc2c1", "F2": "Oc1cccnc1", "F3": "CC1CCNCC1"}
CONDS = ("c0", "c1")
SAMPLES, SEED = 3, 2026
QC_HEAD = ["key", "uniprot", "length", "fragment", "condition", "status", "n_samples", "residues_touched_any", "residues_touched_half",
           "min_dist_fragment_adp_per_sample", "batch_seconds", "peak_gpu_mib", "returncode"]


def yaml_text(seq, smi, cond):
    t = "version: 1\nsequences:\n  - protein:\n      id: A\n      sequence: " + seq + "\n      msa: empty\n"
    if cond == "c1":
        t += "  - ligand:\n      id: B\n      ccd: ADP\n"
    return t + "  - ligand:\n      id: C\n      smiles: '" + smi + "'\n"


def key(u, f, c): return f"{u}_{f}_{c}"


def pending(u, cdir):
    return [(f, c) for f in FRAGS for c in CONDS if not os.path.exists(os.path.join(cdir, key(u, f, c) + ".tsv"))]


def gpu_used():
    try:
        o = subprocess.run(["nvidia-smi", "--query-gpu=memory.used", "--format=csv,noheader,nounits"], capture_output=True, text=True, timeout=10).stdout
        return int(o.strip().splitlines()[0])
    except Exception:
        return -1


def run_boltz(indir, outdir, logpath, timeout_s):
    cmd = [BOLTZ, "predict", indir, "--out_dir", outdir, "--cache", CACHE, "--accelerator", "gpu", "--devices", "1", "--diffusion_samples", str(SAMPLES),
           "--seed", str(SEED), "--no_kernels", "--output_format", "mmcif", "--override"]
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
    import frag_contacts as fc
    cdir, ldir = Q + "/contacts", Q + "/logs"
    os.makedirs(cdir, exist_ok=True); os.makedirs(ldir, exist_ok=True)
    todo = pending(u, cdir)
    if not todo: return []
    work = Q + "/work/" + u
    shutil.rmtree(work, ignore_errors=True); os.makedirs(work + "/in")
    for f, c in todo:
        open(f"{work}/in/{key(u, f, c)}.yaml", "w", encoding="utf-8").write(yaml_text(seq, FRAGS[f], c))
    rc, sec, peak = run_boltz(work + "/in", work + "/out", f"{ldir}/{u}.log", timeout_s)
    rows = []
    for f, c in todo:
        k = key(u, f, c)
        pdir = f"{work}/out/boltz_results_in/predictions/{k}"
        row = [k, u, len(seq), f, c, "", 0, "", "", "", sec, peak, rc]
        try:
            n, tf, ta, per, nres = fc.contacts(pdir)
            assert nres == len(seq), f"protein chain has {nres} residues, sequence {len(seq)}"
            fc.write_tsv(f"{cdir}/{k}.tsv", n, tf, ta, len(seq))
            row[5:10] = ["ok", n, len(tf), sum(1 for v in tf.values() if v / n >= 0.5), ",".join(str(r[3]) for r in per) if ta is not None else "NA"]
        except Exception as e:
            row[5] = ("failed: " + str(rc) + " " + type(e).__name__ + " " + str(e))[:200].replace("\t", " ").replace("\n", " ")
        rows.append(row)
    shutil.rmtree(work, ignore_errors=True)
    return rows


def append_qc(rows):
    path = Q + "/q_qc.tsv"
    new = not os.path.exists(path)
    with open(path, "a", encoding="utf-8", newline="") as o:
        w = csv.writer(o, delimiter="\t")
        if new: w.writerow(QC_HEAD)
        w.writerows(rows)


def selftest():
    y = yaml_text("MKV", FRAGS["F2"], "c1")
    assert y.count("ligand") == 2 and "ccd: ADP" in y and "msa: empty" in y and "smiles: 'Oc1cccnc1'" in y, y
    y0 = yaml_text("MKV", FRAGS["F1"], "c0")
    assert "ADP" not in y0 and y0.count("ligand") == 1 and "id: C" in y0, y0
    assert "constraints" not in y and "pocket" not in y and "contact" not in y
    with tempfile.TemporaryDirectory() as d:
        assert len(pending("P1", d)) == 6
        open(os.path.join(d, key("P1", "F2", "c1") + ".tsv"), "w").close()
        p = pending("P1", d)
        assert len(p) == 5 and ("F2", "c1") not in p and ("F2", "c0") in p
    print("selftest ok")


if __name__ == "__main__":
    if sys.argv[1:] == ["--selftest"]:
        selftest(); sys.exit()
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default=""); ap.add_argument("--max-len", type=int, default=0)
    ap.add_argument("--timeout-min", type=float, default=360); ap.add_argument("--dry", action="store_true")
    a = ap.parse_args()
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    seqs = {r["uniprot"]: r["sequence"] for r in csv.DictReader(open(ROOT + "/dataset_v2/c1_protein_labels.tsv", encoding="utf-8"), delimiter="\t")}
    order = sorted(seqs, key=lambda u: (len(seqs[u]), u))
    if a.only: order = [u for u in a.only.split(",")]
    if a.max_len: order = [u for u in order if len(seqs[u]) <= a.max_len]
    njobs = sum(len(pending(u, Q + "/contacts")) for u in order)
    print(f"proteins {len(order)}, inputs still to run {njobs}, samples {SAMPLES}, seed {SEED}", flush=True)
    if a.dry: sys.exit()
    for u in order:
        rows = run_protein(u, seqs[u], a.timeout_min * 60)
        if rows:
            append_qc(rows)
            print(u, len(seqs[u]), "ok" if all(r[5] == "ok" for r in rows) else "FAILED " + rows[0][5], "seconds", rows[0][10], "peak MiB", rows[0][11], flush=True)
