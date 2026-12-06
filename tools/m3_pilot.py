"""M3 pilot: time and GPU memory of Boltz-2 on a few proteins (10_methodology_3d_fragments.md, steps S0 and S1). Runs on the server.
For each protein it builds two inputs from dataset_v2/c1_protein_labels.tsv and runs `boltz predict` on each:
  apo  : protein only, 1 diffusion sample, --write_embeddings (checks s and z shapes, step S0)
  frag : protein + ADP (CCD ADP) + one illustrative fragment (indole, NOT a chosen fragment; timing only), 10 diffusion samples
MSA is `msa: empty` (single sequence): no sequence leaves the server, but the timing is a floor because deeper MSAs cost more.
Writes experiments/m3/m3_runs.tsv: protein, length, condition, samples, seconds, peak_gpu_mib (nvidia-smi sampled every second, includes other
processes on the GPU), return code; and the stderr tail of failed runs. Output structures stay in experiments/m3/<protein>_<condition>/ .
Run: <boltz_venv python> m3_pilot.py P24941 P12931 ...        (Windows paths use forward slashes)
Nothing here selects fragments for the study; the fragment table is a decision still open."""
import csv, os, subprocess, sys, threading, time

ROOT = "C:/jupyter/Luck/ATPbinding-botlz/boltz_e0"
CACHE = "C:/jupyter/Luck/ATPbinding-botlz/boltz2_weights"
BOLTZ = "C:/Users/b1607/boltz_venv/Scripts/boltz.exe"
OUT = ROOT + "/experiments/m3"
FRAG = "c1ccc2[nH]ccc2c1"  # indole, timing only

seqs = {r["uniprot"]: r["sequence"] for r in csv.DictReader(open(ROOT + "/dataset_v2/c1_protein_labels.tsv", encoding="utf-8"), delimiter="\t")}
os.makedirs(OUT, exist_ok=True)


def yaml_text(seq, frag):
    t = "version: 1\nsequences:\n  - protein:\n      id: A\n      sequence: " + seq + "\n      msa: empty\n"
    if frag:
        t += "  - ligand:\n      id: B\n      ccd: ADP\n  - ligand:\n      id: C\n      smiles: '" + FRAG + "'\n"
    return t


def gpu_used():
    try:
        o = subprocess.run(["nvidia-smi", "--query-gpu=memory.used", "--format=csv,noheader,nounits"], capture_output=True, text=True, timeout=10).stdout
        return int(o.strip().splitlines()[0])
    except Exception:
        return -1


def run_one(u, cond):
    seq = seqs[u]
    frag = cond == "frag"
    ypath = OUT + "/" + u + "_" + cond + ".yaml"
    open(ypath, "w", encoding="utf-8").write(yaml_text(seq, frag))
    samples = 10 if frag else 1
    cmd = [BOLTZ, "predict", ypath, "--out_dir", OUT + "/" + u + "_" + cond, "--cache", CACHE, "--accelerator", "gpu", "--devices", "1",
           "--diffusion_samples", str(samples), "--no_kernels", "--output_format", "mmcif", "--override"]
    if not frag:
        cmd.append("--write_embeddings")
    peak = [gpu_used()]
    stop = threading.Event()

    def poll():
        while not stop.is_set():
            peak[0] = max(peak[0], gpu_used())
            time.sleep(1)

    th = threading.Thread(target=poll, daemon=True)
    th.start()
    t0 = time.time()
    p = subprocess.run(cmd, capture_output=True, text=True)
    sec = time.time() - t0
    stop.set(); th.join()
    open(OUT + "/" + u + "_" + cond + ".log", "w", encoding="utf-8").write((p.stdout or "") + "\n--- stderr ---\n" + (p.stderr or ""))
    return [u, len(seq), cond, samples, round(sec, 1), peak[0], p.returncode]


if __name__ == "__main__":
    rows = []
    path = OUT + "/m3_runs.tsv"
    base = gpu_used()
    for u in sys.argv[1:]:
        for cond in ("apo", "frag"):
            r = run_one(u, cond)
            rows.append(r)
            print(r, flush=True)
            with open(path, "w", encoding="utf-8", newline="") as o:
                w = csv.writer(o, delimiter="\t")
                w.writerow(["uniprot", "length", "condition", "diffusion_samples", "seconds", "peak_gpu_mib", "returncode", "gpu_mib_before"])
                for x in rows:
                    w.writerow(x + [base])
