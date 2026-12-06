"""Features of the AURKA mutants and of a re-run of the wild type, for the case study with the main model (17_mutation_pocket_test.md, sections 5e to 5h). Runs on the server.
Input : case_aurka/forms.txt, one mutation form per line in UniProt numbering ('T288A', 'K124A+T287A+T288A'), from tools/c7_aurka_mutants.py.
Items : 'O14965_WT' (the wild-type sequence, run again as a control of the whole chain) and 'O14965_<form with + replaced by _>' for every form; the sequence is the UniProt sequence of
        AURKA with the substitutions, every wild-type letter checked. The features are the same as for the 58 proteins and made by the same code:
          ESM-2 650M embedding (e0_embed.embed_sequence), group S (s_run: Boltz-2 apo, msa: empty, 1 sample, seed 2026), group G (g_features), group Q (q_run: three fragments, two conditions,
          3 samples, seed 2026, q_features.build). No label is read.
Modes : prepare   forms.txt + the wild-type sequence in dataset_v2/c1_protein_labels_typeIV58.tsv -> case_aurka/mutants.tsv and case_aurka/dataset_v2/c1_protein_labels_typeIV58.tsv
        embed     (python of esm_env, HF_HUB_OFFLINE=1)  case_aurka/experiments/features/esm2_650m/<id>.npy
        boltz     (python of boltz_venv)  apo and fragment runs, one item at a time, resumable, failures logged and not retried; then G and Q features
        check     the re-run of the wild type against the stored features of O14965
        --selftest
Output: everything under case_aurka/ ; the files of the 58 proteins are never written."""
import csv, hashlib, importlib.util, os, sys

ROOT = "C:/jupyter/Luck/ATPbinding-botlz/boltz_e0"
CASE = ROOT + "/case_aurka"
TOOLS = ROOT + "/tools"
ACC = "O14965"


def load_tool(name):
    sys.path.insert(0, TOOLS)  # q_run imports frag_contacts from its own folder
    spec = importlib.util.spec_from_file_location(name, f"{TOOLS}/{name}.py")
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


def apply_form(seq, muts):
    s = list(seq)
    for m in muts:
        wt, pos, mu = m[0], int(m[1:-1]), m[-1]
        assert s[pos - 1] == wt, (m, s[pos - 1])
        s[pos - 1] = mu
    return "".join(s)


def item_id(form): return f"{ACC}_WT" if form == "WT" else f"{ACC}_{form.replace('+', '_')}"


def read_items(case=CASE):
    return [(r["id"], r["form"], r["sequence"]) for r in csv.DictReader(open(case + "/mutants.tsv", encoding="utf-8"), delimiter="\t")]


def prepare(case=CASE, root=ROOT):
    wt = next(r["sequence"] for r in csv.DictReader(open(root + "/dataset_v2/c1_protein_labels_typeIV58.tsv", encoding="utf-8"), delimiter="\t") if r["uniprot"] == ACC)
    forms = ["WT"] + [l.strip() for l in open(case + "/forms.txt", encoding="utf-8") if l.strip()]
    assert len(set(forms)) == len(forms)
    items = [(item_id(f), f, wt if f == "WT" else apply_form(wt, f.split("+"))) for f in forms]
    os.makedirs(case + "/dataset_v2", exist_ok=True)
    with open(case + "/mutants.tsv", "w", encoding="utf-8", newline="") as o:
        w = csv.writer(o, delimiter="\t"); w.writerow(["id", "form", "sequence"]); w.writerows(items)
    with open(case + "/dataset_v2/c1_protein_labels_typeIV58.tsv", "w", encoding="utf-8", newline="") as o:
        w = csv.writer(o, delimiter="\t"); w.writerow(["uniprot", "length", "sequence"]); w.writerows((i, len(s), s) for i, _, s in items)
    print(len(items), "items; sha256 of the sequences joined by newline:", hashlib.sha256("\n".join(s for _, _, s in items).encode()).hexdigest())


def embed():
    os.environ.setdefault("HF_HUB_OFFLINE", "1")
    import numpy as np, torch
    from transformers import AutoTokenizer, EsmModel
    e0 = load_tool("e0_embed")
    name = "facebook/esm2_t33_650M_UR50D"
    tok = AutoTokenizer.from_pretrained(name)
    model = EsmModel.from_pretrained(name, add_pooling_layer=False).to("cuda").half().eval()

    def fn(sub):
        enc = tok(sub, return_tensors="pt").to("cuda")
        with torch.no_grad():
            h = model(**enc).last_hidden_state[0, 1:-1]
        assert h.shape[0] == len(sub)
        return h.float().cpu().numpy()
    out = CASE + "/experiments/features/esm2_650m"; os.makedirs(out, exist_ok=True)
    for i, _, seq in read_items():
        p = f"{out}/{i}.npy"
        if not os.path.exists(p): np.save(p, e0.embed_sequence(seq, fn).astype(np.float16))
        print(i, len(seq), flush=True)
    print("done")


def boltz():
    import numpy as np
    s_run, q_run, g_features, q_features = (load_tool(n) for n in ("s_run", "q_run", "g_features", "q_features"))
    s_run.A, s_run.FEAT = CASE + "/experiments/apo", CASE + "/experiments/features/s"
    q_run.Q = CASE + "/experiments/q"
    alias, apo = os.environ.get("CASE_EXP_ALIAS"), os.environ.get("CASE_APO_ALIAS")  # short paths (junction to case_aurka/experiments, drive for experiments/apo): the 7-substitution form overflowed the 260-character Windows path limit
    if alias: s_run.FEAT, q_run.Q = alias + "/features/s", alias + "/q"
    if apo: s_run.A = apo
    items = read_items()
    for i, _, seq in items:
        if not s_run.done(i):
            row = s_run.run_protein(i, seq, 180 * 60); s_run.append_qc(row)
            print(i, "apo", row[2], "seconds", row[3], flush=True)
        rows = q_run.run_protein(i, seq, 360 * 60)
        if rows:
            q_run.append_qc(rows)
            print(i, "fragments", "ok" if all(r[5] == "ok" for r in rows) else "FAILED " + rows[0][5], "seconds", rows[0][10], flush=True)
    g_features.main(CASE, [i for i, _, _ in items])
    out = CASE + "/experiments/features/q"; os.makedirs(out, exist_ok=True)
    status = q_features.latest_ok(q_run.Q + "/q_qc.tsv")
    for i, _, seq in items:
        bad = [k for k in (f"{i}_{f}_{c}" for f in q_features.FRAGS for c in q_features.CONDS) if status.get(k) != "ok"]
        assert not bad, f"latest QC row is not ok for {bad}"
        np.save(f"{out}/{i}.npy", q_features.build(i, len(seq), q_run.Q + "/contacts"))
    print("done")


def check():
    import numpy as np
    i = f"{ACC}_WT"
    pairs = [("esm2", f"{CASE}/experiments/features/esm2_650m/{i}.npy", f"{ROOT}/experiments/features/esm2_650m/{ACC}.npy"),
             ("g", f"{CASE}/experiments/features/g/{i}.npy", f"{ROOT}/experiments/features/g/{ACC}.npy"),
             ("q", f"{CASE}/experiments/features/q/{i}.npy", f"{ROOT}/experiments/features/q/{ACC}.npy")]
    for n, a, b in pairs:
        x, y = np.load(a).astype(np.float32), np.load(b).astype(np.float32)
        print(f"{n}: shape {x.shape}, max abs difference {np.abs(x - y).max():.6g}, max abs value {np.abs(y).max():.4g}")
    a, b = np.load(f"{CASE}/experiments/features/s/{i}.npz"), np.load(f"{ROOT}/experiments/features/s/{ACC}.npz")
    for k in ("s", "zeta"):
        print(f"{k}: shape {a[k].shape}, max abs difference {np.abs(a[k] - b[k]).max():.6g}, max abs value {np.abs(b[k]).max():.4g}")


def selftest():
    assert item_id("WT") == "O14965_WT" and item_id("K124A+T287A") == "O14965_K124A_T287A"
    assert apply_form("ABCDE", ["B2X", "D4Y"]) == "AXCYE"
    try:
        apply_form("ABCDE", ["C2X"]); raise SystemExit("a wrong wild-type letter must fail")
    except AssertionError:
        pass
    print("selftest ok")


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    {"--selftest": selftest, "prepare": prepare, "embed": embed, "boltz": boltz, "check": check}.get(mode, lambda: sys.exit(__doc__))()
