"""External model 1: the fine-tuned ESM2-650M of Riedlova et al. (code github.com/skrhakv/LBS-pLM, weights LBS-pLM-model.pt), run AS IT IS on the 58 proteins; no training here. Runs on the server (esm_env).
Input : full UniProt sequences of dataset_v2/c1_protein_labels_typeIV58.tsv (columns uniprot, sequence).
Output: experiments/pred/ext_LBS-pLM.tsv (uniprot, position, score = sigmoid of the classifier logit), the same format as the other prediction files, so tools/e1_score_typeIV58.py scores it.
Model class and call follow predict.ipynb of the repository (MAX_LENGTH 1024, dropout 0.25, one output). A sequence longer than 1022 residues is read in windows of 1022 residues with a stride of 511 and the score of a residue
is the mean over the windows that cover it (the same rule as for the ESM-2 embedding of this study); the repository does not say what to do with longer chains (they would be cut at 1022).
Safety: the weights are a pickled Python object, so they are loaded with a restricted unpickler that accepts only torch, transformers, tokenizers, numpy, collections and the class FinetuneESM defined here, and a few builtin types;
anything else stops the run with the name of the global it asked for.
Run: python -I -X utf8 tools/ext_lbsplm_predict.py [--only P24941,...] [--selftest]"""
import argparse, builtins, csv, os, pickle, sys, types

import numpy as np
import torch
import torch.nn as nn
from transformers import AutoTokenizer, EsmModel

ROOT = "C:/jupyter/Luck/ATPbinding-botlz/boltz_e0"
MODEL = ROOT + "/external/LBS-pLM-model.pt"
LABELS = ROOT + "/dataset_v2/c1_protein_labels_typeIV58.tsv"
OUT = ROOT + "/experiments/pred/ext_LBS-pLM.tsv"
NAME, MAXLEN, DROPOUT, WIN, STRIDE = "facebook/esm2_t33_650M_UR50D", 1024, 0.25, 1022, 511
UTILS_CLASSES = {"FinetunedEsmModelWithCnn", "MultitaskFinetunedEsmModelWithCnn", "MultitaskFinetunedEsmModel", "FinetunedEsmModel"}
SAFE = {"set", "frozenset", "dict", "list", "tuple", "int", "float", "bool", "complex", "slice", "range", "bytearray", "object", "str", "bytes"}


class FinetuneESM(nn.Module):  # the class of predict.ipynb; the pickled model refers to it by name
    def __init__(self, esm_model: str) -> None:
        super().__init__()
        self.llm = EsmModel.from_pretrained(esm_model)
        self.dropout = nn.Dropout(DROPOUT)
        self.classifier = nn.Linear(self.llm.config.hidden_size, 1)
        self.plDDT_regressor = nn.Linear(self.llm.config.hidden_size, 1)
        self.distance_regressor = nn.Linear(self.llm.config.hidden_size, 1)

    def forward(self, batch):
        h = self.llm(input_ids=batch["input_ids"], attention_mask=batch["attention_mask"]).last_hidden_state
        return self.classifier(h), self.plDDT_regressor(h), self.distance_regressor(h)


class RestrictedUnpickler(pickle.Unpickler):
    def find_class(self, module, name):
        if module in ("builtins", "__builtin__"):
            if name in SAFE:
                return getattr(builtins, name)
            raise pickle.UnpicklingError(f"refused {module}.{name}")
        if module.split(".")[0] in ("torch", "transformers", "tokenizers", "numpy", "collections") or (module == "__main__" and name == "FinetuneESM") or (module == "finetuning_utils" and name in UTILS_CLASSES):
            return super().find_class(module, name)
        raise pickle.UnpicklingError(f"refused {module}.{name}")


def load_utils():
    """The pickled model refers to a class of finetuning_utils.py (cryptic-finetuning repository, saved in external/). Make that module from its constants and its four nn.Module classes (reviewed: no file, network or process call),
    without its imports of datasets and sklearn, which the classes do not use."""
    src = open(ROOT + "/external/finetuning_utils.py", encoding="utf-8").read().split("def process_sequence_dataset")[0]
    src = chr(10).join(l for l in src.splitlines() if not l.startswith(("from datasets", "from sklearn")))
    m = types.ModuleType("finetuning_utils")
    exec(compile(src, "finetuning_utils.py", "exec"), m.__dict__)
    sys.modules["finetuning_utils"] = m


def restricted_module():
    m = types.ModuleType("restricted_pickle")
    m.Unpickler, m.UnpicklingError, m.load = RestrictedUnpickler, pickle.UnpicklingError, pickle.load
    return m


def windows(n):
    if n <= WIN:
        return [(0, n)]
    starts = list(range(0, n - WIN + 1, STRIDE))
    if starts[-1] + WIN < n:
        starts.append(n - WIN)
    return [(s, s + WIN) for s in starts]


@torch.no_grad()
def score(model, tok, seq, dev):
    tot, cnt = np.zeros(len(seq)), np.zeros(len(seq))
    for a, b in windows(len(seq)):
        t = tok(seq[a:b], max_length=MAXLEN, padding="max_length", truncation=True)
        t = {k: torch.tensor([v]).to(dev) for k, v in t.items()}
        out = model(t)
        out = out[0] if isinstance(out, tuple) else out
        keep = (t["attention_mask"] == 1).flatten()
        p = torch.sigmoid(out.flatten()[keep][1:-1]).cpu().numpy()
        assert len(p) == b - a, (len(p), b - a)
        tot[a:b] += p; cnt[a:b] += 1
    return tot / cnt


def selftest():
    assert windows(300) == [(0, 300)] and windows(1022) == [(0, 1022)]
    w = windows(1132)
    assert w[0] == (0, 1022) and w[-1][1] == 1132 and all(b - a == 1022 for a, b in w) and {i for a, b in w for i in range(a, b)} == set(range(1132)), w
    try:
        class Evil: pass
        import io
        buf = io.BytesIO(pickle.dumps(types.SimpleNamespace))  # a global outside the allowed modules
        RestrictedUnpickler(buf).load(); raise SystemExit("the restricted unpickler accepted a foreign global")
    except pickle.UnpicklingError:
        pass
    print("ext_lbsplm_predict selftest ok")


def main(only):
    seqs = {r["uniprot"]: r["sequence"] for r in csv.DictReader(open(LABELS, encoding="utf-8"), delimiter="\t")}
    if only:
        seqs = {u: seqs[u] for u in only}
    dev = "cuda" if torch.cuda.is_available() else "cpu"
    sys.modules["__main__"].FinetuneESM = FinetuneESM
    load_utils()
    model = torch.load(MODEL, map_location=dev, weights_only=False, pickle_module=restricted_module()).eval()
    tok = AutoTokenizer.from_pretrained(NAME)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT if not only else OUT.replace(".tsv", "_only.tsv"), "w", encoding="utf-8", newline="") as o:
        w = csv.writer(o, delimiter="\t"); w.writerow(["uniprot", "position", "score"])
        for u, s in seqs.items():
            p = score(model, tok, s, dev)
            for i, v in enumerate(p, 1):
                w.writerow([u, i, f"{v:.6f}"])
            print(u, len(s), "min %.3f max %.3f" % (p.min(), p.max()), flush=True)
    print("written", OUT)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--only", default=""); ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    selftest() if a.selftest else main([x for x in a.only.split(",") if x])
