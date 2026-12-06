"""Scores LBS-pLM, P2Rank, the six models of the project (three seeds) and random scores on the proteins of the 58 that are in none of the lists of the LBS-pLM repository
(data/filtered-LIGYSIS/train.txt, validation.txt, data/unfiltered-LIGYSIS/train.txt; match by UniProt accession, the first field of a line). A protein of the 58 that has a close relative in a list is NOT removed:
only the accession is compared, so the subset is a lower bound of the overlap. Same measures and same functions as tools/e1_score_typeIV58.py (macro AUPR over clusters and over proteins, micro AUPR, AUROC; no fold columns,
because a subset can leave a fold empty). Random level: mean of 200 draws, seed 2026, on the subset. Nothing is trained.
Run on the server: python -I -X utf8 tools/ext_lbsplm_clean_subset.py [--selftest]  -> experiments/results/ext_lbsplm_clean_subset_<date>.md"""
import datetime, importlib.util, os, random, statistics, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))
spec = importlib.util.spec_from_file_location("e1", os.path.join(HERE, "e1_score_typeIV58.py")); e1 = importlib.util.module_from_spec(spec); spec.loader.exec_module(e1)
rm = e1.rm
PRED = ROOT + "/experiments/pred"
LISTS = {"filtered train": "filtered-LIGYSIS/train.txt", "filtered validation": "filtered-LIGYSIS/validation.txt", "unfiltered train": "unfiltered-LIGYSIS/train.txt"}
OWN = [("ESM2+MLP", "ESM2-MLP-p0.3"), ("ESM2+MCNN", "ESM2-MCNN-p0.3"), ("ESM2+Pairformer+MCNN", "ESM2-MCNN+S-p0.3"),
       ("ESM2+Geometry+MCNN", "ESM2-MCNN+G-p0.3"), ("ESM2+Probe+MCNN", "ESM2-MCNN+Q-p0.3"), ("DeepCoF-MCNN", "ESM2-MCNN+SGQ-p0.3")]
COLS = e1.COLUMNS[:4]


def accessions(path):
    return {l.split(";", 1)[0] for l in open(path, encoding="utf-8") if ";" in l}


def measures(ids, label, pred, cluster):
    return list(rm.metrics(ids, label, pred, cluster))


def subset_ids(label):
    lists = {k: accessions(ROOT + "/external/LBS-pLM/data/" + v) for k, v in LISTS.items()}
    inn = {k: sorted(u for u in label if u in s) for k, s in lists.items()}
    union = set().union(*inn.values())
    return sorted(u for u in label if u not in union), inn, union


def selftest():
    length, label, cluster, fold = e1.load()
    ids = sorted(label)[:10]
    perfect = {u: [1.0 if i + 1 in label[u] else 0.0 for i in range(n)] for u, n in length.items()}
    got = measures(ids, label, perfect, cluster)
    assert all(abs(v - 1) < 1e-12 for v in got), got
    print("ext_lbsplm_clean_subset selftest ok")


def main():
    length, label, cluster, fold = e1.load()
    ids, inn, union = subset_ids(label)
    n_res, n_pos = sum(length[u] for u in ids), sum(len(label[u]) for u in ids)
    L = [f"LBS-pLM and the other models on the proteins of the 58 that are in none of the lists of the LBS-pLM repository ({datetime.date.today().isoformat()}, tools/ext_lbsplm_clean_subset.py)", "",
         "Overlap by UniProt accession (first field of a line) with the lists: " + "; ".join(f"{k}: {len(v)}" for k, v in inn.items()) + f"; union {len(union)} of 58; subset {len(ids)} proteins.",
         "A relative of a listed protein (a paralog, another kinase of the same family) is not removed, so the subset is a lower bound of the overlap.",
         f"Subset: {len(ids)} proteins in {len({cluster[u] for u in ids})} clusters, {n_res} residues, {n_pos} positives (rate {n_pos / n_res:.4f}); folds {sorted({fold[u] for u in ids})}.",
         "Proteins: " + ", ".join(f"{u} (fold {fold[u]}, {length[u]} residues, {len(label[u])} positives)" for u in ids), ""]
    head = "| model | runs | " + " | ".join(COLS) + " |"
    L += [head, "|" + "---|" * (2 + len(COLS))]
    for name, stem in OWN:
        runs = []
        for seed in (2026, 2027, 2028):
            pred = rm.load_pred(f"{PRED}/{stem}" + ("" if seed == 2026 else f"-s{seed}") + ".tsv", length)
            runs.append(measures(ids, label, pred, cluster))
        L.append(f"| {name} | 3 seeds | " + " | ".join(f"{statistics.mean(r[i] for r in runs):.4f} ± {statistics.stdev(r[i] for r in runs):.4f}" for i in range(len(COLS))) + " |")
    for name, stem in (("LBS-pLM (published)", "ext_LBS-pLM"), ("P2Rank (published, probability)", "ext_P2Rank")):
        pred = rm.load_pred(f"{PRED}/{stem}.tsv", length)
        L.append(f"| {name} | 1 | " + " | ".join(f"{v:.4f}" for v in measures(ids, label, pred, cluster)) + " |")
    rng = random.Random(e1.SEED); tot = [0.0] * len(COLS)
    for _ in range(e1.DRAWS):
        pred = {u: [rng.random() for _ in range(length[u])] for u in ids}
        tot = [t + v for t, v in zip(tot, measures(ids, label, pred, cluster))]
    L.append(f"| random scores | {e1.DRAWS} draws | " + " | ".join(f"{t / e1.DRAWS:.4f}" for t in tot) + " |")
    L += ["", "Own models are out of fold. The subset is small, so the scores move with a few proteins; no interval and no test."]
    text = "\n".join(L) + "\n"
    out = os.path.join(ROOT, "experiments", "results"); os.makedirs(out, exist_ok=True)
    open(os.path.join(out, f"ext_lbsplm_clean_subset_{datetime.date.today().isoformat()}.md"), "w", encoding="utf-8").write(text)
    print(text)


if __name__ == "__main__":
    selftest() if sys.argv[1:] == ["--selftest"] else main()
