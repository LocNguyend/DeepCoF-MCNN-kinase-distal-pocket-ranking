"""C3: remove from train every protein that is similar to a test protein (no leakage between train and test), from a table of pairwise hits.

  python -I -X utf8 c3_remove_similar.py <hits.tsv> <label>

hits.tsv: tab-separated, no header, columns  query  target  fident  alnlen  qcov  tcov  (the MMseqs2 easy-search output with
--format-output query,target,fident,alnlen,qcov,tcov; a file made by the own aligner of b5_clusters.py has the same columns and is only a stand-in).
Roles (decision rows 11, 12 of 05 and the user's message of 2026-11-24): test = every protein with positives after the Boltz-2 cutoff 2023-06-01
(the date only matches the Boltz-2 training cutoff); train pool = every protein with positives up to the cutoff; a train-pool protein is REMOVED when it is
the same protein as a test protein or has a hit to any test protein that passes the similarity rule; validation = about 20% of what is left, a seed-2026
draw of single proteins (all of them already dissimilar to every test protein; validation proteins may still have relatives in train).
Two similarity rules, four identity thresholds each:
  domain  identity at least T over at least 150 aligned columns (the kinase domain is shared)
  full    identity at least T and at least 0.8 of BOTH sequences aligned (the rule of decision 8 of 05)
Prints the table of how many train proteins remain per rule and threshold and writes one split file per setting,
dataset_v2/c3_split_<label>_<rule><T*100>.tsv (the choice of setting is the user's), plus dataset_v2/c3_summary_<label>.txt.
shortcut: no clustering of train and validation among themselves; one validation seed. A hits file that was cut at identity 0.30 (as the MMseqs2
file of 2026-11-24 was, rows with a test protein only) is enough for thresholds from 0.30 up, not for lower ones.
"""
import collections, csv, datetime, pathlib, random, statistics, sys

HERE = pathlib.Path(__file__).resolve().parent
V2 = HERE.parent / "dataset_v2"
csv.field_size_limit(10 ** 9)
HITS, LABEL = pathlib.Path(sys.argv[1]), sys.argv[2]
SEED, VAL_FRACTION = 2026, 0.20

R = list(csv.DictReader(open(V2 / "c1_protein_labels.tsv", encoding="utf-8"), delimiter="\t"))
info = {r["uniprot"]: r for r in R}
test = {u for u in info if int(info[u]["n_pos_post"]) > 0}
pool = {u for u in info if int(info[u]["n_pos_pre"]) > 0}
hits = collections.defaultdict(list)                       # unordered pair -> [(fident, alnlen, qcov, tcov)]
for ln in open(HITS, encoding="utf-8"):
    q, t, fid, aln, qc, tc = ln.rstrip("\n").split("\t")[:6]
    if q != t and q in info and t in info:
        hits[frozenset((q, t))].append((float(fid), int(float(aln)), float(qc), float(tc)))


def similar(a, b, rule, T):
    for fid, aln, qc, tc in hits.get(frozenset((a, b)), []):
        if fid >= T and (aln >= 150 if rule == "domain" else (qc >= 0.8 and tc >= 0.8)):
            return True
    return False


def removal(rule, T):
    why = {}
    for s in sorted(pool):
        if s in test:
            why[s] = "same protein as a test protein"
            continue
        for t in sorted(test):
            if similar(s, t, rule, T):
                why[s] = f"similar to test protein {info[t]['gene']} ({t})"
                break
    return why



L = [f"C3 remove train proteins similar to a test protein; hits: {HITS.name} ({LABEL}); {datetime.date.today().isoformat()}",
     f"proteins {len(info)}; test {len(test)} ({sum(int(info[u]['n_pos_post']) for u in test)} positive residues); train pool {len(pool)}; pairs with a hit {len(hits)}",
     f"{'rule':7s} {'T':>5s} {'removed':>8s} {'train':>6s} {'val':>4s} {'train pos':>10s} {'val pos':>8s} {'test proteins with a relative in the pool (before removal)':>60s}"]
for rule in ("domain", "full"):
    for T in (0.30, 0.40, 0.50):
        why = removal(rule, T)
        kept = pool - set(why)
        rest = sorted(kept)
        random.Random(SEED).shuffle(rest)
        val = set(rest[:round(VAL_FRACTION * len(rest))])
        train = kept - val
        assert not (train & test) and not (val & test)
        leaky = sum(1 for t in test if any(similar(t, s, rule, T) for s in pool if s != t))
        L.append(f"{rule:7s} {T:5.2f} {len(why):8d} {len(train):6d} {len(val):4d} {sum(int(info[u]['n_pos_pre']) for u in train):10d} "
                 f"{sum(int(info[u]['n_pos_pre']) for u in val):8d} {leaky:60d}")
        with open(V2 / f"c3_split_{LABEL}_{rule}{round(T * 100)}.tsv", "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f, delimiter="	"); w.writerow(["uniprot", "gene", "length", "tier", "role", "n_pos_pre", "n_pos_post", "removed_from_train_because"])
            for u in sorted(info):
                role = "test" if u in test else "train" if u in train else "validation" if u in val else "not used"
                w.writerow([u, info[u]["gene"], info[u]["length"], info[u]["tier"], role, info[u]["n_pos_pre"], info[u]["n_pos_post"], why.get(u, "")])
L.append("test tiers: " + str(dict(collections.Counter(info[u]["tier"] for u in test))) + "; 18 proteins that are in both windows are always removed from train (same protein)")
txt = "\n".join(L)
(V2 / f"c3_summary_{LABEL}.txt").write_text(txt + "\n", encoding="utf-8")
print(txt)
