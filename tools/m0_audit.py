"""M0: release-date and leakage-strata audit of the test chains against a co-folding training cutoff.

  python -I -X utf8 m0_audit.py <cutoff YYYY-MM-DD> [out_dir]

Reads release dates from the RCSB mmCIF headers already on disk (data/raw/rcsb_headers, first revision
= initial release) and the labelled dataset (datasets/phase3_clusterB_alphac). Zero network calls.

Strata per (chain, class) pair, for the val and test splits (cluster-held-out proteins):
  T0  the chain's own entry was released on or before the cutoff (inside the co-folding model's PDB universe)
  T1  entry after the cutoff, but another entry of the same protein with the same class label is on or before it
  T2  entry after the cutoff, protein seen before it, but not with this class
  T3  entry after the cutoff and no earlier entry of the protein in OUR data
shortcut: "seen" is judged from our dataset only (a subset of the PDB), so T2 and T3 are upper bounds on
truly unseen; a PDB-wide check (UniProt accession -> RCSB search) would tighten them.
"""
import csv, json, pathlib, re, sys, collections

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]                       # kinase-project
CUT = sys.argv[1]                            # ISO dates compare as strings
OUT = pathlib.Path(sys.argv[2]) if len(sys.argv) > 2 else HERE.parent / "m0"
OUT.mkdir(exist_ok=True)
DATA = ROOT / "datasets" / "phase3_clusterB_alphac" / "phase3_dataset.jsonl"
HDR = ROOT / "data" / "raw" / "rcsb_headers"
FIRST_REV = re.compile(r"^1\s+'Structure model'\s+\d+\s+\d+\s+(\d{4}-\d{2}-\d{2})", re.M)


KV_REV = re.compile(r"^_pdbx_audit_revision_history\.revision_date\s+(\d{4}-\d{2}-\d{2})", re.M)  # entries with one revision


def release(pdb):
    t = (HDR / f"{pdb}.cif").read_text(encoding="utf-8", errors="replace")
    m = FIRST_REV.search(t) or KV_REV.search(t)
    return m.group(1) if m else None


rows = [json.loads(l) for l in open(DATA, encoding="utf-8")]
rel = {p: release(p) for p in {r["pdb_id"] for r in rows}}
missing = [p for p, d in rel.items() if d is None]
assert not missing, f"no release date parsed for {len(missing)} entries, e.g. {missing[:5]}"

first_prot, first_cls = {}, {}
for r in rows:                                # earliest release per protein and per (protein, class), all splits
    d = rel[r["pdb_id"]]
    first_prot[r["uniprot"]] = min(d, first_prot.get(r["uniprot"], d))
    for c in r["labelled_classes"]:
        k = (r["uniprot"], c)
        first_cls[k] = min(d, first_cls.get(k, d))


def stratum(r, c):
    d = rel[r["pdb_id"]]
    if d <= CUT:
        return "T0"
    # earliest entry of this protein/class that is not this one cannot be later than d, so use <= CUT directly
    if first_cls[(r["uniprot"], c)] <= CUT:
        return "T1"
    return "T2" if first_prot[r["uniprot"]] <= CUT else "T3"


pairs = [(r["split"], c, r["id"], r["uniprot"], rel[r["pdb_id"]], stratum(r, c))
         for r in rows if r["split"] in ("val", "test") for c in r["labelled_classes"]]
with open(OUT / f"pairs_{CUT}.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f); w.writerow(["split", "class", "chain", "uniprot", "release", "stratum"]); w.writerows(pairs)

lines = [f"M0 cutoff {CUT}: val and test (chain, class) pairs by stratum; counts of pairs / chains / proteins"]
for split in ("val", "test", "val+test"):
    sel = [p for p in pairs if split == "val+test" or p[0] == split]
    cnt = collections.Counter(p[5] for p in sel)
    lines.append(f"\n[{split}] pairs {len(sel)}, chains {len({p[2] for p in sel})}, proteins {len({p[3] for p in sel})}")
    for s in ("T0", "T1", "T2", "T3"):
        ch = {p[2] for p in sel if p[5] == s}; pr = {p[3] for p in sel if p[5] == s}
        lines.append(f"  {s}: pairs {cnt[s]:5d}  chains {len(ch):5d}  proteins {len(pr):4d}")
    lines.append("  by class (pairs T0/T1/T2/T3):")
    for c in sorted({p[1] for p in sel}):
        k = collections.Counter(p[5] for p in sel if p[1] == c)
        lines.append(f"    {c:16s} {k['T0']:5d} {k['T1']:5d} {k['T2']:5d} {k['T3']:5d}")
yr = collections.Counter((r["split"], rel[r["pdb_id"]][:4]) for r in rows if r["split"] in ("val", "test"))
lines.append("\nrelease year of val/test entries (chains): " + ", ".join(f"{s}-{y}:{n}" for (s, y), n in sorted(yr.items())))
lines.append(f"latest release in the dataset: {max(rel.values())}; entries parsed: {len(rel)}")
lines.append(f"\nall splits: chains / proteins per class, and those whose entry was released after {CUT}")
for c in sorted({c for r in rows for c in r["labelled_classes"]}):
    allc = [r for r in rows if c in r["labelled_classes"]]
    post = [r for r in allc if rel[r["pdb_id"]] > CUT]
    bys = collections.Counter(r["split"] for r in post)
    tp = {r["uniprot"] for r in allc if r["split"] == "test"}
    lines.append(f"  {c:16s} all: chains {len(allc):5d} proteins {len({r['uniprot'] for r in allc}):3d} (test proteins {len(tp):2d}) | "
                 f"after cutoff: chains {len(post):3d} (train {bys['train']}, val {bys['val']}, test {bys['test']}) "
                 f"entries {len({r['pdb_id'] for r in post}):3d} proteins {len({r['uniprot'] for r in post}):3d}")
(OUT / f"summary_{CUT}.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
print("\n".join(lines))
