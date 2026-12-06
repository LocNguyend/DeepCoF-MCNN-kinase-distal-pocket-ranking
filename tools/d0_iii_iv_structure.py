"""D0: how Type III and Type IV (ALLO) labels are spread over proteins, kinase groups and time, in the OLD dataset.

  python -I -X utf8 d0_iii_iv_structure.py <cutoff YYYY-MM-DD>

Used only to plan the new dataset (the old one is not an input of the new topic). Zero network calls.
Kinase group comes from the KinCoRe Excel files (column Group); release date from the RCSB headers on disk.
shortcut: the old data stop at 2024-04-03 and cover only what KinCoRe collected, so every count is a floor.
"""
import collections, json, pathlib, re, sys, zipfile

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CUT = sys.argv[1]
OUT = HERE.parent / "m0"
FIRST = re.compile(r"^1\s+'Structure model'\s+\d+\s+\d+\s+(\d{4}-\d{2}-\d{2})", re.M)
KV = re.compile(r"^_pdbx_audit_revision_history\.revision_date\s+(\d{4}-\d{2}-\d{2})", re.M)
XL = ROOT / "data/raw/riedlova_zenodo_18226590/extracted/plm-vs-p2rank-kinases/data/KinCoRe/x/KinCoRe"
FILES = {"Kinase_Type_III": "Kinase_Type_III/Kinase_Ligands_Type III.xlsx",
         "Kinase_Type_ALLO": "Kinase_Type_ALLO/Allostreric Kinase LIgands Only.xlsx"}


def rel(pdb):
    t = (ROOT / "data/raw/rcsb_headers" / f"{pdb}.cif").read_text(encoding="utf-8", errors="replace")
    return (FIRST.search(t) or KV.search(t)).group(1)


def group_by_uniprot(path):
    z = zipfile.ZipFile(path)
    ss = [re.sub(r"<[^>]+>", "", x) for x in re.findall(r"<si>(.*?)</si>", z.read("xl/sharedStrings.xml").decode("utf-8", "replace"), flags=re.S)]
    out = {}
    for row in re.findall(r"<row[^>]*>(.*?)</row>", z.read("xl/worksheets/sheet1.xml").decode("utf-8", "replace"), flags=re.S)[1:]:
        cells = {}
        for col, t, v in re.findall(r'<c r="([A-Z]+)\d+"[^>]*?(?: t="(\w+)")?[^>]*>(?:<v>(.*?)</v>)?', row):
            cells[col] = ss[int(v)] if t == "s" and v else v
        out[cells.get("D")] = cells.get("B")          # D = UniprotID, B = Group
    return out


grp = {}
for f in FILES.values():
    grp.update(group_by_uniprot(XL / f))
rows = [json.loads(l) for l in open(ROOT / "datasets/phase3_clusterB_alphac/phase3_dataset.jsonl", encoding="utf-8")]
date = {p: rel(p) for p in {r["pdb_id"] for r in rows}}
L = [f"D0 old-dataset structure of Type III and IV labels; cutoff {CUT}"]
for cls in FILES:
    rs = [r for r in rows if cls in r["labelled_classes"]]
    prot = collections.Counter(r["uniprot"] for r in rs)
    ent = {r["pdb_id"] for r in rs}
    pre = {r["uniprot"] for r in rs if date[r["pdb_id"]] <= CUT}
    post = {r["uniprot"] for r in rs if date[r["pdb_id"]] > CUT}
    L.append(f"\n[{cls}] chains {len(rs)}, entries {len(ent)}, proteins {len(prot)}")
    top = prot.most_common(5)
    L.append("  top proteins by chains: " + ", ".join(f"{p} {n}" for p, n in top) + f"  (top5 share {sum(n for _, n in top) / len(rs):.2f})")
    L.append(f"  proteins with entries on or before cutoff {len(pre)}; after cutoff {len(post)}; "
             f"after-cutoff proteins that also have an earlier entry (known protein, new structure) {len(post & pre)}; "
             f"after-cutoff proteins with no earlier entry (new protein) {len(post - pre)}")
    g = collections.defaultdict(set)
    for p in prot:
        g[grp.get(p, "?")].add(p)
    L.append("  proteins by kinase group: " + ", ".join(f"{k} {len(v)}" for k, v in sorted(g.items(), key=lambda kv: -len(kv[1]))))
    gc = collections.Counter(grp.get(r["uniprot"], "?") for r in rs)
    L.append("  chains by kinase group:   " + ", ".join(f"{k} {n}" for k, n in gc.most_common()))
(OUT / f"d0_summary_{CUT}.txt").write_text("\n".join(L) + "\n", encoding="utf-8")
print("\n".join(L))
