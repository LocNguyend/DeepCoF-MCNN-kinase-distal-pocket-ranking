"""B1: list protein-kinase entries of the PDB with release dates (metadata only, RCSB public APIs).

  python -I -X utf8 b1_universe.py count   # counts of the two kinase definitions by release window
  python -I -X utf8 b1_universe.py list    # entry ids of the union, then release date and UniProt per entry (GraphQL batches)

Kinase definitions (both need at least one non-polymer entity in the entry):
  EC   polymer entity in EC lineage 2.7.10, 2.7.11 or 2.7.12
  PFAM polymer entity annotated with Pfam PF00069 (Pkinase) or PF07714 (PK_Tyr_Ser-Thr); catches kinases without an EC number
Windows follow the decisions of 05_dataset_v2_and_folding.md section 9: Boltz-2 cutoff 2023-06-01; old training end 2024-04-03.
Each call is logged in ../sources/search_log.tsv. No key, no e-mail.
shortcut: first-page counts and ids only; ligand identity (ion or drug) is NOT filtered here, that is step B3.
"""
import datetime, json, pathlib, sys, time, urllib.request

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE.parent / "dataset_v2"
OUT.mkdir(exist_ok=True)
SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
GQL = "https://data.rcsb.org/graphql"
CUT1, CUT2 = "2023-06-01", "2024-04-03"
TODAY = datetime.date.today().isoformat()
UA = {"Content-Type": "application/json", "User-Agent": "literature-scan/1.0"}


def post(url, body, tries=3):
    for i in range(tries):
        try:
            req = urllib.request.Request(url, data=json.dumps(body).encode(), headers=UA)
            with urllib.request.urlopen(req, timeout=90) as r:
                return json.load(r)
        except Exception as e:
            err = e
            time.sleep(2 * (i + 1))
    raise RuntimeError(f"{url}: {err}")


def log(qid, query, hits, got):
    with open(HERE.parent / "sources" / "search_log.tsv", "a", encoding="utf-8") as f:
        f.write(f"{TODAY}\trcsb\t{qid}\t{query}\t{hits}\t{got}\n")


def term(attr, op, val):
    return {"type": "terminal", "service": "text", "parameters": {"attribute": attr, "operator": op, "value": val}}


KIN = {
    "EC": term("rcsb_polymer_entity.rcsb_ec_lineage.id", "in", ["2.7.10", "2.7.11", "2.7.12"]),
    "PFAM": term("rcsb_polymer_entity_annotation.annotation_id", "in", ["PF00069", "PF07714"]),
}
KIN["UNION"] = {"type": "group", "logical_operator": "or", "nodes": [KIN["EC"], KIN["PFAM"]]}
LIG = term("rcsb_entry_info.nonpolymer_entity_count", "greater", 0)
REL = "rcsb_accession_info.initial_release_date"


def query(kin, lo=None, hi=None, rows=None, start=0):
    nodes = [KIN[kin], LIG]
    if lo:
        nodes.append(term(REL, "greater", lo + "T00:00:00Z"))
    if hi:
        nodes.append(term(REL, "less_or_equal", hi + "T23:59:59Z"))
    q = {"query": {"type": "group", "logical_operator": "and", "nodes": nodes}, "return_type": "entry"}
    q["request_options"] = {"return_counts": True} if rows is None else {"paginate": {"start": start, "rows": rows}, "sort": [{"sort_by": REL, "direction": "asc"}]}
    return q


def count():
    wins = [("all", None, None), (f"<= {CUT1}", None, CUT1), (f"{CUT1} to {CUT2}", CUT1, CUT2), (f"> {CUT2}", CUT2, None)]
    rows = []
    for kin in ("EC", "PFAM", "UNION"):
        line = [kin]
        for name, lo, hi in wins:
            n = post(SEARCH, query(kin, lo, hi))["total_count"]
            log(f"B1-{kin}", f"{kin} window {name}", n, "count only")
            line.append(n)
            time.sleep(0.3)
        rows.append(line)
    hdr = ["definition"] + [w[0] for w in wins]
    text = "\t".join(hdr) + "\n" + "\n".join("\t".join(map(str, r)) for r in rows)
    (OUT / f"b1_counts_{TODAY}.tsv").write_text(text + "\n", encoding="utf-8")
    print(text)


def listing():
    ids = []
    start = 0
    total = post(SEARCH, query("UNION"))["total_count"]
    assert total <= 40000, f"universe of {total} entries is larger than planned; stop and re-plan"
    while start < total:
        r = post(SEARCH, query("UNION", rows=10000, start=start))
        got = [h["identifier"] for h in r.get("result_set", [])]
        if not got:
            break
        ids += got
        start += len(got)
        time.sleep(0.5)
    log("B1-LIST", "UNION ids", total, len(ids))
    assert len(ids) == total, f"retrieved {len(ids)} of {total}"
    gq = "query($ids:[String!]!){entries(entry_ids:$ids){rcsb_id rcsb_accession_info{initial_release_date} rcsb_entry_info{nonpolymer_entity_count} polymer_entities{rcsb_polymer_entity_container_identifiers{uniprot_ids} rcsb_polymer_entity_annotation{annotation_id}}}}"
    out = []
    for i in range(0, len(ids), 400):
        r = post(GQL, {"query": gq, "variables": {"ids": ids[i:i + 400]}})
        for e in r["data"]["entries"]:
            up = sorted({u for p in e["polymer_entities"] or [] for u in (p["rcsb_polymer_entity_container_identifiers"].get("uniprot_ids") or [])})
            out.append((e["rcsb_id"], e["rcsb_accession_info"]["initial_release_date"][:10], e["rcsb_entry_info"]["nonpolymer_entity_count"], ";".join(up)))
        log("B1-GQL", f"entries {i}-{i + 400}", len(ids), len(r["data"]["entries"]))
        time.sleep(0.5)
    assert len(out) == len(ids), f"GraphQL returned {len(out)} of {len(ids)}"
    p = OUT / f"b1_kinase_entries_{TODAY}.tsv"
    p.write_text("pdb_id\trelease_date\tnonpolymer_entities\tuniprot_ids\n" + "\n".join("\t".join(map(str, r)) for r in out) + "\n", encoding="utf-8")
    print(f"wrote {len(out)} entries to {p}")


if __name__ == "__main__":
    {"count": count, "list": listing}[sys.argv[1]]()
