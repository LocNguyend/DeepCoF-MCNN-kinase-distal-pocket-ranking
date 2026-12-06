"""B2: download the mmCIF files of the entries that carry a Type3 or Allosteric ligand (human and non-human Kincore All tables).

  python -I -X utf8 b2_fetch_structures.py [cap_MB]

Writes dataset_v2/structures/<ID>.cif.gz (a NEW folder: external data, never executed or imported) and
dataset_v2/structures_manifest.tsv (id, bytes, sha256, status). Skips files already present. Stops by itself if the
running total passes cap_MB (default 400, about 2.4 x the 166 MB estimate from a 20-file HEAD sample), so a wrong
estimate cannot turn into a large download. Each file is checked: HTTP 200, gzip decompresses, text starts with 'data_'.
Sequential, 0.15 s apart, to be polite to files.rcsb.org. No key, no e-mail.
shortcut: no resume of a half-written file beyond skipping complete ones; rerun the script to retry failures.
"""
import csv, datetime, gzip, hashlib, pathlib, re, sys, time, urllib.request

HERE = pathlib.Path(__file__).resolve().parent
V2 = HERE.parent / "dataset_v2"
OUT = V2 / "structures"
OUT.mkdir(exist_ok=True)
CAP = float(sys.argv[1]) * 1e6 if len(sys.argv) > 1 else 400e6

ids = set()
for fn in ("Human_Allgroups_Allspatials_Alldihedrals_All.tab", "Nonhuman_Allgroups_Allspatials_Alldihedrals_All.tab"):
    for r in csv.DictReader(open(V2 / "kincore_tables" / fn, encoding="utf-8"), delimiter="\t", quoting=csv.QUOTE_NONE):
        if {"Type3", "Allosteric"} & set(x for x in re.split(r"[,\s]+", r["Ligand_type"].strip()) if x):
            ids.add(r["pdbchain"][:4].upper())
ids = sorted(ids)
assert len(ids) == 835, len(ids)

man = V2 / "structures_manifest.tsv"
done = {}
if man.exists():
    for r in csv.DictReader(open(man, encoding="utf-8"), delimiter="\t"):
        if r["status"] == "ok":
            done[r["id"]] = r
rows = list(done.values())
total = sum(int(r["bytes"]) for r in rows)
fails = []
for n, e in enumerate(ids, 1):
    if e in done:
        continue
    if total > CAP:
        print(f"STOP: running total {total/1e6:.0f} MB passed the cap {CAP/1e6:.0f} MB at {n - 1} of {len(ids)} entries")
        break
    status = "ok"
    for attempt in range(3):
        try:
            data = urllib.request.urlopen(urllib.request.Request(f"https://files.rcsb.org/download/{e}.cif.gz", headers={"User-Agent": "literature-scan/1.0"}), timeout=60).read()
            assert gzip.decompress(data)[:5] == b"data_", "not an mmCIF"
            (OUT / f"{e}.cif.gz").write_bytes(data)
            rows.append({"id": e, "bytes": len(data), "sha256": hashlib.sha256(data).hexdigest(), "status": "ok"})
            total += len(data)
            break
        except Exception as ex:
            status = f"fail: {ex}"
            time.sleep(2 * (attempt + 1))
    else:
        fails.append((e, status))
        rows.append({"id": e, "bytes": 0, "sha256": "", "status": status})
    if n % 100 == 0:
        print(f"{n}/{len(ids)} entries, {total/1e6:.0f} MB so far, {len(fails)} failures", flush=True)
    time.sleep(0.15)
with open(man, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=["id", "bytes", "sha256", "status"], delimiter="\t")
    w.writeheader(); w.writerows(rows)
ok = [r for r in rows if r["status"] == "ok"]
with open(HERE.parent / "sources" / "search_log.tsv", "a", encoding="utf-8") as f:
    f.write(f"{datetime.date.today().isoformat()}\trcsb-files\tB2\tmmCIF .cif.gz of the 835 entries with a Type3 or Allosteric ligand (user-approved)\t{len(ids)}\t{len(ok)} ok, {total/1e6:.0f} MB, {len(fails)} failed\n")
print(f"done: {len(ok)} ok of {len(ids)}, {total/1e6:.0f} MB, failures {fails[:10]}")
