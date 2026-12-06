"""B9: tai toan bo entry PDB cua mot hoac nhieu UniProt accession, de co du cac
DANG DOT BIEN cua cung mot kinase (phep thu "tui allosteric co doi khi khe ATP
dot bien khong", 2026-11-26).

  python -I -X utf8 b9_fetch_by_uniprot.py P00519[,Q02750,...] [cap_MB]

Khac B2: B2 lay entry tu bang Kincore (835 entry, moi entry co ligand Type3 hoac
Allosteric). B9 lay MOI entry cua mot protein, ke ca entry khong co ligand nao,
vi phep thu can cac dang dot bien chu khong can ligand.

Ghi vao dataset_v2/structures_mut/<ID>.cif.gz (folder MOI: du lieu ngoai, khong
bao gio chay hay import) va dataset_v2/structures_mut_manifest.tsv
(id, uniprot, bytes, sha256, status). Bo qua file da co o structures/ hoac
structures_mut/, nen khong tai lai 835 file cua B2. Dung neu tong vuot cap_MB
(mac dinh 500). Moi file duoc kiem: HTTP 200, gzip giai nen duoc, text bat dau
bang 'data_'. Tuan tu, cach nhau 0,15 s. Khong key, khong e-mail.
shortcut: khong resume file viet do dang, chi bo qua file da xong; chay lai de thu lai.
"""
import csv, datetime, gzip, hashlib, json, pathlib, sys, time, urllib.request

HERE = pathlib.Path(__file__).resolve().parent
V2 = HERE.parent / "dataset_v2"
OLD = V2 / "structures"
OUT = V2 / "structures_mut"
OUT.mkdir(exist_ok=True)

ACCS = [a.strip().upper() for a in sys.argv[1].split(",")] if len(sys.argv) > 1 else ["P00519"]
CAP = float(sys.argv[2]) * 1e6 if len(sys.argv) > 2 else 500e6

SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
UNP = ("rcsb_polymer_entity_container_identifiers"
       ".reference_sequence_identifiers.database_accession")
UA = {"User-Agent": "kinase-pocket-scan/1.0"}


def entries_for(acc):
    body = {"query": {"type": "terminal", "service": "text",
                      "parameters": {"attribute": UNP, "operator": "exact_match",
                                     "value": acc}},
            "return_type": "entry",
            "request_options": {"paginate": {"start": 0, "rows": 2000},
                                "results_verbosity": "compact"}}
    req = urllib.request.Request(SEARCH, data=json.dumps(body).encode(),
                                 headers={**UA, "Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return [i.upper() for i in json.loads(r.read()).get("result_set", [])]


def fetch(pdb_id):
    url = f"https://files.rcsb.org/download/{pdb_id}.cif.gz"
    data = urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=60).read()
    assert gzip.decompress(data)[:5] == b"data_", "not an mmCIF"
    return data


def main():
    want = {}
    for acc in ACCS:
        ids = entries_for(acc)
        print(f"{acc}: {len(ids)} entry tu RCSB")
        for i in ids:
            want.setdefault(i, acc)

    man = V2 / "structures_mut_manifest.tsv"
    rows, done = [], {}
    if man.exists():
        for r in csv.DictReader(open(man, encoding="utf-8"), delimiter="\t"):
            rows.append(r)
            if r["status"] == "ok":
                done[r["id"]] = r
    total = sum(int(r["bytes"]) for r in rows if r["status"] == "ok")

    todo = [i for i in sorted(want)
            if i not in done and not (OUT / f"{i}.cif.gz").exists()]
    have_old = [i for i in todo if (OLD / f"{i}.cif.gz").exists()]
    todo = [i for i in todo if i not in set(have_old)]
    print(f"{len(have_old)} entry da co o structures/ (bo qua), con {len(todo)} entry can tai")

    fails = []
    for n, e in enumerate(todo, 1):
        if total > CAP:
            print(f"STOP: {total/1e6:.0f} MB vuot cap {CAP/1e6:.0f} MB tai {n-1}/{len(todo)}")
            break
        status = "ok"
        for attempt in range(3):
            try:
                data = fetch(e)
                (OUT / f"{e}.cif.gz").write_bytes(data)
                rows.append({"id": e, "uniprot": want[e], "bytes": len(data),
                             "sha256": hashlib.sha256(data).hexdigest(), "status": "ok"})
                total += len(data)
                break
            except Exception as ex:
                status = f"fail: {ex}"
                time.sleep(2 * (attempt + 1))
        else:
            fails.append((e, status))
            rows.append({"id": e, "uniprot": want[e], "bytes": 0, "sha256": "", "status": status})
        if n % 25 == 0:
            print(f"{n}/{len(todo)}, {total/1e6:.0f} MB, {len(fails)} loi", flush=True)
        time.sleep(0.15)

    with open(man, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["id", "uniprot", "bytes", "sha256", "status"],
                           delimiter="\t")
        w.writeheader(); w.writerows(rows)
    ok = [r for r in rows if r["status"] == "ok"]
    log = HERE.parent / "sources" / "search_log.tsv"
    if log.exists():
        with open(log, "a", encoding="utf-8") as f:
            f.write(f"{datetime.date.today().isoformat()}\trcsb-files\tB9\t"
                    f"moi entry PDB cua {','.join(ACCS)} de co cac dang dot bien "
                    f"(user-approved)\t{len(want)}\t{len(ok)} ok, {total/1e6:.0f} MB, "
                    f"{len(fails)} failed\n")
    print(f"xong: {len(ok)} ok trong {len(want)} entry, {total/1e6:.0f} MB, loi {fails[:5]}")


if __name__ == "__main__":
    main()
