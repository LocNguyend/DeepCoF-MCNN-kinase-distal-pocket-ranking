"""D12: tai entry mmCIF con thieu cua 6 protein dai (EGFR, ALK, IGF1R, GAK, BMP2K, CDC42BPB) ma bang Kincore nguoi liet ke.
Quy tac: pocket_ranking/11_rules_independent_test_long_2026-12-02.md (nguoi dung cho phep tai 2026-12-04).

  python -I -X utf8 d12_fetch_kincore_six.py [--selftest] [cap_MB]

Lay pdb id tu cot pdbchain cua Human_..._All.tab voi UniprotID thuoc 6 accession, bo entry da co o structures/ hoac
structures_mut/ va cac ma AlphaFold ("AF-..."). Tai tu files.rcsb.org (giong b9_fetch_by_uniprot.py), ghi vao
dataset_v2/structures_mut/<ID>.cif.gz va them dong vao structures_mut_manifest.tsv (khong sua dong cu).
Khong key, khong e-mail; tuan tu cach nhau 0,15 s; dung neu tong vuot cap (mac dinh 150 MB)."""
import csv, gzip, hashlib, pathlib, re, sys, time, urllib.request

HERE = pathlib.Path(__file__).resolve().parent
DS = HERE.parent.parent / "dataset_v2"
SIX = {"P00533", "Q9UM73", "P08069", "O14976", "Q9NSY1", "Q9Y5S2"}
UA = {"User-Agent": "kinase-pocket-scan/1.0"}


def missing():
    have = {p.name.split(".")[0] for d in ("structures", "structures_mut") for p in (DS / d).glob("*.cif.gz")}
    need = {}
    for r in csv.DictReader(open(DS / "kincore_tables" / "Human_Allgroups_Allspatials_Alldihedrals_All.tab", encoding="utf-8"),
                            delimiter="\t", quoting=csv.QUOTE_NONE):
        pdb = r["pdbchain"][:4].upper()
        if r["UniprotID"] in SIX and re.fullmatch(r"[0-9][A-Z0-9]{3}", pdb) and pdb not in have:
            need.setdefault(pdb, r["UniprotID"])
    return need


def fetch(pdb):
    data = urllib.request.urlopen(urllib.request.Request(f"https://files.rcsb.org/download/{pdb}.cif.gz", headers=UA), timeout=60).read()
    assert gzip.decompress(data)[:5] == b"data_", "not an mmCIF"
    return data


def main():
    need = missing()
    assert need and not any(i.startswith("AF") for i in need)
    if "--selftest" in sys.argv:
        from collections import Counter
        print("selftest ok:", len(need), "entry can tai", dict(Counter(need.values())))
        return
    cap = float(next((a for a in sys.argv[1:] if not a.startswith("-")), 150)) * 1e6
    man = DS / "structures_mut_manifest.tsv"
    known = {r["id"] for r in csv.DictReader(open(man, encoding="utf-8"), delimiter="\t")}
    rows, total = [], 0
    for n, (e, u) in enumerate(sorted(need.items()), 1):
        if e in known or total > cap:
            continue
        for k in range(3):
            try:
                d = fetch(e)
                (DS / "structures_mut" / f"{e}.cif.gz").write_bytes(d)
                rows.append(dict(id=e, uniprot=u, bytes=len(d), sha256=hashlib.sha256(d).hexdigest(), status="ok"))
                total += len(d)
                break
            except Exception as ex:
                st = f"fail: {ex}"
                time.sleep(2 * (k + 1))
        else:
            rows.append(dict(id=e, uniprot=u, bytes=0, sha256="", status=st))
        time.sleep(0.15)
    with open(man, "a", newline="", encoding="utf-8") as f:           # them cuoi file, giu nguyen CRLF va cac dong cu
        csv.DictWriter(f, fieldnames=["id", "uniprot", "bytes", "sha256", "status"], delimiter="\t").writerows(rows)
    ok = [r for r in rows if r["status"] == "ok"]
    print(f"xong: {len(ok)} ok / {len(rows)} dong, {total/1e6:.1f} MB, loi {[r['id'] for r in rows if r['status'] != 'ok']}")


if __name__ == "__main__":
    main()
