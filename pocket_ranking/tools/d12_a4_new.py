"""D12: them cac dong chat luong (R10) cua entry vua tai (d12_fetch_kincore_six.py) vao BAN SAO a4_quality cua results_long6/six/.
File da cong bo pocket_ranking/results/a4_quality_2026-12-01.tsv khong bi sua. Dung ham quality() cua a4_quality.py.
  python -I -X utf8 pocket_ranking/tools/d12_a4_new.py [--selftest]"""
import csv, pathlib, sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import a4_quality as A4

F = HERE.parent / "results_long6" / "six" / "a4_quality_2026-12-01.tsv"
FIELDS = ["id", "folder", "method", "resolution", "res_field", "r_free"]


def rows():
    return list(csv.DictReader(open(F, encoding="utf-8"), delimiter="\t"))


def main():
    old = rows()
    have = {r["id"] for r in old}
    paths = A4.entry_paths()
    new = [dict(id=e, folder=p.parent.name, **A4.quality(p)) for e, p in sorted(paths.items()) if e not in have]
    if "--selftest" in sys.argv:                 # cac dong da co phai dung lai duoc tu file (5 entry bat ky cua structures_mut)
        for r in [r for r in old if r["folder"] == "structures_mut"][::700]:
            q = A4.quality(paths[r["id"]])
            assert all(r[k] == q[k] for k in q), (r, q)
        print("selftest ok:", len(old), "dong cu khop; con", len(new), "entry moi")
        return
    allr = sorted(old + new, key=lambda r: r["id"])
    with open(F, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS, delimiter="\t"); w.writeheader(); w.writerows(allr)
    ok = [r for r in new if r["resolution"] and float(r["resolution"]) <= 3.0]
    print(f"them {len(new)} dong; {len(ok)} dat R10 (<= 3 A), {len(new) - len(ok)} khong dat hoac khong co do phan giai")


if __name__ == "__main__":
    main()
