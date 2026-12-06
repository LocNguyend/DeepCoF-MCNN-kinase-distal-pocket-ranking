"""Tu kiem cua cac ban sao *_long6.py: o che do LONG6_SET=58 phai dung lai cac file da cong bo cua 58 protein (pocket_ranking/results/), tung byte.
  (1) b1_long6 voi nhan res3 da cong bo -> b1_pockets va b1_copies (_res3) bang file da cong bo;
  (2) a1_long6 voi a3 da cong bo va a4 -> a1_label_states_pdbfull_res3 bang file da cong bo;
  (3) a3_long6 --limit 150 voi b1 (khong hau to) da cong bo -> cac dong cua cac entry da quet bang cac dong cung entry cua a3 da cong bo.
Chay: python -X utf8 pocket_ranking/tools/long6_check58.py   (CPU, cuc bo; ghi vao pocket_ranking/results_long6/58/; khong ghi de file da cong bo)"""
import csv, os, pathlib, shutil, subprocess, sys

HERE = pathlib.Path(__file__).resolve().parent
R = HERE.parent / "results"
W = HERE.parent / "results_long6" / "58"
W.mkdir(parents=True, exist_ok=True)
ENV = dict(os.environ, LONG6_SET="58")
D = "2026-12-01"


def run(script, *a):
    r = subprocess.run([sys.executable, "-X", "utf8", str(HERE / script), *a], env=ENV, capture_output=True, text=True)
    assert r.returncode == 0, (script, r.stderr[-800:])
    return r.stdout


def same(a, b):
    return pathlib.Path(a).read_bytes() == pathlib.Path(b).read_bytes()


def main():
    shutil.copy(R / f"a1_label_states_{D}_pdbfull_res3.tsv", W / f"a1_label_states_{D}_pdbfull_res3.tsv")
    shutil.copy(R / f"a3_newlig_site_{D}.tsv", W / f"a3_newlig_site_{D}.tsv")
    shutil.copy(R / f"a4_quality_{D}.tsv", W / f"a4_quality_{D}.tsv")
    shutil.copy(R / f"b1_pockets_{D}.tsv", W / f"b1_pockets_{D}.tsv")
    res = []
    run("b1_long6.py")                                          # (1) la etiqueta res3 publicada es la mas reciente por nombre
    today = [p for p in W.glob("b1_pockets_*_res3.tsv") if not p.name.startswith(f"b1_pockets_{D}")][0].name.split("_")[2]
    for n in ("b1_pockets", "b1_copies"):
        res.append((n + "_res3", same(W / f"{n}_{today}_res3.tsv", R / f"{n}_{D}_res3.tsv")))
    (W / f"a1_label_states_{D}_pdbfull_res3.tsv").rename(W / "published_a1_res3.tsv")   # (2) a1 se recalcula, no se lee
    run("a1_long6.py")
    new_a1 = [p for p in W.glob("a1_label_states_*_pdbfull_res3.tsv")][0]
    res.append(("a1_label_states_pdbfull_res3", same(new_a1, R / f"a1_label_states_{D}_pdbfull_res3.tsv")))
    run("a3_long6.py", "--limit", "150")                           # (3)
    new_a3 = [p for p in W.glob("a3_newlig_site_*.tsv") if p.name != f"a3_newlig_site_{D}.tsv"][0]
    mine = list(csv.DictReader(open(new_a3, encoding="utf-8"), delimiter="\t"))
    pub = list(csv.DictReader(open(R / f"a3_newlig_site_{D}.tsv", encoding="utf-8"), delimiter="\t"))
    ents = {r["entry"] for r in mine}
    pub_sub = [r for r in pub if r["entry"] in ents]
    key = lambda r: (r["entry"], r["chain"], r["lig_seq"], r["lig_code"], r["uniprot"])
    res.append((f"a3 --limit 150: {len(mine)} dong de {len(ents)} entry", sorted(mine, key=key) == sorted(pub_sub, key=key) and len(mine) > 0))
    for n, ok in res:
        print(("ok   " if ok else "KHAC ") + n)
    assert all(ok for _, ok in res), res
    print("tu kiem ok: cac ban sao long6 o che do 58 dung lai cac file da cong bo")


if __name__ == "__main__":
    main()
