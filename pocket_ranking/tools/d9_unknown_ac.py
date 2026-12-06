"""D9: residue unknown A va C trong pocket du doan (phu luc I cua pocket_ranking/05_rules_predicted_pocket_2026-12-01.md).

CHAY TREN SERVER, chi dung CPU, canh c1:
  cd C:/jupyter/Luck/ATPbinding-botlz/boltz_e0
  python -I -X utf8 pocket_ranking_in/d9_unknown_ac.py [--selftest]

Khong sua c1: thay read_reference() bang du lieu bien the roi goi c1.main(), nhu d5 doi MODELS va thu muc ra.
  U1: reference va atp_core chi con residue da kiem chung (bo A, B, C); tap 'unk' cua c1 chi con B.
      => residue A/C cua pocket du doan KHONG bi bo khoi Jaccard, va khong co trong reference.
  U2: reference va atp_core giu nguyen (gom ca A/C); tap 'unk' chi con B.
Ra: pocket_ranking_out/d9_<bien the>[_clean]/c1_*  va d9_summary.txt
"""
import contextlib, csv, importlib.util, io, pathlib, sys

ARGV = sys.argv
ROOT = pathlib.Path(ARGV[ARGV.index("--root") + 1] if "--root" in ARGV else "C:/jupyter/Luck/ATPbinding-botlz/boltz_e0")
HERE = pathlib.Path(__file__).resolve().parent


def load_c1():
    spec = importlib.util.spec_from_file_location("c1", HERE / "c1_pocket_ranking.py")
    c1 = importlib.util.module_from_spec(spec)
    sys.argv = ["c1", "--root", str(ROOT)]
    spec.loader.exec_module(c1)
    return c1


def read_ac(c1):
    A, C = {}, {}
    for r in csv.DictReader(open(c1.IN / "d9_unknown_ac_2026-12-02.tsv", encoding="utf-8"), delimiter="\t"):
        A[r["uniprot"]], C[r["uniprot"]] = c1.unpack(r["unknown_a"]), c1.unpack(r["unknown_c"])
    return A, C


def data(c1, orig, mode):
    refs, atp, unk, clu, length = orig
    A, C = read_ac(c1)
    assert set(A) == set(unk), "d9_unknown_ac khong cung tap protein"
    B = {}
    for u in unk:
        assert A[u] <= unk[u] and C[u] <= unk[u] and not (A[u] & C[u]), u
        B[u] = unk[u] - A[u] - C[u]
    assert (sum(map(len, A.values())), sum(map(len, B.values())), sum(map(len, C.values()))) == (221, 6555, 214)
    if mode == "orig":
        return orig
    if mode == "U1":
        refs = {u: [dict(r, res=r["res"] - unk[u]) for r in v] for u, v in refs.items()}
        assert all(r["res"] for v in refs.values() for r in v), "reference rong sau khi bo unknown"
        atp = {u: v - unk[u] for u, v in atp.items()}
    return refs, atp, B, clu, length


def run(c1, orig, mode, prefix, name):
    base = c1.OUTD
    c1.read_reference = lambda: data(c1, orig, mode)
    c1.MODELS = {k: [prefix + a for a in v] for k, v in MODELS0.items()}
    c1.OUTD = base / name
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            c1.main()
    finally:
        c1.OUTD = base
    date = c1.newest("c0_inputs_*.tsv").stem.replace("c0_inputs_", "")
    return c1.OUTD / name / f"c1_main_table_{date}.md", c1.OUTD / name / f"c1_pockets_{date}.tsv"


def selftest():
    global MODELS0
    c1 = load_c1()
    MODELS0 = dict(c1.MODELS)
    orig = c1.read_reference()
    data(c1, orig, "U1"); data(c1, orig, "U2")
    new, _ = run(c1, orig, "orig", "", "d9_selftest")
    date = c1.newest("c0_inputs_*.tsv").stem.replace("c0_inputs_", "")
    old = c1.OUTD / f"c1_main_table_{date}.md"
    assert new.read_bytes() == old.read_bytes(), (new, old)
    print(f"selftest ok: A, B, C = 221, 6555, 214 va hop thanh 'unk'; duong monkeypatch dung lai giong tung byte {old.name}")


def main():
    global MODELS0
    c1 = load_c1()
    MODELS0 = dict(c1.MODELS)
    orig = c1.read_reference()
    A, C = read_ac(c1)
    L = []
    for mode in ("U1", "U2"):
        for prefix, tag in (("", ""), ("clean-", "_clean")):
            table, pockets = run(c1, orig, mode, prefix, f"d9_{mode}{tag}")
            L.append(f"{mode}{tag}: {table}")
            if not tag:
                rows = list(csv.DictReader(open(pockets, encoding="utf-8"), delimiter="\t"))
                per = {}
                for r in rows:
                    if r["rank"] == "ATP":
                        continue
                    res = {int(x) for x in r["residues"].split(",") if x}
                    s = per.setdefault(r["method"], [0, 0])
                    s[0] += 1
                    s[1] += int(bool(res & (A[r["uniprot"]] | C[r["uniprot"]])))
                L += [f"  {m}: {a} pockets, {b} with A or C residues" for m, (a, b) in per.items() if "[" not in m or "s2026" in m or m.startswith("P2")]
    (c1.OUTD / "d9_summary.txt").write_text("\n".join(L) + "\n", encoding="utf-8", newline="\n")
    print("\n".join(L))


MODELS0 = {}

if __name__ == "__main__":
    selftest() if "--selftest" in ARGV else main()
