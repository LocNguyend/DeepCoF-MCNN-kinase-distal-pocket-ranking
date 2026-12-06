"""GENERADO por long6_make.py desde b3_pack_inputs.py; no sua tay. Doi tap protein: long6_common.py."""
"""B3: dong ba bang cua giai doan A/B thanh MOT file nho de day len server cho giai doan C.

  python -I -X utf8 pocket_ranking/tools/b3_pack_inputs.py [--selftest]

Vi sao: giai doan C chay tren server GPU, va cach day file len do la dan noi dung qua contents API,
nen phai nho. Ba bang goc cong lai hon 100 KB, phan lon la danh sach vi tri unknown-B; nen o day
vi tri duoc nen thanh KHOANG ("1-120,355-403").

Noi dung: mot dong moi muc, cot kind in {ref, atp, unk}:
  ref  uniprot  key=pocket_id  extra=stratum   positions (khoang)
  atp  uniprot  key=pocket_id  extra=frac      positions (khoang)   # chi frac 0,25
  unk  uniprot  key=cluster    extra=length    positions (khoang)   # unknown_a hop unknown_b hop unknown_c (R9)

Ra: pocket_ranking/results/c0_inputs_<date>.tsv
"""
import csv, pathlib, sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from long6_common import MODE, N, patch_preamble   # ban sao long6: doi tap protein, xem long6_common.py
OUT = HERE.parent / "results_long6" / MODE
ATP_FRAC = 0.25


def pack(ps):
    """[3,1,2,9,10] -> '1-3,9-10'"""
    s = sorted(set(ps))
    out, i = [], 0
    while i < len(s):
        j = i
        while j + 1 < len(s) and s[j + 1] == s[j] + 1:
            j += 1
        out.append(str(s[i]) if i == j else f"{s[i]}-{s[j]}")
        i = j + 1
    return ",".join(out)


def unpack(t):
    out = set()
    for part in t.split(","):
        if not part:
            continue
        if "-" in part.lstrip("-"):
            a, b = part.split("-", 1)
            out |= set(range(int(a), int(b) + 1))
        else:
            out.add(int(part))
    return out


def selftest():
    for v in ([3, 1, 2, 9, 10], [], [5], list(range(1, 50)) + [100, 200, 201]):
        assert unpack(pack(v)) == set(v), (v, pack(v))
    assert pack([3, 1, 2, 9, 10]) == "1-3,9-10"
    print("selftest ok: nen va giai nen khoang vi tri")


def newest(pat):
    c = [p for p in OUT.glob(pat) if "only" not in p.name and "limit" not in p.name]
    return max(c, key=lambda p: p.name)


def main():
    pok = newest("b1_pockets_*.tsv")
    date = pok.stem.replace("b1_pockets_", "")
    S = lambda s: {int(x) for x in s.split(",") if x}
    recs = []
    for r in csv.DictReader(open(pok, encoding="utf-8"), delimiter="\t"):
        if r["kind"] == "ref_distal":
            recs.append(dict(kind="ref", uniprot=r["uniprot"], key=r["pocket_id"], extra=r["stratum"],
                             positions=pack(S(r["residues"]))))
    for r in csv.DictReader(open(newest("b2_atp_core_*.tsv"), encoding="utf-8"), delimiter="\t"):
        if abs(float(r["frac"]) - ATP_FRAC) < 1e-9:
            recs.append(dict(kind="atp", uniprot=r["uniprot"], key=r["pocket_id"], extra=r["frac"],
                             positions=pack(S(r["residues"]))))
    keep = {r["uniprot"] for r in recs}
    for r in csv.DictReader(open(newest("a1_label_states_*.tsv"), encoding="utf-8"), delimiter="\t"):
        if r["uniprot"] in keep:
            recs.append(dict(kind="unk", uniprot=r["uniprot"], key=r["uniprot"], extra=r["length"],
                             positions=pack(S(r["unknown_a"]) | S(r["unknown_b"]) | S(r.get("unknown_c", "")))))
    f = OUT / f"c0_inputs_{date}.tsv"
    with open(f, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["kind", "uniprot", "key", "extra", "positions"], delimiter="\t")
        w.writeheader(); w.writerows(recs)
    n = {k: sum(1 for r in recs if r["kind"] == k) for k in ("ref", "atp", "unk")}
    print(f"{f.relative_to(HERE.parents[1]).as_posix()}: {f.stat().st_size} byte; ref {n['ref']}, atp {n['atp']}, unk {n['unk']}")


if __name__ == "__main__":
    selftest() if "--selftest" in sys.argv else main()
