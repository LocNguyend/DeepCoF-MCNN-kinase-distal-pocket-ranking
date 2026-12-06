"""C4: HTML 3D tuong tac cho AURKA (mot file, khong can thu vien ngoai, mo bang trinh duyet).

Chay local:  python -I -X utf8 pocket_ranking/tools/c4_aurka_3d_html.py
Vao : results/c3_aurka_inputs_2026-12-01.json (toa do C-alpha, pocket du doan, pocket tham chieu, nen khe ATP)
      results/c4_aurka_scores_2026-12-01.json (diem tung residue cua 9 phuong phap, doc tu server)
Ra  : results/c4_aurka_3d_2026-12-01.html
Chi nhung du lieu vao mau tools/c4_aurka_3d_template.html; moi tinh toan hien thi (Jaccard, hang, mau) lam trong trinh duyet.
"""
import json, pathlib, sys

HERE = pathlib.Path(__file__).resolve().parent
RES = HERE.parent / "results"


def unpack(t):
    out = set()
    for part in t.split(","):
        if "-" in part:
            a, b = part.split("-")
            out |= set(range(int(a), int(b) + 1))
        elif part:
            out.add(int(part))
    return out


def main():
    d = json.loads((RES / "c3_aurka_inputs_2026-12-01.json").read_text(encoding="utf-8"))
    s = json.loads((RES / "c4_aurka_scores_2026-12-01.json").read_text(encoding="utf-8"))["scores"]
    scores = {k: [float(x) if x != "" else None for x in v.split(",")] for k, v in s.items()}
    for k, v in scores.items():
        assert len(v) == d["length"] == 403, (k, len(v))
    pockets = [dict(method=m, rank=r, score=sc, ref=ref, j=j, res=sorted(unpack(res))) for m, r, sc, ref, j, res in d["pockets"]]
    assert {p["method"] for p in pockets} <= set(scores), "co phuong phap co pocket nhung khong co diem"
    data = dict(ca_raw=d["ca_raw"], atp=sorted(unpack(d["atp_core"])), unknown=sorted(unpack(d["unknown"])),
                refs={k: sorted(unpack(v)) for k, v in d["refs"].items()}, pockets=pockets, scores=scores)
    blob = json.dumps(data, separators=(",", ":")).replace("</", "<\\/")
    tpl = (HERE / "c4_aurka_3d_template.html").read_text(encoding="utf-8")
    assert tpl.count("/*__DATA__*/null") == 1
    out = RES / "c4_aurka_3d_2026-12-01.html"
    out.write_text(tpl.replace("/*__DATA__*/null", blob), encoding="utf-8")
    print("wrote", out, out.stat().st_size, "bytes;", len(scores), "phuong phap,", len(pockets), "pocket")


if __name__ == "__main__":
    main()
