"""C6: xuat du lieu hien thi 3D cho MOI kinase trong mau so endpoint. Chi doc, chay CPU tren server GPU:
  python -I -X utf8 pocket_ranking_in/c6_export_all_kinases.py [--selftest]
Goi lai ham cua c1_pocket_ranking.py (khong chep logic). Ra: pocket_ranking_out/c6_all_kinases.json
--selftest va ca lan chay that deu phai dung lai so kinase hit Top-3 cua c1_main_table, sai thi dung.
"""
import base64, json, pathlib, sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import c1_pocket_ranking as C

TOP3 = {"P2Rank": 9, "Probe-only c0": 5, "Probe-only c1": 7,
        "DeepCoF-MCNN s2026": 4, "DeepCoF-MCNN s2027": 4, "DeepCoF-MCNN s2028": 3,
        "ESM2+Probe+MCNN s2026": 4, "ESM2+Probe+MCNN s2027": 6, "ESM2+Probe+MCNN s2028": 3}


def read_ca(u):
    """-> (list [x,y,z,...] theo residue 1..n, list pLDDT)"""
    names, out = [], {}
    for line in open(C.APO / (u + ".cif"), encoding="utf-8"):
        if line.startswith("_atom_site."):
            names.append(line.strip()[len("_atom_site."):])
        elif names and line.startswith("ATOM"):
            d = dict(zip(names, line.split()))
            if d.get("label_atom_id") == "CA":
                out[int(d["label_seq_id"])] = (float(d["Cartn_x"]), float(d["Cartn_y"]), float(d["Cartn_z"]),
                                               float(d["B_iso_or_equiv"]))
    n = len(out)
    assert sorted(out) == list(range(1, n + 1)), u
    return ([round(v, 1) for i in range(1, n + 1) for v in out[i][:3]], [int(round(out[i][3])) for i in range(1, n + 1)])


def quant(sc, n):
    """diem residue -> (max, base64 uint16 little-endian)"""
    v = np.array([sc.get(i, 0.0) for i in range(1, n + 1)])
    m = float(v.max()) or 1.0
    return [round(m, 4), base64.b64encode(np.round(np.clip(v, 0, None) / m * 65535).astype("<u2").tobytes()).decode()]


def p2_residue_scores(u):
    import csv
    out = {}
    for r in csv.DictReader(open(C.P2OUT / (u + ".cif_residues.csv"), encoding="utf-8", newline="")):
        k = {x.strip(): (v.strip() if v else "") for x, v in r.items()}
        out[int(k["residue_label"])] = float(k["score"])
    return out


def main():
    refs, atp, unk, clu, length = C.read_reference()
    prot = sorted(refs)
    coords = {u: C.read_apo(u) for u in prot}
    scores, pockets = {}, {}
    scores["P2Rank"] = {u: p2_residue_scores(u) for u in prot}
    pockets["P2Rank"] = {u: [dict(p) for p in C.read_p2rank(u)] for u in prot}
    for c in ("0", "1"):
        m = "Probe-only c" + c
        scores[m] = {u: C.read_q(u, c, "max")[0] for u in prot}
    for label, files in C.MODELS.items():
        for seed, fn in zip(("s2026", "s2027", "s2028"), files):
            scores[label + " " + seed] = C.read_pred(fn)
    for m in scores:
        if m not in pockets:
            pockets[m] = {u: C.make_pockets(scores[m][u], coords[u], C.NSEED) for u in prot}

    kin = sorted(u for u in refs if any(r["stratum"] in ("T1", "T2", "T3") for r in refs[u]))
    assert len(kin) == 43, len(kin)
    data = {}
    for u in kin:
        xyz, pl = read_ca(u)
        n = len(pl)
        data[u] = dict(n=n, cluster=clu[u], xyz=xyz, plddt=pl, atp=sorted(atp[u]), unk=sorted(unk[u]),
                       refs=[[r["id"], r["stratum"], sorted(r["res"])] for r in refs[u] if r["stratum"] in ("T1", "T2", "T3")],
                       m={})
    for m in TOP3:
        res = C.run_method(m, pockets[m], refs, atp, unk, clu)
        got = sum(res["hits"][3].values())
        assert got == TOP3[m], ("Top-3 khong khop c1_main_table", m, got, TOP3[m])
        row = {(r["uniprot"], r["rank_raw"]): r for r in res["rows"] if r["rank"] != "ATP"}
        for u in kin:
            pk = []
            for p in pockets[m][u]:
                r = row.get((u, p["rank"]))        # None = pocket ATP da bi bo (Q4)
                pk.append([p["rank"], r["rank"] if r else 0, round(float(p.get("score", 0.0)), 4),
                           r["matched_ref"] if r else "", r["jaccard"] if r else "", sorted(p["res"])])
            data[u]["m"][m] = dict(sc=quant(scores[m][u], data[u]["n"]), pk=pk)
        print("ok %-24s Top-3 %d/43" % (m, got))
    if "--selftest" in sys.argv:
        print("selftest ok: Top-3 cua 9 phuong phap khop c1_main_table")
        return
    f = C.OUTD / "c6_all_kinases.json"
    f.write_bytes(json.dumps(data, separators=(",", ":")).encode())
    print("wrote", f, f.stat().st_size, "bytes")


if __name__ == "__main__":
    main()
