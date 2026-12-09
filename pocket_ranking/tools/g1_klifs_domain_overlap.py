"""G1: 33 protein cua KLIFS (allosteric theo KLIFS, ngoai 44 protein cua bai) co cung cum domain voi 44 protein khong?
Cung phep do voi split F1: SW local (sw() cua tools/b5_clusters.py), domain UniProt, lien ket khi identity >= 0,50 va >= 150 cot.
  python -I -X utf8 pocket_ranking/tools/g1_klifs_domain_overlap.py [--selftest]
Vao: s1_data/g1_klifs_candidates_2026-12-09.tsv, s1_data/f1_split_70_15_15_2026-12-09.tsv, dataset_v2 (domain 44 protein).
UniProt REST: mot loi goi doc (chuoi va domain cua 33 protein), khong tai file. Ra: results_fixed/g1_klifs_domain_overlap_2026-12-09.tsv
shortcut: lay moi feature Domain co 'kinase' hoac 'PI3K' / 'PI4K' trong ten; protein khong co feature nao khong do duoc (ghi 'khong domain')."""
import csv, json, pathlib, sys, urllib.request
HERE = pathlib.Path(__file__).resolve().parent; PR = HERE.parent; ROOT = PR.parent
sys.path.insert(0, str(HERE))
import d1_domain_split_audit as d1   # exec phan dau b5 de lay sw; main() chi chay khi goi truc tiep
sw = d1.sw
OUT = PR / "results_fixed" / "g1_klifs_domain_overlap_2026-12-09.tsv"

def tsv(p): return list(csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"))

def uniprot(accs):
    url = "https://rest.uniprot.org/uniprotkb/accessions?format=json&accessions=" + ",".join(accs)
    j = json.load(urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "research-client"}), timeout=60))
    out = {}
    for e in j["results"]:
        seq = e["sequence"]["value"]
        ds = [(f["description"], f["location"]["start"]["value"], f["location"]["end"]["value"]) for f in e["features"]
              if f["type"] == "Domain" and any(k in f.get("description", "") for k in ("kinase", "PI3K", "PI4K"))]
        out[e["primaryAccession"]] = [(d, seq[a - 1:b]) for d, a, b in ds]
    return out

def best(doms, ref):
    """(identity, cols, uniprot ref, ten domain) cao nhat cua cac domain ung vien so voi 44 protein."""
    top = (0, 0, "-", "-")
    for dn, ds in doms:
        for u, rs in ref.items():
            i, c = sw(ds, rs)
            if (i if c >= 150 else 0) > (top[0] if top[1] >= 150 else 0) or (top[0] == 0 and i > top[0]): top = (i, c, u, dn)
    return top

def selftest():
    s = "MKKVLGEGAFGTVYKAKDRVSGKTVAIKKIRLEHEEEGVPSTAIREISLLKELNHPNIVKLLDVIHTE"
    i, c = sw(s, s); assert i > 0.99 and c >= len(s) - 1, (i, c)
    i2, _ = sw(s, "WWWWPPPPCCCCHHHHMMMMYYYYWWWWPPPPCCCCHHHH"); assert i2 < 0.5, i2
    assert best([("kinase", s)], {"X": s})[2] == "X"
    print("selftest ok")

def main():
    cand = tsv(PR / "s1_data" / "g1_klifs_candidates_2026-12-09.tsv")
    role = {r["uniprot"]: r["role"] for r in tsv(PR / "s1_data" / "f1_split_70_15_15_2026-12-09.tsv")}
    dom44, _ = d1.domains(); ref = {u: dom44[u] for u in role}
    assert len(ref) == 44, len(ref)
    new = uniprot([r["uniprot"] for r in cand]); rows = []
    for r in cand:
        u = r["uniprot"]; doms = new.get(u, [])
        i, c, ru, dn = best(doms, ref) if doms else (0, 0, "-", "khong domain")
        link = i >= 0.50 and c >= 150
        rows.append([u, r["klifs_name"], r["n_entries"], r["first_release"], r["ligands"], dn, f"{i:.3f}", c, ru, role.get(ru, "-"), "LIEN KET" if link else "doc lap"])
        print(*rows[-1], sep="\t", flush=True)
    OUT.parent.mkdir(exist_ok=True)
    with open(OUT, "w", encoding="utf-8", newline="\n") as o:
        w = csv.writer(o, delimiter="\t", lineterminator="\n")
        w.writerow(["uniprot", "klifs", "n_entries", "first_release", "ligands", "domain", "best_identity", "cols", "best_vs", "best_role", "ket_luan"]); w.writerows(rows)

if __name__ == "__main__":
    selftest() if "--selftest" in sys.argv else main()
