"""D1: kiem split 5 fold cua bai o muc KINASE CATALYTIC DOMAIN, thi hanh dung D1-D3 cua
pocket_ranking/06_rules_split_2026-12-01.md (viet truoc khi chay, 2026-12-01).

  python -I -X utf8 pocket_ranking/tools/d1_domain_split_audit.py [--selftest]

Cau hoi: cluster cua split (`c4_split_k5_human58.tsv`, dung tuong dong CHUOI DAY DU 30%) co bo sot cap nao
giong nhau o DOMAIN XUC TAC ma lai nam o hai fold khac nhau khong? Cap nhu vay la ro ri.

Khong dinh nghia lai gi: ham can chuoi la `sw()` cua tools/b5_clusters.py, lay bang cach exec phan dau
file (cat TRUOC "def fetch(") nen KHONG chay phan goi UniProt va phan ghi file cua b5.
Doan domain: kin_start..kin_end cua dataset_v2/kinase_domain_ranges_2026-11-24.tsv.
Ra: pocket_ranking/results/d1_domain_split_<date>.txt
"""
import csv, datetime, itertools, pathlib, re, sys

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DS = ROOT / "dataset_v2"
OUT = HERE.parent / "results"
B5 = ROOT / "tools" / "b5_clusters.py"

_src = B5.read_text(encoding="utf-8").split("\ndef fetch(")[0]
G = {"__file__": str(B5), "__name__": "b5_preamble", "__builtins__": __builtins__}
exec(compile(_src, str(B5), "exec"), G)
sw = G["sw"]
T_MAIN, TS, MINCOLS = 0.30, (0.30, 0.40, 0.50), 150


def fasta(path):
    seqs, cur = {}, None
    for ln in open(path, encoding="utf-8"):
        ln = ln.strip()
        if ln.startswith(">"):
            cur = ln[1:].split("|")[-1].split()[0]; seqs[cur] = ""
        elif cur:
            seqs[cur] += ln
    return seqs


def domains():
    """accession -> doan domain xuc tac (chuoi con kin_start..kin_end)."""
    seqs = fasta(DS / "c3_sequences.fasta")
    out, miss = {}, []
    for r in csv.DictReader(open(DS / "kinase_domain_ranges_2026-11-24.tsv", encoding="utf-8"), delimiter="\t"):
        u, s, e = r["uniprot"], r["kin_start"], r["kin_end"]
        if u not in seqs or not s or not e:
            miss.append(u); continue
        a, b = int(s), int(e)
        assert len(seqs[u]) == int(r["length"]), (u, len(seqs[u]), r["length"])
        out[u] = seqs[u][a - 1:b]
    return out, miss


def split():
    """uniprot -> (fold, cluster chuoi day du, gene) cho 58 protein cua bai."""
    return {r["uniprot"]: (r["outer_fold"], r["cluster_id"], r["gene"])
            for r in csv.DictReader(open(DS / "c4_split_k5_human58.tsv", encoding="utf-8"), delimiter="\t")}


def curated():
    f = max((OUT).glob("a1_label_states_*_res*.tsv"), key=lambda p: p.name)
    return {r["uniprot"] for r in csv.DictReader(open(f, encoding="utf-8"), delimiter="\t") if r["in_curated"] == "1"}, f


def components(members, edges):
    par = {u: u for u in members}
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    for a, b in edges:
        par[find(a)] = find(b)
    out = {}
    for u in members:
        out.setdefault(find(u), []).append(u)
    return [sorted(v) for v in out.values()]


def pairs_of(dom, members, cache=None):
    """(identity, cot can duoc, len a, len b) cho moi cap - phan ton thoi gian, tinh mot lan roi ghi cache."""
    if cache and cache.exists():
        p = {}
        for r in csv.DictReader(open(cache, encoding="utf-8"), delimiter="	"):
            p[(r["a"], r["b"])] = (float(r["identity"]), int(r["cols"]), int(r["len_a"]), int(r["len_b"]))
        print(f"dung lai {len(p)} cap da tinh o {cache.name}")
        return p
    p, m = {}, sorted(members)
    for i, (a, b) in enumerate(itertools.combinations(m, 2)):
        p[(a, b)] = sw(dom[a], dom[b]) + (len(dom[a]), len(dom[b]))
        if i % 200 == 199:
            print(f"  {i + 1} cap", flush=True)
    if cache:
        with open(cache, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh, delimiter="	"); w.writerow(["a", "b", "identity", "cols", "len_a", "len_b"])
            for (a, b), v in sorted(p.items()):
                w.writerow([a, b, f"{v[0]:.4f}", v[1], v[2], v[3]])
    return p


def link(p, a, b, t, strict):
    idn, cols, la, lb = p[(a, b)] if (a, b) in p else p[(b, a)]
    cov = (cols >= 0.8 * la and cols >= 0.8 * lb) if strict else cols >= MINCOLS
    return idn >= t and cov


def audit(dom, sp, members, p, t, strict):
    ms = sorted(members)
    edges = [(a, b) for a, b in itertools.combinations(ms, 2) if link(p, a, b, t, strict)]
    comps = components(ms, edges)
    leak = [(a, b) for a, b in edges if sp[a][0] != sp[b][0]]
    return comps, leak, edges


def selftest():
    dom, miss = domains()
    sp = split()
    assert len(sp) == 58
    have = [u for u in sp if u in dom]
    assert len(have) == 58, f"thieu doan domain cho {sorted(set(sp) - set(dom))}"
    assert all(200 <= len(dom[u]) <= 700 for u in have), sorted((len(dom[u]), u) for u in have)[:3]
    assert sw(dom["P24941"], dom["P24941"])[0] == 1.0                 # tu can voi chinh no = 100%
    idn, cols = sw(dom["P19784"], dom["P68400"])                      # CSNK2A2 va CSNK2A1: hai tieu don vi alpha
    assert idn > 0.8 and cols > 200, (idn, cols)                      # phai rat giong nhau
    cur, f = curated()
    assert len(cur) == 44, len(cur)
    print(f"selftest ok: 58 protein deu co doan domain ({min(len(dom[u]) for u in have)}-{max(len(dom[u]) for u in have)} aa), "
          f"CSNK2A1/CSNK2A2 identity {idn:.2f} tren {cols} cot, tap curate {len(cur)} protein tu {f.name}")


def main():
    dom, miss = domains()
    sp = split()
    cur, f_lab = curated()
    print(f"tinh cap tren 58 protein ({58 * 57 // 2} cap)...", flush=True)
    p = pairs_of(dom, set(sp), cache=OUT / f"d1_pairs_{datetime.date.today().isoformat()}.tsv")
    today = datetime.date.today().isoformat()
    L = [f"D1 kiem split o muc kinase domain, {today} (quy tac: pocket_ranking/06_rules_split_2026-12-01.md)",
         f"Doan domain: kinase_domain_ranges_2026-11-24.tsv; chuoi: c3_sequences.fasta; ham can: sw() cua tools/b5_clusters.py",
         f"Tap curate: {len(cur)} protein tu {f_lab.name}", ""]
    for name, members in (("44 protein tap curate", cur), ("58 protein cua bai", set(sp))):
        L += [f"## {name}", "",
              "| Ngung | Luat phu | Cum domain | Cum chuoi day du (cua split) | Canh noi | CAP RO RI (khac fold) |",
              "|---|---|---:|---:|---:|---:|"]
        nfull = len({sp[u][1] for u in members})
        for t in TS:
            for strict in (False, True):
                comps, leak, edges = audit(dom, sp, members, p, t, strict)
                L.append(f"| {t:.2f} | {'strict' if strict else 'loose (>=150 cot)'} | {len(comps)} | {nfull} | {len(edges)} | **{len(leak)}** |")
        L.append("")
        for t_ in (0.50, 0.40):                                  # liet ke cap ro ri o nguong chat, con 0,30 qua nhieu nen chi dem
            comps, leak, edges = audit(dom, sp, members, p, t_, False)
            L.append(f"Cap ro ri o nguong {t_:.2f}, luat loose: {len(leak)}")
            for a, b in sorted(leak):
                idn, cols, la, lb = p[(a, b)] if (a, b) in p else p[(b, a)]
                L.append(f"  {sp[a][2]:10s} ({a}, fold {sp[a][0]}, cum {sp[a][1]})  <->  {sp[b][2]:10s} ({b}, fold {sp[b][0]}, cum {sp[b][1]})"
                         f"   identity {idn:.3f} tren {cols} cot")
            L.append("")
        big = sorted(comps, key=len, reverse=True)[:5]
        L.append(f"Cum domain lon nhat: " + "; ".join(f"{len(c)} ({', '.join(sp[u][2] for u in c[:6])}{'...' if len(c) > 6 else ''})" for c in big))
        L.append("")
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / f"d1_domain_split_{today}.txt").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    selftest() if "--selftest" in sys.argv else main()
