"""Kiem lai phan pocket (§2.9, §3.1): Table 5, 6, 7, cac so dem trong cau, nhom pocket va tang tu b1_copies, loc do phan giai,
split theo domain, ADP. Doc tu file ket qua; khong co cau truc apo hay diem tho o may nay nen khong dung lai tung ung vien.
Chi doc; ghi manuscript/claim_checks_pocket_2026-12-02.md. Chay: python -X utf8 claim_checks_pocket_2026-12-02.py [--selftest]"""
import csv, hashlib, itertools, json, re, statistics, sys
from collections import Counter, defaultdict
from pathlib import Path

B = Path(__file__).resolve().parents[2]
PR = B / "pocket_ranking"
RS = PR / "results"
MS = B / "manuscript"
TAG = MS / "manuscript_tagged.md"
SD = statistics.stdev
f3 = lambda x: f"{x:.3f}"
ms = lambda v: f"{statistics.mean(v):.3f} ± {SD(v):.3f}"


def rd(name, d=RS):
    return list(csv.DictReader(open(d / name, encoding="utf-8"), delimiter="\t"))


def unpack(t):
    o = set()
    for p in t.split(","):
        if p:
            a, _, b = p.partition("-") if "-" in p.lstrip("-") else (p, "", "")
            o |= set(range(int(a), int(b) + 1)) if b else {int(a)}
    return o


def jaccard(a, b):
    return len(a & b) / len(a | b) if (a | b) else 0.0


def single_linkage(sets, thr):
    n = len(sets)
    par = list(range(n))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i, j in itertools.combinations(range(n), 2):
        if jaccard(sets[i], sets[j]) >= thr:
            par[find(i)] = find(j)
    g = defaultdict(list)
    for i in range(n):
        g[find(i)].append(i)
    return list(g.values())


def table_rows(text, head):
    i = text.index(head)
    out = []
    for ln in text[i:].splitlines()[1:]:
        if ln.startswith("|"):
            if "---" in ln:
                continue
            out.append([x.strip() for x in ln.strip().strip("|").split("|")])
        elif out:
            break
    return out[1:]


def main():
    L, bad = [], [0]

    def chk(name, got, exp):
        ok = str(got) == str(exp)
        bad[0] += not ok
        L.append(f"| {name} | {got} | {exp} | {'ok' if ok else 'KHAC'} |")

    def info(name, t):
        L.append(f"| {name} | {t} | | thong tin |")

    text = TAG.read_text(encoding="utf-8")
    TEXT = {}
    for ln in text.split("\n"):
        m = re.search(r"\[claim:(C\d+)\]", ln)
        if m:
            TEXT[m.group(1)] = re.sub(r"\s*\[(claim|evidence):[^\]]*\]", "", ln).strip()

    def need(cid, label, *strings):
        miss = [s for s in strings if s not in TEXT[cid]]
        chk(f"{cid} {label}: moi so co trong cau", not miss, True if not miss else f"thieu {miss}")

    # ---------- sha256 cua nguon E070-E078 so voi manifest
    man = json.load(open(MS / "source_manifest.json", encoding="utf-8"))["sources"]
    nh = nbad = 0
    for e in man:
        if e["evidence_id"] in ("E070", "E071", "E072", "E073", "E074", "E077", "E078"):
            for path, h in re.findall(r"(boltz_direction/\S+) \(sha256 ([0-9a-f]{64})\)", e["locator"]):
                fp = B.parent / path
                nh += 1
                if not fp.exists() or hashlib.sha256(fp.read_bytes()).hexdigest() != h:
                    nbad += 1
                    L.append(f"| sha256 {e['evidence_id']} {path} | khac hoac thieu | {h[:12]} | KHAC |")
                    bad[0] += 1
    chk(f"sha256 cua {nh} file nguon E070-E078 trong manifest", nbad, 0)

    D7 = rd("d7_counts_2026-12-01_p6.tsv")
    rows = lambda v, m, s: [r for r in D7 if (r["variant"], r["method"], r["split"]) == (v, m, s)]

    # ---------- nhom pocket va tang tu b1_copies (tinh lai doc lap)
    copies = rd("b1_copies_2026-12-01_res3.tsv")
    pockets = rd("b1_pockets_2026-12-01_res3.tsv")
    chk("C462 so ban sao ligand 5,302 va so pocket 256", (len(copies), len(pockets)), (5302, 256))
    byu = defaultdict(list)
    for c in copies:
        byu[c["uniprot"]].append(c)
    mine, same = {}, True
    for u, cs in byu.items():
        use = [c for c in cs if c["positions"]]
        for grp in single_linkage([unpack(c["positions"]) for c in use], 0.5):
            key = frozenset(use[k]["pocket_id"] for k in grp)
            same &= len(key) == 1
            pid = next(iter(key))
            mine[pid] = [use[k] for k in grp]
    chk("C459 nhom ban sao bang single linkage Jaccard 0.5 (tinh lai) trung voi pocket_id cua b1", (same, len(mine)), (True, 256))
    pk = {p["pocket_id"]: p for p in pockets}
    resok = all(set(map(str, sorted(set().union(*(unpack(c["positions"]) for c in mine[i]))))) == set(map(str, sorted(unpack(pk[i]["residues"])))) for i in mine)
    chk("C459 residue cua pocket = hop vi tri cua cac ban sao (tinh lai)", resok, True)
    qual = {i for i, cs in mine.items() if any(c["ltype"] == "Allosteric" and c["drug_like"] == "1" for c in cs)}
    kinds = Counter(p["kind"] for p in pockets)
    refs = {i for i, p in pk.items() if p["kind"] == "ref_distal"}
    chk("C462 loai pocket: ref_distal 119, unknown 72, atp 44, atp_site_other 16, proximal 5", (kinds["ref_distal"], kinds["unknown_pocket"], kinds["atp"], kinds["atp_site_other"], kinds["proximal"]), (119, 72, 44, 16, 5))
    chk("C459 pocket co >=1 ban sao drug-like Allosteric (tinh lai) = ref_distal cua b1 hop voi pocket ATP", sorted(qual - refs) == sorted(i for i in qual - refs if pk[i]["kind"] == "atp"), True)
    chk("C459 so pocket tham chieu tinh lai tru pocket ATP", len(qual - {i for i in pk if pk[i]["kind"] == "atp"}), 119)

    def stratum(p):
        if p["f_ov"] and float(p["f_ov"]) >= 0.5:
            return "T0"
        d = float(p["d_min"]) if p["d_min"] else None
        if d is None:
            return "ND" if not (p["f_ov"] and float(p["f_ov"]) > 0) else "T1"
        if float(p["f_ov"]) > 0 or d < 5:
            return "T1"
        return "T2" if d < 10 else "T3"
    st = Counter(stratum(pk[i]) for i in refs)
    chk("C461 tang tinh lai tu f_ov va d_min: T0 3, T1 58, T2 23, T3 33, khong do duoc 2", (st["T0"], st["T1"], st["T2"], st["T3"], st["ND"]), (3, 58, 23, 33, 2))
    chk("C461 tang cua b1 trung voi tang tinh lai o moi pocket", all((pk[i]["stratum"] if pk[i]["stratum"] != "khong do duoc" else "ND") == stratum(pk[i]) for i in refs), True)
    inp = rd("c0_inputs_2026-12-01_res3.tsv")
    ref = [r for r in inp if r["kind"] == "ref"]
    chk("C462 c0_inputs co 119 pocket tham chieu, dung tang T0..T3", (len(ref), Counter(r["extra"] for r in ref)["T1"], Counter(r["extra"] for r in ref)["T2"], Counter(r["extra"] for r in ref)["T3"]), (119, 58, 23, 33))
    k43 = {r["uniprot"] for r in ref if r["extra"] in ("T1", "T2", "T3")}
    chk("C462 so kinase co pocket tham chieu T1-T3 (mau so)", len(k43), 43)
    nref = Counter(r["uniprot"] for r in ref if r["extra"] in ("T1", "T2", "T3"))
    chk("C462 114 pocket tham chieu tren 43 kinase", sum(nref.values()), 114)
    kst = {t: len({r["uniprot"] for r in ref if r["extra"] == t}) for t in ("T1", "T2", "T3")}
    chk("Table 5 tieu de: T1 31 kinase, T2 17, T3 14", (kst["T1"], kst["T2"], kst["T3"]), (31, 17, 14))
    per44 = Counter(p["uniprot"] for p in pockets if p["kind"] == "ref_distal")
    chk("C502 so protein trong 44 co >=2 pocket tham chieu", (len(per44), sum(1 for v in per44.values() if v >= 2)), (44, 21))
    # C460: pocket ATP va loi cua no
    NUC = set("ATP ADP AMP ANP ACP AGS APC ATR ADX GTP GDP GNP GSP".split())
    ATPTY = {"Type1", "Type1.5_Back", "Type1.5_Front", "Type2", "ATPlike"}
    badpick, badcore = [], []
    atprows = {r["key"]: unpack(r["positions"]) for r in inp if r["kind"] == "atp"}
    for u in per44:
        pu = [p for p in pockets if p["uniprot"] == u]
        nuc = lambda i: sum(c["code"] in NUC for c in mine[i])
        aty = lambda i: sum(c["ltype"] in ATPTY for c in mine[i])
        key = "n_nuc" if any(nuc(p["pocket_id"]) for p in pu) else "n_atpty"
        f = nuc if key == "n_nuc" else aty
        top = max(f(p["pocket_id"]) for p in pu)
        chosen = [p["pocket_id"] for p in pu if p["kind"] == "atp"]
        if len(chosen) != 1 or f(chosen[0]) != top:
            badpick.append(u)
            continue
        cs = [c for c in mine[chosen[0]] if (c["code"] in NUC if key == "n_nuc" else c["ltype"] in ATPTY)]
        cnt = Counter(x for c in cs for x in unpack(c["positions"]))
        core = {x for x, n in cnt.items() if n / len(cs) >= 0.25}
        if core != atprows.get(chosen[0]):
            badcore.append(chosen[0])
    chk("C460 pocket ATP = pocket co nhieu ban sao nucleotide nhat (khong co thi nhieu ban sao lop ATP nhat); 44 protein, moi protein mot pocket ATP", badpick, [])
    chk("C460 loi ATP tinh lai = residue ma >= 25% ban sao nucleotide cua pocket do cham toi (trung voi c0_inputs, 44 pocket)", (badcore, len(atprows)), ([], 44))
    # C458
    q = {r["id"]: r for r in rd("a4_quality_2026-12-01.tsv")}
    okres = lambda pdb: pdb in q and q[pdb]["resolution"] not in ("", "?", None) and float(q[pdb]["resolution"]) <= 3.0
    removed = fewer = shrunk = 0
    for i in refs:
        cs = mine[i]
        keep = [c for c in cs if okres(c["pdb"])]
        if not any(c["ltype"] == "Allosteric" and c["drug_like"] == "1" for c in keep):
            removed += 1
        elif len(keep) < len(cs):
            fewer += 1
            shrunk += set().union(*(unpack(c["positions"]) for c in keep)) != set().union(*(unpack(c["positions"]) for c in cs))
    chk("C458 loc do phan giai (<= 3.0 A) ap len ban sao ligand: pocket tham chieu bi bo, pocket mat ban sao ('nho lai' theo file 04, phu luc B), pocket mat it nhat mot residue", (removed, fewer, shrunk), (0, 2, 1))
    info("C458 cau trong bai 'would shrink two of them' dung voi so ban sao (P54646_p2 14->10, Q13131_p2 4->3) nhung chi P54646_p2 mat residue (13->12)", "")

    # ---------- Table 4 (khoang tin cay) so voi c1_main_table
    t4 = {(r[0], r[1]): r[4:] for r in table_rows(text, "**Table 4.")}
    main = {}
    for ln in open(RS / "c1_main_table_2026-12-01_res3_p6.md", encoding="utf-8"):
        c = [x.strip() for x in ln.strip().strip("|").split("|")]
        if len(c) == 6 and (c[0].startswith("P2Rank") or c[0].startswith("Probe-only")) and "[" in c[1]:
            main.setdefault(c[0], c[1:5])
    for lab, key in (("P2Rank (hang goc)", ("P2Rank", "not used")), ("Probe-only c0 (max)", ("Probe-only, fragments alone (c0)", "not used")), ("Probe-only c1 (max)", ("Probe-only, with ADP (c1)", "not used"))):
        chk(f"Table 4 {key[0]}: Top-1/3/5/10 va khoang bootstrap = c1_main_table", t4[key], [x.replace("–", "–") for x in main[lab]])

    # ---------- Table 5
    t5 = {(r[0], r[1]): r[2:] for r in table_rows(text, "**Table 5.")}
    KEY = {("P2", "-"): ("P2Rank", "not used"), ("c0", "-"): ("Probe-only, fragments alone (c0)", "not used"), ("c1", "-"): ("Probe-only, with ADP (c1)", "not used"),
           ("Q", "seq"): ("ESM2+Probe+MCNN", "sequence clusters"), ("DC", "seq"): ("DeepCoF-MCNN", "sequence clusters"),
           ("Q", "dom"): ("ESM2+Probe+MCNN", "domain clusters"), ("DC", "dom"): ("DeepCoF-MCNN", "domain clusters")}
    den = {"t1": 31, "t2": 17, "t3": 14}
    diffs = []
    for (m, s), k in KEY.items():
        R = rows("V0", m, s)
        exp = []
        for t in ("t1", "t2", "t3"):
            for col in ("a", "b"):
                v = [int(r[t + col]) / den[t] for r in R]
                exp.append(f3(v[0]) if len(v) == 1 else ms(v))
        if exp != t5[k]:
            diffs.append((k, t5[k], exp))
    chk("Table 5: moi o = dem tang cua d7 (V0) / 31, 17, 14; ± = do lech chuan mau cua 3 seed", diffs, [])

    # ---------- Table 6
    t6 = {(r[0], r[1]): r[2:] for r in table_rows(text, "**Table 6.")}
    SP = {"not used": "-", "sequence clusters": "seq", "sequence clusters, retrained": "ref", "domain clusters": "dom"}
    MM = {"P2Rank": "P2", "Probe-only, fragments alone (c0)": "c0", "Probe-only, with ADP (c1)": "c1", "ESM2+Probe+MCNN": "Q", "DeepCoF-MCNN": "DC"}
    diffs = []
    for (m, s), cells in t6.items():
        exp = []
        for v in ("V0", "V1", "V2", "V3", "V4", "V5"):
            R = rows(v, MM[m], SP[s])
            if not R:
                exp.append("–")
            else:
                x = [int(r["h3"]) / 43 for r in R]
                exp.append(f3(x[0]) if len(x) == 1 else ms(x))
        if exp != cells:
            diffs.append(((m, s), cells, exp))
    chk("Table 6: moi o = h3 / 43 cua d7 o bien the V0 den V5 (retrained = split 'ref')", diffs, [])
    top3 = lambda v, m, s: statistics.mean(int(r["h3"]) / 43 for r in rows(v, m, s))
    chk("C504 voi 40 va 100 hat giong, trung binh cua ca hai model thap hon probe-only c1 (0.163) tren split cum chuoi",
        all(top3(v, m, "seq") < top3("V0", "c1", "-") for v in ("V1", "V2") for m in ("Q", "DC")), True)
    chk("C505 probe mean: c1 tu 0.163 len 0.209 bang P2Rank; c0 giu 0.116",
        (f3(top3("V0", "c1", "-")), f3(top3("V5", "c1", "-")), f3(top3("V0", "P2", "-")), f3(top3("V5", "c0", "-")), f3(top3("V0", "c0", "-"))), ("0.163", "0.209", "0.209", "0.116", "0.116"))
    need("C505", "so trong cau", "0.163 to 0.209", "0.116")
    v3 = {m: top3("V3", m, "-" if m in ("P2", "c0", "c1") else "seq") for m in ("P2", "DC", "c1", "Q", "c0")}
    v4 = {m: top3("V4", m, "-" if m in ("P2", "c0", "c1") else "seq") for m in ("P2", "DC", "c1", "Q", "c0")}
    chk("C506 thu tu o 0.1: P2Rank > DeepCoF > c1 > ESM2+Probe+MCNN > c0", sorted(v3, key=lambda m: -round(v3[m], 3)), ["P2", "DC", "c1", "Q", "c0"])
    chk("C506 gia tri o 0.5: c1 0.093, P2Rank 0.070, c0 va ESM2+Probe+MCNN 0.023, DeepCoF 0.000", {m: round(v4[m], 3) for m in v4}, {"P2": 0.07, "DC": 0.0, "c1": 0.093, "Q": 0.023, "c0": 0.023})
    need("C506", "so trong cau", "0.326", "0.240 ± 0.027", "0.233", "0.225 ± 0.059", "0.140", "0.093", "0.070", "0.023", "0.000")
    ctrl = lambda v, m: top3(v, m, "ref")
    dd = {m: {v: (top3(v, m, "dom"), ctrl(v, m)) for v in ("V0", "V1", "V2", "V3", "V4")} for m in ("DC", "Q")}
    chk("C507 DeepCoF-MCNN tren split domain thap hon doi chung (cum chuoi huan luyen lai) o 40, 100 va 0.1; ca hai 0.000 o 0.5",
        (all(dd["DC"][v][0] < dd["DC"][v][1] for v in ("V1", "V2", "V3")), dd["DC"]["V4"][0] == 0 and dd["DC"]["V4"][1] == 0), (True, True))
    chk("C507 ESM2+Probe+MCNN: thap hon doi chung o 40 va 100; 0.240 so voi 0.233 o 0.1; bang nhau o 0.5",
        (all(dd["Q"][v][0] < dd["Q"][v][1] for v in ("V1", "V2")), f3(dd["Q"]["V3"][0]), f3(dd["Q"]["V3"][1]), round(dd["Q"]["V4"][0], 6) == round(dd["Q"]["V4"][1], 6)), (True, "0.240", "0.233", True))
    t3hits = [(r["variant"], r["method"], r["seed"], r["t3a"], r["t3b"]) for r in D7 if r["method"] in ("Q", "DC") and r["split"] == "seq" and (int(r["t3a"]) or int(r["t3b"]))]
    chk("C508 T3 tren split cum chuoi: chi mot lan khop cua model trong cac phep kiem khai bao (V0-V4): DeepCoF-MCNN seed 2026, Jaccard 0.1", t3hits, [("V3", "DC", "2026", "1", "1")])

    # ---------- C509, C510
    cov3 = lambda v, m, s: [int(r["cov3"]) for r in rows(v, m, s)]
    chk("C509 so pocket tham chieu khop o Top-3 (V0): P2Rank 10, c0 5, c1 7; ESM2+Probe+MCNN 3-6, DeepCoF-MCNN 3-4 (split cum chuoi)",
        (cov3("V0", "P2", "-"), cov3("V0", "c0", "-"), cov3("V0", "c1", "-"), (min(cov3("V0", "Q", "seq")), max(cov3("V0", "Q", "seq"))), (min(cov3("V0", "DC", "seq")), max(cov3("V0", "DC", "seq")))),
        ([10], [5], [7], (3, 6), (3, 4)))
    at = lambda m, s, c: [int(r[c]) for r in rows("V0", m, s)]
    chk("C510 ATP candidate bi bo: P2Rank 31 (hang 1: 22), c0 37 (37), c1 8 (7); moi lan chay cua hai model <= 2",
        (at("P2", "-", "atp"), at("P2", "-", "atp1"), at("c0", "-", "atp"), at("c0", "-", "atp1"), at("c1", "-", "atp"), at("c1", "-", "atp1"), max(int(r["atp"]) for m in ("Q", "DC") for s in ("seq", "ref", "dom") for r in rows("V0", m, s))),
        ([31], [22], [37], [37], [8], [7], 2))

    # ---------- C475 (huan luyen lai)
    seqd = {(m, r["seed"]): r for m in ("Q", "DC") for r in rows("V0", m, "seq")}
    refd = {(m, r["seed"]): r for m in ("Q", "DC") for r in rows("V0", m, "ref")}
    diffrun = [(m, sd) for (m, sd) in seqd if any(seqd[(m, sd)][c] != refd[(m, sd)][c] for c in ("h1", "h3", "h5", "h10", "t1a", "t2a", "t3a", "t1b", "t2b", "t3b", "cov1", "cov3", "cov5", "cov10"))]
    chk("C475 V0: so lan chay co hit rate, tang hoac pocket khop khac nhau giua cum chuoi va huan luyen lai", diffrun, [])
    chk("C475 V0: hang goc cua ATP pocket khac o mot lan chay (ESM2+Probe+MCNN seed 2026: 0 -> 1 kinase)", [(m, sd, seqd[(m, sd)]["atp"], refd[(m, sd)]["atp"]) for (m, sd) in seqd if seqd[(m, sd)]["atp"] != refd[(m, sd)]["atp"]], [("Q", "2026", "0", "1")])
    chk("C475 Top-3 cua lan chay do tu 0.163 len 0.186 voi 40 hat giong va voi Jaccard 0.1",
        [(v, f3(int(rows(v, "Q", "seq")[0]["h3"]) / 43), f3(int(rows(v, "Q", "ref")[0]["h3"]) / 43)) for v in ("V1", "V3")], [("V1", "0.163", "0.186"), ("V3", "0.163", "0.186")])
    other = [(v, m, sd) for v in ("V0", "V1", "V2", "V3", "V4") for m in ("Q", "DC") for sd in ("2026", "2027", "2028")
             for a, b in [(next((r for r in rows(v, m, "seq") if r["seed"] == sd), None), next((r for r in rows(v, m, "ref") if r["seed"] == sd), None))]
             if a and b and (a["h3"], a["h1"], a["h5"], a["h10"]) != (b["h3"], b["h1"], b["h5"], b["h10"])]
    chk("C475 cac lan chay con lai: hit rate khac nhau giua hai ban o V0-V4 chi o ESM2+Probe+MCNN seed 2026 voi V1, V3", other, [("V1", "Q", "2026"), ("V3", "Q", "2026")])

    # ---------- C487, C489, C488
    t3 = lambda m, s, c: [int(r[c]) for r in rows("V0", m, s)]
    chk("C487 T3 tren split cum chuoi: khong khop o moi k (14 kinase); split domain: DeepCoF-MCNN 1/14 o Top-3 ca ba seed, ESM2+Probe+MCNN 0; P2Rank 3/14 = 0.214",
        ([t3(m, "seq", c) for m in ("Q", "DC") for c in ("t3a", "t3b")], t3("DC", "dom", "t3a"), t3("Q", "dom", "t3a"), t3("P2", "-", "t3a"), f3(3 / 14)), ([[0, 0, 0]] * 4, [1, 1, 1], [0, 0, 0], [3], "0.214"))
    # C489
    cx = {"ABL1": "P00519", "SRC": "P12931", "KIT": "P10721", "FGFR2": "P21802"}
    chk("C489 bon kinase cua hai cap ABL1-SRC va KIT-FGFR2 deu thuoc 43 kinase cua phan tich pocket", all(u in k43 for u in cx.values()), True)
    chk("C489 bo bon kinase thi Top-3: P2Rank 9/43 = 0.209 -> 9/39 = 0.231; moi model seed 2026 4/43 = 0.093 -> 4/39 = 0.103",
        (f3(9 / 43), f3(9 / 39), f3(4 / 43), f3(4 / 39), at("P2", "-", "h3"), [int(seqd[(m, "2026")]["h3"]) for m in ("Q", "DC")]), ("0.209", "0.231", "0.093", "0.103", [9], [4, 4]))
    info("C489 'khong kinase nao trong bon kinase khop o Top-3' va 'c1 khop mot' khong tinh lai duoc (khong co ket qua theo tung kinase tren may nay); phep chia chi dung neu dung vay", "")
    c2 = [ln for ln in open(RS / "c2_diag_pockets_2026-12-01.md", encoding="utf-8") if re.match(r"\| (ESM2\+Probe\+MCNN|DeepCoF-MCNN) s202[678] \|", ln)]
    ds = [float(ln.split("|")[5].strip().replace(",", ".")) for ln in c2]
    chk("C488 khoang cach tu tam pocket hang 1 toi tam nen khe ATP: 6 lan chay cua hai model, nho nhat va lon nhat", (len(ds), min(ds), max(ds)), (6, 9.8, 11.2))
    chk("C488 reference pocket cach nen khe ATP 21.5 A (cau trong c2)", "21,5" in (RS / "c2_diag_pockets_2026-12-01.md").read_text(encoding="utf-8"), True)
    info("C488 c2 duoc chay truoc khi sua P6; khong co cau truc apo o may nay de tinh lai", "")

    # ---------- split theo domain (C471-C476)
    d1 = (RS / "d1_domain_split_2026-12-01.txt").read_text(encoding="utf-8")
    sec44, sec58 = d1.split("## 58 protein cua bai")[0], d1.split("## 58 protein cua bai")[1]
    row = lambda sec, thr, rule: next(ln for ln in sec.splitlines() if ln.startswith(f"| {thr} | {rule}"))
    cells = lambda ln: [x.strip(" *") for x in ln.strip("|\n").split("|")]
    chk("C472 44 protein, nguong 0.30 luat loose: 2 cum domain, 35 cum chuoi, nen khong chia duoc 5 fold", cells(row(sec44, "0.30", "loose"))[2:4], ["2", "35"])
    chk("C473 o 0.50: 5 cap khac fold trong 58 protein, 2 cap trong 44 protein", (cells(row(sec58, "0.50", "loose"))[-1], cells(row(sec44, "0.50", "loose"))[-1]), ("5", "2"))
    pairs = re.findall(r"(\w[\w-]*)\s+\((\w+), fold \d, cum \w+\)\s+<->\s+(\w[\w-]*)\s+\((\w+), fold \d, cum \w+\)\s+identity ([\d.]+) tren (\d+) cot", sec44.split("Cap ro ri o nguong 0.40")[0])
    chk("C473 hai cap trong 44 protein: ABL1-SRC (0.510) va KIT-FGFR2 (0.528)", [(a, b, i) for a, _, b, _, i, _ in pairs], [("ABL1", "SRC", "0.510"), ("KIT", "FGFR2", "0.528")])
    d3 = (RS / "d3_split_summary_2026-12-01.txt").read_text(encoding="utf-8")
    chk("C474 47 cum tren 58 protein; moi fold 259 positive; khong cap khac fold o 0.50", ("47 cum tren 58 protein" in d3, d3.count("positive 259"), "S2.1 cap ro ri o 0,50 khac fold: 0 (DAT)" in d3), (True, 5, True))
    # Jaccard cua tap train (C476) tu hai file chia fold
    A = {r["uniprot"]: r for r in rd("c4_split_k5_human58.tsv", B / "dataset_v2")}
    Bc = {r["uniprot"]: r for r in rd("d3_split_k5_clean_2026-12-01.tsv")}
    js = []
    for u in A:
        fa, fb = int(A[u]["outer_fold"]), int(Bc[u]["outer_fold"])
        ta = {v for v, r in A.items() if r[f"role_f{fa}"] == "train"}
        tb = {v for v, r in Bc.items() if r[f"role_f{fb}"] == "train"}
        js.append(jaccard(ta, tb))
    chk("C476 Jaccard trung binh giua tap train cua hai split, cung protein test (58 protein)", (len(js), f"{statistics.mean(js):.2f}"), (58, "0.48"))

    # ---------- d6: C497, C498, C499
    T6, key = {}, None
    for ln in open(RS / "d6_tables_2026-12-01_p6.md", encoding="utf-8"):
        if ln.startswith("## "):
            key = ln[3:].strip()
            T6[key] = {}
        c = [x.strip() for x in ln.strip().strip("|").split("|")]
        if key and len(c) == 10 and c[0] != "Phuong phap" and not c[0].startswith("---"):
            T6[key][(c[0], c[1])] = [float(x) for x in c[2:9]]
    chk("C496-C500 d6 co 9 to hop", len(T6), 9)
    res = {}
    for tag, mm in (("DC", "DeepCoF-MCNN"), ("Q", "ESM2+Probe+MCNN")):
        f = r_ = u = 0
        for t in T6.values():
            a, b = t[(mm, "gpuref")][2], t[(mm, "sach")][2]
            f += b < a
            r_ += b > a
            u += b == a
        res[tag] = (f, r_, u)
    chk("C497 tu doi chung toi split domain, Top-3 giam / tang / khong doi: DeepCoF-MCNN 5/3/1, ESM2+Probe+MCNN 4/3/2", res, {"DC": (5, 3, 1), "Q": (4, 3, 2)})
    t3dc = sum(t[("DeepCoF-MCNN", "cong bo")][5] > t[("diem ngau nhien", "-")][5] for t in T6.values())
    t3q = sum(t[("ESM2+Probe+MCNN", "cong bo")][5] > t[("diem ngau nhien", "-")][5] for t in T6.values())
    chk("C498 T3 Top-3 tren split cum chuoi cao hon diem ngau nhien: DeepCoF-MCNN 1 trong 9, ESM2+Probe+MCNN 0", (t3dc, t3q), (1, 0))
    k3m2 = next(v for k, v in T6.items() if k.startswith("K3") and "tam-tam <= 8" in k)
    chk("C499 peeling, khop tam 8 A: diem ngau nhien Top-10 = 0.390", k3m2[("diem ngau nhien", "-")][4], 0.39)
    # K1 M1 trong d6 trung d7
    # ---------- Table 7 (chep tu d6 va file sd)
    k3m1 = next(v for k, v in T6.items() if k.startswith("K3") and "Jaccard" in k)
    sdr = {(r["method"], r["split"]): r for r in rd("d6_k3_m1_sd_2026-12-02.tsv")}
    t7 = {(r[0], r[1]): r[2:] for r in table_rows(text, "**Table 7.")}
    K7 = {("P2Rank", "not used"): ("P2Rank", "-"), ("Probe-only, fragments alone (c0)", "not used"): ("Probe-only c0", "-"), ("Probe-only, with ADP (c1)", "not used"): ("Probe-only c1", "-"),
          ("Random residue scores", "not used"): ("diem ngau nhien", "-")}
    diffs = []
    for k, cells_ in t7.items():
        if k in K7:
            v = k3m1[K7[k]]
            exp = [f"{v[0]:.1f}"] + [f3(x) for x in v[1:7]]
        else:
            mm = {"ESM2+Probe+MCNN": "ESM2+Probe+MCNN", "DeepCoF-MCNN": "DeepCoF-MCNN"}[k[0]]
            r = sdr[(mm, "cong bo" if k[1] == "sequence clusters" else "sach")]
            exp = [f"{float(r['cand']):.1f}"] + [r[c].replace("~", " ± ") for c in ("top1", "top3", "top5", "top10", "t3_top3", "t3_top10")]
        if exp != cells_:
            diffs.append((k, cells_, exp))
    chk("Table 7: moi o = d6 (K3, M1) va file do lech chuan cua d6 (chep so; so dem cua K3 khong co o may nay)", diffs, [])
    r = sdr[("ESM2+Probe+MCNN", "gpuref")]
    chk("C493 doi chung: ESM2+Probe+MCNN Top-3 0.256, Top-10 0.326; DeepCoF-MCNN giong diem da luu", (r["top3"].split("~")[0], r["top10"].split("~")[0], sdr[("DeepCoF-MCNN", "gpuref")]["top3"] == sdr[("DeepCoF-MCNN", "cong bo")]["top3"]), ("0.256", "0.326", True))

    # ---------- C556-C559 (ADP)
    runs = rd("d8_q_runs_2026-12-01.tsv")
    ok = [r for r in runs if r["ok"] == "1"]
    sh = [float(r["share"]) for r in ok]
    chk("C556 so lan chay: 132 (44 protein x 3 fragment), tat ca co bang", (len(runs), len(ok), len({r["u"] for r in runs})), (132, 132, 44))
    chk("C556 share >= 0.5: 124/132; >= 0.3: 126; >= 0.7: 108", (sum(x >= 0.5 for x in sh), sum(x >= 0.3 for x in sh), sum(x >= 0.7 for x in sh)), (124, 126, 108))
    chk("C556 trung vi share 0.93; trung vi do phu cua loi 0.74", (f"{statistics.median(sh):.2f}", f"{statistics.median(float(r['cover']) for r in ok):.2f}"), ("0.93", "0.74"))
    per = Counter(r["u"] for r in ok if float(r["share"]) >= 0.5)
    chk("C556 so protein co >= 2 trong 3 fragment dat share 0.5", sum(1 for u in {r["u"] for r in ok} if per[u] >= 2), 41)
    in43 = [r for r in ok if r["u"] in k43]
    chk("C556 123 trong 129 lan chay cua 43 kinase", (len(in43), sum(float(r["share"]) >= 0.5 for r in in43)), (129, 123))
    low = [r for r in ok if float(r["share"]) < 0.5]
    chk("C557 tam lan chay duoi 0.5 nam o bon protein: O60674, Q8NB16, Q9UK32, Q9HCP0", (len(low), sorted({r["u"] for r in low})), (8, ["O60674", "Q8NB16", "Q9HCP0", "Q9UK32"]))
    chk("C558 fragment trong 4.0 A cua ADP: 150/396 mau; >=1 mau o 74/132 lan chay", (sum(int(r["clash"]) for r in ok), sum(int(r["nsamp"]) for r in ok), sum(1 for r in ok if int(r["clash"]))), (150, 396, 74))
    dif = [float(r["c1"]) - float(r["c0"]) for r in ok]
    below, zero = sum(x < 0 for x in dif), sum(x == 0 for x in dif)
    summ = (RS / "d8_summary_2026-12-01.txt").read_text(encoding="utf-8")
    chk("C558 tiep xuc cua fragment voi loi ATP thap hon khi co ADP: file d8_summary (do chinh xac day du) ghi 89/132 cap; bang chay chi co 3 chu so thap phan nen 88 cap < 0 va 12 cap = 0 la phu hop (89 nam trong 88..100), trung vi chenh 0.11",
        (below <= 89 <= below + zero, "pairs with c1 below c0 89 of 132" in summ, f"{abs(statistics.median(dif)):.2f}"), (True, True, "0.11"))
    chk("C466 ca ba fragment co mat voi moi protein o ca hai dieu kien (d8 chi nhan lan chay khi ca hai bang c0 va c1 doc duoc)", all(r["ok"] == "1" for r in runs), True)

    d6h = (RS / "d6_tables_2026-12-01_p6.md").read_text(encoding="utf-8")
    chk("C480 diem ngau nhien: trung binh 20 lan boc, seed 2026 (dau file d6); 43 kinase, 114 pocket", "Diem ngau nhien: trung binh 20 lan boc, seed 2026" in d6h and "Mau so 43 kinase, 114 reference pocket" in d6h, True)
    chk("C477-C480 d6 khai bao truoc khong co phep kiem thong ke (dau file d6)", "Khong co phep kiem thong ke nao duoc khai bao" in d6h, True)
    # ---------- hang so cua c1_pocket_ranking.py (C463-C470)
    src = (PR / "tools" / "c1_pocket_ranking.py").read_text(encoding="utf-8")
    consts = dict(re.findall(r"^(NSEED|LINK|MINPOCK|CAP|TOPSC|JAC|ATP_FRAC|BOOT)\b[^=]*=\s*([^\n#]+)", src, re.M))
    m = re.search(r"^NSEED, NSEED_EXTRA = (\d+), \((\d+), (\d+)\)", src, re.M)
    chk("C463 C464 hang so: 60 hat giong (40 va 100 khi kiem), lien ket 8 A, >=4 residue, giu 10, diem = trung binh 5 diem cao nhat, Jaccard 0.25",
        (m.groups(), re.search(r"^LINK, LINK_CHECK = ([\d.]+)", src, re.M)[1], re.search(r"^MINPOCK, CAP, TOPSC = (\d+), (\d+), (\d+)", src, re.M).groups(), re.search(r"^JAC, JAC_EXTRA = ([\d.]+), \(([\d.]+), ([\d.]+)\)", src, re.M).groups()),
        (("60", "40", "100"), "8.0", ("4", "10", "5"), ("0.25", "0.1", "0.5")))
    chk("C469 bootstrap 1000 lan, seed 2026, theo cum", re.search(r"^BOOT, BOOT_SEED = (\d+), (\d+)", src, re.M).groups(), ("1000", "2026"))
    chk("C465 P2Rank cat con 10 residue theo diem residue (CAP) va giu hang goc", "[:CAP]" in src and "rank=int(k[\"rank\"])" in src, True)
    chk("C466 probe-only: diem residue = max cua cac fragment (mac dinh), tach c0 va c1", "f = max if agg == \"max\"" in src, True)
    chk("C467 loai pocket chi gom residue unknown va chon pocket khop tot nhat voi loi ATP, moi pocket khop mot lan", "jac(p[\"res\"], core, unk)" in src and "P6" in src, True)

    out = ["# Kiem lai phan pocket (§2.9, §3.1) – 2026-12-02", "",
           "Tinh lai tu file ket qua: so dem cua `d7_counts_2026-12-01_p6.tsv`, `d6_tables_2026-12-01_p6.md`, `b1_copies_2026-12-01_res3.tsv` (nhom pocket va tang tinh lai doc lap), `a4_quality`, `d8_q_runs`, hai file chia fold. Khong co cau truc apo va diem tho o may nay nen khong dung lai tung ung vien; nhung so tu c2, d6 cho K3 va khoang bootstrap chi duoc chep doi chieu.", "",
           "| Muc | Tinh lai | Trong bai / mong doi | Ket qua |", "|---|---|---|---|"] + L + ["", f"Tong: {len(L)} dong, {bad[0]} khac."]
    return out, bad[0]


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        assert unpack("1-3,9,12-13") == {1, 2, 3, 9, 12, 13}
        assert jaccard({1, 2, 3, 4}, {1, 2, 3, 9}) == 0.6
        assert len(single_linkage([{1, 2, 3, 4}, {3, 4, 5, 6}, {5, 6, 7, 8}], 0.33)) == 1
        assert len(single_linkage([{1, 2, 3, 4}, {3, 4, 5, 6}, {5, 6, 7, 8}], 0.34)) == 3
        assert ms([2 / 31, 3 / 31, 2 / 31]) == "0.075 ± 0.019"
        print("selftest ok")
        sys.exit(0)
    out, n = main()
    (MS / "claim_checks_pocket_2026-12-02.md").write_text("\n".join(out) + "\n", encoding="utf-8")
    print("\n".join(out[6:]))
