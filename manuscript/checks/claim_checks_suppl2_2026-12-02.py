"""Kiem lai Supplementary Tables S18-S25 va cac claim di kem: S18-S20 (cua so va do rong cua khoi MCNN) voi e3_valid_and_test va duong cong;
S21 (pocket thu hai cua AURKA theo phuong phap) tinh lai Jaccard; S22 (ADP) tu d8; S23-S25 tu d10, e2 va d9.
Chi doc; ghi manuscript/claim_checks_suppl2_2026-12-02.md. Chay: python -X utf8 claim_checks_suppl2_2026-12-02.py [--selftest]"""
import csv, json, re, statistics, sys
from collections import Counter, defaultdict
from pathlib import Path

B = Path(__file__).resolve().parents[2]
RS, EX = B / "pocket_ranking" / "results", B / "experiments" / "results"
TAG = B / "manuscript" / "manuscript_tagged.md"
SPL = {"not used": "-", "sequence clusters": "seq", "sequence clusters, retrained": "ref", "domain clusters": "dom"}
MET = {"P2Rank": "P2", "Probe-only, fragments alone (c0)": "c0", "Probe-only, with ADP (c1)": "c1", "ESM2+Probe+MCNN": "Q", "DeepCoF-MCNN": "DC"}
f3 = lambda x: f"{x:.3f}"
ms = lambda v: f"{statistics.mean(v):.3f} ± {statistics.stdev(v):.3f}"


def table(text, tag):
    i = text.index(f"**Table {tag}.")
    out = []
    for ln in text[i:].splitlines()[1:]:
        if ln.startswith("|"):
            if "---" not in ln:
                out.append([x.strip() for x in ln.strip().strip("|").split("|")])
        elif out:
            break
    return out[1:]


def unpack(t):
    o = set()
    for p in t.split(","):
        if p:
            if "-" in p:
                a, b = p.split("-")
                o |= set(range(int(a), int(b) + 1))
            else:
                o.add(int(p))
    return o


def jac(a, b, unk):
    a, b = a - unk, b - unk
    return len(a & b) / len(a | b) if (a | b) else 0.0


def main():
    L, bad = [], [0]

    def chk(name, got, exp):
        ok = str(got) == str(exp)
        bad[0] += not ok
        L.append(f"| {name} | {got} | {exp} | {'ok' if ok else 'KHAC'} |")

    def info(name, t=""):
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

    # ================= S18-S20 =================
    e3 = (EX / "e3_valid_and_test_2026-11-28.md").read_text(encoding="utf-8")
    E3 = {}
    for ln in e3.splitlines():
        c = [x.strip() for x in ln.strip().strip("|").split("|")]
        if len(c) == 6 and "·" in c[0] and c[1].isdigit():
            w, _, f = c[0].replace(" ← chosen by the validation rule", "").replace(" (default)", "").partition(" · ")
            E3[(w, int(f))] = c[1:]
    num = lambda p: f"{int(p):,}"
    r18 = table(text, "S18")
    exp18 = []
    diffs = []
    for r in r18:
        w = r[0].replace(" (default)", "").replace(", ", ",")
        e = E3[(w, 1280)]
        if [num(e[0])] + e[1:] != r[1:]:
            diffs.append((r[0], r[1:], e))
    chk("Table S18: 7 dong = e3_valid_and_test (cua so, rong 1,280)", (len(r18), diffs), (7, []))
    r19 = table(text, "S19")
    diffs = []
    for r in r19:
        wd = int(r[0].replace(",", "").replace(" (default)", ""))
        e = E3[("4,8,16", wd)]
        if [num(e[0])] + e[1:] != r[1:]:
            diffs.append((r[0], r[1:], e))
    chk("Table S19: 4 dong = e3_valid_and_test (cua so 4,8,16, bon do rong)", (len(r19), diffs), (4, []))
    r20 = table(text, "S20")
    diffs = []
    for r in r20:
        w = r[0].replace(" (default)", "").replace(", ", ",")
        exp = [E3[(w, wd)][1] for wd in (64, 128, 256, 1280)]
        if exp != r[1:]:
            diffs.append((r[0], r[1:], exp))
    chk("Table S20: 4 dong x 4 cot = validation AUPR cua e3_valid_and_test", (len(r20), diffs), (4, []))
    v18 = [float(r[2].split()[0]) for r in r18]
    chk("C350 so tham so tang tu 228,547 den 375,747 (S18)", (min(int(r[1].replace(",", "")) for r in r18), max(int(r[1].replace(",", "")) for r in r18)), (228547, 375747))
    chk("C351 validation AUPR cua 7 bo: nho nhat 0.1407, lon nhat 0.1477 o cua so 4,8; mac dinh 0.1466 ± 0.0153; khoang cach nho hon SD cua mac dinh (0.0153)",
        (min(v18), max(v18), r18[v18.index(max(v18))][0], round(max(v18) - min(v18), 4) < 0.0153), (0.1407, 0.1477, "4, 8", True))
    micro = {r[0]: float(r[3].split()[0]) for r in r18}
    chk("C352 cot 'Test micro AUPR': 7 gia tri trai tu 0.0941 den 0.1361, bo mac dinh thap nhat", (min(micro.values()), max(micro.values()), min(micro, key=micro.get)), (0.0941, 0.1361, "4, 8, 16 (default)"))
    vd = [float(r[2].split()[0]) for r in r19]
    chk("C366 rong 1,280 co validation AUPR cao nhat (0.1466 ± 0.0153), ba rong con lai 0.1095 den 0.1168; micro AUPR test cua bon rong 0.0854 den 0.1022; rong 1,280 0.0941 ± 0.0073",
        (max(vd), r19[vd.index(max(vd))][0], min(vd[:3]), max(vd[:3]), min(float(r[3].split()[0]) for r in r19), max(float(r[3].split()[0]) for r in r19), r19[3][3]), (0.1466, "1,280 (default)", 0.1095, 0.1168, 0.0854, 0.1022, "0.0941 ± 0.0073"))
    chk("C365 so tham so khong theo thu tu rong: 120,707; 213,827; 400,067; 250,307", [r[1] for r in r19], ["120,707", "213,827", "400,067", "250,307"])
    cols = [[float(c.split()[0]) for c in r[1:]] for r in r20]
    chk("C370 o moi bo cua so, rong 1,280 co validation AUPR cao nhat; bon gia tri (0.1407 den 0.1477) cao hon muoi hai gia tri con lai (0.1095 den 0.1202)",
        (all(c[3] == max(c) for c in cols), min(c[3] for c in cols), max(c[3] for c in cols), min(x for c in cols for x in c[:3]), max(x for c in cols for x in c[:3]), len([x for c in cols for x in c[:3]])), (True, 0.1407, 0.1477, 0.1095, 0.1202, 12))
    sets20 = [r[0].replace(" (default)", "") for r in r20]
    by18 = {r[0].replace(" (default)", ""): r[2] for r in r18}
    chk("C369 bon gia tri cua cot 1,280 trong S20 = bon dong tuong ung cua S18", [by18[x] for x in sets20], [r[4] for r in r20])
    # duong cong
    J = json.loads((EX / "curves_typeIV58_2026-11-29.json").read_text(encoding="utf-8"))
    fpr, rec, ab = J["fpr"], J["recall"], J["ablation"]
    k7 = [f"{r[0].replace(' (default)', '').replace(', ', ',')} · 1280" for r in r18]
    p005 = [ab[k]["pr"][rec.index(0.005)] for k in k7]
    p10 = [ab[k]["pr"][rec.index(0.1)] for k in k7]
    t02 = [ab[k]["roc"][fpr.index(0.2)] for k in k7]
    chk("C353 7 bo cua so: precision tai recall 0.005 tu 0.0867 den 0.3352; tai recall 0.10 tu 0.1098 den 0.2287, nho nhat o bo mac dinh; TPR tai FPR 0.2 tu 0.5704 den 0.6402",
        (min(p005), max(p005), min(p10), max(p10), k7[p10.index(min(p10))], min(t02), max(t02)), (0.0867, 0.3352, 0.1098, 0.2287, "4,8,16 · 1280", 0.5704, 0.6402))
    k4 = [f"4,8,16 · {w}" for w in (64, 128, 256, 1280)]
    q005 = [ab[k]["pr"][rec.index(0.005)] for k in k4]
    q10 = [ab[k]["pr"][rec.index(0.1)] for k in k4]
    q02 = [ab[k]["roc"][fpr.index(0.2)] for k in k4]
    chk("C367 4 rong: precision tai recall 0.005 tu 0.0937 den 0.1947; tai 0.10 tu 0.0925 den 0.1476; TPR tai FPR 0.2 tu 0.5362 den 0.5704", (min(q005), max(q005), min(q10), max(q10), min(q02), max(q02)), (0.0937, 0.1947, 0.0925, 0.1476, 0.5362, 0.5704))

    # ================= S21 =================
    inp = list(csv.DictReader(open(RS / "c0_inputs_2026-12-01_res3.tsv", encoding="utf-8"), delimiter="\t"))
    p2 = unpack(next(r["positions"] for r in inp if r["key"] == "O14965_p2"))
    unk = set()
    for r in inp:
        if r["kind"] == "unk" and r["uniprot"] == "O14965":
            unk |= unpack(r["positions"])
    ap = list(csv.DictReader(open(RS / "aurka_pockets_2026-12-01.tsv", encoding="utf-8"), delimiter="\t"))
    grp = defaultdict(list)
    for r in ap:
        if r["rank"] != "ATP":
            grp[(r["split"], r["method"])].append(r)
    NAME = {"P2Rank (hang goc)": ("P2Rank", "not used", "–"), "Probe-only c0 (max)": ("Probe-only, fragments alone (c0)", "not used", "–"), "Probe-only c1 (max)": ("Probe-only, with ADP (c1)", "not used", "–")}
    diffs = []
    s21 = table(text, "S21")
    for (sp, m), rows in grp.items():
        if m in NAME:
            key = NAME[m]
        else:
            nm, sd = re.match(r"(.+) \[s(\d+)\]", m).groups()
            key = (nm, "sequence clusters" if sp == "stored" else "domain clusters", sd)
        cand = [(int(r["rank"]), jac(unpack(r["residues"]), p2, unk), r["matched_ref"]) for r in rows]
        counted = next((str(rk) for rk, j, mr in cand if mr == "O14965_p2"), "–")
        bestj = max(j for _, j, _ in cand)
        best = next(((rk, mr) for rk, j, mr in cand if j == bestj and j > 0), None)
        refname = "–" if not best or not best[1] else ("second pocket" if best[1] == "O14965_p2" else "pocket " + best[1].split("_p")[1])
        exp = [str(len(cand)), counted, f"{bestj:.2f}", str(best[0]) if best else "–", refname]
        row = next(r for r in s21 if (r[0], r[1], r[2]) == key)
        if exp != row[3:]:
            diffs.append((key, row[3:], exp))
    chk("Table S21: 15 dong; so ung vien, hang cua ung vien dem cho pocket thu hai, Jaccard cao nhat voi pocket thu hai (sau khi bo unknown), hang va pocket tham chieu - tinh lai tu aurka_pockets va c0_inputs", (len(grp), len(s21), diffs), (15, 15, []))

    # ================= S22 =================
    runs = list(csv.DictReader(open(RS / "d8_q_runs_2026-12-01.tsv", encoding="utf-8"), delimiter="\t"))
    k43 = {r["uniprot"] for r in inp if r["kind"] == "ref" and r["extra"] in ("T1", "T2", "T3")}
    s22 = {r[0]: r for r in table(text, "S22")}

    def row_of(rs):
        sh = [float(r["share"]) for r in rs]
        per = Counter(r["u"] for r in rs if float(r["share"]) >= 0.5)
        nprot = len({r["u"] for r in rs})
        dif = [float(r["c1"]) - float(r["c0"]) for r in rs]
        return [str(len(rs)), str(sum(x >= 0.5 for x in sh)), str(sum(x >= 0.3 for x in sh)), str(sum(x >= 0.7 for x in sh)), f"{sum(1 for u in {r['u'] for r in rs} if per[u] >= 2)} of {nprot}",
                f"{statistics.median(sh):.2f}", f"{statistics.median(float(r['cover']) for r in rs):.2f}", f"{sum(int(r['clash']) for r in rs)} of {sum(int(r['nsamp']) for r in rs)}",
                sum(x < 0 for x in dif), sum(x == 0 for x in dif), f"{statistics.median(dif):.2f}"]
    for key, rs in (("Probe runs, 44 proteins", runs), ("Probe runs, 43 kinases of the pocket analysis", [r for r in runs if r["u"] in k43])):
        got = row_of(rs)
        row = s22[key]
        n = int(row[9].split(" of ")[0])
        ok = got[:8] == row[1:9] and got[8] <= n <= got[8] + got[9] and got[10] == row[10]
        chk(f"Table S22 '{key}': 8 o dau va trung vi chenh tinh lai tu d8_q_runs; 'cap thap hon' {n} nam trong {got[8]}..{got[8] + got[9]} (bang chay chi co 3 chu so thap phan)", ok, True)
    aur = list(csv.DictReader(open(RS / "d8_aurka_samples_2026-12-01.tsv", encoding="utf-8"), delimiter="\t"))
    sh = [float(r["share"]) for r in aur]
    chk("Table S22 AURKA: 21 mau; share >= 0.5, 0.3, 0.7 = 19, 19, 18; trung vi share 0.93; trung vi do phu 0.79; ligand trong 4 A cua ADP 1/21",
        (len(aur), sum(x >= 0.5 for x in sh), sum(x >= 0.3 for x in sh), sum(x >= 0.7 for x in sh), f"{statistics.median(sh):.2f}", f"{statistics.median(float(r['cover']) for r in aur):.2f}", sum(float(r["d_lig_adp"]) <= 4.0 for r in aur)),
        (21, 19, 19, 18, "0.93", "0.79", 1))
    chk("Table S22 dong AURKA dung nhu trong bai", s22["Co-folding of AURKA with seven ligands, condition c1"][1:5] + s22["Co-folding of AURKA with seven ligands, condition c1"][6:9], ["21", "19", "19", "18", "0.93", "0.79", "ligand within 4 Å of ADP: 1 of 21"])

    # ================= S23 (d10, 6 A), S24 (e2), S25 (d9) =================
    D10 = list(csv.DictReader(open(RS / "d10_counts_link6_2026-12-02.tsv", encoding="utf-8"), delimiter="\t"))
    rows7 = lambda D, v, m, s: [r for r in D if (r["variant"], r["method"], r["split"]) == (v, m, s)]
    den = {"1": 31, "2": 17, "3": 14}
    rows = table(text, "S23")
    diffs = []
    for r in rows:
        R = rows7(D10, "V6", MET[r[0]], SPL[r[1]])
        mean = lambda col, d: statistics.mean(int(x[col]) / d for x in R)
        exp = [f"{statistics.mean(int(x['cand']) / 43 for x in R):.1f}", f3(mean("h1", 43)), f3(mean("h3", 43))]
        if len(R) == 1:
            lo, _, hi = R[0]["ci3"].partition("-")
            exp.append(f"{lo}–{hi}")
        else:
            exp.append("–")
        exp += [f3(mean("h5", 43)), f3(mean("h10", 43))] + [f3(mean(f"t{t}a", den[t])) for t in "123"] + [f3(mean(f"t{t}b", den[t])) for t in "123"]
        if exp != r[2:]:
            diffs.append((r[:2], r[2:], exp))
    chk("Table S23: 9 dong x 12 cot = d10 (lien ket 6 A)", (len(rows), diffs), (9, []))
    E2 = (RS / "e2_density_peaks_2026-12-01.md").read_text(encoding="utf-8")
    sec = None
    E2T = defaultdict(dict)
    for ln in E2.splitlines():
        if ln.startswith("## "):
            sec = ln[3:].strip()
        elif ln.startswith("| ") and "---" not in ln and not ln.startswith("| Phuong"):
            c = [x.strip() for x in ln.strip().strip("|").split("|")]
            E2T[sec if sec else "main"][(c[0], c[1])] = c[2:]
    main_e2 = {}
    for ln in E2.split("\n## ")[0].splitlines():
        if ln.startswith("| ") and "---" not in ln and not ln.startswith("| Phuong"):
            c = [x.strip() for x in ln.strip().strip("|").split("|")]
            main_e2[(c[0], c[1])] = c[2:]
    rt = lambda x, d: round(float(x.split()[0]) * d) / d
    s24 = table(text, "S24")
    diffs = []
    D7 = list(csv.DictReader(open(RS / "d7_counts_2026-12-01_p6.tsv", encoding="utf-8"), delimiter="\t"))
    D11 = list(csv.DictReader(open(RS / "d11_counts_density_domain_2026-12-02.tsv", encoding="utf-8"), delimiter="\t"))
    for r in s24:
        meth, built, sp = r[0], r[1], r[2]
        if built.startswith("own"):
            R = rows7(D7, "V0", "P2", "-")
            exp = [f"{statistics.mean(int(x['cand']) / 43 for x in R):.1f}"] + [f3(int(R[0][c]) / 43) for c in ("h1", "h3", "h5", "h10")] + [f3(int(R[0][f"t{t}a"]) / den[t]) for t in "123"] + [f3(int(R[0]["t3b"]) / 14)]
        elif built.startswith("single"):
            R = rows7(D7, "V0", MET[meth], SPL[sp])
            mk = (lambda v: f3(v[0])) if len(R) == 1 else ms
            exp = [f"{statistics.mean(int(x['cand']) / 43 for x in R):.1f}"] + [mk([int(x[c]) / 43 for x in R]) for c in ("h1", "h3", "h5", "h10")] + [mk([int(x[f"t{t}a"]) / den[t] for x in R]) for t in "123"] + [mk([int(x["t3b"]) / 14 for x in R])]
        elif sp == "domain clusters":   # density peaks on the domain split (d11; rules 10_rules_density_peaks_domain_2026-12-02.md)
            R = rows7(D11, "H0", MET[meth], "dom")
            exp = [f"{statistics.mean(int(x['cand']) / 43 for x in R):.1f}"] + [ms([int(x[c]) / 43 for x in R]) for c in ("h1", "h3", "h5", "h10")] + [ms([int(x[f"t{t}a"]) / den[t] for x in R]) for t in "123"] + [ms([int(x["t3b"]) / 14 for x in R])]
        else:
            name = meth if meth.startswith("Probe") else None
            if name:
                nm = {"Probe-only, fragments alone (c0)": "Probe-only c0 (max)", "Probe-only, with ADP (c1)": "Probe-only c1 (max)"}[meth]
                keys = [nm]
            else:
                keys = [f"{meth} [s{s}]" for s in (2026, 2027, 2028)]
            hp = "H density peaks"
            mk = (lambda v: f3(v[0])) if len(keys) == 1 else ms
            cand = [float(main_e2[(k, hp)][4]) for k in keys]
            exp = [f"{statistics.mean(cand):.1f}"] + [mk([rt(main_e2[(k, hp)][i], 43) for k in keys]) for i in range(4)]
            exp += [mk([rt(E2T[f"Tang T{t}"][(k, hp)][1], den[str(t)]) for k in keys]) for t in (1, 2, 3)] + [mk([rt(E2T["Tang T3"][(k, hp)][3], 14) for k in keys])]
        if exp != r[3:]:
            diffs.append((r[:3], r[3:], exp))
    chk("Table S24: 13 dong x 9 cot = d7 (V0), e2 (density peaks, split seq; Top-k lam tron ve so dem) va d11 (density peaks, split dom)", (len(s24), diffs), (13, []))
    # C577-C579 (density peaks on the domain split, d11) and C530 / C574 numbers, from the counts of d11, d7 and e2
    top3 = lambda R, m, sp, d=43, k="h3": ms([int(x[k]) / d for x in rows7(R, R[0]["variant"], m, sp)])
    cn = lambda R, m, sp: f"{statistics.mean(int(x['cand']) / 43 for x in rows7(R, R[0]['variant'], m, sp)):.1f}"
    chk("C577 domain, density peaks: candidatos/kinase y Top-3 de Q y DC", (cn(D11, "Q", "dom"), cn(D11, "DC", "dom"), top3(D11, "Q", "dom"), top3(D11, "DC", "dom")), ("4.8", "4.8", "0.217 ± 0.027", "0.163 ± 0.047"))
    chk("C577 domain, single linkage (d7 V0): Top-3 de Q y DC", (top3(D7, "Q", "dom"), top3(D7, "DC", "dom")), ("0.062 ± 0.036", "0.039 ± 0.013"))
    chk("C577 seq, density peaks: Top-3 de Q y DC", (ms([rt(main_e2[(f"ESM2+Probe+MCNN [s{y}]", "H density peaks")][1], 43) for y in (2026, 2027, 2028)]), ms([rt(main_e2[(f"DeepCoF-MCNN [s{y}]", "H density peaks")][1], 43) for y in (2026, 2027, 2028)])), ("0.248 ± 0.071", "0.233 ± 0.040"))
    chk("C578 T3 Top-3 domain (Q, DC) y seq (Q, DC) con density peaks", (top3(D11, "Q", "dom", 14, "t3a"), top3(D11, "DC", "dom", 14, "t3a"), top3(D11, "Q", "seq", 14, "t3a"), top3(D11, "DC", "seq", 14, "t3a")), ("0.071 ± 0.000", "0.119 ± 0.041", "0.071 ± 0.071", "0.000 ± 0.000"))
    chk("C579 domain dp < seq dp en Top-3 (Q, DC) y subida desde single linkage", (statistics.mean(int(x["h3"]) for x in rows7(D11, "H0", "Q", "dom")) < statistics.mean(int(x["h3"]) for x in rows7(D11, "H0", "Q", "seq")), statistics.mean(int(x["h3"]) for x in rows7(D11, "H0", "DC", "dom")) < statistics.mean(int(x["h3"]) for x in rows7(D11, "H0", "DC", "seq"))), (True, True))
    # S25
    D9, sec = defaultdict(dict), None
    for ln in (RS / "d9_main_tables_2026-12-02.md").read_text(encoding="utf-8").splitlines():
        if ln.startswith("## "):
            sec = ln[3:].strip()
        elif sec and ln.startswith("| ") and "---" not in ln and not ln.startswith("| Phuong"):
            c = [x.strip() for x in ln.strip().strip("|").split("|")]
            D9[sec][c[0]] = c[1:]
    s25 = table(text, "S25")
    diffs = []
    for r in s25:
        meth, sp = r[0], r[1]
        s = SPL[sp]
        R = rows7(D7, "V0", MET[meth], s)
        keys = {"P2Rank": ["P2Rank (hang goc)"], "Probe-only, fragments alone (c0)": ["Probe-only c0 (max)"], "Probe-only, with ADP (c1)": ["Probe-only c1 (max)"]}.get(meth, [f"{meth} [s{x}]" for x in (2026, 2027, 2028)])
        mk = (lambda v: f3(v[0])) if len(keys) == 1 else ms
        main = [mk([int(x[c]) / 43 for x in R]) for c in ("h1", "h3", "h10")]
        suf = "" if s in ("-", "seq") else "_clean"
        outs = []
        for u in ("U2", "U1"):
            tb = D9[f"d9_{u}{suf}"]
            outs += [mk([rt(tb[k][i], 43) for k in keys]) for i in (0, 1, 3)]
        exp = main + outs
        if exp != r[2:]:
            diffs.append((r[:2], r[2:], exp))
    chk("Table S25: 7 dong x 9 cot = d7 (V0, 'positive only') va d9 (U2 = 'positive and unknown', U1 = 'reference verified only')", (len(s25), diffs), (7, []))
    out = ["# Kiem lai Supplementary Tables S18-S25 – 2026-12-02", "",
           "S18-S20 doi chieu `experiments/results/e3_valid_and_test_2026-11-28.md` va `curves_typeIV58_2026-11-29.json`; S21 tinh lai Jaccard giua tung ung vien cua AURKA va pocket thu hai (sau khi bo residue unknown) tu `aurka_pockets_2026-12-01.tsv` va `c0_inputs`; S22 tu `d8_q_runs` va `d8_aurka_samples`; S23 tu `d10_counts_link6`; S24 tu d7 va `e2_density_peaks`; S25 tu d7 va `d9_main_tables`. Khong tinh lai tung ung vien (khong co cau truc apo) va khong tinh lai bootstrap.", "",
           "| Muc | Tinh lai | Trong bai | Ket qua |", "|---|---|---|---|"] + L + ["", f"Tong: {len(L)} dong, {bad[0]} khac."]
    return out, bad[0]


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        assert unpack("1-3,9") == {1, 2, 3, 9}
        assert jac({1, 2, 3}, {2, 3, 4}, {4}) == 2 / 3
        assert jac(set(), set(), set()) == 0.0
        assert ms([0.1, 0.2, 0.3]) == "0.200 ± 0.100"
        print("selftest ok")
        sys.exit(0)
    out, n = main()
    (B / "manuscript" / "claim_checks_suppl2_2026-12-02.md").write_text("\n".join(out) + "\n", encoding="utf-8", newline="\n")
    print("\n".join(out[6:]))
