"""Kiem lai Methods 2.3-2.8 o muc co the doi chieu bang file/ma local: so tham so cua 6 model va 19 cau hinh MCNN (cong thuc viet lai),
thong ke vi tri positive doc chuoi, chon cau hinh MCNN, kiem tra fragment, so dem/thoi gian tren server, sieu tham so trong ma huan luyen,
muc ngau nhien (viet lai AP/AUROC bang numpy), so lieu AURKA o 2.8.
Chay: python -X utf8 claim_checks_methods_2026-12-02.py [--selftest]. Chi doc; ghi manuscript/claim_checks_methods_2026-12-02.md."""
import csv, math, re, statistics as st, sys
from pathlib import Path

import numpy as np

B = Path(__file__).resolve().parents[2]
DS, EX, TL = B / "dataset_v2", B / "experiments", B / "tools"
MS = B / "manuscript" / "manuscript_tagged.md"


def lin(i, o):
    return i * o + o


def params(d=1280, windows=(4, 8, 16), groups="", dg=5, proj_in=1280):
    """so tham so cua MCNN (rong d); groups con cua 'SGQ'. Cong thuc tu mo ta trong bai, khong goi PyTorch."""
    n = 2 * proj_in  # LayerNorm cua embedding
    if d != proj_in:
        n += lin(proj_in, d)
    if "S" in groups:
        n += 2 * lin(384, 32) + 2 * 2 * 32 + 2 * lin(32, d) + lin(d + 64, 2)
    if "G" in groups:
        n += lin(dg, d)
    if "Q" in groups:
        n += lin(4, d)
    n += sum(d * k + d for k in windows)  # tich chap theo kenh: k trong so + 1 bias moi kenh
    n += lin(d, 64) + lin(64, 1)
    return n


def mlp_params():
    return lin(1280, 64) + 2 * 64 + lin(64, 64) + lin(64, 1)


def ap_auc(y, s):
    """AP (dang bac thang) va AUROC (hang trung binh khi hoa) cho diem lien tuc, khong co ties."""
    o = np.argsort(-s, kind="stable")
    yy = y[o]
    tp = np.cumsum(yy)
    prec = tp / np.arange(1, len(y) + 1)
    ap = float((prec * yy).sum() / yy.sum())
    r = np.empty(len(s))
    r[np.argsort(s, kind="stable")] = np.arange(1, len(s) + 1)
    n1 = yy.sum()
    n0 = len(y) - n1
    auc = float((r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))
    return ap, auc


def main():
    L, bad = [], [0]

    def chk(name, got, exp):
        ok = str(got) == str(exp)
        bad[0] += not ok
        L.append(f"| {name} | {got} | {exp} | {'ok' if ok else 'KHAC'} |")

    def info(name, t):
        L.append(f"| {name} | {t} | | thong tin |")

    text = MS.read_text(encoding="utf-8")
    srv = (EX / "server_counts_2026-11-28.txt").read_text(encoding="utf-8")
    # --- A. tham so
    chk("C062 ESM2+MLP: 81,984 + 128 + 4,160 + 65 = 86,337", (lin(1280, 64), 2 * 64, lin(64, 64), lin(64, 1), mlp_params()), (81984, 128, 4160, 65, 86337))
    chk("C128 ESM2+MCNN: LN 2,560; ba tich chap 6,400, 11,520, 21,760 (cong 39,680); dau 82,049; tong 124,289",
        (2 * 1280, [1280 * k + 1280 for k in (4, 8, 16)], sum(1280 * k + 1280 for k in (4, 8, 16)), lin(1280, 64) + lin(64, 1), params()), (2560, [6400, 11520, 21760], 39680, 82049, 124289))
    chk("C128 ti le 124,289 / 86,337 ~ 1.4", round(124289 / 86337, 1), 1.4)
    exp = {"ESM2+MLP": 86337, "ESM2+MCNN": 124289, "ESM2+Pairformer+MCNN": 236227, "ESM2+Geometry+MCNN": 131969, "ESM2+Probe+MCNN": 130689, "DeepCoF-MCNN": 250307}
    got = {"ESM2+MLP": mlp_params(), "ESM2+MCNN": params(), "ESM2+Pairformer+MCNN": params(groups="S"), "ESM2+Geometry+MCNN": params(groups="G"), "ESM2+Probe+MCNN": params(groups="Q"), "DeepCoF-MCNN": params(groups="SGQ")}
    chk("Table 3 so tham so tinh lai bang cong thuc (d_G = 5)", got, exp)
    t3 = {}
    i = text.index("**Table 3.")
    for ln in text[i:].splitlines()[1:]:
        if ln.startswith("|") and "---" not in ln and not ln.startswith("| Model"):
            c = [x.strip() for x in ln.strip("|").split("|")]
            t3[c[0]] = c[-1]
        elif t3:
            break
    chk("Table 3 cot Parameters trong bai", {k: int(v.replace(",", "")) for k, v in t3.items()}, exp)
    log = dict(re.findall(r"train_(ESM2-\w+(?:\+\w+)?) = [\d.]+ s, (\d+) parameters", srv))
    chk("so tham so ghi trong log huan luyen (server_counts) khop Table 3", sorted(int(v) for v in log.values()), sorted(exp.values()))
    chk("C316/C419 model kich thuoc: ESM2+MCNN voi cua so 4, 8, 16, 32, 64", params(windows=(4, 8, 16, 32, 64)), 249729)
    chk("C419 khac 250,307 la 578", 250307 - 249729, 578)
    chk("C216 W1 la 64 x 1,280 o model co MCNN: lin(1280,64) = 81,984", lin(1280, 64), 81984)
    # 19 cau hinh cua e3: tham so tinh lai
    e3 = (EX / "results" / "e3_mcnn_selection_2026-11-28.md").read_text(encoding="utf-8")
    ok_all, rows = True, []
    for ln in e3.splitlines():
        m = re.match(r"\| ([\d,]+) \| (\d+) \| (\d+) \| ([\d. /]+) \| ([\d.]+) \| ([\d.]+) \|", ln)
        if m:
            w = tuple(int(x) for x in m[1].split(","))
            d = int(m[2])
            rows.append((w, d, int(m[3]), [float(x) for x in m[4].split("/")], float(m[5]), float(m[6])))
    chk("C226 so cau hinh trong e3", len(rows), 19)
    bad_p = [(w, d, p, params(d, w, "SGQ")) for w, d, p, *_ in rows if params(d, w, "SGQ") != p]
    chk("C226 so tham so cua 19 cau hinh tinh lai bang cong thuc", bad_p, [])
    dev = max(max(abs(st.mean(v) - m), abs(st.stdev(v) - s)) for _, _, _, v, m, s in rows)
    chk("C226 trung binh va SD (n-1) cua 19 cau hinh tinh lai tu ba gia tri theo seed (sai lech < 2e-4 vi lam tron 4 chu so)", dev < 2e-4, True)
    info("C226 sai lech lon nhat giua tinh lai va file", f"{dev:.5f}")
    dflt = [r for r in rows if r[0] == (4, 8, 16) and r[1] == 1280][0]
    best = max(rows, key=lambda r: r[4])
    chk("C191 mac dinh: tb 0.1466, SD 0.0153; cao nhat 0.1477 (cua so 4, 8; 1280); hon 0.0011", (f"{st.mean(dflt[3]):.4f}", f"{st.stdev(dflt[3]):.4f}", best[0], best[1], f"{st.mean(best[3]):.4f}", f"{st.mean(best[3]) - st.mean(dflt[3]):.4f}"), ("0.1466", "0.0153", (4, 8), 1280, "0.1477", "0.0011"))
    chk("C191 0 trong 19 cau hinh vuot mac dinh hon SD cua mac dinh", sum(st.mean(r[3]) - st.mean(dflt[3]) > st.stdev(dflt[3]) for r in rows), 0)
    # --- B. thong ke vi tri positive
    pl = list(csv.DictReader(open(DS / "c1_protein_labels_typeIV58.tsv", encoding="utf-8"), delimiter="\t"))
    prot = {r["uniprot"]: (int(r["length"]), sorted(int(x) for x in r["pos"].split(",") if x)) for r in pl}
    tot = sum(len(p) for _, p in prot.values())
    chk("1,295 positive", tot, 1295)
    for w, e_obs, e_rnd in ((4, 92.6, 57.5), (8, 95.8, 69.4), (16, 97.8, 80.1)):
        near = sum(1 for _, p in prot.values() for x in p if any(0 < abs(x - y) <= w for y in p))
        exp_rnd = exp_pos = 0.0
        for Lp, p in prot.values():
            n = len(p)
            if n < 2:
                continue
            for i in range(1, Lp + 1):  # (a) ky vong khi n vi tri duoc chon ngau nhien deu tren chuoi
                nb = min(Lp, i + w) - max(1, i - w)
                exp_rnd += (n / Lp) * (1 - math.comb(Lp - 1 - nb, n - 1) / math.comb(Lp - 1, n - 1))
            for x in p:  # (b) nhu model_design_counts.py: giu vi tri cua tung positive that, cac positive con lai dat ngau nhien
                nb = min(Lp, x + w) - max(1, x - w)
                exp_pos += 1 - math.comb(Lp - 1 - nb, n - 1) / math.comb(Lp - 1, n - 1) if Lp - 1 - nb >= n - 1 else 1.0
        chk(f"C129 trong {w} residue: co positive khac (that; ky vong khi giu vi tri cua tung positive va dat cac positive con lai ngau nhien) %", (round(100 * near / tot, 1), round(100 * exp_pos / tot, 1)), (e_obs, e_rnd))
        info(f"C129 trong {w} residue: ky vong khi ca n vi tri deu ngau nhien (cach hieu khac cua 'placed at random')", round(100 * exp_rnd / tot, 1))
    runs = []
    for _, p in prot.values():
        r = 1
        for a, b in zip(p, p[1:]):
            if b == a + 1:
                r += 1
            else:
                runs.append(r)
                r = 1
        runs.append(r)
    chk("C129 so chuoi positive lien tiep, ty le chuoi 1 residue, trung vi, dai nhat", (len(runs), round(100 * sum(r == 1 for r in runs) / len(runs), 1), st.median(runs), max(runs)), (699, 60.5, 1, 15))
    wid = []
    for _, p in prot.values():
        a = p[0]
        prev = p[0]
        for x in p[1:]:
            if x - prev < 5:
                prev = x
            else:
                wid.append(prev - a + 1)
                a = prev = x
        wid.append(prev - a + 1)
    chk("C129 nhom positive cach nhau < 5: so nhom, trung vi, phan vi 90, rong nhat", (len(wid), float(st.median(wid)), float(np.percentile(wid, 90)), max(wid)), (328, 3.0, 11.0, 65))
    # --- C. fragment
    fr = (EX / "frag_independence_2026-11-24.txt").read_text(encoding="utf-8")
    chk("C144 cac so tuong tu Tanimoto lon nhat va so cau truc con (indole, 3-hydroxypyridine, 4-methylpiperidine)",
        (re.findall(r"F1 indole.*?max Tanimoto ([\d.]+).*?contained in (\d+) of 626", fr)[0], re.findall(r"3-hydroxypyridine\s+Oc1cccnc1\s+7\s+([\d.]+) \(\w+\)\s+in (\d+) of 626", fr)[0], re.findall(r"F3 4-methylpiperidine.*?max Tanimoto ([\d.]+).*?contained in (\d+) of 626", fr)[0]),
        (("0.462", "45"), ("0.364", "1"), ("0.240", "17")))
    chk("C143 benzamide: Tanimoto 1.000, UNU, PRKACA, 6SNX", all(s in fr for s in ("max Tanimoto 1.000 (UNU, PRKACA 6SNX", "F2 benzamide")), True)
    chk("C145 43 ma khong co cau truc; 626 da kiem tra; tong 669", all(s in fr for s in ("669 distinct", "626", "43 missing")), True)
    chk("C140 SMILES va so nguyen tu nang: indole 9, 3-hydroxypyridine 7, 4-methylpiperidine 7", ("c1ccc2[nH]ccc2c1        9 heavy atoms" in fr, "Oc1cccnc1       7" in fr, "CC1CCNCC1   7 heavy atoms" in fr), (True, True, True))
    # --- D. server
    S = lambda k: float(re.search(rf"^{k} = ([\d.]+)", srv, re.M)[1])
    chk("C202 apo: 3.7 gio, 92 s (298 residue) -> 817 s (1,132 residue)", (round(S("s_seconds_total") / 3600, 1), round(S("s_seconds_min")), round(S("s_seconds_max"))), (3.7, 92, 817))
    chk("C204 probe: 348 dau vao, 46.7 gio; hai protein dai nhat 5.8 va 6.0 gio", (int(S("q_inputs")), round(S("q_seconds_total") / 3600, 1), round(21043.1 / 3600, 1), round(S("q_seconds_max") / 3600, 1)), (348, 46.7, 5.8, 6.0))
    chk("C203 G: 55 file; 3 protein khong co anchor; 6 chi co aspartate", (int(S("g_files")), re.search(r"g_no_anchor = ([A-Z0-9, ]+?)(?: \(|$)", srv, re.M)[1].strip(), int(S("g_asp_only"))), (55, "P49759, Q13873, Q8NB16", 6))
    chk("C187/C188 phien ban: Boltz-2 2.2.1, torch 2.5.1+cu121, numpy 1.26.4, python 3.11.7; recycling 3, sampling 200", ("boltz 2.2.1" in (EX / "m3_notes.md").read_text(encoding="utf-8") and "python 3.11.7" in (EX / "m3_notes.md").read_text(encoding="utf-8") and "numpy 1.26.4" in (EX / "m3_notes.md").read_text(encoding="utf-8"), "recycling_steps = 3, sampling_steps = 200" in srv), (True, True))
    m3 = (EX / "m3_notes.md").read_text(encoding="utf-8")
    chk("C074 s (1, 298, 384), z (1, 298, 298, 128) tren CDK2 298 residue", "s (1, 298, 384)" in m3 and "z (1, 298, 298, 128)" in m3, True)
    chk("C113 972 residue dung 16,018 / 16,380 MiB voi 10 mau; 1,911 residue chua xong sau 37 phut", all(s in m3 for s in ("972", "16018 of 16380", "about 37 minutes")), True)
    lens = [v[0] for v in prot.values()]
    chk("C111 58 protein: tong N*N*128*2 byte = 5.8 GiB", round(sum(n * n for n in lens) * 128 * 2 / 2 ** 30, 1), 5.8)
    # --- E. sieu tham so trong ma huan luyen
    code = (TL / "e0_train_typeIV.py").read_text(encoding="utf-8")
    chk("C066 AdamW lr 1e-3, weight decay 1e-2; toi da 100 epoch; patience 10", all(s in code for s in ("AdamW(model.parameters(), lr=1e-3, weight_decay=1e-2)", "max_epochs=100, patience=10")), True)
    chk("C064/C065 pos_weight = am / duong cua phan huan luyen; BCE tren residue that", all(s in code for s in ("pos_weight=torch.tensor(nneg / npos", "reduction=\"none\"")), True)
    chk("C127 dropout 0.3 sau GELU cua dau va cua moi tich chap; C086 p_off 0.2", ("DROPOUT = 0.3" in code, "nn.GELU(), nn.Dropout(p)" in code, "F.gelu(c(" in code and "self.drop(" in code, "p_off 0.2" in srv), (True, True, True, True))
    chk("C064 batch 8 protein (cua ma, dong dau)", "batches of 8 proteins" in code, True)
    chk("C068 seed 2026 mac dinh; tuy chon --seed (2027, 2028) ghi vao ten arm", ("SEED = 2026" in code, 'a.arm += f"-s{a.seed}"' in code), (True, True))
    chk("C126 cua so cua tich chap k=16 nhin 7 truoc va 8 sau: pad ((k-1)//2, k//2)", ((16 - 1) // 2, 16 // 2), (7, 8))
    # --- F. muc ngau nhien
    sp = list(csv.DictReader(open(DS / "c4_split_k5_human58.tsv", encoding="utf-8"), delimiter="\t"))
    ys, pid, fold, clu = [], [], [], []
    for r in sp:
        Lp, pos = prot[r["uniprot"]]
        y = np.zeros(Lp)
        y[[i - 1 for i in pos]] = 1
        ys.append(y)
        pid += [r["uniprot"]] * Lp
        fold += [int(r["outer_fold"])] * Lp
        clu += [r["cluster_id"]] * Lp
    Y = np.concatenate(ys)
    pid, fold, clu = np.array(pid), np.array(fold), np.array(clu)
    chk("35,188 residue, 1,295 positive, 58 protein, 45 cum", (len(Y), int(Y.sum()), len(set(pid)), len(set(clu))), (35188, 1295, 58, 45))
    rng = np.random.default_rng(2026)
    acc = np.zeros(5)
    ndraw = 200
    cl_of = {u: c for u, c in zip(pid, clu)}
    for _ in range(ndraw):
        s = rng.random(len(Y))
        ap_p = {}
        for u in set(pid):
            m = pid == u
            ap_p[u] = ap_auc(Y[m], s[m])[0]
        byc = {}
        for u, a in ap_p.items():
            byc.setdefault(cl_of[u], []).append(a)
        mic, auc = ap_auc(Y, s)
        mf = fold != 0
        acc += [np.mean([np.mean(v) for v in byc.values()]), np.mean(list(ap_p.values())), mic, ap_auc(Y[mf], s[mf])[0], auc]
    acc /= ndraw
    exp_r = [0.0434, 0.0604, 0.0372, 0.0246, 0.5006]
    info("C192 muc ngau nhien tinh lai (numpy default_rng(2026), 200 lan; luong so ngau nhien khac voi script goc)", [round(float(x), 4) for x in acc])
    chk("C192 muc ngau nhien nam trong 0.002 so voi C273 o ca 5 do", all(abs(a - e) < 0.002 for a, e in zip(acc, exp_r)), True)
    # --- G. AURKA 2.8
    cc = (B / "manuscript" / "checks" / "aurka_case_counts_2026-11-28.txt").read_text(encoding="utf-8")
    g = lambda k: int(re.search(rf"^{k} = (\d+)", cc, re.M)[1])
    chk("C162 AURKA 403 residue, fold 2, cum 1 protein", (g("length"), g("fold"), g("cluster_size")), (403, 2, 1))
    chk("C164/C166 200 cau truc dung duoc; 284 ban sao; 9 nhom", (g("usable"), g("ncopy"), g("ngroups")), (200, 284, 9))
    chk("C169 pocket 1: 235 ban sao, 102 nucleotide, 56 residue; pocket 2: 36 ban sao, 32 ma, 36 entry, 1 nucleotide, 14 residue", (g("p1_copies"), g("p1_nuc"), g("p1_res"), g("p2_copies"), g("p2_codes"), g("p2_entries"), g("p2_nuc"), g("p2_res")), (235, 102, 56, 36, 32, 36, 1, 14))
    sp5 = (DS / "c5_label_split_O14965_2026-11-27.txt").read_text(encoding="utf-8")
    chk("C213 61 positive: 39 chi ngoai ATP, 10 chi ATP, 6 ca hai, 6 khong cham", re.findall(r"^\s*(nonatp|atp|both|unassigned)\s+(\d+)", sp5, re.M), [("nonatp", "39"), ("atp", "10"), ("both", "6"), ("unassigned", "6")])
    c7 = (DS / "c7_aurka_summary_2026-11-28.txt").read_text(encoding="utf-8")
    chk("C220 119 khong dot bien; 65 co dot bien (18 dang, 21 thay the); 16 truong khong cho thay the; 2 khong chuyen duoc", all(s in c7 for s in ("(WT): 119", "'?'): 16", "resolved mutation: 65", "distinct mutation forms (resolved): 18; distinct single substitutions: 21", "'S93R': 1", "'N85K': 1")), True)
    chk("C218 hai pocket chia se 3 residue; 7 pocket con lai moi pocket <= 4 ban sao", (sorted(set([169, 178, 182, 195, 280, 290]) & set([166, 169, 170, 175, 178, 179, 182, 183, 199, 200, 201, 202, 203, 206]) & set([143, 144, 162, 164, 169, 174, 177, 178, 181, 182, 195, 274, 276, 277, 280, 290])), [r for r in re.findall(r"^\s*(\d)\s+(\d+)\s+\d+\s+\d+\s+\d+\s+\d+\s+[\d.]+", (DS / "b10_pocket_by_mutant_O14965_thr05_2026-11-27.txt").read_text(encoding="utf-8"), re.M)][2:] == [("3", "4"), ("4", "4"), ("5", "1"), ("6", "1"), ("7", "1"), ("8", "1"), ("9", "1")]), ([169, 178, 182], True))
    b03 = (DS / "b10_pocket_by_mutant_O14965_2026-11-27.txt").read_text(encoding="utf-8")
    t1 = re.findall(r"^\s*(\d)\s+(\d+)\s+(\d+)\s+\d+\s+\d+\s+(\d+)\s+[\d.]+\s+([\d-]+)", b03, re.M)[:4]
    t5 = re.findall(r"^\s*(\d)\s+(\d+)\s+(\d+)\s+\d+\s+\d+\s+(\d+)\s+[\d.]+\s+([\d-]+)", (DS / "b10_pocket_by_mutant_O14965_thr05_2026-11-27.txt").read_text(encoding="utf-8"), re.M)[:4]
    chk("C170 nguong 0.3 va 0.5: pocket 1, 2 giong (ban sao, ma, residue, khoang); pocket 3, 4 khac", (t1[:2] == t5[:2], t1[2:] != t5[2:]), (True, True))
    chk("C180 pocket 2 ho: 183 -> 199 (nhay 16 trong chuoi; 15 vi tri o giua)", (199 - 183, 199 - 183 - 1), (16, 15))
    c8 = list(csv.DictReader(open(DS / "c8_aurka_ligands_2026-11-28.tsv", encoding="utf-8"), delimiter="\t"))
    ha = {r["code"]: r["atoms"] for r in c8 if r["code"] in ("5DN", "T4O", "JRW", "A6H", "A5W")}
    chk("C224 so nguyen tu nang: 5DN 21, T4O 33, JRW 23, A6H 16, A5W 20", [ha[k] for k in ("5DN", "T4O", "JRW", "A6H", "A5W")], ["21", "33", "23", "16", "20"])
    info("C224 VX6 33 nguyen tu va IBP 15 nguyen tu", "khong co trong file c8 (cot atoms trong cho VX6, khong co IBP); chua doi chieu")
    hdr = ("Cac muc chua kiem: sach phien ban/ket qua cua Boltz-2 (C106-C109), tai lieu goc (CAFE, Boltz-2, ESM-2), mo ta ma o dang van xuoi ngoai nhung dong da liet ke, cac so thoi gian (chi doc file tong), "
           "Kincore/CCD, AURKA tren RCSB (202 entry, 200 dung duoc: chi doc tu file dem).")
    out = ["# Kiem lai Methods §2.3-2.8 (phan doi chieu duoc bang file va ma local) – 2026-12-02", "",
           "Moi dong la mot phep so lai tu cac file local (cong thuc so tham so viet lai, thong ke vi tri positive tinh lai tu `c1_protein_labels_typeIV58.tsv`, `e3_mcnn_selection`, `frag_independence`, `server_counts`, ma `tools/e0_train_typeIV.py`, `aurka_case_counts`, `c5_*`, `c7_*`, `c8_*`). Muc ngau nhien dung numpy rieng (khong co scikit-learn o may nay), nen chi doi chieu voi sai so 0.002.", "",
           "| Muc | Tinh lai | Trong bai | Ket qua |", "|---|---|---|---|"] + L + ["", f"Tong: {len(L)} dong, {bad[0]} khac.", "", hdr]
    return out, bad[0]


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        assert params() == 124289 and params(groups="SGQ") == 250307 and mlp_params() == 86337
        y = np.array([1, 0, 1, 0.0])
        ap, auc = ap_auc(y, np.array([0.9, 0.8, 0.7, 0.1]))
        assert abs(ap - (1 + 2 / 3) / 2) < 1e-12 and abs(auc - 0.75) < 1e-12
        print("selftest ok")
        sys.exit(0)
    out, n = main()
    (B / "manuscript" / "claim_checks_methods_2026-12-02.md").write_text("\n".join(out) + "\n", encoding="utf-8")
    print("\n".join(out[6:]))
