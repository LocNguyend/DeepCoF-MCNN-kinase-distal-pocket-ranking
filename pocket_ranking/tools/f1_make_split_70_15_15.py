"""F1: chia CO DINH 70/15/15 theo cum domain, AURKA o test. Quy tac: pocket_ranking/28_rules_fixed_split_70_15_15_2026-12-09.md (F1-F4, A1-A5).
Chi dung so dem cua du lieu (nhan S1, reference pocket T1-T3, cap domain); khong doc diem cua model nao.

  python -I -X utf8 f1_make_split_70_15_15.py [--selftest]   (khong can torch; moi may chay duoc)
Ra: s1_data/f1_split_70_15_15_2026-12-09.tsv (uniprot, cluster_id, role) va f1_split_70_15_15_2026-12-09_summary.txt
Thuat toan (F3): cum domain cua s1_data/s1_split_domain_2026-12-04.tsv (35 cum); cum AURKA vao test truoc; con lai sap theo sha256(f"{SEED}:{d}:{cum}"),
d = 0,1,2,...; test them cum cho den >= 7 kinase (bo cum lam tong > 8); validation them cum cho den >= 6 kinase (bo cum lam tong > 7); train la phan con lai;
nhan lan boc d dau tien thoa A1-A5; sau 10000 lan khong thoa thi dung.
shortcut: tieu chi A1-A3 la gia tri mac dinh do tac gia (Loc 2026-12-09 'chay luon'), khong toi uu."""
import csv, hashlib, pathlib, sys
from collections import Counter, defaultdict

SEED, NMAX, AURKA = "20261209", 10000, "O14965"
HERE = pathlib.Path(__file__).resolve().parent
PR = HERE.parent
DOM, LAB, POCK, PAIRS = (PR / "s1_data" / "s1_split_domain_2026-12-04.tsv", PR / "s1_data" / "s1_labels_single_2026-12-04.tsv",
                         PR / "results" / "b1_pockets_2026-12-01_res3.tsv", PR / "results" / "d1_pairs_2026-12-01.tsv")
OUT = PR / "s1_data" / "f1_split_70_15_15_2026-12-09.tsv"


def tsv(p): return list(csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"))


def n_pos(s):
    n = 0
    for t in filter(None, s.split(",")):
        a, _, b = t.partition("-"); n += int(b or a) - int(a) + 1
    return n


def data():
    dom = {r["uniprot"]: r["cluster_id"] for r in tsv(DOM)}
    lab = tsv(LAB)
    npos = {r["uniprot"]: n_pos(r["pos"]) for r in lab}
    assert len(dom) == 44 and set(dom) == set(npos) and sum(npos.values()) == 984
    st = defaultdict(Counter)
    for p in tsv(POCK):
        if p["kind"] == "ref_distal" and p["stratum"] in ("T1", "T2", "T3"): st[p["uniprot"]][p["stratum"]] += 1
    assert sum(sum(c.values()) for c in st.values()) == 114 and len(st) == 43
    return dom, npos, st


def stats(units, npos, st):
    c = Counter()
    for u in units: c.update(st.get(u, {}))
    return dict(kin=len(units), end=sum(1 for u in units if st.get(u)), T1=c["T1"], T2=c["T2"], T3=c["T3"], pos=sum(npos[u] for u in units))


def accept(parts, npos, st):
    """A1-A3 (A4 va A5 kiem rieng). parts: {'test': [u], 'validation': [u], 'train': [u]} -> danh sach dieu kien hong."""
    t, v, r = (stats(parts[k], npos, st) for k in ("test", "validation", "train"))
    bad = []
    if not (7 <= t["kin"] <= 8 and AURKA in parts["test"]): bad.append("A1 test 7-8 kinase gom AURKA")
    if t["end"] < 6: bad.append("A1 >= 6 kinase thuoc mau so")
    if t["T1"] < 6 or t["T2"] < 2 or t["T3"] < 2: bad.append("A1 tang T1>=6 T2>=2 T3>=2")
    if not (98 <= t["pos"] <= 246): bad.append("A1 duong 98-246")
    if not (6 <= v["kin"] <= 7 and v["pos"] >= 79): bad.append("A2 validation 6-7 kinase, >= 79 duong")
    if not (r["kin"] >= 29 and r["pos"] >= 590): bad.append("A3 train >= 29 kinase, >= 590 duong")
    return bad


def draw(d, dom, npos, st):
    cl = defaultdict(list)
    for u, c in dom.items(): cl[c].append(u)
    a = dom[AURKA]
    order = sorted((c for c in cl if c != a), key=lambda c: hashlib.sha256(f"{SEED}:{d}:{c}".encode()).hexdigest())
    parts = {"test": list(cl[a]), "validation": [], "train": []}
    left = []
    for c in order:
        if len(parts["test"]) < 7 and len(parts["test"]) + len(cl[c]) <= 8: parts["test"] += cl[c]
        else: left.append(c)
    rest = []
    for c in left:
        if len(parts["validation"]) < 6 and len(parts["validation"]) + len(cl[c]) <= 7: parts["validation"] += cl[c]
        else: rest.append(c)
    parts["train"] = [u for c in rest for u in cl[c]]
    return {k: sorted(v) for k, v in parts.items()}, cl


def leak_pairs(parts, dom):
    """A4: cap domain identity >= 0,50 va >= 150 cot ma khac vai tro (hoac cum domain bi tach)."""
    role = {u: k for k, v in parts.items() for u in v}
    bad = [(r["a"], r["b"]) for r in tsv(PAIRS) if r["a"] in role and r["b"] in role and float(r["identity"]) >= 0.50 and int(r["cols"]) >= 150 and role[r["a"]] != role[r["b"]]]
    split_cl = [c for c in set(dom.values()) if len({role[u] for u in dom if dom[u] == c}) > 1]
    return bad, split_cl


def build(out=OUT):
    dom, npos, st = data()
    for d in range(NMAX):
        parts, cl = draw(d, dom, npos, st)
        bad = accept(parts, npos, st)
        lk, sc = leak_pairs(parts, dom)
        assert sum(len(v) for v in parts.values()) == 44 and not (set(parts["test"]) & set(parts["train"]))
        if not bad and not lk and not sc: break
    else:
        raise SystemExit(f"khong lan boc nao trong {NMAX} thoa A1-A5; dung, khong noi tieu chi")
    role = {u: k for k, v in parts.items() for u in v}
    with open(out, "w", encoding="utf-8", newline="\n") as o:
        w = csv.writer(o, delimiter="\t", lineterminator="\n"); w.writerow(["uniprot", "cluster_id", "role"])
        for u in sorted(dom): w.writerow([u, dom[u], role[u]])
    gene = {p["uniprot"]: p["gene"] for p in tsv(POCK) if p["kind"] == "atp"}
    lines = [f"F1 split co dinh 70/15/15 theo cum domain, seed {SEED}, lan boc d = {d} (lan dau thoa A1-A5), 44 protein, 35 cum domain, duong 984"]
    for k in ("test", "validation", "train"):
        s = stats(parts[k], npos, st)
        lines.append(f"{k}: {s['kin']} kinase ({s['end']} thuoc mau so endpoint), pocket tham chieu T1 {s['T1']} T2 {s['T2']} T3 {s['T3']}, duong {s['pos']}: " + ", ".join(gene.get(u, u) for u in parts[k]))
    lines.append(f"A4: 0 cap domain >= 0,50 khac vai tro, 0 cum bi tach; A5: tong 44 protein, 984 duong")
    open(str(out).replace(".tsv", "_summary.txt"), "w", encoding="utf-8", newline="\n").write("\n".join(lines) + "\n")
    print("\n".join(lines))


def selftest():
    dom, npos, st = data()
    parts, cl = draw(0, dom, npos, st)
    assert sorted(u for v in parts.values() for u in v) == sorted(dom) and AURKA in parts["test"]
    assert all(len({k for k, v in parts.items() for u in v if dom[u] == c}) == 1 for c in cl), "mot cum bi tach"
    assert draw(0, dom, npos, st)[0] == parts, "phai tat dinh"
    assert any(draw(d, dom, npos, st)[0] != parts for d in range(1, 5)), "lan boc khac nhau phai cho split khac nhau"
    # accept bat duoc cac loi: dua AURKA ra khoi test, hoac dua tat ca vao train
    bad = dict(parts); bad["test"] = [u for u in parts["test"] if u != AURKA]; bad["train"] = parts["train"] + [AURKA]
    assert accept(bad, npos, st), "split khong co AURKA o test phai bi chan"
    assert accept({"test": parts["test"][:3], "validation": parts["validation"], "train": parts["train"] + parts["test"][3:]}, npos, st), "test qua nho phai bi chan"
    lk, sp = leak_pairs(parts, dom); assert isinstance(lk, list) and isinstance(sp, list)
    # cap domain >= 0,50 cua tap goc phai bi bat khi tach: dat hai cum cung tap cap vao hai vai tro
    pair = next((r for r in tsv(PAIRS) if r["a"] in dom and r["b"] in dom and float(r["identity"]) >= 0.5 and int(r["cols"]) >= 150), None)
    if pair:
        fake = {"test": [pair["a"]], "validation": [pair["b"]], "train": [u for u in dom if u not in (pair["a"], pair["b"])]}
        assert leak_pairs(fake, dom)[0], "leak_pairs phai bat cap bi tach"
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        o = pathlib.Path(td) / "s.tsv"; build(o)
        a = o.read_bytes(); build(o); assert a == o.read_bytes(), "build phai tai tao dung tung byte"
    print("selftest ok")


if __name__ == "__main__":
    selftest() if "--selftest" in sys.argv else build()
