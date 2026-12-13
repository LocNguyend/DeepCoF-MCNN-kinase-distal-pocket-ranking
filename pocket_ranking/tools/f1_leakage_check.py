"""F1: kiem ro ri cua split 70/15/15 va cua tap external (28_rules Phu luc K). Khong train, khong doc diem.
Cap duoc kiem: test voi train+validation; validation voi train; external (sau kinase dai) voi train+validation+test.
(a) chuoi day du: so cap khac vai tro trong file MMseqs2 da co (dataset_v2/mmseqs_hits_fullrule_117.tsv, identity >= 0,30 va coverage >= 0,8 hai chieu) va lang gieng gan nhat theo Smith-Waterman (b5_clusters.sw);
(b) domain xuc tac: so cap khac vai tro o identity >= 0,30 / 0,40 / 0,50 tren >= 150 cot, va lang gieng gan nhat. CD-HIT khong co va khong phan cum duoi 40% identity: khong dung.
  python -I -X utf8 f1_leakage_check.py [--selftest]      -> results_fixed/f1_leakage_check_2026-12-09.md va .tsv"""
import csv, importlib.util, itertools, pathlib, sys

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
spec = importlib.util.spec_from_file_location("d1", HERE / "d1_domain_split_audit.py"); d1 = importlib.util.module_from_spec(spec); spec.loader.exec_module(d1)
SIX = ("P00533", "Q9UM73", "P08069", "O14976", "Q9NSY1", "Q9Y5S2")
TS, MINCOLS = (0.30, 0.40, 0.50), 150
GENE = {}


def cross_pairs(roles):
    """Cac cap can kiem: test-(train,validation), validation-train, external-(train,validation,test). Moi cap mot lan, (a, b) voi a la ben 'sau' hon."""
    allowed = {("test", "train"), ("test", "validation"), ("validation", "train"), ("external", "train"), ("external", "validation"), ("external", "test")}
    return [(a, b) for a, b in itertools.permutations(sorted(roles), 2) if (roles[a], roles[b]) in allowed]


def covered(cols, la, lb): return cols >= 0.8 * la and cols >= 0.8 * lb


def selftest():
    roles = {"a": "test", "b": "train", "c": "validation", "d": "external", "e": "train"}
    cp = cross_pairs(roles)
    assert ("a", "b") in cp and ("a", "c") in cp and ("c", "b") in cp and ("d", "a") in cp and ("d", "e") in cp
    assert ("b", "e") not in cp and ("e", "b") not in cp and ("b", "a") not in cp and len(cp) == 9
    assert len(cp) == len(set(cp)) and all(roles[x] != "train" for x, _ in cp)
    assert covered(100, 120, 110) and not covered(100, 150, 110)
    t = "MKKFFDSRREQGSKVLYAHSEDLRGMAVRQTDWLPNCAEHIGY" * 4
    assert d1.sw(t, t) == (1.0, len(t))
    print("selftest ok: cap can kiem, coverage, Smith-Waterman")


def main():
    roles = {r["uniprot"]: r["role"] for r in csv.DictReader(open(ROOT / "pocket_ranking" / "s1_data" / "f1_split_70_15_15_2026-12-09.tsv", encoding="utf-8"), delimiter="\t")}
    assert len(roles) == 44 and not (set(SIX) & set(roles)); roles.update({u: "external" for u in SIX})
    seqs = d1.fasta(d1.DS / "c3_sequences.fasta"); dom, _ = d1.domains()
    for r in csv.DictReader(open(d1.DS / "kinase_domain_ranges_2026-11-24.tsv", encoding="utf-8"), delimiter="\t"): GENE[r["uniprot"]] = r["gene"]
    assert all(u in seqs and u in dom for u in roles), [u for u in roles if u not in dom]
    mm = [l.split("\t")[:2] for l in open(d1.DS / "mmseqs_hits_fullrule_117.tsv", encoding="utf-8") if l.strip()]
    mm_cross = [(a, b) for a, b in mm if a in roles and b in roles and a != b and roles[a] != roles[b]]
    mm_within = sum(1 for a, b in mm if a in roles and b in roles and a != b and roles[a] == roles[b])
    rows = []
    for a, b in cross_pairs(roles):
        di, dc = d1.sw(dom[a], dom[b]); fi, fc = d1.sw(seqs[a], seqs[b])
        rows.append(dict(a=a, b=b, role_a=roles[a], role_b=roles[b], dom_id=di, dom_cols=dc, full_id=fi, full_cols=fc, full_cov=covered(fc, len(seqs[a]), len(seqs[b]))))
    out = ["# F1 - kiem ro ri cua split va cua tap external (2026-12-09)", "", "Quy tac: Phu luc K cua `28_rules_fixed_split_70_15_15_2026-12-09.md`. Smith-Waterman cua `b5_clusters.sw` (xap xi MMseqs2), MMseqs2 la file da co cua du an.", "",
           f"## (a) Chuoi day du, MMseqs2 (identity >= 0,30, coverage >= 0,8 hai chieu), file da co: {len(mm)} dong, {mm_within} cap cung vai tro, **{len(mm_cross)} cap khac vai tro**" + (": " + ", ".join(f"{GENE.get(a, a)}({roles[a]})-{GENE.get(b, b)}({roles[b]})" for a, b in mm_cross) if mm_cross else ""), ""]
    pairs = {("test", "train/validation"): ("test", ("train", "validation")), ("validation", "train"): ("validation", ("train",)), ("external", "train/validation/test"): ("external", ("train", "validation", "test"))}
    out += ["## (b) Cap khac vai tro theo Smith-Waterman: so cap / tong cap kiem", "", "| nhom | domain >= 0,30 | domain >= 0,40 | domain >= 0,50 | chuoi day du identity >= 0,30 va coverage >= 0,8 | chuoi day du identity >= 0,30 (khong coverage, >= 150 cot) |", "|---|---|---|---|---|---|"]
    for (name, _), (ra, rbs) in pairs.items():
        sub = [r for r in rows if r["role_a"] == ra and r["role_b"] in rbs]
        dd = [sum(1 for r in sub if r["dom_id"] >= t and r["dom_cols"] >= MINCOLS) for t in TS]
        out.append(f"| {ra} - {'/'.join(rbs)} | " + " | ".join(f"{x}/{len(sub)}" for x in dd) + f" | {sum(1 for r in sub if r['full_id'] >= 0.30 and r['full_cov'])}/{len(sub)} | {sum(1 for r in sub if r['full_id'] >= 0.30 and r['full_cols'] >= MINCOLS)}/{len(sub)} |")
    leak = [r for r in rows if r["dom_id"] >= 0.50 and r["dom_cols"] >= MINCOLS]
    out += ["", "Cap domain >= 0,50 tren >= 150 cot khac vai tro (tieu chi tao split): " + (", ".join(f"{GENE.get(r['a'], r['a'])}({r['role_a']})-{GENE.get(r['b'], r['b'])}({r['role_b']}) {r['dom_id']:.3f}/{r['dom_cols']}" for r in leak) if leak else "khong co"), ""]
    out += ["## Lang gieng gan nhat cua tung protein o vai tro khac (domain: identity / so cot; chuoi day du: identity / so cot)", "", "| protein | vai tro | lang gieng domain gan nhat (vai tro) | domain | lang gieng chuoi gan nhat (vai tro) | chuoi day du |", "|---|---|---|---|---|---|"]
    for u in sorted([u for u in roles if roles[u] in ("test", "validation", "external")], key=lambda u: ({"test": 0, "validation": 1, "external": 2}[roles[u]], u)):
        mine = [r for r in rows if r["a"] == u]
        bd = max(mine, key=lambda r: (r["dom_id"] if r["dom_cols"] >= MINCOLS else 0, r["dom_cols"])); bf = max(mine, key=lambda r: (r["full_id"] if r["full_cols"] >= MINCOLS else 0, r["full_cols"]))
        out.append(f"| {GENE.get(u, u)} ({u}) | {roles[u]} | {GENE.get(bd['b'], bd['b'])} ({bd['role_b']}) | {bd['dom_id']:.3f} / {bd['dom_cols']} | {GENE.get(bf['b'], bf['b'])} ({bf['role_b']}) | {bf['full_id']:.3f} / {bf['full_cols']} |")
    out += ["", "Lang gieng gan nhat chi tinh cap co >= 150 cot can duoc. Cap domain nghia la doan domain xuc tac (kin_start..kin_end)."]
    txt = "\n".join(out) + "\n"
    res = ROOT / "pocket_ranking" / "results_fixed"
    (res / "f1_leakage_check_2026-12-09.md").write_text(txt, encoding="utf-8", newline="\n")
    head = list(rows[0])
    (res / "f1_leakage_check_2026-12-09.tsv").write_text("\n".join(["\t".join(head)] + ["\t".join(f"{r[h]:.4f}" if isinstance(r[h], float) else str(r[h]) for h in head) for r in rows]) + "\n", encoding="utf-8", newline="\n")
    print(txt)


if __name__ == "__main__":
    selftest() if sys.argv[1:] == ["--selftest"] else main()
