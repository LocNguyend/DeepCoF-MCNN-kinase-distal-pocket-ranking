"""D7: chay cho du cac phep kiem do ben da khai bao (phu luc F cua pocket_ranking/05_rules_predicted_pocket_2026-12-01.md).

CHAY TREN SERVER, chi dung CPU, canh c1:
  cd C:/jupyter/Luck/ATPbinding-botlz/boltz_e0
  python -I -X utf8 pocket_ranking_in/d7_declared_checks.py [--selftest]

Khong dinh nghia lai gi: make_pockets, read_q, run_method cua c1; moi bien the doi dung mot tham so.
Ra: pocket_ranking_out/d7/d7_counts.tsv - SO DEM NGUYEN cho tung lan chay (mau so 43 kinase; T1 31, T2 17,
T3 14 kinase; 114 reference pocket), de may local tu tinh ti le va do lech chuan.
"""
import importlib.util, pathlib, sys

ARGV = sys.argv
ROOT = pathlib.Path(ARGV[ARGV.index("--root") + 1] if "--root" in ARGV else "C:/jupyter/Luck/ATPbinding-botlz/boltz_e0")
HERE = pathlib.Path(__file__).resolve().parent
SPLITS = (("seq", ""), ("ref", "gpuref-"), ("dom", "clean-"))
#        ten, so hat giong, nguong Jaccard, cach gop diem probe
VARIANTS = (("V0", 60, 0.25, "max"), ("V1", 40, 0.25, "max"), ("V2", 100, 0.25, "max"),
            ("V3", 60, 0.1, "max"), ("V4", 60, 0.5, "max"), ("V5", 60, 0.25, "mean"))
HEAD = "variant method split seed cand h1 h3 h5 h10 t1a t2a t3a t1b t2b t3b cov1 cov3 cov5 cov10 atp atp1 ci3".split()


def load_c1():
    spec = importlib.util.spec_from_file_location("c1", HERE / "c1_pocket_ranking.py")
    c1 = importlib.util.module_from_spec(spec)
    sys.argv = ["c1", "--root", str(ROOT)]          # c1 doc --root luc import
    spec.loader.exec_module(c1)
    return c1


def counts(c1, res, single):
    r = [sum(res["n_cand"])] + [sum(res["hits"][k].values()) for k in c1.KS]
    r += [sum(res["hits_t"][t][k].values()) for k in (3, 10) for t in ("T1", "T2", "T3")]
    r += [res["cov"][k] for k in c1.KS]
    r += [sum(1 for a in res["atp_ranks"] if a), sum(1 for a in res["atp_ranks"] if a == 1)]
    lo, hi = c1.boot_ci(res["hits"][3], res["clu"])
    return r + [f"{lo:.3f}-{hi:.3f}" if single else "-"]


def wanted(variant, method, split):
    if variant == "V5":
        return method in ("c0", "c1")
    return not (method == "P2" and variant in ("V1", "V2"))


def run_all(c1, variants, splits):
    """-> (variant, method, split, seed, ten theo cach goi cua c1, ket qua cua run_method)"""
    refs, atp, unk, clu, length = c1.read_reference()
    prot = sorted(refs)
    coords = {u: c1.read_apo(u) for u in prot}
    preds = {}
    for split, prefix in splits:
        for method, label in (("Q", "ESM2+Probe+MCNN"), ("DC", "DeepCoF-MCNN")):
            for fn in c1.MODELS[label]:
                seed = fn.rsplit("-s", 1)[1] if fn.endswith(("7", "8")) else "2026"
                preds[(method, split, seed)] = (f"{label} [s{seed}]", c1.read_pred(prefix + fn))
    p2 = {u: c1.read_p2rank(u) for u in prot}
    for v, nseed, thr, agg in variants:
        todo = []
        if wanted(v, "P2", "-"):
            todo.append(("P2", "-", "-", "P2Rank (hang goc)", {u: [dict(p) for p in p2[u]] for u in prot}))
        for cond in ("0", "1"):
            sc = {u: c1.read_q(u, cond, agg)[0] for u in prot}
            todo.append(("c" + cond, "-", "-", f"Probe-only c{cond} (max)",
                         {u: c1.make_pockets(sc[u], coords[u], nseed) for u in prot}))
        for (method, split, seed), (name, sc) in preds.items():
            if wanted(v, method, split):
                todo.append((method, split, seed, name, {u: c1.make_pockets(sc[u], coords[u], nseed) for u in prot}))
        for method, split, seed, name, pk in todo:
            if wanted(v, method, split):
                yield v, method, split, seed, name, c1.run_method(name, pk, refs, atp, unk, clu, thr=thr)


def selftest():
    c1 = load_c1()
    date = c1.newest("c0_inputs_*.tsv").stem.replace("c0_inputs_", "")
    main_rows, robust, sec = {}, {}, ""
    for line in (c1.OUTD / f"c1_main_table_{date}.md").read_text(encoding="utf-8").splitlines():
        if line.startswith("## "):
            sec = line
        c = [x.strip() for x in line.strip().strip("|").split("|")]
        if line.startswith("| ") and "[" in line.split("|", 2)[-1]:
            if len(c) == 6:
                main_rows.setdefault(c[0], c[1:5])
            elif len(c) == 5 and sec.startswith("## Do ben"):
                robust[c[0]] = c[1:5]
    assert len(main_rows) == 9 and len(robust) == 6, (len(main_rows), len(robust))
    suffix = {"V1": "hat giong 40", "V2": "hat giong 100", "V3": "Jaccard 0.1", "V4": "Jaccard 0.5"}
    seen_main, seen_robust = 0, 0
    for v, method, split, seed, name, res in run_all(c1, VARIANTS[:5], SPLITS[:1]):
        got = [c1.fmt(res, k) for k in c1.KS]
        if v == "V0":
            assert main_rows[name] == got, (name, got, main_rows[name]); seen_main += 1
        elif method in ("Q", "DC") and seed == "2026":
            key = f"{name.split(' [')[0]} [{suffix[v]}]"
            if key in robust:
                assert robust[key] == got, (key, got, robust[key]); seen_robust += 1
    assert (seen_main, seen_robust) == (9, 6), (seen_main, seen_robust)
    print(f"selftest ok: V0 dung lai {seen_main} dong bang chinh va V1-V4 dung lai {seen_robust} dong do ben cua c1_main_table_{date}.md (kem khoang bootstrap)")


def main():
    c1 = load_c1()
    out = c1.OUTD / "d7"
    out.mkdir(parents=True, exist_ok=True)
    rows = ["\t".join(HEAD)]
    for v, method, split, seed, name, res in run_all(c1, VARIANTS, SPLITS):
        assert len(res["kinases"]) == 43 and sum(res["tot_ref"].values()) == 114
        rows.append("\t".join(map(str, [v, method, split, seed] + counts(c1, res, seed == "-"))))
    (out / "d7_counts.tsv").write_text("\n".join(rows) + "\n", encoding="utf-8", newline="\n")
    print("\n".join(rows))


if __name__ == "__main__":
    selftest() if "--selftest" in ARGV else main()
