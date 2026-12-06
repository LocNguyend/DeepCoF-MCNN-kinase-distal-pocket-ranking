"""D8: ADP co chiem khe ATP trong cac lan co-fold khong? (pocket_ranking/09_rules_adp_check_2026-12-01.md)

CHAY TREN SERVER, chi dung CPU, canh c1:
  cd C:/jupyter/Luck/ATPbinding-botlz/boltz_e0
  python -I -X utf8 pocket_ranking_in/d8_adp_check.py [--selftest]

K2: bang experiments/q/contacts (cot f_adp, f_fragment) va q_qc.tsv; K3: cau truc *_c1_model_N.cif cua AURKA con tren server
(khong dung gemmi: doc mmCIF bang van ban nhu c1.read_apo). Khong chay lai Boltz-2.
Ra: pocket_ranking_out/d8/d8_q_runs.tsv, d8_aurka_samples.tsv, d8_summary.txt
"""
import collections, csv, importlib.util, pathlib, statistics, sys

import numpy as np

ARGV = sys.argv
ROOT = pathlib.Path(ARGV[ARGV.index("--root") + 1] if "--root" in ARGV else "C:/jupyter/Luck/ATPbinding-botlz/boltz_e0")
HERE = pathlib.Path(__file__).resolve().parent
Q, COF = ROOT / "experiments/q", ROOT / "case_aurka/cofold"
PRED = COF / "work/out/boltz_results_in/predictions"
FRAGS, CUT, FRAC, SHARE, ALT = ("F1", "F2", "F3"), 4.0, 0.6, 0.5, (0.3, 0.7)
LIGS = ("5DN", "T4O", "JRW", "A6H", "A5W", "VX6", "IBP")


def load_c1():
    spec = importlib.util.spec_from_file_location("c1", HERE / "c1_pocket_ranking.py")
    c1 = importlib.util.module_from_spec(spec)
    sys.argv = ["c1", "--root", str(ROOT)]
    spec.loader.exec_module(c1)
    return c1


def table(path):
    return list(csv.DictReader(open(path, encoding="utf-8", newline=""), delimiter="\t"))


def latest_qc():
    out = {}
    for r in table(Q / "q_qc.tsv"):
        out[r["key"]] = {k: (v or "").strip() for k, v in r.items()}      # dong cuoi cua moi khoa thang
    return out


def read_cif(path):
    """-> protein {seq: xyz array}, adp xyz or None, ligand xyz; chi nguyen tu nang."""
    names, prot, adp, lig = [], collections.defaultdict(list), [], []
    for line in open(path, encoding="utf-8"):
        if line.startswith("_atom_site."):
            names.append(line.strip()[len("_atom_site."):])
        elif names and line[:4] in ("ATOM", "HETA"):
            t = line.split()
            if len(t) != len(names):
                continue
            d = dict(zip(names, t))
            if d["type_symbol"] in ("H", "D"):
                continue
            xyz = (float(d["Cartn_x"]), float(d["Cartn_y"]), float(d["Cartn_z"]))
            if d["group_PDB"] == "ATOM":
                prot[int(d["label_seq_id"])].append(xyz)
            elif d["label_comp_id"] == "ADP":
                adp.append(xyz)
            else:
                lig.append(xyz)
    return {k: np.array(v) for k, v in prot.items()}, (np.array(adp) if adp else None), np.array(lig)


def near(prot, xyz, cut=CUT):
    out = set()
    for r, a in prot.items():
        if (np.sqrt(((a[:, None, :] - xyz[None, :, :]) ** 2).sum(-1)) <= cut).any():
            out.add(r)
    return out


def f_table(path):
    rows = table(path)
    return {int(r["residue"]): (float(r["f_fragment"]), None if r["f_adp"] == "NA" else float(r["f_adp"])) for r in rows}


def q_runs(core, qc):
    out = []
    for u in sorted(core):
        for f in FRAGS:
            k1 = f"{u}_{f}_c1"
            if qc.get(k1, {}).get("status") != "ok" or qc.get(f"{u}_{f}_c0", {}).get("status") != "ok":
                out.append(dict(u=u, f=f, ok=0)); continue
            t1, t0 = f_table(Q / f"contacts/{k1}.tsv"), f_table(Q / f"contacts/{u}_{f}_c0.tsv")
            fp = {r for r, (_, a) in t1.items() if a is not None and a >= FRAC}
            c = core[u]
            inter = len(fp & c)
            d = [float(x) for x in qc[k1]["min_dist_fragment_adp_per_sample"].split(",")]
            out.append(dict(u=u, f=f, ok=1, nfp=len(fp), share=(inter / len(fp)) if fp else None, cover=inter / len(c),
                            c0=statistics.mean(t0[r][0] for r in c if r in t0), c1=statistics.mean(t1[r][0] for r in c if r in t1),
                            clash=sum(x <= CUT for x in d), nsamp=len(d)))
    return out


def aurka_samples(core):
    out = []
    for lig in LIGS:
        for n in range(3):
            prot, adp, lg = read_cif(PRED / f"{lig}_c1" / f"{lig}_c1_model_{n}.cif")
            assert adp is not None and len(lg), (lig, n)
            fp = near(prot, adp)
            d = float(np.sqrt(((lg[:, None, :] - adp[None, :, :]) ** 2).sum(-1)).min())
            out.append(dict(lig=lig, n=n, nfp=len(fp), share=len(fp & core) / len(fp) if fp else None,
                            cover=len(fp & core) / len(core), d=d))
    return out


def selftest():
    c1 = load_c1()
    refs, atp, unk, clu, length = c1.read_reference()
    qc = latest_qc()
    bad = n = 0
    for k, r in qc.items():
        if r["status"] != "ok":
            continue
        t = f_table(Q / f"contacts/{k}.tsv")
        any_, half = sum(v[0] > 0 for v in t.values()), sum(v[0] >= 0.5 for v in t.values())
        assert (any_, half) == (int(r["residues_touched_any"]), int(r["residues_touched_half"])), (k, any_, half, r["residues_touched_any"], r["residues_touched_half"])
        n += 1
    p2 = c1.read_reference()[0]["O14965"]
    target = next(x["res"] for x in p2 if x["id"] == "O14965_p2")
    rows = table(COF / "summary.tsv")
    assert len(rows) == 42, len(rows)
    for r in rows:
        prot, adp, lg = read_cif(PRED / f"{r['ligand']}_{r['condition']}" / f"{r['ligand']}_{r['condition']}_model_{r['sample']}.cif")
        cont = near(prot, lg)
        assert (len(cont), len(cont & target)) == (int(r["residues"]), int(r["in_pocket2"])), (r["ligand"], r["condition"], r["sample"], len(cont), r["residues"])
    print(f"selftest ok: {n} khoa q_qc dung lai so residue cham (any, half); 42 mau co-fold AURKA dung lai residues va in_pocket2 cua summary.tsv")


def med(x):
    x = [v for v in x if v is not None]
    return f"{statistics.median(x):.3f}" if x else "nan"


def main():
    c1 = load_c1()
    refs, atp, unk, clu, length = c1.read_reference()
    kin = {u for u in refs if any(r["stratum"] in ("T1", "T2", "T3") for r in refs[u])}
    qc = latest_qc()
    runs = q_runs(atp, qc)
    aur = aurka_samples(atp["O14965"])
    out = c1.OUTD / "d8"
    out.mkdir(parents=True, exist_ok=True)
    fmt = lambda v: "NA" if v is None else f"{v:.3f}"
    with open(out / "d8_q_runs.tsv", "w", encoding="utf-8", newline="\n") as o:
        o.write("u\tf\tok\tnfp\tshare\tcover\tc0\tc1\tclash\tnsamp\n")
        for r in runs:
            o.write("\t".join([r["u"], r["f"], str(r["ok"])] + ([str(r["nfp"]), fmt(r["share"]), fmt(r["cover"]), fmt(r["c0"]), fmt(r["c1"]), str(r["clash"]), str(r["nsamp"])] if r["ok"] else ["NA"] * 7)) + "\n")
    with open(out / "d8_aurka_samples.tsv", "w", encoding="utf-8", newline="\n") as o:
        o.write("lig\tsample\tnfp\tshare\tcover\td_lig_adp\n")
        for r in aur:
            o.write(f"{r['lig']}\t{r['n']}\t{r['nfp']}\t{fmt(r['share'])}\t{fmt(r['cover'])}\t{r['d']:.2f}\n")
    L = []
    for name, sel in (("44 proteins", lambda r: True), ("43 kinases of the endpoint", lambda r: r["u"] in kin)):
        ok = [r for r in runs if sel(r) and r["ok"]]
        L.append(f"[{name}] runs with tables {len(ok)} of {sum(1 for r in runs if sel(r))}; without footprint {sum(1 for r in ok if r['nfp'] == 0)}")
        for thr in (SHARE,) + ALT:
            occ = [r for r in ok if r["share"] is not None and r["share"] >= thr]
            per = collections.defaultdict(int)
            for r in occ:
                per[r["u"]] += 1
            L.append(f"  share >= {thr}: {len(occ)} of {len(ok)} runs; proteins occupied in >=2 of 3 fragments: {sum(1 for v in per.values() if v >= 2)} of {len({r['u'] for r in ok})}")
        L.append(f"  median share {med(r['share'] for r in ok)}; median cover {med(r['cover'] for r in ok)}; median footprint size {med(float(r['nfp']) for r in ok)}")
        L.append(f"  fragment within 4 A of ADP: {sum(r['clash'] for r in ok)} of {sum(r['nsamp'] for r in ok)} samples; runs with at least one such sample {sum(1 for r in ok if r['clash'])}")
        dif = [r["c1"] - r["c0"] for r in ok]
        L.append(f"  mean f_fragment over the ATP core, c1 minus c0: median {statistics.median(dif):.3f}; pairs with c1 below c0 {sum(d < 0 for d in dif)} of {len(dif)}")
    L.append(f"[AURKA, 21 c1 samples] share >= {SHARE}: {sum(1 for r in aur if r['share'] is not None and r['share'] >= SHARE)} of {len(aur)}; "
             f"median share {med(r['share'] for r in aur)}; median cover {med(r['cover'] for r in aur)}; ligand within 4 A of ADP: {sum(r['d'] <= CUT for r in aur)} of {len(aur)}")
    (out / "d8_summary.txt").write_text("\n".join(L) + "\n", encoding="utf-8", newline="\n")
    print("\n".join(L))


if __name__ == "__main__":
    selftest() if "--selftest" in ARGV else main()
