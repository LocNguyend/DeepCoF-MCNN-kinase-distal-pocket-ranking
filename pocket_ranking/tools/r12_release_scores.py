"""R12 (2026-12-23): release of the per-residue scores behind the tables of the paper (data availability). Reads the scores that exist; nothing is trained.
  scores_test_kinases.tsv      model, seed, uniprot, position, label, score    the 7 test kinases (2,829 scored residues, 133 positive): ESM2+MLP, ESM2+MCNN, ESM2+S+MCNN, ESM2+G+MCNN, ESM2+Q+MCNN,
                                                                               DeepCoF-MCNN and LBS-pLM trained on the split, seeds 2026 to 2030
  scores_external_kinases.tsv  same columns                                    the 6 external kinases (2,069 scored residues, 83 positive): DeepCoF-MCNN, ESM2+Q+MCNN, LBS-pLM trained on the split
Checks: micro AUPR and AUROC of DeepCoF-MCNN (mean over 5 seeds) 0.2552 and 0.8181 within 6e-5 (as r11_figdata.py); counts of scored and positive residues as above.
CHAY TREN SERVER (CPU):  python -I -X utf8 r12_release_scores.py --root <boltz_e0> --labels <s1_labels_single_2026-12-04.tsv> --split <f1_split_70_15_15_2026-12-09.tsv> --ext-labels <f1_external_residue_labels_2026-12-13.tsv> --out <thu muc ra>
  python -I -X utf8 r12_release_scores.py --selftest"""
import argparse, csv, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r1_zscore_ensemble as R

SEEDS = tuple(range(2026, 2031))
ARMS = (("ESM2+MLP", "F1-ESM2-MLP-p0.3"), ("ESM2+MCNN", "F1-ESM2-MCNN-p0.3"), ("ESM2+S+MCNN", "F1-ESM2-MCNN+S-p0.3"), ("ESM2+G+MCNN", "F1-ESM2-MCNN+G-p0.3"),
        ("ESM2+Q+MCNN", "F1-ESM2-MCNN+Q-p0.3"), ("DeepCoF-MCNN", "F1-ESM2-MCNN+SGQ-p0.3"))
EXT_ARMS = ARMS[4:]


def sfx(sd): return "" if sd == 2026 else f"-s{sd}"


def read_pred(path):
    out = {}
    for r in csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"): out.setdefault(r["uniprot"], {})[int(r["position"])] = float(r["score"])
    return out


def selftest():
    assert len(ARMS) == 6 and sfx(2026) == "" and sfx(2030) == "-s2030" and R.SEEDS == SEEDS
    print("selftest ok")


def main():
    ap = argparse.ArgumentParser(); [ap.add_argument(f"--{k}") for k in ("root", "labels", "split", "out")]; ap.add_argument("--ext-labels"); ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest: return selftest()
    rm = R.load_rm(a.root); length, pos, keep = R.read_labels(a.labels)
    role = {r["uniprot"]: r["role"] for r in csv.DictReader(open(a.split, encoding="utf-8"), delimiter="\t")}
    test = sorted(u for u in role if role[u] == "test"); assert len(test) == 7
    P = {u: sorted(keep[u]) for u in test}; Y = {u: [1 if p in pos[u] else 0 for p in P[u]] for u in test}
    assert (sum(len(P[u]) for u in test), sum(sum(Y[u]) for u in test)) == (2829, 133)
    os.makedirs(a.out, exist_ok=True); pd = os.path.join(a.root, "experiments", "pred_fixed"); lb = os.path.join(a.root, "experiments", "pred_lbsplm_retrain_lr1e-5")
    hdr = ["model", "seed", "uniprot", "position", "label", "score"]; chk = {}
    with open(os.path.join(a.out, "scores_test_kinases.tsv"), "w", encoding="utf-8", newline="") as o:
        w = csv.writer(o, delimiter="\t", lineterminator="\n"); w.writerow(hdr)
        for name, arm in ARMS + (("LBS-pLM trained on the split", None),):
            for sd in SEEDS:
                sc = read_pred(os.path.join(pd, arm + sfx(sd) + ".tsv") if arm else os.path.join(lb, f"LBSretrain-test-s{sd}.tsv"))
                for u in test:
                    for p, y in zip(P[u], Y[u]): w.writerow([name, sd, u, p, y, f"{sc[u][p]:.6f}"])
                if name == "DeepCoF-MCNN":
                    yy = [y for u in test for y in Y[u]]; s = [sc[u][p] for u in test for p in P[u]]; chk[sd] = (rm.avg_precision(yy, s), rm.auroc(yy, s))
    m_ap = sum(v[0] for v in chk.values()) / 5; m_au = sum(v[1] for v in chk.values()) / 5
    assert abs(m_ap - 0.2552) < 6e-5 and abs(m_au - 0.8181) < 6e-5, (m_ap, m_au)
    lab = {}
    for r in csv.DictReader(open(a.ext_labels, encoding="utf-8"), delimiter="\t"): lab.setdefault(r["uniprot"], {})[int(r["position"])] = int(r["label"])
    assert sum(len(d) for d in lab.values()) == 2069 and sum(sum(d.values()) for d in lab.values()) == 83 and len(lab) == 6
    ep = os.path.join(a.root, "long6_eval_s1", "experiments", "pred")
    with open(os.path.join(a.out, "scores_external_kinases.tsv"), "w", encoding="utf-8", newline="") as o:
        w = csv.writer(o, delimiter="\t", lineterminator="\n"); w.writerow(hdr)
        for name, arm in EXT_ARMS + (("LBS-pLM trained on the split", None),):
            for sd in SEEDS:
                sc = read_pred(os.path.join(ep, arm + sfx(sd) + ".tsv") if arm else os.path.join(lb, f"LBSretrain-ext-s{sd}.tsv"))
                for u in sorted(lab):
                    for p in sorted(lab[u]): w.writerow([name, sd, u, p, lab[u][p], f"{sc[u][p]:.6f}"])
    print("written; DeepCoF micro AUPR %.4f AUROC %.4f" % (m_ap, m_au))


if __name__ == "__main__":
    main()
