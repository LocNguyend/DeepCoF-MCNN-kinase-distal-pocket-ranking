"""Kiem lai Table 8-9 (3.2): tinh lai mean ± SD (n-1) tu cac dong theo seed va so voi so trong manuscript_tagged.md.
Chay: python claim_checks_t89_2026-12-02.py [--selftest]. Chi doc; khong ghi claims.csv."""
import re, sys, statistics as st
from pathlib import Path
R = Path(__file__).resolve().parents[2] / "pocket_ranking" / "results"
M = Path(__file__).resolve().parents[1] / "manuscript_tagged.md"
COLS = ["clu", "prot", "micro", "auroc", "f0", "f1", "f2", "f3", "f4", "nof0"]
def rows(path, section):
    out, on = {}, False
    for ln in Path(path).read_text(encoding="utf-8").splitlines():
        if ln.startswith("## "): on = ln.startswith("## " + section)
        elif on and ln.startswith("|") and not ln.startswith("|---") and not ln.startswith("| model"):
            c = [x.strip() for x in ln.strip("|").split("|")]
            out[c[0]] = dict(zip(COLS, map(float, c[1:])))
    return out
def ms(rs, key):
    v = [r[key] for r in rs]
    return st.mean(v), (st.stdev(v) if len(v) > 1 else None)
def fmt(m, s): return f"{m:.4f}" + (f" ± {s:.4f}" if s is not None else "")
def manu_rows():
    d = {}
    for ln in M.read_text(encoding="utf-8").splitlines():
        if ln.startswith("| ") and re.search(r"±|published", ln):
            c = [x.strip() for x in ln.strip("|").split("|")]
            if len(c) == 7: d.setdefault(c[0], c[2:])
    return d
def main():
    t4 = rows(R / "a5_metrics_2026-12-01_table4.md", "Nhan moi")
    cl = rows(R / "a5_metrics_2026-12-01_clean.md", "Nhan moi")
    t4b = rows(R / "a5_metrics_2026-12-01_table4.md", "Nhan da cong bo")
    cb = rows(R / "a5_metrics_2026-12-01_clean.md", "Nhan da cong bo")
    grp = {"ESM2+MLP": "MLP_", "ESM2+MCNN": "MCNN_", "ESM2+Pairformer+MCNN": "S_", "ESM2+Geometry+MCNN": "G_",
           "ESM2+Probe+MCNN": "Q_", "DeepCoF-MCNN": "SGQ_"}
    keys = ["clu", "prot", "micro", "nof0", "auroc"]
    mm = manu_rows(); lines = []; bad = 0
    def chk(name, got, label):
        nonlocal bad
        ok = got == label; bad += not ok
        lines.append(f"| {name} | {got} | {label} | {'ok' if ok else 'KHAC'} |")
    for name, p in grp.items():
        rs = [r for k, r in t4.items() if k.startswith(p) and re.fullmatch(p + r"\d{4}", k)]
        assert len(rs) == 3, (name, len(rs))
        got = [fmt(*ms(rs, k)) for k in keys]
        for k, g, lab in zip(keys, got, mm[name]): chk(f"{name} {k}", g, lab)
    for name, k in [("LBS-pLM (published)", "LBS_1"), ("P2Rank (published)", "P2R_1")]:
        got = [f"{t4[k][c]:.4f}" for c in keys]
        for c, g, lab in zip(keys, got, mm[name]): chk(f"{name} {c}", g, lab)
    # random-level and AUROC binary-label comparisons in the text
    rnd = t4["random scores (mean of 200 draws)"]; rb = t4b["random scores (mean of 200 draws)"]
    text = M.read_text(encoding="utf-8")
    for r_, tag in [(rnd, "5-state"), (rb, "binary")]:
        for c in ["clu", "prot", "micro", "nof0", "auroc"]:
            v = f"{r_[c]:.4f}"; ok = v in text; bad += not ok
            lines.append(f"| random {tag} {c} | {v} | co trong bai | {'ok' if ok else 'KHAC'} |")
    # C516: AUROC lower for every model, binary-vs-5-state
    for name, p in list(grp.items()):
        a5 = [r["auroc"] for k, r in t4.items() if re.fullmatch(p + r"\d{4}", k)]
        ab = [r["auroc"] for k, r in t4b.items() if re.fullmatch(p + r"\d{4}", k)]
        ok = st.mean(a5) < st.mean(ab); bad += not ok
        lines.append(f"| AUROC thap hon voi nhan 5 trang thai: {name} | {st.mean(a5):.4f} vs {st.mean(ab):.4f} | thap hon | {'ok' if ok else 'KHAC'} |")
    for k in ("LBS_1", "P2R_1"):
        ok = t4[k]["auroc"] < t4b[k]["auroc"]; bad += not ok
        lines.append(f"| AUROC thap hon: {k} | {t4[k]['auroc']:.4f} vs {t4b[k]['auroc']:.4f} | thap hon | {'ok' if ok else 'KHAC'} |")
    d5 = [r["auroc"] for k, r in t4.items() if re.fullmatch(r"SGQ_\d{4}", k)]
    db = [r["auroc"] for k, r in t4b.items() if re.fullmatch(r"SGQ_\d{4}", k)]
    chk("C516 DeepCoF-MCNN AUROC trung binh 3 seed", f"{st.mean(d5):.4f} vs {st.mean(db):.4f}", "0.7026 vs 0.7631")
    chk("C516 DeepCoF-MCNN AUROC seed 2026", f"{t4['SGQ_2026']['auroc']:.4f} vs {t4b['SGQ_2026']['auroc']:.4f}", "0.7010 vs 0.7650")
    # C517 order of macro AUPR over clusters
    order = sorted(grp, key=lambda n: -ms([r for k, r in t4.items() if re.fullmatch(grp[n] + r"\d{4}", k)], "clu")[0])
    lines.append(f"| C517 thu tu macro AUPR cum | {' > '.join(order)} | | thong tin |")
    mlp, mcnn = (ms([r for k, r in t4.items() if re.fullmatch(grp[n] + r"\d{4}", k)], "clu")[0] for n in ("ESM2+MLP", "ESM2+MCNN"))
    chk("C517 MLP vs MCNN", f"{mlp:.4f} > {mcnn:.4f}", "0.0932 > 0.0928")
    ok = t4["SGQ_2026"]["clu"] and ms([r for k, r in t4.items() if re.fullmatch(r"SGQ_\d{4}", k)], "clu")[0] > max(t4["LBS_1"]["clu"], t4["P2R_1"]["clu"]); bad += not ok
    lines.append(f"| C517 DeepCoF-MCNN tren LBS-pLM va P2Rank | | | {'ok' if ok else 'KHAC'} |")
    # C518 domain split (5-state): clean-SGQ and clean-Q
    for tag, p, ex_clu, ex_au in [("DeepCoF-MCNN", "clean-ESM2-MCNN+SGQ-p0.3", "0.1138", "0.7264"), ("ESM2+Probe+MCNN", "clean-ESM2-MCNN+Q-p0.3", "0.1297", "0.7050")]:
        rs = [r for k, r in cl.items() if k.startswith(p)]; assert len(rs) == 3
        chk(f"C518 {tag} domain macro clu", f"{st.mean(r['clu'] for r in rs):.4f}", ex_clu)
        chk(f"C518 {tag} domain AUROC", f"{st.mean(r['auroc'] for r in rs):.4f}", ex_au)
    # published-model pub- vs seed equivalence (same stored predictions)
    for a, b in [("SGQ_2026", "pub-ESM2-MCNN+SGQ-p0.3"), ("Q_2026", "pub-ESM2-MCNN+Q-p0.3")]:
        ok = t4[a] == cl[b]; bad += not ok
        lines.append(f"| cung du doan: {a} = {b} | | | {'ok' if ok else 'KHAC'} |")
    # Figure 1 (C576): curves of the five-state label, counts of grid points where the model is above both published models
    import json
    J = json.loads((R / "curves_five_state_2026-12-02.json").read_text(encoding="utf-8")); Mo = J["models"]
    chk("C576 luoi: 44 protein, 18683 residue, 984 positive; FPR 20 diem, recall 18 diem", (J["proteins"], J["residues"], J["positives"], len(J["fpr"]), len(J["recall"])), (44, 18683, 984, 20, 18))
    for m, lab in (("DeepCoF-MCNN", (17, 17)), ("ESM2+Probe+MCNN", (18, 18))):
        up = lambda k, rg: sum(Mo[m][k][i] > max(Mo["LBS-pLM"][k][i], Mo["P2Rank"][k][i]) for i in rg)
        chk(f"C576 {m}: ROC tren hai model o x/18 diem FPR trong, PR o x/18 muc recall", (up("roc", range(1, 19)), up("pr", range(18))), lab)
    rep = ["# Kiem lai Table 8-9 (muc 3.2) – 2026-12-02", "",
           "Tinh lai mean ± SD (n-1) tu cac dong theo seed trong `a5_metrics_2026-12-01_table4.md` va `..._clean.md`; so voi bang trong `manuscript_tagged.md`. Day chi la kiem phep tinh va chep so; chua tinh lai tu file du doan tho (xem muc sau).", "",
           "| Muc | Tinh lai | Trong bai | Ket qua |", "|---|---|---|---|"] + lines + ["", f"Tong: {len(lines)} dong, {bad} khac."]
    return rep, bad
if __name__ == "__main__":
    if "--selftest" in sys.argv:
        assert fmt(*ms([{"a": 1.0}, {"a": 3.0}], "a")) == "2.0000 ± 1.4142"
        print("selftest ok"); sys.exit(0)
    rep, bad = main()
    out = Path(__file__).resolve().parents[1] / "claim_checks_t89_2026-12-02.md"
    out.write_text("\n".join(rep) + "\n", encoding="utf-8"); print("\n".join(rep[-40:])); print("khac:", bad)
