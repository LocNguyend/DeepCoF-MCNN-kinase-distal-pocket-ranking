"""Kiem lai Supplementary Tables S1-S15 (phan pocket): moi o doi chieu voi d6 (S1-S9) va d7 (S10-S15).
Chi doc; ghi manuscript/claim_checks_suppl_pocket_2026-12-02.md. Chay: python -X utf8 claim_checks_suppl_pocket_2026-12-02.py [--selftest]"""
import csv, re, statistics, sys
from pathlib import Path

B = Path(__file__).resolve().parents[2]
RS = B / "pocket_ranking" / "results"
TAG = B / "manuscript" / "manuscript_tagged.md"
SPL = {"not used": "-", "sequence clusters": "seq", "sequence clusters, retrained": "ref", "domain clusters": "dom"}
MET = {"P2Rank": "P2", "Probe-only, fragments alone (c0)": "c0", "Probe-only, with ADP (c1)": "c1", "ESM2+Probe+MCNN": "Q", "DeepCoF-MCNN": "DC"}
D6SPL = {"-": "-", "seq": "cong bo", "ref": "gpuref", "dom": "sach"}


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


def fmt(v, n=3):
    return f"{v:.{n}f}"


def main():
    L, bad = [], [0]

    def chk(name, got, exp):
        ok = str(got) == str(exp)
        bad[0] += not ok
        L.append(f"| {name} | {got} | {exp} | {'ok' if ok else 'KHAC'} |")

    text = TAG.read_text(encoding="utf-8")
    # ---- S1-S9 tu d6
    T6, key = {}, None
    for ln in open(RS / "d6_tables_2026-12-01_p6.md", encoding="utf-8"):
        if ln.startswith("## "):
            key = ln[3:].strip()
            T6[key] = {}
        c = [x.strip() for x in ln.strip().strip("|").split("|")]
        if key and len(c) == 10 and c[0] != "Phuong phap" and not c[0].startswith("---"):
            T6[key][(c[0], c[1])] = c[2:]
    sections = list(T6.values())
    D6M = {"P2Rank": "P2Rank", "Probe-only, fragments alone (c0)": "Probe-only c0", "Probe-only, with ADP (c1)": "Probe-only c1", "ESM2+Probe+MCNN": "ESM2+Probe+MCNN", "DeepCoF-MCNN": "DeepCoF-MCNN", "Random residue scores": "diem ngau nhien"}
    for n in range(1, 10):
        rows = table(text, f"S{n}")
        sec = sections[n - 1]
        diffs = []
        for r in rows:
            sp = SPL.get(r[1], r[1])
            k = (D6M[r[0]], "-" if r[0] == "Random residue scores" else D6SPL[sp])
            if sec[k] != r[2:]:
                diffs.append((r[:2], r[2:], sec[k]))
        chk(f"Table S{n}: {len(rows)} dong x 8 cot = d6 (muc {n})", diffs, [])

    # ---- S10-S15 tu d7
    D7 = list(csv.DictReader(open(RS / "d7_counts_2026-12-01_p6.tsv", encoding="utf-8"), delimiter="\t"))
    rows7 = lambda v, m, s: [r for r in D7 if (r["variant"], r["method"], r["split"]) == (v, m, s)]
    den = {"1": 31, "2": 17, "3": 14}
    for tag, v in (("S10", "V1"), ("S11", "V2"), ("S12", "V3"), ("S13", "V4"), ("S14", "V5")):
        rows = table(text, tag)
        diffs = []
        for r in rows:
            R = rows7(v, MET[r[0]], SPL[r[1]])
            if not R:
                diffs.append((r[:2], "khong co dong trong d7"))
                continue
            mean = lambda col, d: statistics.mean(int(x[col]) / d for x in R)
            exp = [fmt(statistics.mean(int(x["cand"]) / 43 for x in R), 1)]
            exp += [fmt(mean("h1", 43)), fmt(mean("h3", 43))]
            if len(R) == 1:
                lo, _, hi = R[0]["ci3"].partition("-")
                exp.append(f"{lo}–{hi}")
            else:
                exp.append("–")
            exp += [fmt(mean("h5", 43)), fmt(mean("h10", 43))]
            exp += [fmt(mean(f"t{t}a", den[t])) for t in "123"] + [fmt(mean(f"t{t}b", den[t])) for t in "123"]
            if exp != r[2:]:
                diffs.append((r[:2], r[2:], exp))
        chk(f"Table {tag}: {len(rows)} dong x 12 cot = d7 (bien the {v}); 'so ung vien' = trung binh cand / 43", diffs, [])
    rows = table(text, "S15")
    diffs = []
    for r in rows:
        R = rows7("V0", MET[r[0]], SPL[r[1]])
        cols = ("cov1", "cov3", "cov5", "cov10", "atp", "atp1")
        exp = []
        for c in cols:
            m = statistics.mean(int(x[c]) for x in R)
            exp.append(str(int(m)) if len(R) == 1 else fmt(m, 1))
        if exp != r[2:]:
            diffs.append((r[:2], r[2:], exp))
    chk("Table S15: 9 dong x 6 cot = d7 (V0): do phu va ATP candidate bi bo", diffs, [])
    out = ["# Kiem lai Supplementary Tables S1-S15 – 2026-12-02", "",
           "Moi o cua S1-S9 doi chieu voi `d6_tables_2026-12-01_p6.md`; S10-S15 tinh lai tu so dem nguyen cua `d7_counts_2026-12-01_p6.tsv` (cung cach lam tron cua cac bang). Khoang tin cay cua cac phuong phap mot lan chay lay tu cot ci3 cua d7 (bootstrap khong tinh lai duoc o may nay: khong co ket qua theo tung kinase).", "",
           "| Muc | Tinh lai | Trong bai | Ket qua |", "|---|---|---|---|"] + L + ["", f"Tong: {len(L)} dong, {bad[0]} khac."]
    return out, bad[0]


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        t = "**Table S0. x**\n\n| a | b |\n|---|---|\n| 1 | 2 |\n\ntext"
        assert table(t, "S0") == [["1", "2"]]
        assert fmt(0.1005, 3) in ("0.100", "0.101")
        print("selftest ok")
        sys.exit(0)
    out, n = main()
    (B / "manuscript" / "claim_checks_suppl_pocket_2026-12-02.md").write_text("\n".join(out) + "\n", encoding="utf-8", newline="\n")
    print("\n".join(out[6:]))
