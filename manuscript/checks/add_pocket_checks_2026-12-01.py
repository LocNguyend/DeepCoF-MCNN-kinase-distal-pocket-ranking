"""Adds the completed declared checks of the pocket analysis to the manuscript: Table 17 (the exploratory Table 17 becomes 18),
Supplementary Tables S10 to S15, coverage and the rank of the ATP candidate. Run once after add_pocket_2026-12-01.py, from the
folder manuscript:  python -X utf8 checks/add_pocket_checks_2026-12-01.py [--selftest]   then checks/make_clean_manuscript.py.
Numbers come from pocket_ranking/results/d7_counts_2026-12-01.tsv (integer counts per run).
"""
import csv, hashlib, importlib.util, json, pathlib, statistics, sys

HERE = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("ap", HERE / "add_pocket_2026-12-01.py")
ap = importlib.util.module_from_spec(spec); spec.loader.exec_module(ap)
MS, RES, TAG, CSVF, SRC, SUPP = ap.MS, ap.RES, ap.TAG, ap.CSVF, ap.SRC, ap.MS / "supplementary.md"
RUNS = list(csv.DictReader(open(RES / "d7_counts_2026-12-01.tsv", encoding="utf-8"), delimiter="\t"))
KEYS = (("P2", "-", "P2Rank"), ("c0", "-", "Probe-only, fragments alone (c0)"), ("c1", "-", "Probe-only, with ADP (c1)"),
        ("Q", "seq", "ESM2+Probe+MCNN"), ("DC", "seq", "DeepCoF-MCNN"), ("Q", "ref", "ESM2+Probe+MCNN"), ("DC", "ref", "DeepCoF-MCNN"),
        ("Q", "dom", "ESM2+Probe+MCNN"), ("DC", "dom", "DeepCoF-MCNN"))
SPLIT = {"-": "not used", "seq": "sequence clusters", "ref": "sequence clusters, retrained", "dom": "domain clusters"}
DEN = {"cand": 43, "h1": 43, "h3": 43, "h5": 43, "h10": 43, "t1a": 31, "t2a": 17, "t3a": 14, "t1b": 31, "t2b": 17, "t3b": 14}
VARIANTS = (("V1", "40 starting residues"), ("V2", "100 starting residues"), ("V3", "Jaccard threshold of 0.1"),
            ("V4", "Jaccard threshold of 0.5"), ("V5", "mean contact frequency in the probe-only baseline"))


def runs(v, method, split):
    g = [r for r in RUNS if (r["variant"], r["method"], r["split"]) == (v, method, split)]
    assert len(g) in (0, 1, 3), (v, method, split, len(g))
    return g


def values(g, col):
    return [int(r[col]) / DEN[col] for r in g]


def cell(g, col, sd=False):
    if not g:
        return "–"
    x = values(g, col)
    return f"{statistics.mean(x):.3f}" + (f" ± {statistics.stdev(x):.3f}" if sd and len(x) > 1 else "")


def table17():
    rows = ["| Method | Split | Rules of Table 15 | 40 starting residues | 100 starting residues | Jaccard 0.1 | Jaccard 0.5 | Probe mean |",
            "|---|---|---|---|---|---|---|---|"]
    for m, s, name in KEYS:
        rows.append(f"| {name} | {SPLIT[s]} | " + " | ".join(cell(runs(v, m, s), "h3", sd=True) for v in ("V0", "V1", "V2", "V3", "V4", "V5")) + " |")
    return rows


def supplement():
    L = ["", "## Supplementary Tables S10 to S14. Checks declared with the pocket rules", "",
         "Each check changes one setting of the rules of Table 15 (Methods, pocket-level ranking). All are over 43 kinases and 114 reference pockets "
         "(T1 58 in 31 kinases, T2 23 in 17, T3 33 in 14). Rows of the two models are means over three training seeds; the interval of a "
         "method with one run is its 95% cluster-bootstrap interval. A Jaccard threshold applies both to the removal of the ATP candidate and "
         "to the match. No random baseline was declared for these checks. No test is run.", ""]
    for n, (v, title) in enumerate(VARIANTS, 10):
        L += [f"**Table S{n}. Hit rates with {title}**", "",
              "| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-3 interval | Top-5 | Top-10 | T1 Top-3 | T2 Top-3 | T3 Top-3 | T1 Top-10 | T2 Top-10 | T3 Top-10 |",
              "|---|---|---:|---|---|---|---|---|---|---|---|---|---|---|"]
        for m, s, name in KEYS:
            g = runs(v, m, s)
            if g:
                ci = g[0]["ci3"].replace("-", "–") if len(g) == 1 else "–"
                L.append(f"| {name} | {SPLIT[s]} | {statistics.mean(values(g, 'cand')):.1f} | {cell(g, 'h1')} | {cell(g, 'h3')} | {ci} | " +
                         " | ".join(cell(g, c) for c in ("h5", "h10", "t1a", "t2a", "t3a", "t1b", "t2b", "t3b")) + " |")
        L.append("")
    L += ["## Supplementary Table S15. Coverage and the removed ATP candidate under the rules of Table 15", "",
          "**Table S15. Distinct reference pockets matched among the k highest-ranked candidates (of 114), and the kinases (of 43) in which a "
          "candidate matching the ATP core was removed (means over three training seeds for the two models)**", "",
          "| Method | Split | Top-1 | Top-3 | Top-5 | Top-10 | ATP candidate removed | Of which at original rank 1 |",
          "|---|---|---:|---:|---:|---:|---:|---:|"]
    for m, s, name in KEYS:
        g = runs("V0", m, s)
        fmt = lambda c: str(int(g[0][c])) if len(g) == 1 else f"{statistics.mean(int(r[c]) for r in g):.1f}"
        L.append(f"| {name} | {SPLIT[s]} | " + " | ".join(fmt(c) for c in ("cov1", "cov3", "cov5", "cov10", "atp", "atp1")) + " |")
    return "\n".join(L) + "\n"


D, C = ("numeric", "descriptive"), ("method", "not_applicable")
# (dau cau cu, van ban moi, bang chung moi)
REPLACE = [
    ("The rules also declared checks with 40 and 100 starting residues",
     "The rules also declared checks that each change one setting: 40 and 100 starting residues for the methods that score residues, Jaccard thresholds of 0.1 and 0.5 for every method, applied both to the removal of the ATP candidate and to the match, and the mean instead of the largest contact frequency in the probe-only baseline.",
     "E071,E074"),
    ("As a control the same code and GPU trained the six runs again",
     "As a control the same code and GPU trained the six runs again on the sequence clusters: five reproduced the stored scores in every residue, and ESM2+Probe+MCNN of seed 2026 did not (largest difference 0.255), which leaves the hit rates, strata and numbers of matched pockets of Tables 15 and 16 unchanged, changes the rank of the ATP pocket in one kinase and raises the Top-3 hit rate of that run from 0.163 to 0.186 both with 40 starting residues and with a Jaccard threshold of 0.1.",
     "E072,E074"),
]
AFTER = [  # (dau cau da co, cau moi chen ngay sau, loai, bang chung, muc)
    ("The rules also declared checks that each change one setting",
     "Part of these checks had first been run for one seed or one method only; they were completed afterwards for every method and seed that they cover and for the three sets of stored scores, with this scope written down before the run, and they are given in Supplementary Tables S10 to S14.",
     C, "E074", "Methods"),
    ("This gave 256 pockets",
     "Of the 44 proteins, 21 have two or more reference pockets; beside the hit rates, the number of distinct reference pockets matched among the k highest-ranked candidates (coverage) and the original rank of the removed ATP candidate are reported.",
     D, "E070,E074", "Methods"),
]
DROP = "In the declared checks that were run"
NEW_BLOCK = [
    (D, "E074", "Table 17 gives the Top-3 hit rate under the declared checks of the Methods, and Supplementary Tables S10 to S14 give every cutoff and stratum."),
    "TABLE",
    (D, "E074", "With 40 and with 100 starting residues both models stayed below the probe-only baseline with ADP (0.163) on the sequence-cluster split."),
    (D, "E074", "With the mean contact frequency, the Top-3 hit rate of the probe-only baseline with ADP rose from 0.163 to 0.209, the value of P2Rank, and that of the baseline with the fragments alone stayed at 0.116."),
    (D, "E074", "The Jaccard threshold changed both the values and the order of the methods: on the sequence-cluster split the Top-3 hit rate at 0.1 was 0.326 for P2Rank, 0.240 ± 0.027 for DeepCoF-MCNN, 0.233 for the probe-only baseline with ADP, 0.225 ± 0.059 for ESM2+Probe+MCNN and 0.140 for the baseline with the fragments alone, and at 0.5 it was 0.093 for the baseline with ADP, 0.070 for P2Rank, 0.023 for the baseline with the fragments alone and for ESM2+Probe+MCNN, and 0.000 for DeepCoF-MCNN."),
    (D, "E074", "On the domain-cluster split the Top-3 hit rate of DeepCoF-MCNN was below that of the control with 40 and with 100 starting residues and at a threshold of 0.1, and both were 0.000 at 0.5; that of ESM2+Probe+MCNN was below the control with 40 and with 100 starting residues, was 0.240 against 0.233 at 0.1 and equalled it at 0.5."),
    (D, "E074", "In the stratum T3 on the sequence-cluster split, the only match by a model in these checks was by DeepCoF-MCNN of seed 2026 at a threshold of 0.1."),
    "",
    (D, "E071,E074", "Under the rules of Table 15, the three highest-ranked candidates matched 10 of the 114 reference pockets for P2Rank, 5 and 7 for the probe-only baseline with the fragments alone and with ADP, and on the sequence-cluster split 3 to 6 for ESM2+Probe+MCNN and 3 to 4 for DeepCoF-MCNN over the three seeds (Supplementary Table S15 gives every k)."),
    (D, "E071,E074", "A candidate matching the ATP core was found and removed in 31 of the 43 kinases for P2Rank (at original rank 1 in 22), in 37 for the probe-only baseline with the fragments alone (37) and in 8 for that with ADP (7), and in no more than 2 for any run of either model."),
]
CAP = "**Table 17. Top-3 pocket hit rate under the declared checks, 43 kinases, each column changing one setting (one run, or mean ± standard deviation over three training seeds; –, not applicable)**"
SOURCE = ("E074", "Project completion of the checks declared with the pocket rules, coverage and rank of the ATP candidate (2026-12-01)",
          ["pocket_ranking/05_rules_predicted_pocket_2026-12-01.md", "pocket_ranking/tools/d7_declared_checks.py",
           "pocket_ranking/results/d7_counts_2026-12-01.tsv"])


def selftest():
    s = TAG.read_bytes().decode("utf-8").replace("\r\n", "\n")
    have = {ap.CLAIM.findall(l)[0]: ap.line_hash(l) for l in s.split("\n") if ap.CLAIM.search(l)}
    rows = list(csv.DictReader(CSVF.read_bytes().decode("utf-8-sig").splitlines()))
    assert all(have.get(r["claim_id"]) == r["claim_text_sha256"] for r in rows)
    # V0 phai dung lai Table 15 (dung tu bang chinh cua giai doan C, mot duong tinh khac)
    t15 = {tuple(c[:2]): c[4:8] for c in ([x.strip() for x in l.strip("|").split("|")] for l in ap.table15()[2:])}
    for m, sp, name in KEYS:
        if sp != "ref":
            got = [cell(runs("V0", m, sp), c, sd=True) for c in ("h1", "h3", "h5", "h10")]
            assert got == [v.split(" [")[0] for v in t15[(name, SPLIT[sp])]], (name, sp, got, t15[(name, SPLIT[sp])])
    # sau dong do ben da co tu truoc (seed 2026, split cum trinh tu)
    old = ap.pick(ap.SEQ, "Do ben")
    for v, m, key in (("V1", "DC", "DeepCoF-MCNN [hat giong 40]"), ("V1", "Q", "ESM2+Probe+MCNN [hat giong 40]"),
                      ("V2", "DC", "DeepCoF-MCNN [hat giong 100]"), ("V2", "Q", "ESM2+Probe+MCNN [hat giong 100]"),
                      ("V3", "DC", "DeepCoF-MCNN [Jaccard 0.1]"), ("V4", "DC", "DeepCoF-MCNN [Jaccard 0.5]")):
        r = next(r for r in runs(v, m, "seq") if r["seed"] == "2026")
        assert [f"{int(r[c]) / 43:.3f}" for c in ("h1", "h3", "h5", "h10")] == [x.split()[0] for x in old[key]], key
    t = {l.split("|")[1].strip() + "/" + l.split("|")[2].strip(): [x.strip() for x in l.split("|")[3:9]] for l in table17()[2:]}
    assert t["DeepCoF-MCNN/sequence clusters"] == ["0.085 ± 0.013", "0.093 ± 0.023", "0.070 ± 0.000", "0.240 ± 0.027", "0.000 ± 0.000", "–"]
    assert t["Probe-only, with ADP (c1)/not used"] == ["0.163", "0.163", "0.163", "0.233", "0.093", "0.209"]
    assert t["ESM2+Probe+MCNN/domain clusters"][3] == "0.240 ± 0.013" and t["ESM2+Probe+MCNN/sequence clusters, retrained"][3] == "0.233 ± 0.047"
    print(f"selftest ok: {len(rows)} hash; so dem dung lai Table 15 va 6 dong do ben cu; cac so viet trong van ban khop Table 17")


def main():
    s = TAG.read_bytes().decode("utf-8").replace("\r\n", "\n")
    assert "under the declared checks" not in s and "Table S15" not in SUPP.read_text(encoding="utf-8"), "da chen roi"
    raw = CSVF.read_bytes().decode("utf-8-sig"); nl = "\r\n" if "\r\n" in raw else "\n"
    rows = list(csv.DictReader(raw.splitlines()))
    byid = {r["claim_id"]: r for r in rows}
    next_id = max(int(i[1:]) for i in byid) + 1
    lines = s.split("\n")

    def find(start):
        hit = [i for i, l in enumerate(lines) if l.startswith(start)]
        assert len(hit) == 1, (start, hit)
        return hit[0]

    # bang tham do cu doi so 17 -> 18 (truoc khi chen Table 17 moi)
    renamed = 0
    for i, l in enumerate(lines):
        if "Table 17" in l:
            lines[i] = l.replace("Table 17", "Table 18"); renamed += 1
            m = ap.CLAIM.search(l)
            if m:
                byid[m.group(1)]["claim_text_sha256"] = ap.line_hash(lines[i])
    assert renamed == 4, renamed                       # cau gioi thieu, chu thich bang, hai cau ket qua

    def new_line(text, kind, ev, section):
        nonlocal next_id
        cid = f"C{next_id}"; next_id += 1
        line = f"{text} [claim:{cid}] [evidence:{ev}]"
        rows.append(dict(claim_id=cid, section=section, claim_kind=kind[0], claim_text_sha256=ap.line_hash(line), evidence_ids=ev.replace(",", ";"),
                         verification_status="unverified", uncertainty="not_estimated", analysis_intent=kind[1]))
        byid[cid] = rows[-1]
        return line

    for start, text, ev in REPLACE:
        i = find(start); cid = ap.CLAIM.search(lines[i]).group(1)
        lines[i] = f"{text} [claim:{cid}] [evidence:{ev}]"
        byid[cid].update(claim_text_sha256=ap.line_hash(lines[i]), evidence_ids=ev.replace(",", ";"))
    for start, text, kind, ev, section in AFTER:
        lines.insert(find(start) + 1, new_line(text, kind, ev, section))
    i = find(DROP); gone = ap.CLAIM.search(lines[i]).group(1)
    del lines[i]; rows.remove(byid.pop(gone))
    block = []
    for it in NEW_BLOCK:
        if it == "TABLE":
            block += ["", CAP, ""] + table17() + [""]
        elif it == "":
            block.append("")
        else:
            block.append(new_line(it[2], it[0], it[1], "Results"))
    at = find("Table 18 gives one of the other ways")
    lines[at:at] = block + [""]
    TAG.write_bytes("\n".join(lines).encode("utf-8"))
    with CSVF.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator=nl); w.writeheader(); w.writerows(rows)

    SUPP.write_text(SUPP.read_text(encoding="utf-8") + supplement(), encoding="utf-8", newline="\n")
    eol = "\r\n" if b"\r\n" in SRC.read_bytes() else "\n"
    man = json.loads(SRC.read_text(encoding="utf-8"))
    eid, title, files = SOURCE
    man["sources"].append(dict(next(x for x in man["sources"] if x["evidence_id"] == "E069"), evidence_id=eid, title=title, locator=""))
    wanted = {k: v[1] for k, v in ap.SOURCES.items()} | {eid: files}
    for x in man["sources"]:                       # tinh lai sha256: cac file quy tac co them phu luc sau lan chen dau
        if x["evidence_id"] in wanted:
            x["locator"] = "; ".join(f"boltz_direction/{f} (sha256 {hashlib.sha256((MS.parent / f).read_bytes()).hexdigest()})" for f in wanted[x["evidence_id"]])
    SRC.write_text(json.dumps(man, ensure_ascii=False, indent=1) + "\n", encoding="utf-8", newline=eol)
    print(f"bo {gone}; claim moi toi C{next_id - 1}; tong {len(rows)} claim, {len(man['sources'])} nguon")


if __name__ == "__main__":
    selftest() if "--selftest" in sys.argv[1:] else main()
