"""Adds the ADP check (pocket_ranking/09_rules_adp_check_2026-12-01.md) to the manuscript: a Methods sentence, a paragraph at the end
of Results 3.1, a sentence in 3.7, one in the Discussion 4.1, one limitation, Supplementary Table S22 and source E077.
Run once, from the folder manuscript:  python -X utf8 checks/add_adp_check_2026-12-01.py --selftest | --apply
then checks/make_clean_manuscript.py. The table is computed from the three result files of pocket_ranking/results/.
"""
import csv, hashlib, importlib.util, json, pathlib, re, statistics, sys

HERE = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("ap", HERE / "add_pocket_2026-12-01.py")
ap = importlib.util.module_from_spec(spec); spec.loader.exec_module(ap)
MS, RES, TAG, CSVF, SRC = ap.MS, ap.RES, ap.TAG, ap.CSVF, ap.SRC


def tsv(name):
    return list(csv.DictReader(open(RES / name, encoding="utf-8"), delimiter="\t"))


Q, A = tsv("d8_q_runs_2026-12-01.tsv"), tsv("d8_aurka_samples_2026-12-01.tsv")
KIN = {r["uniprot"] for r in tsv("c0_inputs_2026-12-01_res3.tsv") if r["kind"] == "ref" and r["extra"] in ("T1", "T2", "T3")}
F = lambda x: float(x)


SUMMARY = (RES / "d8_summary_2026-12-01.txt").read_text(encoding="utf-8")
LOWER = [int(x) for x in re.findall(r"pairs with c1 below c0 (\d+) of", SUMMARY)]   # tinh o do chinh xac day du tren server; bang lam tron 3 chu so co the lech 1


def stats_q(rows, lower=None):
    ok = [r for r in rows if r["ok"] == "1"]
    sh = [F(r["share"]) for r in ok]
    occ = lambda t: [r for r in ok if F(r["share"]) >= t]
    per = {}
    for r in occ(0.5):
        per[r["u"]] = per.get(r["u"], 0) + 1
    dif = [F(r["c1"]) - F(r["c0"]) for r in ok]
    return dict(n=len(ok), o5=len(occ(0.5)), o3=len(occ(0.3)), o7=len(occ(0.7)), prot=sum(v >= 2 for v in per.values()), nprot=len({r["u"] for r in ok}),
                msh=statistics.median(sh), mcov=statistics.median(F(r["cover"]) for r in ok),
                clash=sum(int(r["clash"]) for r in ok), ns=sum(int(r["nsamp"]) for r in ok), dm=statistics.median(dif),
                lower=lower if lower is not None else sum(d < 0 for d in dif), lower_rounded=sum(d < 0 for d in dif))


def stats_a():
    sh = [F(r["share"]) for r in A]
    return dict(n=len(A), o5=sum(s >= 0.5 for s in sh), o3=sum(s >= 0.3 for s in sh), o7=sum(s >= 0.7 for s in sh),
                msh=statistics.median(sh), mcov=statistics.median(F(r["cover"]) for r in A), touch=sum(F(r["d_lig_adp"]) <= 4.0 for r in A))


def table():
    q44, q43, a = stats_q(Q, LOWER[0]), stats_q([r for r in Q if r["u"] in KIN], LOWER[1]), stats_a()
    rows = ["| Set | Runs or samples | ADP in the ATP core, share ≥ 0.5 | at 0.3 | at 0.7 | Proteins with ≥ 2 of 3 fragments | Median share | Median coverage of the core | Fragment within 4 Å of ADP (samples) | Pairs with lower core contact with ADP | Median difference |",
            "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for name, s in (("Probe runs, 44 proteins", q44), ("Probe runs, 43 kinases of the pocket analysis", q43)):
        rows.append(f"| {name} | {s['n']} | {s['o5']} | {s['o3']} | {s['o7']} | {s['prot']} of {s['nprot']} | {s['msh']:.2f} | {s['mcov']:.2f} | {s['clash']} of {s['ns']} | {s['lower']} of {s['n']} | {s['dm']:.2f} |")
    rows.append(f"| Co-folding of AURKA with seven ligands, condition c1 | {a['n']} | {a['o5']} | {a['o3']} | {a['o7']} | – | {a['msh']:.2f} | {a['mcov']:.2f} | ligand within 4 Å of ADP: {a['touch']} of {a['n']} | – | – |")
    return rows, q44, q43, a


M, D, I = ("method", "not_applicable"), ("numeric", "descriptive"), ("interpretive", "descriptive")
METHOD = (M, "E077", "Afterwards, with a rule written before the numbers were read, it was checked whether the ADP sat in the ATP pocket: the footprint of the ADP in a probe run is the set of residues that touch it in at least two of the three samples, in a co-folding sample it is the residues within 4.0 Å of it, and the ADP counts as occupying the pocket when at least half of its footprint lies in the core of the ATP pocket of the pocket analysis.")
RESULTS = [
    (D, "E077", "The condition with ADP did largely what it was meant to do: in the probe runs of the 44 proteins the ADP occupied the ATP core in 124 of the 132 runs (123 of 129 for the 43 kinases of the pocket analysis), in 126 at a share of 0.3 and in 108 at 0.7, with a median share of 0.93 and a median coverage of the core of 0.74, and in 41 of the 44 proteins it did so with at least two of the three fragments."),
    (D, "E077", "The eight runs below a share of 0.5 lie in four proteins, with the UniProt accessions O60674, Q8NB16, Q9UK32 and Q9HCP0."),
    (D, "E077", "The ADP did not keep the fragments away from its neighbourhood: a fragment came within 4.0 Å of the ADP in 150 of the 396 samples and in at least one sample of 74 of the 132 runs, and the contact of the fragment with the ATP core was lower with ADP than without it in 89 of the 132 pairs, by a median of 0.11 (Supplementary Table S22)."),
    (I, "E077", "The ATP pocket is therefore occupied in most runs of the condition with ADP but not blocked, and the probe-only baseline with ADP is read as a baseline with that pocket largely occupied."),
]
S37 = (D, "E077", "In the 21 samples of the seven ligands with ADP, the ADP occupied the ATP core in 19; in the other two, both of tozasertib, a ligand of the ATP cleft, the ADP lay 18.8 and 21.1 Å from the ligand, and a ligand came within 4.0 Å of the ADP in one sample only (tozasertib, 3.2 Å), so the ADP sat in the ATP pocket in every sample of the five ligands of the second pocket and of ibuprofen.")
DISC = (I, "E077", "In most probe runs the added ADP sat in the ATP pocket, so the probe-only baseline with ADP is read as a baseline in which that pocket is largely occupied and not blocked, since fragments still came within 4.0 Å of the ADP in 150 of 396 samples.")
LIMIT = (I, "E077", "The structures of the probe runs were not kept, so the ADP was checked from its contact frequencies over three samples and not sample by sample.")
CAPS22 = "**Table S22. Whether the ADP of the condition with ADP sat in the ATP pocket, in the probe runs and in the co-folding of AURKA (footprint of the ADP: residues that touch it in at least two of three samples for a probe run, residues within 4 Å for a co-folding sample; ATP core of the pocket analysis)**"
SOURCE = ("E077", "Project check of whether the ADP of the condition with ADP sat in the ATP pocket in the probe runs and in the co-folding of AURKA (2026-12-01)",
          ["pocket_ranking/09_rules_adp_check_2026-12-01.md", "pocket_ranking/tools/d8_adp_check.py", "pocket_ranking/results/d8_q_runs_2026-12-01.tsv",
           "pocket_ranking/results/d8_aurka_samples_2026-12-01.tsv", "pocket_ranking/results/d8_summary_2026-12-01.txt"])


def selftest():
    s = TAG.read_bytes().decode("utf-8").replace("\r\n", "\n")
    have = {ap.CLAIM.findall(l)[0]: ap.line_hash(l) for l in s.split("\n") if ap.CLAIM.search(l)}
    rows = list(csv.DictReader(CSVF.read_bytes().decode("utf-8-sig").splitlines()))
    assert all(have.get(r["claim_id"]) == r["claim_text_sha256"] for r in rows)
    _, q44, q43, a = table()
    assert len(Q) == 132 and len(A) == 21 and len(KIN) == 43
    assert (q44["n"], q44["o5"], q44["o3"], q44["o7"], q44["prot"], q44["nprot"], q44["clash"], q44["ns"], q44["lower"]) == (132, 124, 126, 108, 41, 44, 150, 396, 89), q44
    assert abs(q44["lower_rounded"] - 89) <= 1 and LOWER == [89, 89]
    assert (round(q44["msh"], 3), round(q44["mcov"], 3), round(q44["dm"], 3)) == (0.929, 0.737, -0.111), q44
    assert (q43["n"], q43["o5"], q43["o3"], q43["o7"], q43["prot"], q43["nprot"], q43["clash"], q43["ns"], q43["lower"]) == (129, 123, 125, 107, 41, 43, 146, 387, 89), q43
    assert round(q43["dm"], 3) == -0.130
    assert (a["o5"], round(a["msh"], 3), round(a["mcov"], 3), a["touch"]) == (19, 0.933, 0.789, 1), a
    low = sorted((r["u"], r["f"]) for r in Q if F(r["share"]) < 0.5)
    assert len(low) == 8 and {u for u, _ in low} == {"O60674", "Q8NB16", "Q9UK32", "Q9HCP0"}, low
    assert sum(1 for r in Q if int(r["clash"]) > 0) == 74
    vx = [(r["sample"], r["share"], r["d_lig_adp"]) for r in A if r["lig"] == "VX6"]
    assert [x[1] for x in vx] == ["0.533", "0.000", "0.000"] and vx[1][2] == "18.83" and vx[2][2] == "21.10" and vx[0][2] == "3.21"
    assert all(F(r["share"]) >= 0.5 for r in A if r["lig"] != "VX6")
    print(f"selftest ok: {len(rows)} hash; bang tinh lai khop moi so tong hop cua d8_summary va cac so viet trong van ban")


def main():
    selftest()
    rows_s22 = table()[0]
    s = TAG.read_bytes().decode("utf-8").replace("\r\n", "\n")
    assert "Table S22" not in s, "da chen roi"
    raw = CSVF.read_bytes().decode("utf-8-sig"); nl = "\r\n" if "\r\n" in raw else "\n"
    rows = list(csv.DictReader(raw.splitlines()))
    nid = [max(int(r["claim_id"][1:]) for r in rows) + 1]
    lines = s.split("\n")

    def idx(prefix):
        hit = [i for i, l in enumerate(lines) if l.startswith(prefix)]
        assert len(hit) == 1, (prefix, hit)
        return hit[0]

    def make(item, section):
        (kind, intent), ev, text = item
        cid = f"C{nid[0]}"; nid[0] += 1
        line = f"{text} [claim:{cid}] [evidence:{ev}]"
        rows.append(dict(claim_id=cid, section=section, claim_kind=kind, claim_text_sha256=ap.line_hash(line), evidence_ids=ev.replace(",", ";"),
                         verification_status="unverified", uncertainty="not_estimated", analysis_intent=intent))
        return line

    lines.insert(idx("Adding ADP as a blocker of the ATP pocket") + 1, make(METHOD, "Methods"))
    at = idx("### 3.2 Residue-level measures")
    lines[at:at] = [make(x, "Results") for x in RESULTS] + [""]
    lines.insert(idx("Together with ADP, all 5 ligands of the second pocket") + 1, make(S37, "Results"))
    lines.insert(idx("The two trained models did not rank clearly above") + 1, make(DISC, "Discussion"))
    lines.insert(idx("The publication behind each ligand was not read"), make(LIMIT, "Discussion"))
    out = "\n".join(lines).rstrip("\n") + "\n\n## Supplementary Table S22. The ADP of the condition with ADP\n\n" + CAPS22 + "\n\n" + "\n".join(rows_s22) + "\n"
    out = re.sub(r"\n{3,}", "\n\n", out)
    words = len(re.sub(r" \[(claim|evidence):[^\]]*\]", "", out.split("## Abstract\n")[1].split("## 1 Introduction")[0]).split())
    assert 150 <= words <= 250, words
    print(f"kiem tra dat: claim {len(rows)}, tom tat {words} tu")
    if "--apply" not in sys.argv:
        return
    TAG.write_bytes(out.encode("utf-8"))
    with CSVF.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator=nl); w.writeheader(); w.writerows(rows)
    eol = "\r\n" if b"\r\n" in SRC.read_bytes() else "\n"
    man = json.loads(SRC.read_text(encoding="utf-8"))
    eid, title, files = SOURCE
    loc = "; ".join(f"boltz_direction/{f} (sha256 {hashlib.sha256((MS.parent / f).read_bytes()).hexdigest()})" for f in files)
    man["sources"].append(dict(next(x for x in man["sources"] if x["evidence_id"] == "E069"), evidence_id=eid, title=title, locator=loc))
    SRC.write_text(json.dumps(man, ensure_ascii=False, indent=1) + "\n", encoding="utf-8", newline=eol)
    print("da ghi; chay checks/make_clean_manuscript.py")


if __name__ == "__main__":
    main()
