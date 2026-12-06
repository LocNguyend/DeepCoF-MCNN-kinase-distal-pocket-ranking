"""Adds the pocket-level reading of AURKA: Figure 3 and its text at the end of Results 3.5, Supplementary Table S21,
one sentence each in the Abstract, the Discussion and the Conclusion, and source E076.
Run once, from the folder manuscript:  python -X utf8 checks/add_aurka_figure_2026-12-01.py --selftest | --apply
then checks/make_clean_manuscript.py. Every number is recomputed by pocket_ranking/tools/c11_aurka_paper_figure.py.
"""
import csv, hashlib, importlib.util, json, pathlib, re, sys

HERE = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("ap", HERE / "add_pocket_2026-12-01.py")
ap = importlib.util.module_from_spec(spec); spec.loader.exec_module(ap)
spec2 = importlib.util.spec_from_file_location("c11", HERE.parents[1] / "pocket_ranking" / "tools" / "c11_aurka_paper_figure.py")
c11 = importlib.util.module_from_spec(spec2); spec2.loader.exec_module(c11)
MS, TAG, CSVF, SRC = ap.MS, ap.TAG, ap.CSVF, ap.SRC

D, M, I = ("numeric", "descriptive"), ("method", "not_applicable"), ("interpretive", "descriptive")
RESULTS = [
    (M, "E076", "The wild type can also be read at the pocket level with the rules of the pocket analysis, a reading added after the residue-level results of AURKA had been seen; the rule written before its scores were read is the residue rule above."),
    (D, "E076", "Figure 3 shows the candidates of DeepCoF-MCNN and ESM2+Probe+MCNN of seed 2026 and of P2Rank on the apo structure, and Supplementary Table S21 gives every method and seed."),
    (D, "E076", "No candidate of any method matched the ATP core of AURKA at a Jaccard index of 0.25, so none was removed and each rank given here is also the rank among all predicted candidates, the ATP site included."),
    (D, "E076", "P2Rank offered nine candidates, none of which shares a residue with the second pocket."),
    (D, "E076", "On the sequence-cluster split ESM2+Probe+MCNN had the second pocket matched at rank 1 in the seeds of 2026 and 2027 (Jaccard index of its one candidate 0.33 and 0.41); in the seed of 2028 its first candidate reached the second pocket (0.26) but was matched to pocket 3, another reference pocket of 11 residues (0.40), and its second candidate did not reach it."),
    (D, "E076", "The one candidate of DeepCoF-MCNN was matched to pocket 3 in all three seeds (0.40 each); its Jaccard index with the second pocket was 0.26, 0.20 and 0.09, so it reached the threshold for the second pocket in one seed and, as a candidate is matched to one reference pocket only, was never counted for it."),
    (D, "E076", "Each probe-only baseline offered one candidate: with ADP it reached the second pocket (0.26) and was matched to pocket 3, and with the fragments alone it matched no reference pocket."),
    (D, "E076", "On the domain-cluster split the second pocket was matched, at rank 1, in one of the three seeds of ESM2+Probe+MCNN (0.26) and in none of DeepCoF-MCNN, and the control trained again on the sequence clusters gave the same candidates for AURKA as the stored scores."),
    (I, "E076,E070", "The second pocket and pocket 3 both lie in stratum T1, next to the ATP site (the second pocket shares no residue with the ATP core and comes within 3.6 Å of it), and a rank of 1 among one candidate says that the single region a model proposes overlaps the pocket, not that the model ranked it above other regions."),
]
CAPFIG = "**Figure 3. Candidate pockets on the apo structure that Boltz-2 predicted for AURKA (Cα trace) for DeepCoF-MCNN and ESM2+Probe+MCNN of seed 2026 on the sequence-cluster split and for P2Rank (white, core of the known ATP pocket; dark orange rings, the second pocket, labelled pocket 2; pale orange rings, pocket 3; numbers, ranks among all predicted candidates; green, a candidate matched to a reference pocket; blue, a candidate not matched; pale dotted backbone, pLDDT below 50; circles that overlap in this projection need not be shared residues)**"
FIG = "![Figure 3](figures/figure_aurka_pockets.png)"
DISC = (I, "E076", "At the pocket level this protein does not favour the main model: on the sequence-cluster split its single candidate was counted for pocket 3 in all three seeds, that of ESM2+Probe+MCNN was counted for the second pocket in two of the three, and none of the nine candidates of P2Rank shared a residue with it; both pockets lie next to the ATP site, and one protein does not rank the methods.")
CONCL = (D, "E076", "At the pocket level, however, the single candidate of the main model on this protein was counted for a neighbouring reference pocket and not for the second pocket in all three seeds on the sequence-cluster split.")
ABSTRACT_ADD = (D, "E076", "On sequence folds, however, its single candidate counted for a neighbouring pocket in all three seeds.")
ABSTRACT_EDIT = [
    ("The two models of this study were trained on 58 kinases in five folds by sequence cluster, and pockets were scored on 43 kinases with 114 reference pockets from ligands that Kincore labels Allosteric;",
     "Our two models were trained on 58 kinases in five sequence-cluster folds, and pockets were scored on 43 kinases with 114 reference pockets from Kincore Allosteric ligands;"),
    (", whose training overlap with these kinases was not analysed,", " (training overlap not analysed),"),
    ("this became the main question after residue-level results had been obtained.", "this question became primary after residue-level results were known."),
    ("On kinase-domain-cluster folds their hit rates were lower under the declared rules, but not under every way of measuring.",
     "On kinase-domain-cluster folds their declared hit rates were lower, but not under every way of measuring."),
    ("Boltz-2 and the reference ligands come from the Protein Data Bank, so memorisation cannot be excluded.",
     "Boltz-2 and the reference ligands share the Protein Data Bank, so memorisation cannot be excluded."),
]
S21CAP = "**Table S21. The second pocket of AURKA among the candidate pockets of each method under the rules of Table 4 (a candidate is matched to one reference pocket only; –, none)**"
SHORT = {"P2Rank (hang goc)": ("P2Rank", "–"), "Probe-only c0 (max)": ("Probe-only, fragments alone (c0)", "–"), "Probe-only c1 (max)": ("Probe-only, with ADP (c1)", "–")}


def s21():
    t, _ = c11.per_method()
    rows = ["| Method | Split | Seed | Candidates | Rank of the candidate counted for the second pocket | Highest Jaccard index with the second pocket | Rank of that candidate | Reference pocket it is matched to |",
            "|---|---|---|---:|---:|---:|---:|---|"]
    for (split, method), x in t.items():
        if method in SHORT:
            name, seed = SHORT[method]; sp = "not used"
        else:
            name, seed = method.split(" [s"); seed = seed.rstrip("]")
            sp = {"stored": "sequence clusters", "domain": "domain clusters"}[split]
        ref = {"p2": "second pocket", "": "–"}.get(x["best_for"], "pocket " + x["best_for"][1:])
        rows.append(f"| {name} | {sp} | {seed} | {x['n']} | {x['counted_rank'] or '–'} | {x['best_j']:.2f} | {x['best_rank'] or '–'} | {ref} |")
    return rows


def check_numbers():
    c11.selftest()
    t, _ = c11.per_method()
    g = lambda split, model: [t[(split, f"{model} [s{s}]")] for s in (2026, 2027, 2028)]
    ep, dc = g("stored", "ESM2+Probe+MCNN"), g("stored", "DeepCoF-MCNN")
    assert [x["n"] for x in ep] == [1, 1, 2] and [x["n"] for x in dc] == [1, 1, 1]
    assert ep[2]["best_rank"] == 1 and ep[2]["best_for"] == "p3"
    assert [x["best_for"] for x in dc if x["best_for"]] == ["p3"] * 3
    c0, c1 = t[("stored", "Probe-only c0 (max)")], t[("stored", "Probe-only c1 (max)")]
    assert (c0["n"], c1["n"], c0["counted_rank"], c1["counted_rank"]) == (1, 1, None, None)
    assert f"{c1['best_j']:.2f}" == "0.26" and c1["best_for"] == "p3" and c0["best_for"] in ("", "p2"), (c0, c1)
    epd, dcd = g("domain", "ESM2+Probe+MCNN"), g("domain", "DeepCoF-MCNN")
    assert [x["counted_rank"] for x in epd] == [None, 1, None] and f"{epd[1]['best_j']:.2f}" == "0.26"
    assert [x["counted_rank"] for x in dcd] == [None] * 3


def main():
    check_numbers()
    rows_s21 = s21()
    s = TAG.read_bytes().decode("utf-8").replace("\r\n", "\n")
    assert "figure_aurka_pockets" not in s, "da chen roi"
    raw = CSVF.read_bytes().decode("utf-8-sig"); nl = "\r\n" if "\r\n" in raw else "\n"
    rows = list(csv.DictReader(raw.splitlines()))
    byid = {r["claim_id"]: r for r in rows}
    next_id = [max(int(i[1:]) for i in byid) + 1]
    lines = s.split("\n")

    def idx(prefix):
        hit = [i for i, l in enumerate(lines) if l.startswith(prefix)]
        assert len(hit) == 1, (prefix, hit)
        return hit[0]

    def make(item, section):
        (kind, intent), ev, text = item
        cid = f"C{next_id[0]}"; next_id[0] += 1
        line = f"{text} [claim:{cid}] [evidence:{ev}]"
        rows.append(dict(claim_id=cid, section=section, claim_kind=kind, claim_text_sha256=ap.line_hash(line), evidence_ids=ev.replace(",", ";"),
                         verification_status="unverified", uncertainty="not_estimated", analysis_intent=intent))
        return line

    for a, b in ABSTRACT_EDIT:
        hit = [i for i, l in enumerate(lines) if a in l and i < idx("## 1 Introduction")]
        assert len(hit) == 1, a[:50]
        lines[hit[0]] = lines[hit[0]].replace(a, b)
        cid = ap.CLAIM.search(lines[hit[0]]).group(1); byid[cid]["claim_text_sha256"] = ap.line_hash(lines[hit[0]])
    lines.insert(idx("A Boltz-2 co-folding check did not separate"), make(ABSTRACT_ADD, "Abstract"))

    at = idx("### 3.6 Effect of substitutions")
    block = [make(x, "Results") for x in RESULTS]
    lines[at:at] = block[:3] + ["", CAPFIG, "", FIG, ""] + block[3:] + [""]
    at = idx("### 4.7 Limitations")
    lines[at:at] = [make(DISC, "Discussion"), ""]
    lines.insert(idx("The next measurements are the two published models trained for this label"), make(CONCL, "Conclusion") + "\n")
    out = "\n".join(lines).rstrip("\n") + "\n\n## Supplementary Table S21. The second pocket of AURKA by method\n\n" + S21CAP + "\n\n" + "\n".join(rows_s21) + "\n"
    out = re.sub(r"\n{3,}", "\n\n", out)

    main_part = out.split("\n## Supplementary material\n")[0]
    assert re.findall(r"^\*\*Figure (\S+?)\.", main_part.split("\n## References")[0], re.M) == ["1", "2", "3"]
    words = len(re.sub(r" \[(claim|evidence):[^\]]*\]", "", out.split("## Abstract\n")[1].split("## 1 Introduction")[0]).split())
    assert 150 <= words <= 250, words
    print(f"kiem tra dat: so tinh lai khop; Figure 1-3 dung thu tu; S21 {len(rows_s21) - 2} dong; tom tat {words} tu; claim {len(rows)}")
    if "--apply" not in sys.argv:
        return
    TAG.write_bytes(out.encode("utf-8"))
    with CSVF.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator=nl); w.writeheader(); w.writerows(rows)
    eol = "\r\n" if b"\r\n" in SRC.read_bytes() else "\n"
    man = json.loads(SRC.read_text(encoding="utf-8"))
    files = ["pocket_ranking/tools/c11_aurka_paper_figure.py", "pocket_ranking/results/aurka_pockets_2026-12-01.tsv",
             "pocket_ranking/results/c0_inputs_2026-12-01_res3.tsv", "pocket_ranking/results/c3_aurka_figure_2026-12-01_v3.svg",
             "manuscript/figures/figure_aurka_pockets.png"]
    loc = "; ".join(f"boltz_direction/{f} (sha256 {hashlib.sha256((MS.parent / f).read_bytes()).hexdigest()})" for f in files)
    man["sources"].append(dict(next(x for x in man["sources"] if x["evidence_id"] == "E069"), evidence_id="E076",
                               title="Project pocket-level reading of AURKA: candidate pockets of each method, their ranks, and the figure (2026-12-01)", locator=loc))
    SRC.write_text(json.dumps(man, ensure_ascii=False, indent=1) + "\n", encoding="utf-8", newline=eol)
    print("da ghi; chay checks/make_clean_manuscript.py")


if __name__ == "__main__":
    main()
