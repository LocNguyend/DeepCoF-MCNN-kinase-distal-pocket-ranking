"""Makes pocket ranking the main question of the manuscript (decisions in pocket_ranking/README.md of 2026-12-01):
new title, Abstract, 1.4 and Conclusion, a new Discussion 4.1, Results 3.1 = pocket ranking and 3.2 = five-state residue
measures, and the old Results 3.1 and 3.2 (the residue comparison of the six models) moved, with their tables and figures,
to a supplementary part of the working file. Tables and figures are renumbered. No table row is changed or lost.
Run once, from the folder manuscript:  python -X utf8 checks/restructure_pocket_2026-12-01.py --selftest | --apply
then checks/make_clean_manuscript.py (which writes manuscript.md and supplementary.md).
"""
import collections, csv, importlib.util, pathlib, re, sys

HERE = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("ap", HERE / "add_pocket_2026-12-01.py")
ap = importlib.util.module_from_spec(spec); spec.loader.exec_module(ap)
MS, TAG, CSVF, SUPP = ap.MS, ap.TAG, ap.CSVF, ap.MS / "supplementary.md"
MARK = "## Supplementary material"

TABLES = {4: "S16", 5: "S17", 6: "S18", 7: "S19", 8: "S20", 15: "4", 16: "5", 17: "6", 18: "7", 19: "8", 20: "9",
          9: "10", 10: "11", 11: "12", 12: "13", 13: "14", 14: "15"}
FIGS = {1: "S1", 2: "S2", 3: "S3", 4: "1", 5: "2"}
REF = re.compile(r"\bTables (\d+) and (\d+)\b|\b(Table|Figure) (\d+)\b")


def one(kind, n):
    new = (TABLES if kind == "Table" else FIGS).get(n, str(n))
    return f"Supplementary {kind} {new}" if new.startswith("S") else f"{kind} {new}"


def renumber(line):
    if re.match(r"^(\*\*|!\[)(Table|Figure) \d", line):                    # chu thich va alt cua hinh: khong them chu Supplementary
        return re.sub(r"^(\*\*|!\[)(Table|Figure) (\d+)",
                      lambda m: f"{m[1]}{m[2]} {(TABLES if m[2] == 'Table' else FIGS).get(int(m[3]), m[3])}", line, count=1) \
            if line.startswith("![") else _caption(line)

    def sub(m):
        if m[1]:
            a, b = one("Table", int(m[1])), one("Table", int(m[2]))
            if not a.startswith("Supp") and not b.startswith("Supp"):
                return f"Tables {a.split()[1]} and {b.split()[1]}"
            return f"{a} and {b}"
        return one(m[3], int(m[4]))
    return REF.sub(sub, line)


def _caption(line):
    head = re.match(r"^\*\*(Table|Figure) (\d+)\.", line)
    new = (TABLES if head[1] == "Table" else FIGS).get(int(head[2]), head[2])
    return f"**{head[1]} {new}." + REF.sub(lambda m: one(m[3], int(m[4])) if m[3] else m[0], line[head.end():])


F, M, N, I = ("factual", "not_applicable"), ("method", "not_applicable"), ("numeric", "descriptive"), ("interpretive", "descriptive")
X = ("numeric", "exploratory")
TITLE = "# Ranking distal ligand-binding pockets of human protein kinases with frozen co-folding and protein language model features, with a closer look at Aurora kinase A"
ABSTRACT = [
    (M, "E070,E071", "We ask whether, once the ATP pocket is set aside, a method places a distal pocket that has held a drug-like ligand among its three highest-ranked candidates for a human protein kinase."),
    (M, "E023,E070", "The two models of this study were trained on 58 kinases in five folds by sequence cluster, and pockets were scored on 43 kinases with 114 reference pockets from ligands that Kincore labels Allosteric; this became the main question after residue-level results had been obtained."),
    (N, "E071,E043", "The Top-3 hit rate was 0.209 for P2Rank, whose training overlap with these kinases was not analysed, 0.163 and 0.116 for Boltz-2 probe contact frequencies with and without ADP, 0.101 ± 0.036 for ESM2+Probe+MCNN and 0.085 ± 0.013 for the main model, DeepCoF-MCNN (three seeds)."),
    (N, "E071,E074", "The two trained models offered about one candidate per kinase and, under the declared rules, matched no pocket 10 Å or more from the ATP site; the order of the methods changed with the matching threshold."),
    (N, "E072,E073", "On folds built from kinase-domain clusters their hit rates were lower under the declared rules, but not under every way of measuring."),
    (N, "E035", "In Aurora kinase A, the 10 highest scores of DeepCoF-MCNN held 5, 4 and 2 of the 14 residues of a second pocket in three seeds, against 0.35 expected by chance among all residues and 2.30, 2.07 and 1.61 among their labelled positives."),
    (F, "E035", "A Boltz-2 co-folding check placed a decoy there too."),
    (I, "E006", "Boltz-2 and the reference ligands come from the Protein Data Bank, so memorisation cannot be excluded."),
]
AIMS = {  # dau cau cu -> (loai, bang chung, van ban moi)
    "We ask three questions about the residues": (M, "E070,E071", "We ask two questions about ligand-binding sites away from the ATP pocket on human protein kinases."),
    "First, how well do frozen ESM-2 embeddings": (M, "E071,E072", "First, with the ATP pocket set aside, does a method place at least one pocket that has held a drug-like ligand of the Kincore class Allosteric among its three highest-ranked candidates for kinases of sequence clusters held out of the training of the models of this study, and how do DeepCoF-MCNN, ESM2+Probe+MCNN, the probe contact frequencies of Boltz-2 used without a neural network, and P2Rank compare?"),
    "Second, how does the ranking change when a network": (M, "E005,E070", "The main model, DeepCoF-MCNN, is a network over neighbouring residues that receives the ESM-2 embedding and three groups of frozen Boltz-2 features: S, summaries of the single and pair representations computed without a ligand, G, geometry of the predicted apo structure, and Q, contact frequencies of probe ligand fragments; ESM2+Probe+MCNN receives the group Q alone."),
    "Four comparisons that answer the second question": (M, "E071", "This pocket question was made the main one after the residue-level results of the six models of this study had been obtained, so it was not declared before those results were seen; its rules were written before any pocket-level result was computed (Methods)."),
    "The rule for the third question concerns AURKA only": (M, "E035", "The rule for the second question concerns AURKA only and is declared in the Methods."),
    "We also place the scores of two published predictors": (M, "E044", "The models are trained on labels of single residues, and their residue-level comparisons, among them four declared before the runs, are given in the Supplementary material; at the residue level we also place two published predictors of ligand-binding residues, the fine-tuned ESM-2 of the two studies above (LBS-pLM) and P2Rank, next to them as an exploratory comparison."),
}
AIM_SECOND = ("Third, for AURKA, a kinase", lambda t: "Second" + t[len("Third"):])
INPLACE = {  # dau cau -> ham sua van ban (giu bang chung)
    "Four comparisons answer the second question and are reported first":
        lambda t: "Four comparisons of residue-level scores were declared before the runs, when the ranking of residues by the six models was one of the questions of this study, in this order: DeepCoF-MCNN against ESM2+MCNN (C1), and ESM2+Pairformer+MCNN, ESM2+Geometry+MCNN and ESM2+Probe+MCNN each against ESM2+MCNN (C2 to C4); they are reported with the six models in the Supplementary material.",
    "The first question is answered by the scores of ESM2+MLP": lambda t: "The ranking by ESM2+MLP is set next to the random level of each measure, and no comparison is declared for it.",
    "The third question is answered by the rule for AURKA": lambda t: "The question about AURKA" + t[len("The third question"):],
    "The first question is answered by ESM2+MLP, which was above": lambda t: "ESM2+MLP was above" + t.split("which was above", 1)[1],
    "A second analysis ranks three-dimensional pockets": lambda t: "The main question is answered by ranking three-dimensional pockets instead of residues: for each kinase, whether at least one of the three highest-ranked candidate pockets, with the ATP pocket set aside, matches a pocket in which a drug-like ligand of the Kincore class Allosteric was observed.",
    "Two labels are built from these ligands": lambda t: t.replace("the residue-level results of Tables 4 to 14 were obtained", "the residue-level results of Tables 10 to 15 and of Supplementary Tables S16 to S20 were obtained").replace("in Tables 19 and 20", "in Tables 8 and 9"),
    "A check on the kinase catalytic domains, made after": lambda t: t.replace("made after the results of Tables 4 to 14", "made after the residue-level results with the binary label"),
    "Trained again on domain clusters, the two models had lower": lambda t: t.replace("the results of Tables 4 to 14 were not computed again", "the residue-level results with the binary label were not computed again"),
    "Two published predictors of ligand-binding residues were run as they are on the same proteins":
        lambda t: t.replace(": LBS-pLM and P2Rank were above", ": in the residue-level measures with the binary label, LBS-pLM and P2Rank were above"),
    "We present a labelled set of 58 human kinases": lambda t: "We also present" + t[len("We present"):],
    "Two published predictors of ligand-binding residues, run as they are, stay below":
        lambda t: "In the residue-level measures with the binary label, two published predictors" + t[len("Two published predictors"):],
}
# cau da duoc doi so bang tay trong INPLACE thi khong chay renumber nua
FROZEN = ("Two labels are built from these ligands",)
DISC = [
    (N, "E071", "With the ATP candidate set aside, every method missed the reference pockets in most kinases: under the declared rules the highest Top-3 hit rate was that of P2Rank, 0.209, with a 95% interval of 0.081 to 0.314, which overlaps the intervals of both probe-only baselines."),
    (I, "E071,E073,E074", "The two trained models did not rank clearly above the probe contact frequencies, which are also one of their inputs: under the declared rules their Top-3 hit rates were below both probe-only baselines on the sequence-cluster split, and in the nine exploratory ways of building and matching candidates the probe-only baseline with ADP was above DeepCoF-MCNN in all nine, although at the declared Jaccard threshold of 0.1 DeepCoF-MCNN was above it by a small margin; no test is run."),
    (I, "E071", "Under the declared rules the trained models offer about one candidate per kinase; a possible reason is that their high scores lie in one connected region, but the sizes of the connected groups before they are cut to 10 residues were not measured."),
    (I, "E071", "On the sequence-cluster split the highest-ranked candidates of the two models lay about 10 Å from the centre of the ATP core, nearer than the reference pockets, which lay 21.5 Å from it on average; this agrees with the lack of matches in the farthest stratum and does not show its cause."),
    (I, "E071,E075", "A residue measure and a pocket measure answer different questions, since a model can rank residues above the random level in pooled measures and still offer a single region per kinase, so the residue-level values of the six models are not read as evidence that a model finds distal pockets."),
    (I, "E070", "None of these results shows that a method is ready to propose a distal pocket on a new kinase: a reference pocket is a site where a ligand was observed and not a site shown to regulate the kinase, and a candidate that matches none is not shown to be unable to bind a ligand."),
]
LIMIT_ADD = (I, "E071", "Because the pocket question was made the main one after the residue-level results had been seen, it does not carry the weight of a question declared before any result.")
CONCL = [
    (M, "E070,E071", "We evaluate whether distal ligand-binding pockets of human protein kinases can be ranked once the ATP pocket is set aside, on 43 kinases with 114 reference pockets, for P2Rank, the probe contact frequencies of Boltz-2 and two trained models."),
    (N, "E071,E074", "Under the declared rules the Top-3 hit rate was highest for P2Rank, at 0.209, and the two trained models, at 0.101 and 0.085 on the sequence-cluster split, were below both probe-only baselines; they offered about one candidate per kinase and the order of the methods changed with the matching threshold, so the evaluation does not establish a reliable ranker of distal pockets."),
]


def transform(text, rows):
    lines = text.split("\n")
    rows = [dict(r) for r in rows]
    byid = {r["claim_id"]: r for r in rows}
    next_id = [max(int(i[1:]) for i in byid) + 1]
    touched, removed = set(), set()

    def idx(prefix, ls=None):
        ls = lines if ls is None else ls
        hit = [i for i, l in enumerate(ls) if l.startswith(prefix)]
        assert len(hit) == 1, (prefix, hit)
        return hit[0]

    cid_of = lambda l: ap.CLAIM.search(l).group(1)
    body = lambda l: l[:l.index(" [claim:")]

    def make(item, section):
        (kind, intent), ev, text_ = item
        cid = f"C{next_id[0]}"; next_id[0] += 1
        line = f"{text_} [claim:{cid}] [evidence:{ev}]"
        rows.append(dict(claim_id=cid, section=section, claim_kind=kind, claim_text_sha256="", evidence_ids=ev.replace(",", ";"),
                         verification_status="unverified", uncertainty="not_estimated", analysis_intent=intent))
        byid[cid] = rows[-1]; touched.add(cid)
        return line

    # 1. so bang va hinh (truoc khi chen van ban moi, vi van ban moi viet san so moi)
    for i, l in enumerate(lines):
        if not l.startswith(FROZEN):
            lines[i] = renumber(l)

    # 2. sua tai cho
    for prefix, change in INPLACE.items():
        i = idx(prefix); c = cid_of(lines[i])
        new = change(body(lines[i])); assert new != body(lines[i]) , prefix
        lines[i] = new + lines[i][lines[i].index(" [claim:"):]; touched.add(c)
    for prefix, (kindintent, ev, new) in AIMS.items():
        i = idx(prefix); c = cid_of(lines[i])
        lines[i] = f"{new} [claim:{c}] [evidence:{ev}]"; touched.add(c)
        byid[c].update(claim_kind=kindintent[0], analysis_intent=kindintent[1], evidence_ids=ev.replace(",", ";"))
    i = idx(AIM_SECOND[0]); touched.add(cid_of(lines[i]))
    lines[i] = AIM_SECOND[1](body(lines[i])) + lines[i][lines[i].index(" [claim:"):]
    # thu tu 1.4: hai cau hoi lien nhau, roi mo ta model
    a = idx("First, with the ATP pocket set aside"); b = idx("The main model, DeepCoF-MCNN, is a network"); c = idx("Second, for AURKA")
    assert a < b < c
    lines[b], lines[c] = lines[c], lines[b]

    # 3. tieu de va tom tat
    t = idx("# DeepCoF-MCNN:"); lines[t] = TITLE
    s, e = idx("## Abstract"), idx("## 1 Introduction")
    for l in lines[s:e]:
        if ap.CLAIM.search(l):
            removed.add(cid_of(l))
    lines[s + 1:e] = [""] + [make(x, "Abstract") for x in ABSTRACT] + [""]

    # 4. Ket qua: 3.9 -> 3.1, 3.10 -> 3.2, 3.1 va 3.2 cu xuong phan bo sung
    heads = ["### 3.1 Comparison of the models on the 58 proteins", "### 3.2 Comparison of the settings of the multi-scale block",
             "### 3.3 Comparison with published models", "### 3.9 Ranking of distal ligand-binding pockets",
             "### 3.10 Residue-level measures with the five-state label", "## 4 Discussion"]
    p = [idx(h) for h in heads]
    assert p == sorted(p)
    old31, old32, mid = lines[p[0]:p[1]], lines[p[1]:p[2]], lines[p[2]:p[3]]
    pocket, five = lines[p[3]:p[4]], lines[p[4]:p[5]]
    pocket[0] = "### 3.1 Ranking of distal ligand-binding pockets"
    five[0] = "### 3.2 Residue-level measures with the five-state label"
    lines[p[0]:p[5]] = pocket + five + mid
    old31[0] = "## Supplementary results 1. Comparison of the six models on the 58 proteins with the binary label"
    old32[0] = "## Supplementary results 2. Comparison of the settings of the multi-scale block"

    # 5. Discussion: 4.1 moi, cac muc cu tang so
    for n in range(6, 0, -1):
        hit = [i for i, l in enumerate(lines) if l.startswith(f"### 4.{n} ")]
        assert len(hit) == 1, n
        lines[hit[0]] = lines[hit[0]].replace(f"### 4.{n} ", f"### 4.{n + 1} ", 1)
    at = idx("### 4.2 ")
    lines[at:at] = ["### 4.1 Ranking distal ligand-binding pockets", ""] + [make(x, "Discussion") for x in DISC] + [""]
    at = idx("The publication behind each ligand was not read")
    lines.insert(at, make(LIMIT_ADD, "Discussion"))
    at = idx("We also present a labelled set of 58 human kinases")
    lines[at:at] = [make(x, "Conclusion") for x in CONCL] + [""]

    # 6. phan bo sung nam sau References, trong cung file lam viec
    supp = [renumber(l) for l in SUPP.read_text(encoding="utf-8").split("\n")]
    assert supp[0] == "# Supplementary material"
    out = lines + ["", MARK] + supp[1:] + [""] + old31 + old32
    text_out = re.sub(r"\n{3,}", "\n\n", "\n".join(out)).rstrip("\n") + "\n"

    rows = [r for r in rows if r["claim_id"] not in removed]
    have = {}
    for l in text_out.split("\n"):
        ids = ap.CLAIM.findall(l)
        if ids:
            assert len(ids) == 1 and ids[0] not in have, ids
            have[ids[0]] = l
    assert set(have) == {r["claim_id"] for r in rows}, (set(have) ^ {r["claim_id"] for r in rows})
    for r in rows:
        r["claim_text_sha256"] = ap.line_hash(have[r["claim_id"]])
    return text_out, rows, touched, removed


def load():
    text = TAG.read_bytes().decode("utf-8").replace("\r\n", "\n")
    raw = CSVF.read_bytes().decode("utf-8-sig")
    return text, list(csv.DictReader(raw.splitlines())), "\r\n" if "\r\n" in raw else "\n"


def check(old_text, old_rows, new_text, new_rows, touched, removed):
    table_rows = lambda t: collections.Counter(l for l in t.split("\n") if l.startswith("|"))
    # moi o giu nguyen; chi so cua bang duoc nhac trong tieu de cot moi duoc doi
    before = collections.Counter(renumber(l) for l in (old_text + "\n" + SUPP.read_text(encoding="utf-8")).split("\n") if l.startswith("|"))
    assert table_rows(new_text) == before, ("dong bang bi doi hoac mat", before - table_rows(new_text), table_rows(new_text) - before)
    main, supp = new_text.split("\n" + MARK + "\n")
    main_body = main.split("\n## References")[0]
    caps = re.findall(r"^\*\*Table (\S+?)\.", main_body, re.M)
    assert caps == [str(i) for i in range(1, 16)], caps
    assert re.findall(r"^\*\*Figure (\S+?)\.", main_body, re.M) == ["1", "2"]
    scaps = re.findall(r"^\*\*Table (\S+?)\.", supp, re.M)
    assert sorted(scaps, key=lambda x: int(x[1:])) == [f"S{i}" for i in range(1, 21)], scaps
    assert re.findall(r"^\*\*Figure (\S+?)\.", supp, re.M) == ["S1", "S2", "S3"]
    for n in re.findall(r"(?<![S\d])\bTables? (\d+)\b", new_text):
        assert 1 <= int(n) <= 15, ("tham chieu bang khong ton tai", n)
    old_claim = {ap.CLAIM.search(l).group(1): l for l in old_text.split("\n") if ap.CLAIM.search(l)}
    new_claim = {ap.CLAIM.search(l).group(1): l for l in new_text.split("\n") if ap.CLAIM.search(l)}
    for cid, l in old_claim.items():
        if cid in removed or cid in touched:
            continue
        assert new_claim[cid] == renumber(l), ("claim doi ngoai y muon", cid)
    assert not re.search(r"(first|second|third) question|three questions", main_body.split("## 1 Introduction")[1].replace("second question concerns AURKA", "")), "con cau nhac cau hoi cu"
    words = len(re.sub(r" \[(claim|evidence):[^\]]*\]", "", main.split("## Abstract\n")[1].split("## 1 Introduction")[0]).split())
    assert 150 <= words <= 250, words
    return words


def main():
    old_text, old_rows, nl = load()
    assert MARK not in old_text, "da chuyen roi"
    new_text, new_rows, touched, removed = transform(old_text, old_rows)
    words = check(old_text, old_rows, new_text, new_rows, touched, removed)
    assert renumber("Tables 15 and 16 and Table 4, Figure 4, Table S10") == "Tables 4 and 5 and Supplementary Table S16, Figure 1, Table S10"
    assert renumber("Tables 4 and 9") == "Supplementary Table S16 and Table 10"
    print(f"kiem tra dat: dong bang giu nguyen; bang chinh 1-15, bo sung S1-S20; tom tat {words} tu; "
          f"claim bo {len(removed)}, claim sua hoac moi {len(touched)}, tong {len(new_rows)} (truoc {len(old_rows)})")
    if "--apply" in sys.argv[1:]:
        TAG.write_bytes(new_text.encode("utf-8"))
        with CSVF.open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(new_rows[0]), lineterminator=nl); w.writeheader(); w.writerows(new_rows)
        print("da ghi manuscript_tagged.md va claims.csv; chay checks/make_clean_manuscript.py")


if __name__ == "__main__":
    main()
