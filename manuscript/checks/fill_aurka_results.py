"""Write the results of the AURKA case into manuscript_tagged.md (Abstract Slot 2A, a Results subsection with Tables 4 and 5, two Methods sentences), at the author's request of 2026-11-28.
Every number is read from the three result files in experiments/results (aurka_case_report, aurka_case_features_check, aurka_cofold_report, all copied from the server and equal byte for byte); none is typed here.
The expected numbers by chance (14 k / 403) are computed here. Registers claims C227 onward, evidence E042 (and the new hashes of the two tools in E039), review note 56.
Runs once: it stops if Slot 2A is already filled.   python -I -X utf8 fill_aurka_results.py   (no network)
Afterwards: python -X utf8 make_clean_manuscript.py, then the audit of the skill."""
import csv, hashlib, io, json, pathlib, re

HERE = pathlib.Path(__file__).resolve().parent
MS = HERE.parent
ROOT = MS.parent
RES = ROOT / "experiments" / "results"
REP, CHK, COF = (RES / n for n in ("aurka_case_report_2026-11-28.txt", "aurka_case_features_check_2026-11-28.txt", "aurka_cofold_report_2026-11-28.txt"))
rep, chk, cof = (f.read_text(encoding="utf-8").splitlines() for f in (REP, CHK, COF))
KS, SEEDS = (10, 15, 20, 30, 50), (2026, 2027, 2028)

# ---- the case report
AB = {}
for l in rep:
    m = re.match(r"\s+seed (\d+): top-k hits of pocket 2 \(k: hits/14\): 10: (\d+), 15: (\d+), 20: (\d+), 30: (\d+), 50: (\d+); AP ([\d.]+) \(random ([\d.]+)\); B AUROC ([\d.]+) \((\d+) against (\d+)\)", l)
    if m: AB[int(m[1])] = dict(hits=[int(x) for x in m.group(2, 3, 4, 5, 6)], ap=m[7], rnd=m[8], auroc=m[9], npos=int(m[10]), nneg=int(m[11]))
assert sorted(AB) == list(SEEDS) and len({v["rnd"] for v in AB.values()}) == 1 and (AB[2026]["npos"], AB[2026]["nneg"]) == (11, 53)
C, cur = {}, None
for l in rep:
    m = re.match(r"\s+reference seed (\d+): (\d+) mutants, (\d+) other seeds", l)
    if m: cur = int(m[1]); C[cur] = {"n": int(m[2])}; continue
    m = re.match(r"\s+(10|15|20|30|50)\s+([\d.]+)\s+([\d.]+)\s+(PASS|FAIL)\s*$", l)
    if m and cur: C[cur][int(m[1])] = (m[2], m[3], m[4])
assert sorted(C) == list(SEEDS) and all(len(C[s]) == 6 for s in SEEDS) and len({C[s]["n"] for s in SEEDS}) == 1
passes = sum(C[s][k][2] == "PASS" for s in SEEDS for k in KS)
assert passes == 15, passes  # the text below says "all"; a failure must be written by hand
NM = C[2026]["n"]
ctl1 = sum("identical file" in l for l in rep)
assert ctl1 == 3
ctl2 = {}
for l in rep:
    m = re.match(r"\s+seed (\d+): max \|score difference\| ([\d.]+); Jaccard of the top-k, k = 10: ([\d.]+), 15: ([\d.]+), 20: ([\d.]+), 30: ([\d.]+), 50: ([\d.]+)", l)
    if m: ctl2[int(m[1])] = (m[2], [m[i] for i in range(3, 8)])
assert sorted(ctl2) == list(SEEDS) and all(set(v[0]) <= {"0", "."} and float(v[0]) == 0 and set(v[1]) == {"1.000"} for v in ctl2.values())
rows, on = {}, False
for l in rep:
    if l.startswith("Per mutant, seed 2026"): on = True; continue
    m = re.match(r"^  (\S+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+(\d+)\s+([\d.]+)\s+([A-Z-])\s*$", l) if on else None
    if m: rows[m[1]] = dict(j10=float(m[2]), j20=float(m[3]), j50=float(m[4]), hits=int(m[5]), b=float(m[6]), mark=m[7])
wt = rows.pop("WT")
assert len(rows) == NM, (len(rows), NM)
mark_t = [k for k, v in rows.items() if v["mark"] == "T"]
bmax = max(rows, key=lambda k: rows[k]["b"])
assert mark_t == [bmax] and len(bmax.split("+")) == 7, (mark_t, bmax)
rng = lambda key: (min(v[key] for v in rows.values()), max(v[key] for v in rows.values()))
assert all(re.match(r"[A-Z]\d+[A-Z]", p) for p in bmax.split("+"))
# ---- the check of the features of the wild type run again
for l in chk:
    m = re.match(r"(esm2|g|q|s|zeta): shape \(\d+, \d+\), max abs difference (\S+),", l)
    assert m and float(m[2]) == 0, l
assert len(chk) == 5
# ---- the co-folding report
cf = {}
for l in cof:
    m = re.match(r"^(\w+)\s+(positive|negative \([^)]*\))\s+(c0|c1)\s+(\d\.\d\d, \d\.\d\d, \d\.\d\d)\s+(\d\.\d\d, \d\.\d\d, \d\.\d\d)\s+(\d\.\d\d\d, \d\.\d\d\d, \d\.\d\d\d)\s+(YES|no)\s*$", l)
    if m:
        t, a, p = (tuple(float(x) for x in g.split(", ")) for g in m.group(4, 5, 6))
        assert (sum(x >= 0.5 for x in t) >= 2) == (m[7] == "YES"), l  # the declared rule, recomputed
        cf[(m[1], m[3])] = dict(role=m[2], t=m[4], a=m[5], p=m[6], tt=t, aa=a, pp=p, placed=m[7] == "YES")
LIG = ("5DN", "T4O", "JRW", "A6H", "A5W", "VX6", "IBP")
assert sorted(cf) == sorted((u, c) for u in LIG for c in ("c0", "c1")), sorted(cf)
POS, NEG = LIG[:5], LIG[5:]
pos0 = [u for u in POS if cf[(u, "c0")]["placed"]]
off0 = [u for u in POS if not cf[(u, "c0")]["placed"]]
assert pos0 == ["5DN", "JRW", "A5W"] and off0 == ["T4O", "A6H"] and all(cf[(u, "c1")]["placed"] for u in POS)  # the sentences below are written for this pattern
assert not cf[("VX6", "c0")]["placed"] and not cf[("VX6", "c1")]["placed"] and cf[("IBP", "c0")]["placed"] and cf[("IBP", "c1")]["placed"]
n_pos0 = len(pos0)
off_a = [x for u in off0 for x in cf[(u, "c0")]["aa"]]
c1_t = [x for u in POS for x in cf[(u, "c1")]["tt"]]
vx_a = [x for c in ("c0", "c1") for x in cf[("VX6", c)]["aa"]]
ib_t = [x for c in ("c0", "c1") for x in cf[("IBP", c)]["tt"]]
ib_p = [x for c in ("c0", "c1") for x in cf[("IBP", c)]["pp"]]
pos_p = [x for u in POS for c in ("c0", "c1") for x in cf[(u, c)]["pp"]]
jrw = cf[("JRW", "c0")]
assert sum(x >= 0.5 for x in jrw["tt"]) == 2 and jrw["tt"][0] < 0.5 and jrw["aa"][0] >= 0.5
f2 = lambda x: f"{x:.2f}"

# ---- sentences
a26, a27, a28 = AB[2026], AB[2027], AB[2028]
chance = {k: 14 * k / 403 for k in KS}
ap_lo, ap_hi = min(float(v["ap"]) for v in AB.values()), max(float(v["ap"]) for v in AB.values())
ab_lo, ab_hi = min(float(v["auroc"]) for v in AB.values()), max(float(v["auroc"]) for v in AB.values())
rnd = float(a26["rnd"])
m20, s20 = C[2026][20][0], C[2026][20][1]
EV = "E042"
abstract = [  # (id, text, evidence, kind)
    ("C227", f"In the wild type of AURKA, the 10 highest scores of seeds 2026, 2027 and 2028 held {a26['hits'][0]}, {a27['hits'][0]} and {a28['hits'][0]} of the 14 residues of the second pocket, against {chance[10]:.2f} expected by chance, "
            f"and the average precision of the second pocket was {a26['ap']}, {a27['ap']} and {a28['ap']}, against {a26['rnd']} at random.", EV, "numeric"),
    ("C228", f"The AUROC of the second pocket against the ATP pocket was {a26['auroc']}, {a27['auroc']} and {a28['auroc']}, so the scores of the two pockets are close to each other (0.5 means no preference).", EV, "numeric"),
    ("C229", f"For the {NM} mutant forms that were scored, the median Jaccard index between the 20 highest scores of a form and of the wild type was {m20} in seed 2026, against {s20} between the wild types of different seeds, and the declared condition was met at all five values of k with each of the three seeds as the reference.", EV, "numeric"),
    ("C230", "The wild type run again through the whole chain reproduced the stored features and scores exactly, and the out-of-fold scores of the run that scores the forms equal those of the earlier run in all three seeds.", EV, "factual"),
    ("C231", f"In the check with Boltz-2, {n_pos0} of the 5 ligands of the second pocket were placed in it when given alone, tozasertib, a ligand of the ATP pocket, was not, and ibuprofen, a decoy, was, so the check does not separate the two kinds of ligand.", EV, "numeric"),
    ("C232", "Two of the 18 mutant forms, which replace Asp274 of the DFG motif, have no group G and were not scored.", EV, "factual"),
]
res_text = []  # lines of the Results subsection: ("p", text, evidence, kind) a claim line; ("raw", text) any other line
P = lambda cid, text, kind="numeric", ev=EV: res_text.append(("p", cid, text, ev, kind))
R = lambda text="": res_text.append(("raw", text))
R("### Controls of the AURKA case"); R()
P("C233", "The out-of-fold scores of the run that scores the forms were equal, file for file, to those of the earlier run of the same seed, in all three seeds.", "factual")
P("C234", "The features of the wild type run again through the whole chain differed from the stored features of AURKA by at most 0 in the ESM-2 embedding, in group G, in group Q and in the two arrays of group S.")
P("C235", f"The scores of the wild type run again differed from the stored scores by at most {ctl2[2026][0]} and the Jaccard index of the k highest scores was 1.000 at k = 10, 15, 20, 30 and 50, in each of the three seeds.")
P("C236", "The chain gave the same features and the same scores when it was run again with the same settings and seed, so a difference below comes from a substitution or from the training seed and not from the chain.", "factual")
R(); R("### Ranking of the second pocket in the wild type"); R()
P("C237", "Table 4 gives, for each of the three seeds, the number of residues of the second pocket among the k highest scores of the wild type, the average precision of the 403 residues for the second pocket and the AUROC of the second pocket against the ATP pocket.", "factual")
R(); R("**Table 4. Residues of the second pocket (14 residues) among the k highest scores of the wild type of AURKA, average precision of the second pocket and AUROC of the second pocket against the ATP pocket, by training seed (chance: expected value for scores drawn at random)**"); R()
R("| Seed | k = 10 | k = 15 | k = 20 | k = 30 | k = 50 | Average precision | AUROC |")
R("|---|---:|---:|---:|---:|---:|---:|---:|")
for s in SEEDS:
    R(f"| {s} | " + " | ".join(str(h) for h in AB[s]["hits"]) + f" | {AB[s]['ap']} | {AB[s]['auroc']} |")
R("| Chance | " + " | ".join(f"{chance[k]:.2f}" for k in KS) + f" | {a26['rnd']} | 0.500 |"); R()
P("C238", f"The 10 highest scores held {a26['hits'][0]}, {a27['hits'][0]} and {a28['hits'][0]} residues of the second pocket in seeds 2026, 2027 and 2028, against {chance[10]:.2f} expected by chance, and the 50 highest held {a26['hits'][4]}, {a27['hits'][4]} and {a28['hits'][4]}, against {chance[50]:.2f}; the 3 residues that the second pocket shares with the ATP pocket are counted.")
P("C239", f"The average precision of the second pocket was between {ap_lo:.3f} and {ap_hi:.3f} over the three seeds, which is {ap_lo / rnd:.0f} to {ap_hi / rnd:.0f} times the random level of {a26['rnd']}.")
P("C240", f"The AUROC of the second pocket against the ATP pocket (the {a26['npos']} residues of the second pocket outside the ATP pocket against the {a26['nneg']} residues of the ATP pocket outside the second pocket) was between {ab_lo:.3f} and {ab_hi:.3f}, so the model ranks the residues of the second pocket only slightly above those of the ATP pocket.")
R(); R("### Mutant forms of AURKA"); R()
P("C241", "The two forms that replace Asp274 were left out (Methods), so the substitution of the catalytic aspartate is not evaluated.", "factual")
P("C242", f"In seed 2026, the reference, the median Jaccard index between the k highest scores of a mutant form and of the wild type was " + ", ".join(C[2026][k][0] for k in KS[:-1]) + f" and {C[2026][50][0]} at k = 10, 15, 20, 30 and 50, against " + ", ".join(C[2026][k][1] for k in KS[:-1]) + f" and {C[2026][50][1]} between the wild types of different seeds.")
P("C243", f"The declared condition, that the first median is at least the second, was met at all five values of k with each of the three seeds as the reference, which is 15 of 15 comparisons for the {NM} forms.")
j10, j20, j50, hh, bb = rng("j10"), rng("j20"), rng("j50"), rng("hits"), rng("b")
P("C244", f"For the single forms in seed 2026, the Jaccard index with the wild type ranged from {j10[0]:.2f} to {j10[1]:.2f} at k = 10, from {j20[0]:.2f} to {j20[1]:.2f} at k = 20 and from {j50[0]:.2f} to {j50[1]:.2f} at k = 50, and the 20 highest scores held {hh[0]} to {hh[1]} residues of the second pocket ({wt['hits']} for the wild type).")
P("C245", f"The AUROC of the second pocket against the ATP pocket of the forms ranged from {bb[0]:.3f} to {bb[1]:.3f} ({wt['b']:.3f} for the wild type); the largest belongs to the form with seven substitutions, which is the only form with a substituted residue in the second pocket (position 203), so the forms do not allow a comparison of substitutions inside and outside the pocket.")
P("C246", "Meeting the condition shows that a substitution moves the highest scores less than a change of the training seed does, and it does not show that the scores are right: a model that ignored the substitutions would meet it too.", "factual")
R(); R("### Placement of seven ligands by Boltz-2"); R()
P("C247", "Table 5 gives, for each ligand and condition, the share of the contact residues of each of the three samples that lies in the second pocket and in the ATP pocket, the interface confidence (ipTM) and whether the declared rule places the ligand in the second pocket.", "factual", "E042,E040")
R(); R("**Table 5. Placement of seven ligands in the second pocket of AURKA by Boltz-2: share of the contact residues in the second pocket and in the ATP pocket, ipTM and the declared rule (three samples, the ligand alone (c0) and with ADP (c1))**"); R()
R("| Ligand | Role | Condition | Share in the second pocket | Share in the ATP pocket | ipTM | Placed |")
R("|---|---|---|---|---|---|---|")
for u in LIG:
    for c in ("c0", "c1"):
        d = cf[(u, c)]
        R(f"| {u} | {d['role']} | {c} | {d['t']} | {d['a']} | {d['p']} | {'yes' if d['placed'] else 'no'} |")
R()
P("C248", f"Given alone, {n_pos0} of the 5 ligands of the second pocket (5DN, JRW and A5W) were placed in it, and the other two (T4O and A6H) lay in the ATP pocket in all three samples, with a share of {f2(min(off_a))} to {f2(max(off_a))}.", "numeric", "E042,E040")
P("C249", "JRW was placed by two of its three samples, and the other sample lay in the ATP pocket.", "numeric", "E042,E040")
P("C250", f"Together with ADP, all 5 ligands of the second pocket were placed in it, with shares between {f2(min(c1_t))} and {f2(max(c1_t))}.", "numeric", "E042,E040")
P("C251", f"Tozasertib, a ligand of the ATP pocket, was not placed in the second pocket in either condition, and its contact residues lay in the ATP pocket with a share of {f2(min(vx_a))} to {f2(max(vx_a))}.", "numeric", "E042,E040")
P("C252", f"Ibuprofen was placed in the second pocket in both conditions, with shares of {f2(min(ib_t))} to {f2(max(ib_t))} and an ipTM of {min(ib_p):.3f} to {max(ib_p):.3f}, within the range of the ligands of the second pocket ({min(pos_p):.3f} to {max(pos_p):.3f}).", "numeric", "E042,E040")
P("C253", "A negative ligand entered the second pocket, so the check does not separate a ligand known to bind the second pocket from this decoy, which is not known to bind AURKA and was not tested for it.", "factual", "E042,E040")
methods = [
    ("C254", "Two of the 18 forms, D274N and D274N with C290A and C393A, replace Asp274 of the DFG motif, which is the anchor of group G, so group G cannot be made for them and the code that scores extra sequences stopped; the author chose to leave the two forms out, after their features were made and before any score of a form was seen, so 16 forms and the wild type run again were scored.", EV, "factual"),
    ("C255", "The features of the form with seven substitutions failed in the first run because the path of a file written by Boltz-2 was longer than the 260 characters that Windows allows, and were made again with shorter paths, the same code, the same settings and the same seed.", EV, "factual"),
]

# ---- apply
tag = (MS / "manuscript_tagged.md").read_bytes().decode("utf-8").split("\n")
slot = [i for i, l in enumerate(tag) if l.startswith("**[Slot 2A:")]
assert len(slot) == 1, "Slot 2A not found exactly once (already filled?)"
ids_new = [c for c, *_ in abstract] + [x[1] for x in res_text if x[0] == "p"] + [c for c, *_ in methods]
assert ids_new == [f"C{n}" for n in range(227, 227 + len(ids_new))], ids_new
assert not any(f"[claim:{c}]" in l for l in tag for c in ids_new)
tag[slot[0]:slot[0] + 1] = [f"{t} [claim:{c}] [evidence:{ev}]" for c, t, ev, _ in abstract]
i = next(k for k, l in enumerate(tag) if l.startswith("[[TODO: not drafted. No result exists yet"))
body = [(f"{x[2]} [claim:{x[1]}] [evidence:{x[3]}]" if x[0] == "p" else x[1]) for x in res_text]
tag[i:i + 1] = ["[[TODO: the Results of the six models on the 58 proteins and the choice of the settings of the network are not drafted yet; this section holds only the AURKA case.]]", ""] + body
k = next(k for k, l in enumerate(tag) if "[claim:C223]" in l)
tag[k + 1:k + 1] = [f"{t} [claim:{c}] [evidence:{ev}]" for c, t, ev, _ in methods]
tag_text = "\n".join(tag)

# claims.csv
raw = (MS / "claims.csv").read_bytes()
assert raw.endswith(b"\r\n")
h = lambda t: hashlib.sha256(" ".join(t.split()).encode()).hexdigest()
buf = io.StringIO(); w = csv.writer(buf, lineterminator="\r\n")
for c, t, ev, kind in abstract:
    w.writerow([c, "Abstract", kind, h(t), ev.replace(",", ";"), "unverified", "not_estimated", "descriptive"])
for x in res_text:
    if x[0] == "p": w.writerow([x[1], "Results", x[4], h(x[2]), x[3].replace(",", ";"), "unverified", "not_estimated", "descriptive"])
for c, t, ev, kind in methods:
    w.writerow([c, "Methods", kind, h(t), ev.replace(",", ";"), "unverified", "not_estimated", "not_applicable"])

# source manifest
man_text = (MS / "source_manifest.json").read_text(encoding="utf-8")
man = json.loads(man_text)
indent = len(man_text.split("\n")[1]) - len(man_text.split("\n")[1].lstrip(" "))
assert json.dumps(man, indent=indent, ensure_ascii=False) == man_text.rstrip("\n"), "manifest layout would change; edit by hand"
assert all(s["evidence_id"] != "E042" for s in man["sources"])
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
for ev_id in ("E039", "E040"):  # the tools were changed on 2026-11-28 (short paths, --extra-skip): new hashes
    s = next(s for s in man["sources"] if s["evidence_id"] == ev_id)
    for t in re.findall(r"(tools/\w+\.py) \(sha256 ([0-9a-f]{64})\)", s["locator"]):
        new = sha(ROOT / t[0])
        s["locator"] = s["locator"].replace(t[1], new)
entry = json.loads(json.dumps(next(s for s in man["sources"] if s["evidence_id"] == "E040")))
entry.update(evidence_id="E042", title="Project results of the AURKA case: scores of the main model on the wild type and 16 mutant forms (three seeds), control of the features of the wild type run again, and Boltz-2 placement of seven ligands",
             locator="boltz_direction/experiments/results/: " + "; ".join(f"{p.name} (sha256 {sha(p)})" for p in (REP, CHK, COF))
                     + "; tools/case_score.py, tools/case_features.py, tools/cofold_ligands.py, tools/e0_train_typeIV.py (option --extra-skip); 17_mutation_pocket_test.md sections 5j and 5k")
man["sources"].append(entry)

# review note
notes = (MS / "review_notes.md").read_bytes().decode("utf-8").rstrip("\n")
notes += ("\n\n56. FILLED 2026-11-28 at the author's request (the information from the model, and the result of the AURKA case): Slot 2A of the Abstract (C227 to C232), a Results subsection (C233 to C253, Tables 4 and 5, three sub-headings) and two Methods sentences (C254, C255); evidence E042. "
          "Every number is read from the three result files by checks/fill_aurka_results.py; the placement of the ligands is recomputed from the shares with the declared rule and must agree with the report. "
          "What the text says in words: the wild type is ranked well above chance (the average precision is 6 to 10 times the random level) but the AUROC of the second pocket against the ATP pocket is only 0.549 to 0.612; the condition on the mutant forms is met 15 times out of 15 and the text says that this does not show that the scores are right; "
          "the decoy ibuprofen enters the second pocket, so the Boltz-2 check does not separate the two kinds of ligand. The two D274N forms were left out at the author's choice (C254, C232); the catalytic aspartate is therefore not evaluated, and the Abstract and the Results say so. "
          "Not done: the Results of the six models on the 58 proteins and the choice of the settings of the network (a TODO line stays), the Discussion and the Conclusion, Slot 3, the mean score of the second pocket against the ATP pocket (a computation made in the session from the prediction file, not in a result file, so it is not in the text), "
          "and the claims are not verified by a person (status unverified). The title says 'a case study', and the Abstract already states that AURKA is one protein.\n")

(MS / "manuscript_tagged.md").write_bytes(tag_text.encode("utf-8"))
(MS / "claims.csv").write_bytes(raw + buf.getvalue().encode("utf-8"))
(MS / "source_manifest.json").write_bytes((json.dumps(man, indent=indent, ensure_ascii=False) + "\n").encode("utf-8"))
(MS / "review_notes.md").write_bytes(notes.encode("utf-8"))
print("\n".join([f"{c}: {t}" for c, t, _, _ in abstract] + [f"{x[1]}: {x[2]}" for x in res_text if x[0] == "p"] + [f"{c}: {t}" for c, t, _, _ in methods]))
