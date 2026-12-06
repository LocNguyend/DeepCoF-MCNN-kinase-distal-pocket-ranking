"""Stage F, second part: the two labels in Sections 2.1-2.2 and Table 1 (the five-state paragraph moves there from 2.9),
the residue measures under the five-state label (Section 3.10, Tables 19 and 20) and new limitations in Section 4.6.
Run once after add_pocket_checks_2026-12-01.py, from the folder manuscript:
  python -X utf8 checks/add_labels_2026-12-01.py [--selftest]    then checks/make_clean_manuscript.py.
Table numbers come from pocket_ranking/results/a5_metrics_2026-12-01_table4.md (4 decimals per run) and, for the
domain-cluster split, from a5_metrics_2026-12-01_clean.md.
"""
import csv, hashlib, importlib.util, json, pathlib, re, statistics, sys

HERE = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("ap", HERE / "add_pocket_2026-12-01.py")
ap = importlib.util.module_from_spec(spec); spec.loader.exec_module(ap)
MS, RES, TAG, CSVF, SRC = ap.MS, ap.RES, ap.TAG, ap.CSVF, ap.SRC

# thu tu cot cua bai (Table 4): macro cluster, macro protein, micro, micro bo fold 0, AUROC
PICK = (0, 1, 2, 9, 3)
SIX = (("ESM2+MLP", "MLP"), ("ESM2+MCNN", "MCNN"), ("ESM2+Pairformer+MCNN", "S"), ("ESM2+Geometry+MCNN", "G"),
       ("ESM2+Probe+MCNN", "Q"), ("DeepCoF-MCNN", "SGQ"))
EXT = (("DeepCoF-MCNN", "SGQ"), ("ESM2+Probe+MCNN", "Q"), ("LBS-pLM (published)", "LBS"), ("P2Rank (published)", "P2R"))


def read_a5(path):
    out, sec = {}, 0
    for l in open(path, encoding="utf-8"):
        if l.startswith("## "):
            sec += 1
        c = [x.strip() for x in l.strip().strip("|").split("|")]
        if l.startswith("| ") and c[0] != "model":
            out[(sec, c[0])] = [float(x) for x in c[1:]]
    return out


A = read_a5(RES / "a5_metrics_2026-12-01_table4.md")
NEW, OLD = 1, 2


def vals(sec, key):
    names = [f"{key}_{s}" for s in (2026, 2027, 2028)] if (sec, f"{key}_2026") in A else [f"{key}_1"]
    return [[A[(sec, n)][i] for i in PICK] for n in names]


def mean(sec, key):
    return [statistics.mean(x) for x in zip(*vals(sec, key))]


def row(sec, label, key):
    v = list(zip(*vals(sec, key)))
    cells = [f"{statistics.mean(x):.4f} ± {statistics.stdev(x):.4f}" if len(x) > 1 else f"{x[0]:.4f}" for x in v]
    return f"| {label} | {'3 seeds' if len(v[0]) > 1 else '1'} | " + " | ".join(cells) + " |"


HEAD = ["| Model | Runs | Macro AUPR over clusters | Macro AUPR over proteins | Micro AUPR | Micro AUPR without fold 0 | AUROC |",
        "|---|---:|---:|---:|---:|---:|---:|"]
CAP19 = "**Table 19. The six models of Table 4 scored with the five-state label on 18,683 residues of 44 proteins (mean ± standard deviation over three training seeds)**"
CAP20 = "**Table 20. DeepCoF-MCNN, ESM2+Probe+MCNN and two published models scored with the five-state label on the same residues (mean ± standard deviation over three training seeds for the models of this study; one run for each published model)**"
CAP1 = "**Table 1. Composition of the labelled data: (A) the binary label by kind of ligand; (B) the binary label beside the five-state label**"
TABLE1B = ["| B. Quantity | Binary label (all ligands) | Five-state label |", "|---|---:|---:|",
           "| Proteins | 58 | 44 |", "| Sequence clusters | 45 | 35 |", "| Residues of these proteins | 35,188 | 25,673 |",
           "| Positive residues | 1,295 | 984 |", "| Negative residues | 33,893 | 17,699 |",
           "| Unknown: only a ligand that is not drug-like | not used | 221 |", "| Unknown: not resolved in a usable structure | not used | 6,555 |",
           "| Unknown: drug-like molecule without a Kincore ligand label | not used | 214 |", "| Residues that are scored | 35,188 | 18,683 |",
           "| Positive share of the scored residues | 3.68% | 5.27% |"]

M = ("method", "not_applicable")
N = ("numeric", "descriptive")
I = ("interpretive", "descriptive")
# sua tai cho: (dau cau cu, van ban moi, bang chung moi hoac None de giu)
REPLACE = [
    ("No ligand is excluded, so ions", lambda t: "In the first of the two labels, the binary label, no ligand is excluded" + t[len("No ligand is excluded"):], None),
    ("A position of a protein is positive when", lambda t: "In the binary label a position" + t[len("A position"):], None),
    ("The 35,188 residues of the 58 proteins are the units", lambda t: "The 35,188 residues of the 58 proteins are the units that are scored with the binary label.", None),
    ("Table 1 gives the entries, ligand rows", lambda t: "Part A of Table 1 gives the entries, ligand rows, proteins and positive residues of all ligands, of the drug-like ligands and of the other ligands, and part B sets the binary label beside the five-state label described below.", "E023,E070"),
]
TWO_LABELS = ("Two labels are built from these ligands: the binary label, with which every model was trained and with which the residue-level results of Tables 4 to 14 were obtained, and a label with five residue states, which is used only to score predictions, in the pocket analysis and in Tables 19 and 20.", M, "E022,E070", "Methods")
# doan chuyen tu 2.9 sang 2.2: (dau cau, van ban moi hoac None de giu)
MOVE = [
    ("For this analysis the residues of the 44 proteins",
     "The five-state label is defined on the residues of the 44 proteins that have a drug-like positive residue, with the filter of drug-like ligands of Table 1; its rules were written in a dated file before it was built and after the residue-level results of the binary label had been obtained, and no model was trained with it."),
    ("A residue is positive when it lies within 4.0 Å of a drug-like ligand", None),
    ("A structure is usable when its resolution", None),
    ("On the 44 proteins (25,673 residues in 35 sequence clusters)",
     "On the 44 proteins (25,673 residues in 35 sequence clusters) 984 residues are positive, 17,699 negative and 6,990 unknown (221, 6,555 and 214 of the three kinds in the order given above), and unknown residues are left out of every measure computed with this label."),
    ("The rule for the molecules without a label and the resolution filter", None),
]
IN_29 = ("The pocket analysis uses the five-state label (Table 1), and unknown residues are left out of every overlap between pockets.", M, "E070", "Methods")

R = [
    (N, "E075", "Table 19 scores the stored predictions of the six models of Table 3 again with the five-state label, on 18,683 residues of 44 proteins with 984 positives (5.27%), and Table 20 does the same for the two published models beside DeepCoF-MCNN and ESM2+Probe+MCNN."),
    (N, "E075", "Nothing was trained again, and the same run of the code with the binary label returns the values of Tables 4 and 9."),
    "T19", "T20",
    (N, "E075", "Tables 19 and 20 cannot be compared value by value with Tables 4 and 9, because the proteins, the scored residues, the positives and so the random level differ: the random level is 0.0559 in the macro AUPR over clusters, 0.0766 in the macro AUPR over proteins, 0.0532 in the micro AUPR, 0.0339 in the micro AUPR without fold 0 and 0.4998 in the AUROC, against 0.0434, 0.0604, 0.0372, 0.0246 and 0.5006 with the binary label."),
    (N, "E075", "The AUROC was lower with the five-state label than with the binary label for each of the six models and the two published models; for DeepCoF-MCNN it was 0.7026 against 0.7631 as the mean over three seeds, and 0.7010 against 0.7650 for the seed of 2026 alone."),
    (N, "E075", "In the macro AUPR over clusters the order of the six models was that of Table 4 except that ESM2+MLP and ESM2+MCNN changed places (0.0932 and 0.0928), and DeepCoF-MCNN (0.1265) stayed above LBS-pLM (0.0708) and P2Rank (0.0781)."),
    (N, "E072,E075", "With the five-state label on the domain-cluster split, the macro AUPR over clusters was 0.1138 for DeepCoF-MCNN and 0.1297 for ESM2+Probe+MCNN against 0.1265 and 0.1479 on the sequence-cluster split, and the AUROC was 0.7264 and 0.7050 against 0.7026 and 0.7110, so the two measures did not move together for DeepCoF-MCNN (means over three seeds)."),
]
L = [
    (I, "E072", "A check on the kinase catalytic domains, made after the results of Tables 4 to 14, found pairs of at least 50% identity in different folds: five pairs among the 58 proteins and two among the 44, ABL1 with SRC and KIT with FGFR2, so the model that scored one kinase of such a pair had the other in its training or validation part."),
    (I, "E072,E073,E074", "Trained again on domain clusters, the two models had lower Top-3 pocket hit rates under the rules of Table 15, but not under every way of building and matching candidates, and since the training sets of the two splits differ widely this neither shows nor excludes an effect of those pairs; the results of Tables 4 to 14 were not computed again on domain clusters."),
    (I, "E075,E070", "With the same stored scores the AUROC of DeepCoF-MCNN was 0.7026 with the five-state label against 0.7631 with the binary label (means over three seeds); the two differ in their proteins, their positives and the residues that are left out, most of which (6,555 of 6,990 on the 44 proteins) were not resolved in any usable structure, and that such residues are easy negatives which raise the value with the binary label is a possible explanation that was not tested."),
    (I, "E071,E074", "In the stratum of reference pockets farthest from the ATP core (T3, 14 kinases) neither model matched any pocket on the sequence-cluster split under the rules of Table 15."),
    (I, "E071,E074", "Under those rules the two models offer about one candidate pocket per kinase, so the pocket analysis does not measure how they rank pockets beyond the first, and the order of the methods changes with the Jaccard threshold."),
    (I, "E071,E072,E073", "The pocket analysis was added after the residue-level results, and both the domain-cluster split and the choice of Table 18 after pocket results had been seen, so these choices were made with results in view."),
    (I, "E070", "The publication behind each ligand was not read to separate distal binding from a demonstrated regulatory role."),
]
SOURCE = ("E075", "Project residue-level measures with the five-state label for the six models of Table 4 and the two published models, and on the domain-cluster split (2026-12-01)",
          ["pocket_ranking/tools/a5_residue_metrics.py", "pocket_ranking/results/a5_label_compact_2026-12-01.tsv",
           "pocket_ranking/results/a5_metrics_2026-12-01_table4.md", "pocket_ranking/results/a5_metrics_2026-12-01_clean.md"])


def selftest():
    s = TAG.read_bytes().decode("utf-8").replace("\r\n", "\n")
    have = {ap.CLAIM.findall(l)[0]: ap.line_hash(l) for l in s.split("\n") if ap.CLAIM.search(l)}
    rows = list(csv.DictReader(CSVF.read_bytes().decode("utf-8-sig").splitlines()))
    assert all(have.get(r["claim_id"]) == r["claim_text_sha256"] for r in rows)
    # bang nhan cu cua lan chay a5 nay phai dung lai MOI O cua Table 4 va Table 9 (lech toi da 0,0001 vi a5 in 4 chu so)
    checked = 0
    for cap, models in (("**Table 4.", SIX), ("**Table 9.", EXT)):
        part = s.split(cap, 1)[1].split("\n")
        table = [l for l in part[1:20] if l.startswith("| ")][1:]
        for label, key in models:
            line = next(l for l in table if l.split("|")[1].strip() == label)
            cells = [x.strip() for x in line.strip().strip("|").split("|")][2:]
            mine = [x.strip() for x in row(OLD, label, key).strip().strip("|").split("|")][2:]
            for a, b in zip(cells, mine):
                for x, y in zip(re.findall(r"0\.\d{4}", a), re.findall(r"0\.\d{4}", b)):
                    assert abs(float(x) - float(y)) < 0.00011, (cap, label, a, b)
                    checked += 1
    assert checked == 6 * 10 + 2 * 10 + 2 * 5, checked
    # cac so viet trong van ban
    assert all(mean(NEW, k)[4] < mean(OLD, k)[4] for k in ("MLP", "MCNN", "S", "G", "Q", "SGQ", "LBS", "P2R"))
    order = lambda sec: [k for _, k in sorted(SIX, key=lambda m: -mean(sec, m[1])[0])]
    assert order(OLD) == ["Q", "SGQ", "S", "G", "MCNN", "MLP"] and order(NEW) == ["Q", "SGQ", "S", "G", "MLP", "MCNN"], (order(OLD), order(NEW))
    assert [f"{mean(NEW, k)[0]:.4f}" for k in ("MLP", "MCNN", "SGQ", "LBS", "P2R")] == ["0.0932", "0.0928", "0.1265", "0.0708", "0.0781"]
    assert f"{mean(NEW, 'SGQ')[4]:.4f} {mean(OLD, 'SGQ')[4]:.4f}" == "0.7026 0.7631"
    assert (A[(NEW, "SGQ_2026")][3], A[(OLD, "SGQ_2026")][3]) == (0.701, 0.765)
    rnd = "random scores (mean of 200 draws)"
    assert [A[(NEW, rnd)][i] for i in PICK] == [0.0559, 0.0766, 0.0532, 0.0339, 0.4998] and [A[(OLD, rnd)][i] for i in PICK] == [0.0434, 0.0604, 0.0372, 0.0246, 0.5006]
    C = read_a5(RES / "a5_metrics_2026-12-01_clean.md")
    m = lambda pre, tag, i: f"{statistics.mean(C[(1, f'{pre}-ESM2-MCNN+{tag}-p0.3{x}')][i] for x in ('', '-s2027', '-s2028')):.4f}"
    assert [m("clean", "SGQ", 0), m("clean", "Q", 0), m("pub", "SGQ", 0), m("pub", "Q", 0)] == ["0.1138", "0.1297", "0.1265", "0.1479"]
    assert [m("clean", "SGQ", 3), m("clean", "Q", 3), m("pub", "SGQ", 3), m("pub", "Q", 3)] == ["0.7264", "0.7050", "0.7026", "0.7110"]
    assert 984 + 17699 == 18683 and 221 + 6555 + 214 == 6990 and 18683 + 6990 == 25673 and 35188 - 1295 == 33893
    print(f"selftest ok: {len(rows)} hash; dung lai {checked} so cua Table 4 va Table 9; cac so viet trong van ban khop file ket qua")


def main():
    s = TAG.read_bytes().decode("utf-8").replace("\r\n", "\n")
    assert "### 3.10 " not in s, "da chen roi"
    raw = CSVF.read_bytes().decode("utf-8-sig"); nl = "\r\n" if "\r\n" in raw else "\n"
    rows = list(csv.DictReader(raw.splitlines()))
    byid = {r["claim_id"]: r for r in rows}
    next_id = max(int(i[1:]) for i in byid) + 1
    lines = s.split("\n")

    def find(start):
        hit = [i for i, l in enumerate(lines) if l.startswith(start)]
        assert len(hit) == 1, (start, hit)
        return hit[0]

    def retext(i, text, ev=None):
        cid = ap.CLAIM.search(lines[i]).group(1)
        ev = ev or ap.EVID.search(lines[i]).group(1)
        lines[i] = f"{text} [claim:{cid}] [evidence:{ev}]"
        byid[cid].update(claim_text_sha256=ap.line_hash(lines[i]), evidence_ids=ev.replace(",", ";"))
        return lines[i]

    body = lambda l: l[:l.index(" [claim:")]

    def new_line(text, kind, ev, section):
        nonlocal next_id
        cid = f"C{next_id}"; next_id += 1
        line = f"{text} [claim:{cid}] [evidence:{ev}]"
        rows.append(dict(claim_id=cid, section=section, claim_kind=kind[0], claim_text_sha256=ap.line_hash(line), evidence_ids=ev.replace(",", ";"),
                         verification_status="unverified", uncertainty="not_estimated", analysis_intent=kind[1]))
        byid[cid] = rows[-1]
        return line

    for start, change, ev in REPLACE:
        i = find(start); retext(i, change(body(lines[i])), ev)
    # 2.1: cau gioi thieu hai nhan, ngay truoc cau ve nhan nhi phan
    lines.insert(find("In the first of the two labels"), new_line(*TWO_LABELS))
    # chuyen doan nam trang thai tu 2.9 sang 2.2
    moved = []
    for start, text in MOVE:
        i = find(start)
        moved.append(retext(i, text if text else body(lines[i])))
        del lines[i]
    lines.insert(find("The ligand copies of a protein were grouped") - 0, new_line(*IN_29))
    # cau ve bo loc do phan giai noi toi reference pocket nen phai dung sau cho dinh nghia pocket
    filt = lines.pop(find("The resolution filter acts on the residue states"))
    lines.insert(find("Of the 44 proteins, 21 have two or more") + 1, filt)
    at = find("The 35,188 residues of the 58 proteins are the units")
    lines[at + 1:at + 1] = [""] + moved
    # Table 1
    cap = find("**Table 1. Composition of the labelled data")
    lines[cap] = CAP1
    head = next(i for i in range(cap, cap + 6) if lines[i].startswith("| Ligands |"))
    lines[head] = lines[head].replace("| Ligands |", "| A. Ligands |")
    end = head
    while lines[end].startswith("|"):
        end += 1
    lines[end:end] = [""] + TABLE1B
    # 3.10
    block = ["### 3.10 Residue-level measures with the five-state label", ""]
    for it in R:
        if it == "T19":
            block += ["", CAP19, ""] + HEAD + [row(NEW, a, k) for a, k in SIX] + [""]
        elif it == "T20":
            block += [CAP20, ""] + HEAD + [row(NEW, a, k) for a, k in EXT] + [""]
        else:
            block.append(new_line(it[2], it[0], it[1], "Results"))
    at = find("## 4 Discussion")
    lines[at:at] = block + [""]
    # 4.6: doan gioi han moi, truoc cau "The next measurements"
    limits = [new_line(t, k, ev, "Discussion") for k, ev, t in L]
    at = find("The next measurements are the two published models trained for the label of this study")
    lines[at:at] = limits + [""]
    out = re.sub(r"\n{3,}", "\n\n", "\n".join(lines))
    TAG.write_bytes(out.encode("utf-8"))
    with CSVF.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator=nl); w.writeheader(); w.writerows(rows)
    eol = "\r\n" if b"\r\n" in SRC.read_bytes() else "\n"
    man = json.loads(SRC.read_text(encoding="utf-8"))
    eid, title, files = SOURCE
    loc = "; ".join(f"boltz_direction/{f} (sha256 {hashlib.sha256((MS.parent / f).read_bytes()).hexdigest()})" for f in files)
    man["sources"].append(dict(next(x for x in man["sources"] if x["evidence_id"] == "E069"), evidence_id=eid, title=title, locator=loc))
    SRC.write_text(json.dumps(man, ensure_ascii=False, indent=1) + "\n", encoding="utf-8", newline=eol)
    print(f"claim moi toi C{next_id - 1}; tong {len(rows)} claim, {len(man['sources'])} nguon")


if __name__ == "__main__":
    selftest() if "--selftest" in sys.argv[1:] else main()
