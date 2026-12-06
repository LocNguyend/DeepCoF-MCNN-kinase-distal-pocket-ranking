"""Writes the Conclusion (section 5) and the conclusion sentence of the Abstract (Slot 3) in manuscript_tagged.md, 2026-11-29, at the author's request (run once; backups in the scratchpad).
The Conclusion says no more than the measurements of Results and Discussion; numbers are read from the result files and every statement of order is asserted first.
Run: python -X utf8 checks/fill_conclusion.py   (from the folder manuscript)"""
import csv, hashlib, io, pathlib, re

MS = pathlib.Path(__file__).resolve().parent.parent
RES = MS.parent / "experiments" / "results"
h = lambda t: hashlib.sha256(" ".join(t.split()).encode()).hexdigest()
TAG = MS / "manuscript_tagged.md"
L = TAG.read_bytes().decode("utf-8").replace("\r\n", "\n").split("\n")
raw = (MS / "claims.csv").read_bytes().decode("utf-8")
rows = list(csv.DictReader(io.StringIO(raw))); byid = {r["claim_id"]: r for r in rows}


def table(path):
    out, head = {}, None
    for l in path.read_text(encoding="utf-8").splitlines():
        if l.startswith("| model |"):
            head = [c.strip() for c in l.strip("|").split("|")]
        elif head and l.startswith("| ") and not l.startswith("|---"):
            c = [x.strip() for x in l.strip("|").split("|")]
            if len(c) == len(head):
                out.setdefault(c[0], dict(zip(head, c)))
    return out


E2 = table(RES / "e2_seed_summary_2026-11-28.md"); EX = table(RES / "ext_lbsplm_scores_2026-11-28.md"); SB = table(RES / "ext_lbsplm_clean_subset_2026-11-29.md")
C5 = ["macro AUPR by cluster", "macro AUPR by protein", "micro AUPR", "micro AUPR without fold 0", "AUROC"]
C4 = [c for c in C5 if c != "micro AUPR without fold 0"]
own = ["ESM2+MLP", "ESM2+MCNN", "ESM2+Pairformer+MCNN", "ESM2+Geometry+MCNN", "ESM2+Probe+MCNN", "DeepCoF-MCNN"]
mu = lambda s: float(s.split(" ± ")[0])
M = {m: {c: E2[m][c] for c in C5} for m in own}
RAND = {c: float(E2["random scores (mean of 200 draws)"][c].split(" ± ")[0]) for c in C5}
LBS = {c: float(EX["LBS-pLM (as it is)"][c]) for c in C5}; P2R = {c: float(EX["P2Rank (probability)"][c]) for c in C5}
S_DC, S_LBS, S_P2R, S_R = SB["DeepCoF-MCNN"], SB["LBS-pLM (published)"], SB["P2Rank (published, probability)"], SB["random scores"]
withg = own[2:]
for c in C5:
    assert mu(M["ESM2+MLP"][c]) > RAND[c]
    assert all(mu(M[m][c]) > mu(M["ESM2+MCNN"][c]) for m in withg)
    assert mu(M["DeepCoF-MCNN"][c]) > LBS[c] and mu(M["DeepCoF-MCNN"][c]) > P2R[c]
    assert max(own, key=lambda m: mu(M[m][c])) != "DeepCoF-MCNN"
for c in C4:
    assert mu(S_DC[c]) > float(S_LBS[c]) and mu(S_DC[c]) > float(S_P2R[c])
lo = min(mu(M[m]["macro AUPR by cluster"]) for m in withg); hi = max(mu(M[m]["macro AUPR by cluster"]) for m in withg)
T = "\n".join(L)
assert "was above the number expected by chance at all five values of k in all three seeds" in T and "was placed in it in both, so the check is shown not to separate" in T   # the Discussion sentences this Conclusion repeats

K = [
    ("C304", f"ESM2+MLP ranked the residues of clusters held out of training above the random level in all five measures, with a macro AUPR over clusters of {M['ESM2+MLP']['macro AUPR by cluster']} against {RAND['macro AUPR by cluster']:.4f}.", "E029"),
    ("C305", f"Adding one Boltz-2 group, or the three groups, to ESM2+MCNN raised all five measures, with a macro AUPR over clusters of {lo:.4f} to {hi:.4f} against {M['ESM2+MCNN']['macro AUPR by cluster']} for ESM2+MCNN, and DeepCoF-MCNN was the highest of the six models in none of the five measures.", "E029,E028"),
    ("C306", "The data do not show that the information in a Boltz-2 group, and not the added parameters, causes the difference, because no control replaces a group by noise.", "E005,E028"),
    ("C307", "LBS-pLM and P2Rank, run as they are, were below DeepCoF-MCNN in every measure on the 58 proteins and on the 19 proteins that are in none of the lists of LBS-pLM.", "E029,E044"),
    ("C308", "In AURKA the residues of the second pocket had scores above chance in all three seeds, and the check with Boltz-2 did not separate a ligand of the second pocket from a decoy.", "E042,E040"),
    ("C309", "The next measurements are a control that replaces each Boltz-2 group by noise, an ESM2+MCNN of the size of ESM2+Pairformer+MCNN and the two published models trained for the label of this study.", "E005,E044"),
]
A = ("C310", "Frozen Boltz-2 features raised the scores of ESM2+MCNN, but the data do not show that the information in a group is the cause.", "E029,E028,E005")
tg = lambda c, t, ev: f"{t} [claim:{c}] [evidence:{ev}]"
for cid, t, ev in K + [A]:
    r = {"claim_id": cid, "section": "Abstract" if cid == "C310" else "Conclusion", "claim_kind": "numeric", "claim_text_sha256": h(t), "evidence_ids": ";".join(ev.split(",")), "verification_status": "unverified", "uncertainty": "not_estimated", "analysis_intent": "descriptive"}
    rows.append(r)
a = L.index("## 5 Conclusion"); b = next(i for i in range(a + 1, len(L)) if L[i].startswith("## "))
assert L[a + 1:b] == ["", "[[TODO: not drafted.]]", ""]
L[a:b] = ["## 5 Conclusion", ""] + [tg(*k) for k in K[:3]] + [""] + [tg(*k) for k in K[3:5]] + [""] + [tg(*K[5])] + [""]
s = [i for i, l in enumerate(L) if l.startswith("**[Slot 3")]; assert len(s) == 1 and L[s[0] - 1] == ""
last = s[0] - 2; assert "[claim:C151]" in L[last]
L[last + 1:s[0] + 1] = [tg(*A)]          # the slot and the blank line before it are replaced by the sentence, inside the paragraph
TAG.write_bytes("\n".join(L).encode("utf-8"))
w = csv.DictWriter(buf := io.StringIO(newline=""), fieldnames=csv.DictReader(io.StringIO(raw)).fieldnames, lineterminator="\r\n" if "\r\n" in raw else "\n")
w.writeheader(); w.writerows(rows)
(MS / "claims.csv").write_bytes(buf.getvalue().encode("utf-8"))
print("done; claims", len(rows))
