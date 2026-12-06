"""Make the clean manuscript (manuscript.md: no claim or evidence markers, no review notes, a paragraph on one line, numbered citations) from the working file with markers
(manuscript_tagged.md, one claim per line, used by the audit of the skill), at the author's request of 2026-11-28.
First run: the working file is made from the current manuscript.md, and the review notes go to review_notes.md (nothing is deleted).
Every claim whose evidence is a cited paper gets that paper's number if the line has no numbered citation yet (not in the Abstract, which names references in words).
Edit manuscript_tagged.md (and claims.csv), then run this script again to renew manuscript.md.
  python -X utf8 make_clean_manuscript.py
"""
import json, pathlib, re

MS = pathlib.Path(__file__).resolve().parent.parent
TAG, CLEAN, NOTES = MS / "manuscript_tagged.md", MS / "manuscript.md", MS / "review_notes.md"
MARK = "# REVIEW NOTES — delete before submission"
if not TAG.exists():
    t = CLEAN.read_bytes().decode("utf-8")
    assert MARK in t
    body, notes = t.split(MARK)
    TAG.write_bytes(body.rstrip("\n").rstrip("-").rstrip("\n").encode("utf-8") + b"\n")
    NOTES.write_bytes(("# Review notes of the manuscript (kept out of manuscript.md, 2026-11-28)\n\nThe notes of the drafting sessions: the evidence table of each section, what was left out, the points that are the authors' to decide, and the log of changes. "
                       "Claim numbers refer to manuscript_tagged.md and claims.csv.\n\n" + notes.strip("\n") + "\n").encode("utf-8"))
text = TAG.read_bytes().decode("utf-8")
assert MARK not in text

# evidence id -> reference number, by DOI or arXiv number
refs = {}
for l in text.split("## References")[1].splitlines():
    m = re.match(r"^(\d+)\. .*?(?:doi:(\S+)|arXiv:(\S+))\s*$", l)
    if m:
        refs[int(m.group(1))] = (m.group(2) or m.group(3)).lower()
man = json.loads((MS / "source_manifest.json").read_text(encoding="utf-8"))
e2r = {}
for s in man["sources"]:
    key = (s["identifiers"].get("doi") or "").lower()
    for n, v in refs.items():
        if v == key or v in (s["locator"] + s["identifiers"].get("url", "")).lower():
            e2r[s["evidence_id"]] = n
if "E013" not in e2r:  # zPocket has an arXiv number and no DOI
    e2r["E013"] = next(n for n, v in refs.items() if v == "2610.17696")
print("evidence -> reference:", dict(sorted(e2r.items())))

lines = text.split("\n")
a = lines.index("## Abstract"); i1 = lines.index("## 1 Introduction"); rf = lines.index("## References")
out = []
for k, l in enumerate(lines):
    m = re.search(r" \[claim:C\d+\] \[evidence:([^\]]*)\]\s*$", l)
    if m:
        ev = [x for x in m.group(1).split(",") if x]
        body = l[:m.start()]
        need = sorted({e2r[e] for e in ev if e in e2r})
        if need and not (a < k < i1) and not re.search(r"\[\d+(?:[,–]\d+)*\]", body):
            cite = "[" + ",".join(map(str, need)) + "]"
            body = body[:-1] + " " + cite + "." if body.endswith(".") else body + " " + cite
        l = body
    out.append(l)
assert not any("[claim:" in l or "[evidence:" in l for l in out)

# one paragraph on one line (not in the References, tables, displays, headings and slots)
plain = lambda l: l.strip() and not l.startswith(("#", "|", "<p", "**Table", "**Figure", "![", "**[Slot", "[[TODO"))
SUPP_MARK = "## Supplementary material"  # from this line on, the working file is the supplement (written to supplementary.md)
sm = out.index(SUPP_MARK) if SUPP_MARK in out else len(out)
res, cur = [], []
for k, l in enumerate(out):
    if (k < rf or k > sm) and plain(l):
        cur.append(l.strip()); continue
    if cur:
        res.append(" ".join(cur)); cur = []
    res.append(l)
if cur:
    res.append(" ".join(cur))
clean = re.sub(r"\n{3,}", "\n\n", "\n".join(res)).rstrip("\n") + "\n"
if "\n" + SUPP_MARK + "\n" in clean:
    clean, supp = clean.split("\n" + SUPP_MARK + "\n")
    (MS / "supplementary.md").write_bytes(("# Supplementary material\n" + supp.rstrip("\n") + "\n").encode("utf-8"))
    clean = clean.rstrip("\n") + "\n"
CLEAN.write_bytes(clean.encode("utf-8"))

# checks
body = clean.split("## References")[0]
seen = []
for g in re.findall(r"\[(\d+(?:[,–]\d+)*)\]", body.split("## 1 Introduction")[1]):
    for p in g.split(","):
        r = p.split("–")
        for x in (range(int(r[0]), int(r[-1]) + 1) if len(r) > 1 else [int(r[0])]):
            if x not in seen:
                seen.append(x)
print("first-citation order:", seen)
print("words:", len(clean.split()), "| lines:", clean.count("\n"), "| markers left:", clean.count("[claim:") + clean.count("[evidence:"))
