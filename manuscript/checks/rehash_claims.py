"""Recomputes claim_text_sha256 of every row of claims.csv from the line that carries the claim in manuscript_tagged.md, with the
normalisation of the writing skill: the markers [claim:...], [evidence:...] and [@Exxx] are removed and whitespace is collapsed.
Use it after editing a claim line by hand; the apply scripts of this folder do the same thing inline for the lines they change.
It changes no text, adds no row and removes none: a claim of the table that is not in the manuscript, or a line with two claim
markers, stops it.

Run: python -X utf8 checks/rehash_claims.py [--dry]   (from the folder manuscript)
"""
import csv, hashlib, pathlib, re, shutil, sys

MS = pathlib.Path(__file__).resolve().parent.parent
TAG, CSVF = MS / "manuscript_tagged.md", MS / "claims.csv"
CLAIM = re.compile(r"\[claim:(C[0-9]{3,8})\]")
EVID = re.compile(r"\[evidence:((?:E[0-9]{3,8})(?:,E[0-9]{3,8})*)\]")
CITE = re.compile(r"\[@(E[0-9]{3,8})\]")
hash_line = lambda l: hashlib.sha256(" ".join(CITE.sub("", EVID.sub("", CLAIM.sub("", l))).split()).encode("utf-8")).hexdigest()

dry = "--dry" in sys.argv[1:]
s = TAG.read_bytes().decode("utf-8").replace("\r\n", "\n")
newhash = {}
for l in s.split("\n"):
    ids = CLAIM.findall(l)
    if ids:
        assert len(ids) == 1, ("two claim markers on one line: " + ", ".join(ids))
        assert ids[0] not in newhash, ("claim twice in the manuscript: " + ids[0])
        newhash[ids[0]] = hash_line(l)

raw = CSVF.read_bytes().decode("utf-8-sig")
nl = "\r\n" if "\r\n" in raw else "\n"
rows = list(csv.DictReader(raw.splitlines()))
fields = list(rows[0].keys())
missing = [r["claim_id"] for r in rows if r["claim_id"] not in newhash]
assert not missing, "claims of the table that are not in the manuscript: " + ", ".join(missing)
changed = [r["claim_id"] for r in rows if r["claim_text_sha256"] != newhash[r["claim_id"]]]
if not dry:
    for r in rows:
        r["claim_text_sha256"] = newhash[r["claim_id"]]
    shutil.copy2(CSVF, MS / "checks" / "claims_before_rehash.csv")
    with CSVF.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, lineterminator=nl)
        w.writeheader()
        w.writerows(rows)
print(("would change " if dry else "changed ") + f"{len(changed)} of {len(rows)} hashes:", ", ".join(changed) or "none")
