"""Three claims rewritten by apply_m1_m4_m5.py now rest on the control results instead of the design notes, so their rows in
claims.csv keep evidence that the line no longer carries (audit code CLAIM_MARKER_MISSING_EVIDENCE_MARKER). This sets the
evidence of those three rows to what the line says.

Run once: python -X utf8 checks/fix_evidence_m1_m4_m5.py   (from the folder manuscript)
"""
import csv, pathlib, shutil

MS = pathlib.Path(__file__).resolve().parent.parent
CSVF = MS / "claims.csv"
shutil.copy2(CSVF, MS / "checks" / "bak_apply_m1_m4_m5" / "claims_before_evidence_fix.csv")
WANT = {"C310": "E066;E029", "C379": "E066;E029", "C397": "E066;E029"}

raw = CSVF.read_bytes().decode("utf-8-sig")
nl = "\r\n" if "\r\n" in raw else "\n"
rows = list(csv.DictReader(raw.splitlines()))
fields = list(rows[0].keys())
done = []
for r in rows:
    if r["claim_id"] in WANT and r["evidence_ids"] != WANT[r["claim_id"]]:
        r["evidence_ids"] = WANT[r["claim_id"]]
        done.append(r["claim_id"])
assert sorted(done) == sorted(WANT), done
with CSVF.open("w", encoding="utf-8", newline=nl) as f:
    w = csv.DictWriter(f, fieldnames=fields, lineterminator=nl)
    w.writeheader()
    w.writerows(rows)
print("evidence updated:", done)
