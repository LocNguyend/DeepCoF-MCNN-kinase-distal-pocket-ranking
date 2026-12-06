"""Dien verification_status trong claims.csv tu cot basis cua claim_verification_2026-12-02.csv. Chay: python -X utf8 apply_status_2026-12-02.py [--selftest]"""
import csv, sys, collections
from pathlib import Path
M = Path(__file__).resolve().parents[1]
MAP = {"recomputed": "verified", "code_consistent": "verified", "number_in_reports": "partially_verified", "lit_abstract": "partially_verified", "lit_fulltext": "verified",
       "own_design": "design_description", "lit_transcribed": "unverified", "lit_unchecked": "unverified", "not_verifiable": "unverified"}


def apply(rows, basis):
    for r in rows: r["verification_status"] = MAP[basis[r["claim_id"]]]
    return rows


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        assert apply([{"claim_id": "C1", "verification_status": "unverified"}], {"C1": "recomputed"})[0]["verification_status"] == "verified"
        assert set(MAP.values()) == {"verified", "partially_verified", "design_description", "unverified"}
        print("selftest ok"); sys.exit(0)
    basis = {r["claim_id"]: r["basis"] for r in csv.DictReader(open(M / "claim_verification_2026-12-02.csv", encoding="utf-8"))}
    rd = csv.DictReader(open(M / "claims.csv", encoding="utf-8")); fields = rd.fieldnames
    rows = apply(list(rd), basis)
    with open(M / "claims.csv", "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fields, lineterminator="\n"); w.writeheader(); w.writerows(rows)
    print(len(rows), dict(collections.Counter(r["verification_status"] for r in rows)))
