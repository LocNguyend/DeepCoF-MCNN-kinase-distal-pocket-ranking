"""Dung chung cho cac ban sao *_long6.py (nhan va pocket tham chieu cua tap test doc lap, pocket_ranking/11_rules_independent_test_long_2026-12-02.md).

LONG6_SET = six (mac dinh): tap la 6 protein dai; LONG6_SET = 58: tap la 58 protein cua bai, de tu kiem (cac ban sao phai dung lai cac file da cong bo).
Moi che do ghi vao pocket_ranking/results_long6/<che do>/ nen khong bao gio ghi de file da cong bo.
patch_preamble doi MOT cho cua preamble c1 (tap protein KEEP58) va khong doi gi khac: tools/c1_merge_typeIV58.py khong bi sua."""
import os, re

MODE = os.environ.get("LONG6_SET", "six")
assert MODE in ("six", "58"), MODE
SIX = ("P00533", "Q9UM73", "P08069", "O14976", "Q9NSY1", "Q9Y5S2")   # EGFR, ALK, IGF1R, GAK, BMP2K, CDC42BPB
N = 6 if MODE == "six" else 58


def patch_preamble(src):
    if MODE == "58":
        return src
    a = re.search(r"^KEEP58 = \{.*\}\n", src, re.M)
    assert a and src.count("KEEP58 = {") == 1, "dong KEEP58 cua preamble khong tim thay dung mot lan"
    src = src.replace(a.group(0), f"KEEP58 = set({SIX!r})\n")
    old = "assert len(KEEP58) == 58 and KEEP58 <= set(T68)"
    assert src.count(old) == 1
    return src.replace(old, f"assert len(KEEP58) == {N} and KEEP58 <= set(T68)")


if __name__ == "__main__":
    s = 'x\nKEEP58 = {r["u"] for r in q}\nT68 = 1\nassert len(KEEP58) == 58 and KEEP58 <= set(T68)\n'
    out = patch_preamble(s)
    if MODE == "six":
        assert "KEEP58 = set(('P00533'" in out and "== 6 and" in out and "== 58" not in out
    else:
        assert out == s
    print("selftest ok", MODE)
