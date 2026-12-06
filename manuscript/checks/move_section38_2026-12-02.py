"""Chuyen muc 3.8 (so sanh tren nhan drug-like) len truoc muc 3.4, danh so lai muc 3.4-3.8 va Table 12-15 trong manuscript_tagged.md.
Chay: python -X utf8 move_section38_2026-12-02.py [--selftest]"""
import re, sys
from pathlib import Path
P = Path(__file__).resolve().parents[1] / "manuscript_tagged.md"
SEC = {"3.4": "3.5", "3.5": "3.6", "3.6": "3.7", "3.7": "3.8"}
TAB = {"12": "13", "13": "14", "14": "15", "15": "12"}


def move(t):
    a = t.index("### 3.8 The comparison on the drug-like part of the label")
    b = t.index("## 4 Discussion")
    blk = t[a:b]
    t = t[:a] + t[b:]
    c = t.index("### 3.4 Reproducibility controls")
    t = t[:c] + blk + t[c:]
    # headings: only the five headings of the section 3 block
    t = re.sub(r"### 3\.8 The comparison on the drug-like", "### 3.4X The comparison on the drug-like", t)
    for old in ("3.7", "3.6", "3.5", "3.4"):
        t = re.sub(rf"### {re.escape(old)} (?=[A-Z])", f"### {SEC[old]} ", t)
    t = t.replace("### 3.4X ", "### 3.4 ")
    t = re.sub(r"\bTable (12|13|14|15)\b", lambda m: "Table " + TAB[m.group(1)], t)
    return t


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        s = ("## 3 Results\n### 3.3 A\n\nTable 11 x\n### 3.4 Reproducibility controls\n\nTable 12 y\n### 3.7 Co\n\nTable 14 z\n### 3.8 The comparison on the drug-like part of the label\n\nTable 15 w; Table S12\n## 4 Discussion\nTable 15 and Table 12\n")
        r = move(s)
        assert r.index("### 3.4 The comparison") < r.index("### 3.5 Reproducibility controls") < r.index("### 3.8 Co"), r
        assert "Table 12 w; Table S12" in r and "Table 13 y" in r and "Table 15 z" in r and "Table 12 and Table 13" in r, r
        print("selftest ok"); sys.exit(0)
    t = P.read_text(encoding="utf-8")
    assert "\r\n" not in t
    out = move(t)
    P.write_bytes(out.encode("utf-8"))
    print(len(t), len(out))
