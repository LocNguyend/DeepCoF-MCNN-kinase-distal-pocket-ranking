"""Sinh s1_long6_eval.py tu long6_eval.py (cung thu muc) bang ba phep thay: R6 = long6_eval_s1, tieu de, ten file tien quyet. Chay: python s1_long6_mk_eval.py"""
import pathlib
H = pathlib.Path(__file__).resolve().parent
t = (H / "long6_eval.py").read_bytes().decode("utf-8").replace("\r\n", "\n")
for a, b in (('R6 = ROOT + "/long6_eval"', 'R6 = ROOT + "/long6_eval_s1"'),
             ("# Tập test độc lập, sáu protein dài, cửa sổ 560 (mục 9b của 11_rules_independent_test_long_2026-12-02.md)", "# Tập test độc lập, sáu protein dài, cửa sổ 560, model nhãn đơn (13_rules_long6_single_label_2026-12-04.md)"),
             ("sau long6_mini_root.py build", "sau s1_long6_scores.py build")):
    assert t.count(a) == 1, a
    t = t.replace(a, b)
(H / "s1_long6_eval.py").write_bytes(('"""GENERADO por s1_long6_mk_eval.py desde long6_eval.py; no sua tay."""\n' + t).encode("utf-8"))
print("written s1_long6_eval.py")
