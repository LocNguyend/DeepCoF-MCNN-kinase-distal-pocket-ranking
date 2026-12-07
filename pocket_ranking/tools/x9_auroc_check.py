"""X9 (2026-12-07): AUROC de ESM2+MCNN theo tung seed, split chuoi va split domain (server, CPU; can KMP_DUPLICATE_LIB_OK=TRUE neu OpenMP bao loi).
  cd C:/jupyter/Luck/ATPbinding-botlz/boltz_e0 ; python -I -X utf8 tools/x9_auroc_check.py"""
import importlib.util, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
def mod(name, f):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, f)); m = importlib.util.module_from_spec(spec); sys.modules[name] = m; spec.loader.exec_module(m); return m
T, SC = mod("s1t", "s1_train_single_label.py"), mod("s1s", "s1_score_single_label.py"); rm = mod("rm", "report_metrics.py")
lab = SC.labels(T); length = lab[0]; pd = os.path.join(T.EXP, "pred_single")
for dom in (False, True):
    for sd in T.SEEDS:
        f = os.path.join(pd, T.arm_name("mcnn", "", sd, False, shuf="", domain=dom) + ".tsv")
        c = SC.cells(rm, lab, rm.load_pred(f, length))
        print("dom" if dom else "seq", sd, os.path.basename(f), "macro %.6f auroc %.6f" % (c[0], c[4]), flush=True)
