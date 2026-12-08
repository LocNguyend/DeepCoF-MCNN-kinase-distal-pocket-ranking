"""Supplementary Figures S2, S3 and S7 of the manuscript: ROC curve (A) and precision-recall curve (B) of the pooled out-of-fold scores of the models of Tables 4 and 5 on the single label
(44 proteins, 18,683 residues, 984 positives), from pocket_ranking/results_s1/s1_curves_models.json (made on the server by pocket_ranking/tools/s1_curves_models.py, run 2026-12-09, which
stops unless the mean AUROC and micro AUPR of every model equal Tables 4 and 5). Same drawing code as s1_make_figure1.py; the colour of a model is that of the other figures, a shuffled group
is drawn dashed in the colour of its group, DeepCoF-MCNN is thick.
Figure S2: the models without and with the Boltz-2 groups (ESM2+MLP, ESM2+MCNN, DeepCoF-MCNN). Figure S3: the groups added one at a time. Figure S7: the shuffle controls.
  python -X utf8 checks/s1_make_figures_models.py             draws figures/figure_curves_models_ladder.*, _groups.*, _controls.* (svg, png by Edge headless)
  python -X utf8 checks/s1_make_figures_models.py --selftest  checks the file and the entries"""
import json, pathlib, subprocess, sys, time

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import s1_make_figure1 as f1

D = json.loads((f1.RES / "s1_curves_models.json").read_text(encoding="utf-8"))
M, S = D["models"], f1.S
COL = dict(f1.COL, **{"DeepCoF-MCNN, S shuffled": f1.COL["ESM2+Pairformer+MCNN"], "DeepCoF-MCNN, G shuffled": f1.COL["ESM2+Geometry+MCNN"],
                      "DeepCoF-MCNN, Q shuffled": f1.COL["ESM2+Probe+MCNN"], "DeepCoF-MCNN, SGQ shuffled": "#333333"})
DASH = {"DeepCoF-MCNN, S shuffled": "7 3", "DeepCoF-MCNN, G shuffled": "7 3", "DeepCoF-MCNN, Q shuffled": "7 3", "DeepCoF-MCNN, SGQ shuffled": "2 3"}
SETS = {"figure_curves_models_ladder": ("ESM2+MLP", "ESM2+MCNN", "DeepCoF-MCNN"),
        "figure_curves_models_groups": ("ESM2+MCNN", "ESM2+Pairformer+MCNN", "ESM2+Geometry+MCNN", "ESM2+Probe+MCNN", "DeepCoF-MCNN"),
        "figure_curves_models_controls": ("DeepCoF-MCNN", "DeepCoF-MCNN, S shuffled", "DeepCoF-MCNN, G shuffled", "DeepCoF-MCNN, Q shuffled", "DeepCoF-MCNN, SGQ shuffled", "ESM2+MCNN")}
TABLE = {"ESM2+MLP": (0.6627, 0.0874), "ESM2+MCNN": (0.6215, 0.0790), "ESM2+Pairformer+MCNN": (0.7151, 0.1157), "ESM2+Geometry+MCNN": (0.6542, 0.0819), "ESM2+Probe+MCNN": (0.5663, 0.0853),
         "DeepCoF-MCNN": (0.6776, 0.1310), "DeepCoF-MCNN, S shuffled": (0.6015, 0.1015), "DeepCoF-MCNN, G shuffled": (0.6111, 0.1148), "DeepCoF-MCNN, Q shuffled": (0.6826, 0.1072),
         "DeepCoF-MCNN, SGQ shuffled": (0.5711, 0.0692)}


def entries(names):
    return [(m, M[m]["roc"], M[m]["pr"], S(COL[m], 3.2 if m == "DeepCoF-MCNN" else 2.2, **({"dash": DASH[m]} if m in DASH else {})), True, m) for m in names]


def selftest():
    assert (D["proteins"], D["residues"], D["positives"]) == (44, 18683, 984) and D["fpr"] == f1.FPR and D["recall"] == f1.REC and set(M) == set(TABLE)
    for m, (au, ap) in TABLE.items():
        e = M[m]; assert len(e["roc"]) == 20 and len(e["pr"]) == 18 and len(e["auroc_runs"]) == 3 and len(e["ap_runs"]) == 3
        assert abs(sum(e["auroc_runs"]) / 3 - au) < 2e-4 and abs(sum(e["ap_runs"]) / 3 - ap) < 2e-4, m   # runs are rounded to 4 digits, the server checked 6e-5 on the unrounded ones
        assert abs(e["roc"][-1] - 1.0) < 1e-9 and all(a <= b + 1e-9 for a, b in zip(e["roc"], e["roc"][1:]))
    assert [len(entries(n)) for n in SETS.values()] == [3, 5, 6] and all("DeepCoF-MCNN" in n for n in SETS.values())
    print("selftest ok: 10 models, 20 ROC and 18 PR points each, means equal to Tables 4 and 5 (4 digits)")


if __name__ == "__main__":
    selftest()
    if "--selftest" not in sys.argv:
        edge = next((p for p in (r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe", r"C:\Program Files\Microsoft\Edge\Application\msedge.exe") if pathlib.Path(p).exists()), None)
        for n, names in SETS.items():
            f1.figure(n, entries(names), 984 / 18683, ncol=4 if len(names) == 3 else 3)
            svg = f1.OUT / f"{n}.svg"; png = svg.with_suffix(".png")
            if edge:
                subprocess.run([edge, "--headless=new", "--disable-gpu", "--hide-scrollbars", "--force-device-scale-factor=2", f"--screenshot={png}", f"--window-size={f1.W},{f1.H}", svg.as_uri()], check=True, timeout=180, capture_output=True)
            for _ in range(40):   # Edge writes the file just after it returns
                if png.exists(): break
                time.sleep(0.5)
            print(svg.name, png.exists())
