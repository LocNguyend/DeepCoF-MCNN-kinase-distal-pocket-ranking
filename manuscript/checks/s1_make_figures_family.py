"""Figures S2 and S3 of the supplement: ROC curve (A) and precision-recall curve (B) of the pooled out-of-fold scores of the settings of the multi-scale block of DeepCoF-MCNN
on the single label (44 proteins, 18,683 residues, 984 positives), from pocket_ranking/results_s1/s1_curves_family.json (made on the server by
pocket_ranking/tools/s1_curves_family.py, which stops unless the mean AUROC and AUPR of every setting equal Tables S16A and S16B). Same drawing code as s1_make_figure1.py.
Figure S2: the seven sets of windows at the block width of 1,280. Figure S3: the four block widths at the windows 4, 8 and 16.
  python -X utf8 checks/s1_make_figures_family.py             draws figures/figureS2_mcnn_windows.* and figureS3_mcnn_width.* (svg, png by Edge headless)
  python -X utf8 checks/s1_make_figures_family.py --selftest  checks the file and the entries"""
import json, pathlib, subprocess, sys, time

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import s1_make_figure1 as f1

D = json.loads((f1.RES / "s1_curves_family.json").read_text(encoding="utf-8"))
M, DOT = D["models"], "\u00b7"
DEF = f"4,8,16 {DOT} 1280"
WCOL = {"4,8": "#0072b2", "2,4,8": "#009e73", "4,8,16": "#d55e00", "8,16,32": "#cc79a7", "16,32,64": "#7f7f7f", "4,8,16,32": "#6a3d9a", "4,8,16,32,64": "#e69f00"}
WDASH = {"4,8": "7 3", "2,4,8": "2 3", "4,8,16": "", "8,16,32": "10 4", "16,32,64": "1 3", "4,8,16,32": "7 3 2 3", "4,8,16,32,64": "12 4 2 4"}
FCOL = {"64": "#7f7f7f", "128": "#0072b2", "256": "#009e73", "1280": "#d55e00"}
S = f1.S


def entries():
    e2 = [(k, M[k]["roc"], M[k]["pr"], S(WCOL[w], 3.2 if k == DEF else 2.0, **({"dash": WDASH[w]} if WDASH[w] else {})), True, "Windows " + w.replace(",", ", ") + (" (default)" if k == DEF else ""))
          for w in WCOL for k in [f"{w} {DOT} 1280"]]
    e3 = [(k, M[k]["roc"], M[k]["pr"], S(FCOL[f], 3.2 if k == DEF else 2.2), True, f"Block width {int(f):,}" + (" (default)" if k == DEF else ""))
          for f in FCOL for k in [f"4,8,16 {DOT} {f}"]]
    return e2, e3


def selftest():
    assert (D["proteins"], D["residues"], D["positives"]) == (44, 18683, 984) and D["fpr"] == f1.FPR and D["recall"] == f1.REC and len(M) == 10
    assert all(len(m["roc"]) == 20 and len(m["pr"]) == 18 and len(m["auroc_runs"]) == 3 for m in M.values())
    assert abs(sum(M[DEF]["auroc_runs"]) / 3 - 0.6776) < 6e-5 and abs(sum(M[f"4,8 {DOT} 1280"]["ap_runs"]) / 3 - 0.1289) < 6e-5 and abs(sum(M[f"4,8,16 {DOT} 256"]["auroc_runs"]) / 3 - 0.5299) < 6e-5
    e2, e3 = entries(); assert len(e2) == 7 and len(e3) == 4 and e2[2][0] == e3[3][0] == DEF
    print("selftest ok: 10 settings, 20 ROC and 18 PR points each, means equal to Tables S16A and S16B")


if __name__ == "__main__":
    selftest()
    if "--selftest" not in sys.argv:
        e2, e3 = entries()
        f1.figure("figureS2_mcnn_windows", e2, 984 / 18683, ncol=3)
        f1.figure("figureS3_mcnn_width", e3, 984 / 18683, ncol=3)
        for n in ("figureS2_mcnn_windows", "figureS3_mcnn_width"):
            svg = f1.OUT / f"{n}.svg"; png = svg.with_suffix(".png")
            edge = next((p for p in (r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe", r"C:\Program Files\Microsoft\Edge\Application\msedge.exe") if pathlib.Path(p).exists()), None)
            if edge:
                subprocess.run([edge, "--headless=new", "--disable-gpu", "--hide-scrollbars", "--force-device-scale-factor=2", f"--screenshot={png}", f"--window-size={f1.W},{f1.H}", svg.as_uri()], check=True, timeout=180, capture_output=True)
            for _ in range(40):   # Edge writes the file just after it returns
                if png.exists(): break
                time.sleep(0.5)
            print(svg.name, png.exists())
