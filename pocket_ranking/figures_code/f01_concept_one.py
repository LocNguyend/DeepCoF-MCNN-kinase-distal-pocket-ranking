"""Figure 1, draft 2 (Loc, 2026-12-08): one frame, one large kinase (PDB 5DPV, Aurora kinase A, drawn from coordinates), descriptions on the right
with leader lines: ATP pocket (56 residues; Type 1, 1.5, 2 inside, Type 3 next to it), second pocket (14 residues, Type 4 / Allosteric, far from the ATP pocket,
with a zoom on its ligand 5DN), and the ranking problem (candidates 1, 2, 3, hit at Jaccard >= 0.25, Top-3).  Helpers come from f01_concept.py.
Candidate positions are an illustration, not model output.  --selftest as in f01_concept.py.  Output (new files): figures_out/f01_concept_one.{svg,pdf,png} + provenance.
  python -X utf8 figures_code/f01_concept_one.py --selftest
  python -X utf8 figures_code/f01_concept_one.py
"""
import argparse, base64, hashlib, json, pathlib, sys
import numpy as np
import xml.etree.ElementTree as ET
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import f01_concept as C  # noqa: E402
import f02_framework as F  # noqa: E402
import f03_aurka as B  # noqa: E402
from f02_framework import Fig, arrow, darker, HUE, INK, GREY, MANU, OUT, ROOT  # noqa: E402

W, H = 1400, 800
FX, FY, FW, FH = 20, 56, 1360, 724
MANU_NUMBERS = ["56", "14", "0.25"]
C_ATP = "#0072B2"; BG = "#eef3f8"; IMG = C.PDB.parent / "5dpv_assembly-1.jpeg"


def build():
    D = B.load(); pr = C.Prot()
    atp, p2 = set(D["atp"]), set(D["p2"])
    hl_atp = {r: C_ATP for r in atp}; hl_p2 = {r: C.C_P2 for r in p2}; hl = dict(hl_atp); hl.update(hl_p2)
    f = Fig(); F.hatch_def(f)
    f.add('<rect width="%d" height="%d" fill="%s"/>' % (W, H, BG))
    # real picture (RCSB assembly image of 5DPV) on the left, no frame
    iw, ix, iy = 330, 28, 175
    b64 = base64.b64encode(IMG.read_bytes()).decode()
    f.defs.append('<clipPath id="imgclip"><rect x="%d" y="%d" width="%d" height="%d" rx="18"/></clipPath>' % (ix, iy, iw, iw))
    f.add('<image x="%d" y="%d" width="%d" height="%d" clip-path="url(#imgclip)" preserveAspectRatio="xMidYMid slice" href="data:image/jpeg;base64,%s"/>' % (ix, iy, iw, iw, b64))
    f.text(ix + iw / 2, iy + iw + 34, "Aurora kinase A, PDB 5DPV (RCSB)", 20, False, "middle", INK, maxw=iw + 20)
    xy = pr.P[:, :2]; ctr0 = (xy.min(0) + xy.max(0)) / 2
    s = min(520 / (xy[:, 0].max() - xy[:, 0].min()), 700 / (xy[:, 1].max() - xy[:, 1].min()))
    cx, cy = 650, 400
    scr = lambda p: (cx + (p[0] - ctr0[0]) * s, cy - (p[1] - ctr0[1]) * s)
    near = lambda lg, h: {r: c for r, c in h.items() if (np.linalg.norm(pr.ca[pr.ids == r] - pr.lig[lg][1].mean(0), axis=1) < 9.5).any()}
    arrow(f, [(ix + iw + 12, iy + iw / 2), (cx - 235, iy + iw / 2)], GREY, 3)
    C.draw(f, pr, cx, cy, s, ctr0, hl, ["SKE", "5DN"], tube=0.7, rad=1.5, arad=0.6)
    cA, cP = pr.cen(atp), pr.cen(p2); ligP = pr.proj(pr.lig["5DN"][1]).mean(0)
    pA, pP, pL = scr(cA), scr(cP), scr(ligP)
    rr = 46
    for n, res, da in ((1, p2, None), (2, D["pocket_res"]["O14965_p4"], "9 6"), (3, D["pocket_res"]["O14965_p5"], "2.5 7")):
        q = scr(pr.cen(set(res))); C.ring(f, q[0], q[1], rr, INK, 4.5, da)
        f.circ(q[0] + rr * 0.72, q[1] - rr * 0.72, 17, fill="#ffffff", stroke=INK, sw=2.5); f.text(q[0] + rr * 0.72, q[1] - rr * 0.72 + 7, str(n), 20, True, "middle", INK)
    zc, zr = (1245, 590), 90
    f.defs.append('<clipPath id="zoomP"><circle cx="%.1f" cy="%.1f" r="%d"/></clipPath>' % (zc[0], zc[1], zr))
    C.cone(f, pL, 22, zc, zr, "#c0392b")
    f.circ(zc[0], zc[1], zr, fill="#ffffff")
    C.draw(f, pr, zc[0], zc[1], 16.0, ligP, near("5DN", hl_p2), ["5DN"], clip="zoomP", tube=0.5, rad=0.9, arad=0.55)
    C.ring(f, zc[0], zc[1], zr, "#c0392b", 4); C.ring(f, pL[0], pL[1], 22, "#c0392b", 3.5)
    f.text(zc[0], zc[1] + zr + 32, "second-pocket ligand, PDB 5DPV", 20, False, "middle", INK, maxw=330)
    X0 = 975
    def dot(y, col): f.circ(X0 + 10, y, 11, fill=col)
    def leader(y, p, col):
        f.line(X0 - 4, y, p[0] + 10, p[1], col, 2.5, dash="8 6"); f.circ(p[0] + 10, p[1], 5, fill=col)
    y = 70
    dot(y, C_ATP); f.text(X0 + 32, y + 8, "ATP pocket, 56 residues", 24, True, "start", INK, maxw=380)
    f.text(X0 + 32, y + 40, "alike in all kinases", 20, False, "start", INK, maxw=380)
    leader(y, pA, C_ATP)
    y = 190
    dot(y, C.C_P2); f.text(X0 + 32, y + 8, "Second pocket, 14 residues", 24, True, "start", INK, maxw=380)
    f.text(X0 + 32, y + 40, "far from the ATP pocket", 20, False, "start", INK, maxw=380)
    leader(y, pP, C.C_P2)
    y = 330
    for k, da in enumerate((None, "9 6", "2.5 7")):
        C.ring(f, X0 + 22 + k * 50, y, 20, INK, 4, da); f.text(X0 + 22 + k * 50, y + 7, str(k + 1), 20, True, "middle", INK)
    f.text(X0 + 176, y + 8, "Ranked candidates", 24, True, "start", INK, maxw=235)
    for i, t in enumerate(("A model orders the candidate pockets", "of a kinase. Hit: a candidate shares", "Jaccard ≥ 0.25 with a reference pocket.", "Top-3: a hit in ranks 1 to 3.")):
        f.text(X0 + 4, y + 52 + 28 * i, t, 20, False, "start", INK, maxw=410)
    return f, D, pr


def svg_text(f):
    return ('<svg xmlns="http://www.w3.org/2000/svg" width="180mm" height="%.2fmm" viewBox="0 0 %d %d" font-family="%s"><defs>%s</defs>' % (180 * H / W, W, H, F.FONT, "".join(f.defs))) + "".join(f.o) + "</svg>"


def check():
    f, D, pr = build(); txt = svg_text(f); ET.fromstring(txt)
    assert not f.warn, f.warn
    assert min(f.sizes) >= F.MINFONT
    assert len(D["atp"]) == 56 and len(D["p2"]) == 14
    near = lambda lg, rs: float(np.linalg.norm(pr.ca[np.isin(pr.ids, sorted(rs))] - pr.lig[lg][1].mean(0), axis=1).min())
    dA, dP = near("SKE", D["atp"]), near("5DN", D["p2"]); assert dA < 7 and dP < 7, (dA, dP)
    m = MANU.read_text(encoding="utf-8"); missing = [x for x in MANU_NUMBERS if x not in m]; assert not missing, missing
    return f, txt, (round(dA, 1), round(dP, 1))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true"); ap.add_argument("--force", action="store_true"); a = ap.parse_args()
    f, txt, dist = check()
    if a.selftest:
        print("selftest OK: valid SVG, %d text items, smallest font %d px (= %.1f pt at 180 mm); 56 + 14 pocket residues; ligand distances %s A" % (len(f.sizes), min(f.sizes), min(f.sizes) * 180 / W / 25.4 * 72, dist)); return
    OUT.mkdir(exist_ok=True); stem = OUT / "f01_concept_one"
    paths = [stem.with_suffix(e) for e in (".svg", ".pdf", ".png")] + [OUT / "f01_concept_one_provenance.json"]
    if not a.force and any(p.exists() for p in paths): sys.exit("refusing to overwrite: " + ", ".join(p.name for p in paths if p.exists()))
    paths[0].write_text(txt, encoding="utf-8")
    import f03_aurka_structure3d as T
    T.render(paths[0], paths[2], paths[1], 180 * H / W * 10)
    sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
    prov = dict(figure="Concept figure in one frame, draft 2", script=pathlib.Path(__file__).name, renderer="headless Microsoft Edge",
                inputs={"PDB 5DPV chain A (files.rcsb.org, downloaded 2026-12-08)": dict(path=str(C.PDB.relative_to(ROOT)), sha256=sha(C.PDB)),
                        "RCSB assembly image of 5DPV (cdn.rcsb.org, downloaded 2026-12-08)": dict(path=str(IMG.relative_to(ROOT)), sha256=sha(IMG)), "pocket residues (AURKA)": dict(path=str(B.F["pockets"].relative_to(ROOT)), sha256=sha(B.F["pockets"])), "manuscript.md (read only)": dict(path=str(MANU.relative_to(ROOT)), sha256=sha(MANU))},
                ligand_to_pocket_distance_A=dict(SKE_to_ATP_pocket=dist[0], ligand_5DN_to_second_pocket=dist[1]),
                notes=["protein drawn from coordinates", "candidate positions (rings 1, 2, 3) are an illustration, not model output", "no result numbers are drawn"])
    paths[3].write_text(json.dumps(prov, indent=1, ensure_ascii=False), encoding="utf-8"); print("written:", ", ".join(p.name for p in paths))


if __name__ == "__main__":
    main()
