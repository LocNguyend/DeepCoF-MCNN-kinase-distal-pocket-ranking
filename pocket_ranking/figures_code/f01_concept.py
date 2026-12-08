"""Figure 1 (draft 1, Loc, 2026-12-08): concept figure in four zones, landscape 180 x ~103 mm:
  1 ATP pocket of a kinase (real coordinates of PDB 5DPV, Aurora kinase A, with a zoom on the ATP-pocket ligand)
  2 ligand types by position (rings around the ATP pocket; geometry only)
  3 the ranking problem (reference pocket, ranked candidates, hit, Top-3; positions are an illustration)
  4 case study AURKA (the ATP pocket and the second pocket on the same structure, with a zoom on the second-pocket ligand)
The protein is drawn from the coordinates (C-alpha tube, residues of the two pockets as spheres, the two ligands as ball and stick), in vector form.
PDB 5DPV was downloaded from files.rcsb.org (figures_data/5DPV.pdb, sha256 in the provenance file); chain A, ligands SKE (ATP pocket) and 5DN (second pocket).
--selftest checks: 56 ATP-pocket residues and 14 second-pocket residues, SKE within 7 A of an ATP-pocket C-alpha, 5DN within 7 A of a second-pocket C-alpha (centroid to nearest C-alpha),
text fits, numbers found in manuscript.md (read only).  Output (new files): figures_out/f01_concept.{svg,pdf,png} + f01_concept_provenance.json
  python -X utf8 figures_code/f01_concept.py --selftest
  python -X utf8 figures_code/f01_concept.py
"""
import argparse, hashlib, json, pathlib, sys
import numpy as np
import xml.etree.ElementTree as ET
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import f02_framework as F  # noqa: E402
import f03_aurka as B  # noqa: E402
from f02_framework import Fig, arrow, darker, HUE, CREAM, INK, GREY, MANU, OUT, ROOT  # noqa: E402

W, H = 1400, 800
PDB = F.PR / "figures_data" / "5DPV.pdb"
ZW, ZG, ZX0, ZY, ZH = 318, 30, 19, 56, 706
MANU_NUMBERS = ["56", "14", "0.25"]
C_ATP, C_P2, C_T3 = "#6f6f6f", "#009e73", "#e69f00"
ELEM = {"C": None, "N": "#2f5fd0", "O": "#d62728", "S": "#e6c200", "F": "#2ca02c", "CL": "#2ca02c", "BR": "#8c564b"}


def mix(h, f):
    c = [int(h[k:k + 2], 16) for k in (1, 3, 5)]
    return "#%02x%02x%02x" % tuple(int(round(v + (255 - v) * f)) for v in c)


class Prot:
    """Chain A of 5DPV: C-alpha trace and the two ligands, in a view that puts the N-lobe on top (principal axes of the chain)."""
    def __init__(self):
        ids, ca, allp, lig = [], [], [], {"SKE": [], "5DN": []}
        for l in PDB.read_text().splitlines():
            if not l.startswith(("ATOM", "HETATM")): continue
            xyz = [float(l[30:38]), float(l[38:46]), float(l[46:54])]
            if l.startswith("ATOM") and l[21] == "A":
                allp.append(xyz)
                if l[12:16].strip() == "CA": ids.append(int(l[22:26])); ca.append(xyz)
            elif l.startswith("HETATM") and l[17:20].strip() in lig and l[21] == "A":
                lig[l[17:20].strip()].append((l[76:78].strip() or l[12:16].strip()[0], xyz))
        self.ids, self.ca = np.array(ids), np.array(ca)
        c = np.array(allp).mean(0); w, V = np.linalg.eigh(np.cov((np.array(allp) - c).T)); V = V[:, ::-1]
        ex, ey = -V[:, 1], V[:, 0]; ez = np.cross(ex, ey)
        self.c, self.R = c, np.stack([ex, ey, ez], 1)
        self.lig = {k: ([e for e, _ in v], np.array([x for _, x in v])) for k, v in lig.items()}
        self.P = (self.ca - c) @ self.R
        self.z0, self.z1 = self.P[:, 2].min(), self.P[:, 2].max()

    def proj(self, xyz): return (np.asarray(xyz) - self.c) @ self.R

    def cen(self, resset):
        m = np.isin(self.ids, sorted(resset)); return self.P[m].mean(0)


def sphere(f, col, d):
    b = 0 if d > 0.66 else 1 if d > 0.33 else 2; gid = "sp%s_%d" % (col[1:], b)
    if not any(('id="%s"' % gid) in x for x in f.defs):
        base = mix(col, 0.16 * b)
        f.defs.append('<radialGradient id="%s" cx="0.35" cy="0.33" r="0.75"><stop offset="0" stop-color="%s"/><stop offset="0.45" stop-color="%s"/><stop offset="1" stop-color="%s"/></radialGradient>' % (gid, mix(base, 0.62), base, darker(base, 0.28)))
    return "url(#%s)" % gid


def draw(f, pr, cx, cy, s, ctr, hl, ligs, clip=None, tube=0.7, rad=1.5, arad=0.55):
    """Painter's algorithm; (cx, cy) screen centre, s px per A, ctr the structure point shown at the centre; hl residue -> colour."""
    X = lambda p: (cx + (p[0] - ctr[0]) * s, cy - (p[1] - ctr[1]) * s)
    dep = lambda z: (z - pr.z0) / (pr.z1 - pr.z0)
    items = []
    for i in range(len(pr.ids) - 1):
        if pr.ids[i + 1] - pr.ids[i] == 1: items.append(((pr.P[i, 2] + pr.P[i + 1, 2]) / 2, "seg", i))
    for r, col in hl.items():
        m = np.where(pr.ids == r)[0]
        if len(m): items.append((pr.P[m[0], 2] + 0.01, "sph", (m[0], col)))
    for k in ligs:
        el, xyz = pr.lig[k]; Pl = pr.proj(xyz)
        for a in range(len(el)):
            items.append((Pl[a, 2] + 0.02, "atm", (el[a], Pl[a], k)))
            for b in range(a + 1, len(el)):
                if np.linalg.norm(xyz[a] - xyz[b]) < 1.9: items.append(((Pl[a, 2] + Pl[b, 2]) / 2 + 0.01, "bnd", (Pl[a], Pl[b], k)))
    items.sort(key=lambda t: t[0])
    if clip: f.add('<g clip-path="url(#%s)">' % clip)
    for z, kind, v in items:
        if kind == "seg":
            a, b = X(pr.P[v]), X(pr.P[v + 1]); d = dep(z); col = mix("#9a9a9a", 0.5 * (1 - d))
            f.add('<path d="M%.1f %.1fL%.1f %.1f" stroke="%s" stroke-width="%.2f" stroke-linecap="round" fill="none"/>' % (a[0], a[1], b[0], b[1], darker(col, 0.25), tube * s * 1.25))
            f.add('<path d="M%.1f %.1fL%.1f %.1f" stroke="%s" stroke-width="%.2f" stroke-linecap="round" fill="none"/>' % (a[0], a[1], b[0], b[1], col, tube * s * 0.8))
        elif kind == "sph":
            i, col = v; x, y = X(pr.P[i]); d = dep(pr.P[i, 2])
            f.add('<circle cx="%.1f" cy="%.1f" r="%.2f" fill="%s" stroke="%s" stroke-width="0.8"/>' % (x, y, rad * s, sphere(f, col, d), darker(col, 0.45)))
        elif kind == "bnd":
            a, b, k = v; pa, pb = X(a), X(b); col = C_ATP if k == "SKE" else C_P2
            f.add('<path d="M%.1f %.1fL%.1f %.1f" stroke="%s" stroke-width="%.2f" stroke-linecap="round"/>' % (pa[0], pa[1], pb[0], pb[1], darker(col, 0.35), max(2.0, 0.32 * s)))
        else:
            el, p, k = v; x, y = X(p); col = ELEM.get(el.upper()) or (C_ATP if k == "SKE" else C_P2); d = dep(p[2])
            f.add('<circle cx="%.1f" cy="%.1f" r="%.2f" fill="%s" stroke="%s" stroke-width="0.8"/>' % (x, y, arad * s, sphere(f, col, d), darker(col, 0.45)))
    if clip: f.add("</g>")


def zone(f, key, title, k):
    hue, tint = HUE[key]; x = ZX0 + k * (ZW + ZG)
    f.rect(x, ZY, ZW, ZH, fill="#ffffff", stroke=darker(hue, 0.35), sw=4, rx=22)
    tw = len(title) * 14.6 + 56
    f.rect(x + 22, ZY - 27, tw, 54, fill=hue, stroke=darker(hue, 0.35), sw=4, rx=14)
    f.text(x + 22 + tw / 2, ZY + 10, title, 26, True, "middle", "#ffffff", maxw=tw - 20)
    return x


def ring(f, x, y, r, col, sw=4, dash=None):
    f.circ(x, y, r, fill="none", stroke=col, sw=sw, dash=dash)


def cone(f, a, ra, b, rb, col):
    """Zoom cone between the circle (a, ra) on the structure and the inset circle (b, rb)."""
    ax, ay = a; bx, by = b; d = np.hypot(bx - ax, by - ay); ux, uy = (bx - ax) / d, (by - ay) / d; nx, ny = -uy, ux
    p = [(ax + nx * ra, ay + ny * ra), (bx + nx * rb, by + ny * rb), (bx - nx * rb, by - ny * rb), (ax - nx * ra, ay - ny * ra)]
    f.add('<polygon points="%s" fill="%s" fill-opacity="0.10"/>' % (" ".join("%.1f,%.1f" % q for q in p), col))
    f.line(p[0][0], p[0][1], p[1][0], p[1][1], col, 2.5); f.line(p[3][0], p[3][1], p[2][0], p[2][1], col, 2.5)


def build():
    D = B.load(); pr = Prot()
    atp, p2 = set(D["atp"]), set(D["p2"])
    hl_atp = {r: C_ATP for r in atp}; hl_p2 = {r: C_P2 for r in p2}
    f = Fig(); F.hatch_def(f)
    f.add('<rect width="%d" height="%d" fill="#ffffff"/>' % (W, H))
    xy = pr.P[:, :2]; ctr0 = (xy.min(0) + xy.max(0)) / 2; s_full = min(288 / (xy[:, 0].max() - xy[:, 0].min()), 300 / (xy[:, 1].max() - xy[:, 1].min()))
    cA, cP = pr.cen(atp), pr.cen(p2)
    s_full *= 0.86
    near = lambda lg, hl: {r: c for r, c in hl.items() if (np.linalg.norm(pr.ca[pr.ids == r] - pr.lig[lg][1].mean(0), axis=1) < 9.5).any()}
    ligA, ligP = pr.proj(pr.lig["SKE"][1]).mean(0), pr.proj(pr.lig["5DN"][1]).mean(0)
    # ---------- zone 1: kinase and ATP pocket
    x1 = zone(f, "data", "ATP pocket", 0)
    cx, cy = x1 + ZW / 2, ZY + 235
    draw(f, pr, cx, cy, s_full, ctr0, hl_atp, ["SKE"])
    sx = lambda p, c, y0, s: (c[0] + (p[0] - ctr0[0]) * s, y0 - (p[1] - ctr0[1]) * s)
    a = sx(ligA, (cx,), cy, s_full); a = (cx + (ligA[0] - ctr0[0]) * s_full, cy - (ligA[1] - ctr0[1]) * s_full)
    ring(f, a[0], a[1], 40, "#c0392b", 3.5)
    zc = (x1 + ZW / 2, ZY + 528); zr = 108
    f.defs.append('<clipPath id="zA"><circle cx="%.1f" cy="%.1f" r="%d"/></clipPath>' % (zc[0], zc[1], zr))
    cone(f, a, 40, zc, zr, "#c0392b")
    f.circ(zc[0], zc[1], zr, fill="#ffffff")
    draw(f, pr, zc[0], zc[1], 17.0, ligA, near("SKE", hl_atp), ["SKE"], clip="zA", tube=0.5, rad=0.9, arad=0.55)
    ring(f, zc[0], zc[1], zr, "#c0392b", 4)
    f.text(x1 + ZW / 2, ZY + 664, "ATP pocket is alike", 20, False, "middle", INK, maxw=300); f.text(x1 + ZW / 2, ZY + 690, "in all kinases", 20, False, "middle", INK, maxw=300)
    # ---------- zone 2: ligand types by position
    x2 = zone(f, "feat", "Ligand types", 1)
    ox, oy = x2 + 90, ZY + 250
    f.circ(ox, oy, 74, fill=mix(C_ATP, 0.7), stroke=C_ATP, sw=4)
    f.circ(ox + 112, oy - 44, 42, fill=mix(C_T3, 0.6), stroke=C_T3, sw=4)
    f.circ(ox + 176, oy + 210, 58, fill=mix(C_P2, 0.65), stroke=C_P2, sw=4)
    f.line(ox + 40, oy + 62, ox + 140, oy + 160, GREY, 3, dash="9 7")
    f.text(ox, oy - 8, "ATP", 22, True, "middle", INK); f.text(ox, oy + 20, "pocket", 22, True, "middle", INK)
    f.text(ox - 70, oy + 106, "Type 1, 1.5, 2", 22, True, "start", INK, maxw=200)
    f.text(ox + 112, oy - 100, "Type 3", 22, True, "middle", INK, maxw=120)
    f.text(ox + 112, oy - 124, "next to it", 20, False, "middle", INK, maxw=140)
    f.text(ox + 176, oy + 288, "Type 4", 22, True, "middle", INK, maxw=120)
    f.text(ox + 176, oy + 314, "Allosteric", 20, False, "middle", INK, maxw=140)
    f.text(ox + 84, oy + 130, "far", 20, False, "start", GREY, italic=True)
    f.text(x2 + ZW / 2, ZY + 664, "named by position,", 20, False, "middle", INK, maxw=300); f.text(x2 + ZW / 2, ZY + 690, "not by function", 20, False, "middle", INK, maxw=300)
    # ---------- zone 3: the ranking problem
    x3 = zone(f, "net", "Pocket ranking", 2)
    sm = 3.2; ctr_s = ctr0
    for row, (ty, cap) in enumerate(((60, "Reference pocket"), (390, "Candidates, ranked"))):
        cx3, cy3 = x3 + ZW / 2, ZY + ty + 125
        f.rect(x3 + 14, ZY + ty, ZW - 28, 262, fill="#ffffff", stroke="#d0d0d0", sw=2, rx=12)
        draw(f, pr, cx3, cy3, sm, ctr_s, {}, [], tube=0.7)
        pc = lambda r, off=(0, 0): (cx3 + (cP[0] - ctr_s[0]) * sm + off[0], cy3 - (cP[1] - ctr_s[1]) * sm + off[1])
        if row == 0:
            p = pc(0); ring(f, p[0], p[1], 26, C_P2, 5)
        else:
            def at(res):
                c = pr.cen(set(res)); return (cx3 + (c[0] - ctr_s[0]) * sm, cy3 - (c[1] - ctr_s[1]) * sm)
            cand = [(at(p2), "", 1), (at(D["pocket_res"]["O14965_p4"]), "7 5", 2), (at(D["pocket_res"]["O14965_p5"]), "2.2 6", 3)]
            for (px, py), da, n in cand:
                ring(f, px, py, 24, INK, 4, da or None); f.circ(px + 26, py - 26, 15, fill="#ffffff", stroke=INK, sw=2.5); f.text(px + 26, py - 19, str(n), 20, True, "middle", INK)
        f.text(x3 + ZW / 2, ZY + ty + 250, cap, 20, True, "middle", INK, maxw=280)
    arrow(f, [(x3 + ZW / 2, ZY + 326), (x3 + ZW / 2, ZY + 384)], HUE["net"][0], 3.5, 14)
    f.text(x3 + ZW / 2 + 22, ZY + 354, "Jaccard ≥ 0.25", 20, False, "start", INK, maxw=150); f.text(x3 + ZW / 2 + 22, ZY + 378, "is a hit", 20, False, "start", INK, maxw=150)
    f.text(x3 + ZW / 2, ZY + 686, "Top-3: a hit in ranks 1-3", 20, False, "middle", INK, maxw=300)
    # ---------- zone 4: case study AURKA
    x4 = zone(f, "pock", "Case study", 3)
    cx, cy = x4 + ZW / 2, ZY + 235
    hl = dict(hl_atp); hl.update(hl_p2)
    draw(f, pr, cx, cy, s_full, ctr0, hl, ["SKE", "5DN"])
    b = (cx + (ligP[0] - ctr0[0]) * s_full, cy - (ligP[1] - ctr0[1]) * s_full)
    ring(f, b[0], b[1], 34, "#c0392b", 3.5)
    zc = (x4 + ZW / 2, ZY + 528)
    f.defs.append('<clipPath id="zD"><circle cx="%.1f" cy="%.1f" r="%d"/></clipPath>' % (zc[0], zc[1], zr))
    cone(f, b, 34, zc, zr, "#c0392b")
    f.circ(zc[0], zc[1], zr, fill="#ffffff")
    draw(f, pr, zc[0], zc[1], 17.0, ligP, near("5DN", hl_p2), ["5DN"], clip="zD", tube=0.5, rad=0.9, arad=0.55)
    ring(f, zc[0], zc[1], zr, "#c0392b", 4)
    a2 = (cx + (ligA[0] - ctr0[0]) * s_full, cy - (ligA[1] - ctr0[1]) * s_full)
    f.rect(x4 + 12, ZY + 48, 18, 18, fill=C_ATP, rx=9); f.text(x4 + 38, ZY + 64, "ATP pocket, 56 residues", 20, False, "start", INK, maxw=270)
    f.rect(x4 + 12, ZY + 76, 18, 18, fill=C_P2, rx=9); f.text(x4 + 38, ZY + 92, "second pocket, 14 residues", 20, False, "start", INK, maxw=280)
    f.text(x4 + ZW / 2, ZY + 686, "AURKA, both pockets", 20, False, "middle", INK, maxw=300)
    for k in range(3):
        xx = ZX0 + (k + 1) * ZW + k * ZG + 2
        arrow(f, [(xx, ZY + 350), (xx + ZG - 4, ZY + 350)], "#555555", 3.5, 13)
    return f, D, pr


def svg_text(f):
    return ('<svg xmlns="http://www.w3.org/2000/svg" width="180mm" height="%.2fmm" viewBox="0 0 %d %d" font-family="%s"><defs>%s</defs>' % (180 * H / W, W, H, F.FONT, "".join(f.defs))) + "".join(f.o) + "</svg>"


def check():
    f, D, pr = build(); txt = svg_text(f); ET.fromstring(txt)
    assert not f.warn, f.warn
    assert min(f.sizes) >= F.MINFONT
    assert len(D["atp"]) == 56 and len(D["p2"]) == 14, (len(D["atp"]), len(D["p2"]))
    near = lambda lg, rs: float(np.linalg.norm(pr.ca[np.isin(pr.ids, sorted(rs))] - pr.lig[lg][1].mean(0), axis=1).min())
    dA, dP = near("SKE", D["atp"]), near("5DN", D["p2"])
    assert dA < 7 and dP < 7, (dA, dP)
    m = MANU.read_text(encoding="utf-8"); missing = [s for s in MANU_NUMBERS if s not in m]; assert not missing, missing
    assert "the set of the 14 residues of the target pocket" in m
    return f, txt, (round(dA, 1), round(dP, 1))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true"); ap.add_argument("--force", action="store_true"); a = ap.parse_args()
    f, txt, dist = check()
    if a.selftest:
        print("selftest OK: valid SVG, %d text items, smallest font %d px (= %.1f pt at 180 mm); 56 + 14 pocket residues; ligand distances %s A" % (len(f.sizes), min(f.sizes), min(f.sizes) * 180 / W / 25.4 * 72, dist)); return
    OUT.mkdir(exist_ok=True); stem = OUT / "f01_concept"
    paths = [stem.with_suffix(e) for e in (".svg", ".pdf", ".png")] + [OUT / "f01_concept_provenance.json"]
    if not a.force and any(p.exists() for p in paths): sys.exit("refusing to overwrite: " + ", ".join(p.name for p in paths if p.exists()))
    paths[0].write_text(txt, encoding="utf-8")
    import f03_aurka_structure3d as T
    T.render(paths[0], paths[2], paths[1], 180 * H / W * 10)
    sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
    prov = dict(figure="Concept figure (kinase, ATP pocket, ligand types, ranking problem, AURKA), draft 1", script=pathlib.Path(__file__).name, renderer="headless Microsoft Edge",
                inputs={"PDB 5DPV chain A (downloaded from files.rcsb.org, 2026-12-08)": dict(path=str(PDB.relative_to(ROOT)), sha256=sha(PDB)),
                        "pocket residues (AURKA)": dict(path=str(B.F["pockets"].relative_to(ROOT)), sha256=sha(B.F["pockets"])), "manuscript.md (read only)": dict(path=str(MANU.relative_to(ROOT)), sha256=sha(MANU))},
                ligand_to_pocket_distance_A=dict(SKE_to_ATP_pocket=dist[0], ligand_5DN_to_second_pocket=dist[1]),
                notes=["protein drawn from coordinates; zone 2 is geometry only; zone 3 positions are an illustration, not model output", "no result numbers are drawn"])
    paths[3].write_text(json.dumps(prov, indent=1, ensure_ascii=False), encoding="utf-8"); print("written:", ", ".join(p.name for p in paths))


if __name__ == "__main__":
    main()
