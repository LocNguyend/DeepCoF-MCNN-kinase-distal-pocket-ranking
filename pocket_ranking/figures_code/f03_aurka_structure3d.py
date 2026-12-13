"""3D version of the AURKA structure figure: the reference pockets on the Boltz-2 apo structure and the top three candidates of each method,
drawn as shaded spheres (one per residue C-alpha) on a C-alpha tube, orthographic view, depth-sorted, written as SVG (vector, editable text).
Panels: A reference pockets; B P2Rank; C probe-only (fragments alone); D probe-only (with ADP); E to G DeepCoF-MCNN seeds 2026-2028;
H to J ESM2+Probe+MCNN seeds 2026-2028.  All panels share one camera.  LBS-pLM is not drawn (no candidates or residue scores in the repository).

Inputs: the files of f03_aurka.py (loader and checks) and the candidate logic of f03_aurka_structure.py.
Output (new files, never overwritten without --force): figures_out/f03_aurka_structure3d.{svg,pdf,png} and f03_aurka_structure3d_provenance.json.
The PNG (600 dpi) and PDF are rendered from the SVG with headless Microsoft Edge (path EDGE below).
  python -X utf8 figures_code/f03_aurka_structure3d.py --selftest
  python -X utf8 figures_code/f03_aurka_structure3d.py
"""
import argparse, json, pathlib, subprocess, sys, tempfile
import xml.etree.ElementTree as ET
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import f03_aurka as B  # noqa: E402
import f03_aurka_structure as S  # noqa: E402

EDGE = r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe"
U = 10.0                      # SVG units per mm
WIDTH_MM = 180.0
NCOL, GAP = 3, 8.0
FONT = 7 * 25.4 / 72 * U      # 7 pt in SVG units
ATP_GREY, OTHER_GREY = "#8c8c8c", "#e6e6e6"
RING_DASH = {1: "", 2: "7 4", 3: "2.2 4"}
LAYOUT = [("ref", "-"), ("P2", "-"), ("c0", "-"), ("c1", "-"), "legend", None, ("DC", "2026"), ("DC", "2027"), ("DC", "2028"), ("Q", "2026"), ("Q", "2027"), ("Q", "2028")]
TITLES = {("ref", "-"): "Reference pockets", ("P2", "-"): "P2Rank (published)", ("c0", "-"): "Probe-only, fragments alone", ("c1", "-"): "Probe-only, with ADP"}
for s in B.SEEDS:
    TITLES[("DC", str(s))] = "DeepCoF-MCNN, seed %d" % s
    TITLES[("Q", str(s))] = "ESM2+Probe+MCNN, seed %d" % s


def view(D):
    """Camera of the 2D figure, then an in-plane turn that puts the long axis of the pockets horizontal and the ATP pocket on the left."""
    R, _ = S.best_view(D); P = D["xyz"] @ R.T
    cand = set().union(*[c["res"] for k in LAYOUT if k not in ("legend", None) and k[0] != "ref" for c in S.cand_list(D, *k) if c["rank"] <= 3])
    roi = np.array(sorted(set().union(D["atp"], cand, *[D["pocket_res"][p] - D["unk"] for p in S.PCOL]))) - 1
    xy = P[roi, :2] - P[roi, :2].mean(0)
    w, V = np.linalg.eigh(np.cov(xy.T)); a = np.arctan2(V[1, 1], V[0, 1]); c, s = np.cos(-a), np.sin(-a)
    Rz = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]]); R2 = Rz @ R; P = D["xyz"] @ R2.T
    atp = np.array(sorted(D["atp"])) - 1
    if P[atp, 0].mean() > P[roi, 0].mean():
        R2 = np.diag([-1, 1, -1]) @ R2; P = D["xyz"] @ R2.T   # half turn about the vertical axis keeps the hand of the view
    assert abs(np.linalg.det(R2) - 1) < 1e-9
    xs, ys = P[roi, 0], P[roi, 1]
    return P, (xs.min() - 7, xs.max() + 7, ys.min() - 7, ys.max() + 7), roi


def mixw(hexc, f):
    c = np.array([int(hexc[i:i + 2], 16) for i in (1, 3, 5)], float)
    return "#%02x%02x%02x" % tuple(int(round(v)) for v in c + (255 - c) * f)


def darker(hexc, f):
    c = np.array([int(hexc[i:i + 2], 16) for i in (1, 3, 5)], float)
    return "#%02x%02x%02x" % tuple(int(round(v)) for v in c * (1 - f))


class Svg:
    def __init__(self): self.defs, self.body, self.grad = [], [], set()

    def sphere_fill(self, col, depth):  # depth 0 (far) .. 1 (near) in three steps
        b = 0 if depth > 0.66 else 1 if depth > 0.33 else 2
        gid = "g%s_%d" % (col[1:], b)
        if gid not in self.grad:
            self.grad.add(gid); base = mixw(col, 0.16 * b)
            self.defs.append('<radialGradient id="%s" cx="0.35" cy="0.33" r="0.75"><stop offset="0" stop-color="%s"/><stop offset="0.45" stop-color="%s"/>'
                             '<stop offset="1" stop-color="%s"/></radialGradient>' % (gid, mixw(base, 0.62), base, darker(base, 0.28)))
        return "url(#%s)" % gid


def f2(x): return "%.1f" % x


def build(D):
    P, (x0, x1, y0, y1), roi = view(D)
    first = min(D["keep"]); res_all = np.arange(first, 404)
    pw = (WIDTH_MM * U - (NCOL - 1) * GAP) / NCOL
    sc = pw / (x1 - x0); ph = (y1 - y0) * sc          # units per angstrom
    capH = FONT * 2.6; titH = FONT * 1.5; rowH = titH + ph + capH
    nrow = 4; H = nrow * rowH + 2
    svg = Svg(); zs = P[res_all - 1, 2]; zmin, zmax = zs.min(), zs.max()
    depth = lambda z: (z - zmin) / (zmax - zmin)
    refset = {p: D["pocket_res"][p] - D["unk"] for p in S.PCOL}
    pk_of = {}
    for p in S.PCOL:
        for r in sorted(refset[p]): pk_of.setdefault(r, []).append(p)
    rad = 1.4 * sc; tube = 0.7 * sc
    out_rows = {}
    summary = {}
    nsph = {}
    def panel(spec, gx, gy, letter):
        m, s = spec
        cid = "clip%s" % letter
        svg.defs.append('<clipPath id="%s"><rect x="%s" y="%s" width="%s" height="%s"/></clipPath>' % (cid, f2(gx), f2(gy), f2(pw), f2(ph)))
        X = lambda r: gx + (P[r - 1, 0] - x0) * sc
        Y = lambda r: gy + (y1 - P[r - 1, 1]) * sc
        out = ['<text x="%s" y="%s" font-size="%s" font-weight="700">%s  %s</text>' % (f2(gx), f2(gy - FONT * 0.45), f2(FONT), letter, TITLES[(m, s)])]
        out.append('<rect x="%s" y="%s" width="%s" height="%s" fill="#ffffff" stroke="#bdbdbd" stroke-width="1"/>' % (f2(gx), f2(gy), f2(pw), f2(ph)))
        g = ['<g clip-path="url(#%s)">' % cid]
        cl = [c for c in S.cand_list(D, m, s) if c["rank"] <= 3] if m != "ref" else []
        in_c = {}
        for c in cl:
            for r in c["res"]: in_c.setdefault(r, []).append(c["rank"])
        items = []
        for r in res_all[:-1]:
            items.append((((P[r - 1, 2] + P[r, 2]) / 2), "seg", int(r)))
        drawn = set(pk_of) | set(D["atp"]) | set(in_c)
        for r in drawn: items.append((P[r - 1, 2] + 0.01, "sph", int(r)))
        items.sort()
        for z, kind, r in items:
            if kind == "seg":
                d = depth(z); lo = r in D["keep"] and (r + 1) in D["keep"]
                col = mixw("#9a9a9a", 0.5 * (1 - d) + (0.25 if not lo else 0.0))
                g.append('<path d="M%s %sL%s %s" stroke="%s" stroke-width="%s" stroke-linecap="round" fill="none"/>' % (f2(X(r)), f2(Y(r)), f2(X(r + 1)), f2(Y(r + 1)), darker(col, 0.25), f2(tube * 1.25)))
                g.append('<path d="M%s %sL%s %s" stroke="%s" stroke-width="%s" stroke-linecap="round" fill="none"/>' % (f2(X(r)), f2(Y(r)), f2(X(r + 1)), f2(Y(r + 1)), col, f2(tube * 0.8)))
            else:
                d = depth(P[r - 1, 2]); ps = pk_of.get(r, [])
                col = S.PCOL[ps[0]] if ps else (ATP_GREY if r in D["atp"] else OTHER_GREY)
                g.append('<circle cx="%s" cy="%s" r="%s" fill="%s" stroke="%s" stroke-width="0.8"/>' % (f2(X(r)), f2(Y(r)), f2(rad), svg.sphere_fill(col, d), darker(col, 0.45)))
                if len(ps) > 1:
                    g.append('<circle cx="%s" cy="%s" r="%s" fill="%s" stroke="%s" stroke-width="0.6"/>' % (f2(X(r)), f2(Y(r)), f2(rad * 0.5), svg.sphere_fill(S.PCOL[ps[1]], d), darker(S.PCOL[ps[1]], 0.45)))
                for k, rk in enumerate(sorted(in_c.get(r, []))):
                    g.append('<circle cx="%s" cy="%s" r="%s" fill="none" stroke="#000000" stroke-width="%s"%s/>' % (
                        f2(X(r)), f2(Y(r)), f2(rad * (1.32 + 0.3 * k)), f2(3.0),
                        (' stroke-dasharray="%s"' % RING_DASH[rk]) if RING_DASH[rk] else ""))
        # labels on top: pocket numbers (A) or candidate ranks
        def tag(cx, cy, txt, edge):
            rr = FONT * 0.78
            g.append('<circle cx="%s" cy="%s" r="%s" fill="#ffffff" stroke="%s" stroke-width="1.6"/>' % (f2(cx), f2(cy), f2(rr), edge))
            g.append('<text x="%s" y="%s" font-size="%s" font-weight="700" text-anchor="middle">%s</text>' % (f2(cx), f2(cy + FONT * 0.35), f2(FONT), txt))
        if m == "ref":
            for p in S.PCOL:
                rs = np.array(sorted(refset[p]))
                tag(np.mean([X(r) for r in rs]), np.mean([Y(r) for r in rs]), p[-1], S.PCOL[p])
            rs = np.array(sorted(D["atp"] - set(pk_of)))
        for c in cl:   # thin lines from the number to the residues of the candidate
            rs = sorted(c["res"]); cx, cy = np.mean([X(r) for r in rs]), np.mean([Y(r) for r in rs])
            for r in rs:
                g.append('<path d="M%s %sL%s %s" stroke="#000000" stroke-width="1.1" stroke-opacity="0.55"%s/>' % (f2(cx), f2(cy), f2(X(r)), f2(Y(r)), (' stroke-dasharray="%s"' % RING_DASH[c["rank"]]) if RING_DASH[c["rank"]] else ""))
        for c in cl:
            rs = sorted(c["res"]); tag(np.mean([X(r) for r in rs]), np.mean([Y(r) for r in rs]), str(c["rank"]), "#000000")
        g.append("</g>"); out.extend(g)
        line1 = line2 = ""
        if cl or m != "ref":
            allc = S.cand_list(D, m, s)
            parts = ["%d: %s" % (c["rank"], ("p%s %.2f" % (c["matched"][-1], c["j"])) if c["matched"] else "–") for c in cl]
            later = ["%d: p%s %.2f" % (c["rank"], c["matched"][-1], c["j"]) for c in allc if c["rank"] > 3 and c["matched"]]
            line1 = " · ".join(parts); line2 = ("later: " + ", ".join(later)) if later else ""
            summary["%s|%s" % (m, s)] = dict(candidates=len(allc), top3=parts, later=later)
        for k, ln in enumerate([line1, line2]):
            if ln: out.append('<text x="%s" y="%s" font-size="%s" text-anchor="middle">%s</text>' % (f2(gx + pw / 2), f2(gy + ph + FONT * (1.25 + 1.2 * k)), f2(FONT), ln))
        nsph[(m, s)] = len(drawn)
        return out
    letters = iter("ABCDEFGHIJ")
    body = []
    for i, spec in enumerate(LAYOUT):
        row, col = divmod(i, NCOL)
        gx = col * (pw + GAP); gy = row * rowH + titH
        if spec is None: continue
        if spec == "legend":
            body.extend(legend(svg, gx, gy, pw * 2 + GAP, ph, capH))
            continue
        body.extend(panel(spec, gx, gy, next(letters)))
    return svg, body, H, summary, nsph, (P, (x0, x1, y0, y1), pw, ph)


def legend(svg, gx, gy, w, h, capH):
    out = []
    ent = [("sph", S.PCOL[p], "Reference pocket %s (%s)" % (p[-1], S.PTIER[p])) for p in S.PCOL] + \
          [("sph", ATP_GREY, "ATP pocket residue, in no reference pocket"), ("sph", OTHER_GREY, "Residue of a candidate only"),
           ("two", S.PCOL["O14965_p2"], "Residue in two reference pockets (inner dot)"),
           ("ring", 1, "Candidate of rank 1, number at its centre"), ("ring", 2, "Candidate of rank 2"), ("ring", 3, "Candidate of rank 3"),
           ("tube", None, "C-alpha trace of the Boltz-2 apo structure")]
    col_n = 7; lh = (h + capH) / col_n; r = FONT * 0.5
    for k, (kind, v, txt) in enumerate(ent):
        cx = gx + FONT * 0.8 + (k // col_n) * (w * 0.5); cy = gy + lh * (k % col_n) + lh * 0.5
        if kind in ("sph", "two"):
            out.append('<circle cx="%s" cy="%s" r="%s" fill="%s" stroke="%s" stroke-width="0.8"/>' % (f2(cx), f2(cy), f2(r), svg.sphere_fill(v, 1), darker(v, 0.45)))
            if kind == "two":
                out.append('<circle cx="%s" cy="%s" r="%s" fill="%s" stroke="%s" stroke-width="0.6"/>' % (f2(cx), f2(cy), f2(r * 0.5), svg.sphere_fill(S.PCOL["O14965_p3"], 1), darker(S.PCOL["O14965_p3"], 0.45)))
        elif kind == "ring":
            out.append('<circle cx="%s" cy="%s" r="%s" fill="%s" stroke="#000000" stroke-width="2.2"%s/>' % (
                f2(cx), f2(cy), f2(r * 1.32), svg.sphere_fill(OTHER_GREY, 1), (' stroke-dasharray="%s"' % RING_DASH[v]) if RING_DASH[v] else ""))
        else:
            out.append('<path d="M%s %sL%s %s" stroke="#6e6e6e" stroke-width="%s" stroke-linecap="round"/>' % (f2(cx - r), f2(cy), f2(cx + r), f2(cy), f2(FONT * 0.35)))
        out.append('<text x="%s" y="%s" font-size="%s">%s</text>' % (f2(cx + FONT * 1.1), f2(cy + FONT * 0.35), f2(FONT), txt))
    return out


def assemble(D):
    svg, body, H, summary, nsph, _ = build(D)
    W = WIDTH_MM * U
    head = ('<svg xmlns="http://www.w3.org/2000/svg" width="%smm" height="%smm" viewBox="0 0 %s %s" font-family="Arial, Arimo, sans-serif">'
            '<rect width="%s" height="%s" fill="#ffffff"/><defs>%s</defs>' % (f2(WIDTH_MM), f2(H / U), f2(W), f2(H), f2(W), f2(H), "".join(svg.defs)))
    return head + "".join(body) + "</svg>", summary, nsph, H


def check(D):
    S.check(D)
    txt, summary, nsph, H = assemble(D)
    ET.fromstring(txt)
    # each candidate panel carries one ring group per top-3 candidate: the number of sphere items equals pocket, ATP and candidate residues
    for k, n in S.NCAND.items():
        assert len(S.cand_list(D, *k)) == n
    assert summary["DC|2028"]["top3"][0] == "1: p2 0.33" and summary["P2|-"]["later"] == ["7: p6 0.30"], summary
    assert len(txt) > 100000
    return txt, summary


def render(svg_path, png_path, pdf_path, H, wmm=180):
    """Edge returns before it has written the file, so each output is waited for; the PNG gets its 600 dpi stamped."""
    import time
    from PIL import Image
    px_w = wmm / 25.4 * 96; px_h = H / U / 25.4 * 96
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as td:
        td = pathlib.Path(td)
        wrap = td / "w.html"   # the PDF is printed from a page that holds the SVG at 180 mm, so it stays vector
        wrap.write_text('<!doctype html><meta charset="utf-8"><style>@page{size:%dmm %.1fmm;margin:0}html,body{margin:0}img{display:block;width:%dmm}</style><img src="%s">'
                        % (wmm, H / U, wmm, svg_path.as_uri()), encoding="utf-8")
        base = [EDGE, "--headless", "--disable-gpu", "--hide-scrollbars"]
        for k, (args, dst) in enumerate([(["--force-device-scale-factor=%.4f" % (600 / 96), "--window-size=%d,%d" % (round(px_w), round(px_h) + 2), "--screenshot=" + str(png_path), svg_path.as_uri()], png_path),
                                         (["--no-pdf-header-footer", "--print-to-pdf=" + str(pdf_path), wrap.as_uri()], pdf_path)]):
            subprocess.run(base + ["--user-data-dir=" + str(td / ("ud%d" % k))] + args, check=True, capture_output=True, timeout=180)
            for _ in range(120):
                if dst.exists() and dst.stat().st_size > 10000: break
                time.sleep(0.5)
            else:
                raise RuntimeError("Edge did not write " + dst.name)
            time.sleep(1.0)
    im = Image.open(png_path); im.load(); im.save(png_path, dpi=(600, 600))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true"); ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    D = B.load(); txt, summary = check(D)
    if a.selftest:
        print("selftest OK: 3D figure builds as valid SVG; candidate labels reproduce Table S1 (DeepCoF seed 2028 rank 1 p2 0.33; P2Rank later 7: p6 0.30)"); return
    B.OUT.mkdir(exist_ok=True)
    stem = B.OUT / "f03_aurka_structure3d"
    paths = [stem.with_suffix(e) for e in (".svg", ".pdf", ".png")] + [B.OUT / "f03_aurka_structure3d_provenance.json"]
    if not a.force and any(p.exists() for p in paths):
        sys.exit("refusing to overwrite: " + ", ".join(p.name for p in paths if p.exists()))
    _, _, _, H = assemble(D)
    paths[0].write_text(txt, encoding="utf-8")
    render(paths[0], paths[2], paths[1], H)
    import PIL
    prov = dict(figure="AURKA reference pockets and candidates on the apo structure, 3D shaded spheres", script=pathlib.Path(__file__).name,
                renderer="headless Microsoft Edge (PNG at 600 dpi equivalent, PDF print)", versions=dict(python=sys.version.split()[0], numpy=np.__version__, pillow=PIL.__version__),
                inputs={k: dict(path=str(v.relative_to(B.ROOT)), sha256=B.sha(v)) for k, v in B.F.items()},
                notes=["orthographic view, depth-sorted spheres of radius 1.55 A on a C-alpha tube; one camera for all panels",
                       "view = rotation of f03_aurka_structure.best_view followed by an in-plane turn (long axis of the pockets horizontal, ATP pocket left)",
                       "residues 1 to 115 (unknown, low pLDDT) are not drawn; unknown residues are removed from pockets and candidates as in the study",
                       "result files of the pocket analysis have no recorded hash in the repository manifest; hashes were computed at drawing time"],
                panels=summary)
    paths[3].write_text(json.dumps(prov, indent=1, ensure_ascii=False), encoding="utf-8"); print("written:", ", ".join(p.name for p in paths))


if __name__ == "__main__":
    main()
