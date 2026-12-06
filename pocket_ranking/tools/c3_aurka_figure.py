"""C3: hinh AURKA — pocket du doan da xep hang, cung voi khe ATP da biet va pocket 2 (reference).

Chay local (khong can thu vien ngoai):
  python -I -X utf8 pocket_ranking/tools/c3_aurka_figure.py [--selftest] [--slide]

Vao : pocket_ranking/results/c3_aurka_inputs_2026-12-01.json (toa do C-alpha cua cau truc apo Boltz-2, cac pocket du doan
      doc tu c1_pockets_2026-12-01.tsv tren server, pocket tham chieu va nen khe ATP tu c0_inputs).
Ra  : mac dinh  c3_aurka_figure_2026-12-01.svg  (hinh day du, co chu)
      --slide   c3_aurka_panels_2026-12-01.svg (chi hinh, KHONG co chu: kho SVG cua slide khong nap font)
                c3_aurka_slide_2026-12-01.html (mot slide, nhan va chu thich la chu that dat de len anh; __BLOB__ la url anh)
Quy tac khop dung lai cua c1_pocket_ranking.py: Jaccard >= 0,25 sau khi bo residue unknown khoi ca hai tap.
"""
import json, math, pathlib, sys, textwrap

HERE = pathlib.Path(__file__).resolve().parent
RES = HERE.parent / "results"
SRC = RES / "c3_aurka_inputs_2026-12-01.json"
OUT_FULL = RES / "c3_aurka_figure_2026-12-01.svg"
OUT_PANELS = RES / "c3_aurka_panels_2026-12-01.svg"
OUT_SLIDE = RES / "c3_aurka_slide_2026-12-01.html"
JAC = 0.25

INK, MUTED, FAINT = "#12262E", "#43555B", "#66767C"
SLATE, TEAL, AMBER, GREY = "#5E6E75", "#0F7C6D", "#B3630C", "#7A8A91"
PANEL = "#EDF1EF"
RANK_FILL = ["#0B5C52", "#137A6B", "#1F9482", "#3AAE9B", "#5CC2B0", "#7FD0C1", "#9CDCCF", "#B8E6DC", "#CFEFE8"]
PANELS = [("DeepCoF-MCNN, seed 2026", "DeepCoF-MCNN s2026"),
          ("ESM2+Probe+MCNN, seed 2026", "ESM2+Probe+MCNN s2026"),
          ("P2Rank, its own pockets", "P2Rank")]


def unpack(t):
    out = set()
    for part in t.split(","):
        if "-" in part:
            a, b = part.split("-")
            out |= set(range(int(a), int(b) + 1))
        elif part:
            out.add(int(part))
    return out


def jac(a, b, unk):
    a, b = a - unk, b - unk
    return len(a & b) / len(a | b) if (a | b) else 0.0


def load():
    d = json.loads(SRC.read_text(encoding="utf-8"))
    ca = {}
    for rec in d["ca_raw"].split(";"):
        s, x, y, z, b = rec.split(",")
        ca[int(s)] = (float(x), float(y), float(z), float(b))
    assert len(ca) == d["length"] == 403
    pk = [dict(method=m, rank=r, score=s, ref=ref, j=float(j) if j else None, res=unpack(res))
          for m, r, s, ref, j, res in d["pockets"]]
    refs = {k: unpack(v) for k, v in d["refs"].items()}
    return d, ca, pk, refs, unpack(d["atp_core"]), unpack(d["unknown"])


def check(pk, refs, atp, unk):
    """Jaccard tinh lai phai trung voi cot jaccard cua c1_pockets (3 chu so) cho cac pocket da khop."""
    n = 0
    for p in pk:
        if p["ref"]:
            ref = refs["pocket" + p["ref"].split("_p")[1]]
            v = jac(p["res"], ref, unk)
            assert abs(v - p["j"]) < 0.0011, (p["method"], p["rank"], p["ref"], v, p["j"])
            n += 1
    assert n == 8, n
    assert len(atp) == 19 and len(refs["pocket2"]) == 14
    print(f"selftest ok: {n} Jaccard khop voi c1_pockets, atp_core 19 residue, pocket 2 co 14 residue")


# ------------------------------------------------------------------ hinh hoc
def centroid(res, ca):
    pts = [ca[r][:3] for r in res if r in ca]
    return tuple(sum(p[i] for p in pts) / len(pts) for i in range(3))


def sub(a, b): return tuple(x - y for x, y in zip(a, b))
def dot(a, b): return sum(x * y for x, y in zip(a, b))
def norm(a): n = math.sqrt(dot(a, a)); return tuple(x / n for x in a)
def cross(a, b): return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def view(ca, atp, p2):
    """Truc X: tu tam khe ATP sang tam pocket 2 (hai pocket tach ngang); truc Y: huong phuong sai lon nhat con lai cua domain."""
    X = norm(sub(centroid(p2, ca), centroid(atp, ca)))
    dom = [ca[r][:3] for r in range(126, 391)]
    mu = tuple(sum(p[i] for p in dom) / len(dom) for i in range(3))
    q = []
    for p in dom:
        v = sub(p, mu)
        c = dot(v, X)
        q.append(tuple(v[i] - c * X[i] for i in range(3)))
    cov = [[sum(v[i] * v[j] for v in q) for j in range(3)] for i in range(3)]
    y = norm(cross(X, (0.3, 0.5, 0.8)))
    for _ in range(60):
        y = norm(tuple(sum(cov[i][j] * y[j] for j in range(3)) for i in range(3)))
        c = dot(y, X)
        y = norm(tuple(y[i] - c * X[i] for i in range(3)))
    Z = cross(X, y)
    mid = tuple((a + b) / 2 for a, b in zip(centroid(atp, ca), centroid(p2, ca)))
    return X, y, Z, mid


def esc(t): return t.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def text(x, y, s, size=22, weight=400, fill=INK, anchor="start", halo=False):
    h = ' stroke="#F7F8F5" stroke-width="5" paint-order="stroke" stroke-linejoin="round"' if halo else ""
    return (f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" font-weight="{weight}" fill="{fill}" '
            f'text-anchor="{anchor}"{h}>{esc(s)}</text>')


class Ctx:
    def __init__(self, PH):
        self.d, self.ca, self.pk, self.refs, self.atp, self.unk = load()
        self.p2, self.p3 = self.refs["pocket2"], self.refs["pocket3"]
        X, Y, Z, mid = view(self.ca, self.atp, self.p2)
        self.P = {}
        for r in self.ca:
            v = sub(self.ca[r][:3], mid)
            self.P[r] = (dot(v, X), -dot(v, Y), dot(v, Z))
        xs = [p[0] for p in self.P.values()]; ys = [p[1] for p in self.P.values()]; zs = [p[2] for p in self.P.values()]
        self.cx, self.cy = (min(xs) + max(xs)) / 2, (min(ys) + max(ys)) / 2
        self.PW, self.PH = 560, PH
        self.sc = min((self.PW - 70) / (max(xs) - min(xs)), (self.PH - 90) / (max(ys) - min(ys)))
        self.zmin, self.zmax = min(zs), max(zs)


def panel(c, title, key, px, py):
    """-> (hinh, nhan, dong chu thich). Nhan = ghi chu cho chu, de ve thanh <text> (ban day du) hoac <p> (slide)."""
    o, lab = [], []
    rows = [p for p in c.pk if p["method"] == key]
    PW, PH = c.PW, c.PH
    o.append(f'<rect x="{px}" y="{py}" width="{PW}" height="{PH}" rx="16" fill="{PANEL}" stroke="#D3DCD8"/>')
    lab.append(dict(kind="title", s=title, x=px + 22, y=py + 38, anchor="start"))
    ox, oy = px + PW / 2, py + 46 + (PH - 46) / 2 + 6

    def pt(r):
        x, y, z = c.P[r]
        return ox + (x - c.cx) * c.sc, oy + (y - c.cy) * c.sc, z

    # xuong song: gop doan theo (mau, muc mo) thanh it <path>
    buckets = {}
    for r in range(1, 403):
        (x1, y1, z1), (x2, y2, z2) = pt(r), pt(r + 1) if r + 1 in c.ca else (None, None, None)
        if x2 is None:
            continue
        b = min(c.ca[r][3], c.ca[r + 1][3])
        col = SLATE if b >= 70 else ("#8FA0A6" if b >= 50 else "#BFCBCE")
        lvl = round((0.35 + 0.60 * ((z1 + z2) / 2 - c.zmin) / (c.zmax - c.zmin)) * 10) / 10
        buckets.setdefault((col, lvl, b < 50), []).append(f"M{x1:.1f} {y1:.1f}L{x2:.1f} {y2:.1f}")
    for (col, lvl, faint), segs in sorted(buckets.items(), key=lambda kv: kv[0][1]):
        dash = ' stroke-dasharray="2 5"' if faint else ""
        o.append(f'<path d="{"".join(segs)}" fill="none" stroke="{col}" stroke-width="3.4" stroke-linecap="round" opacity="{lvl}"{dash}/>')
    for r in sorted(c.p3 - c.unk):
        x, y, _ = pt(r)
        o.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="12.5" fill="none" stroke="{GREY}" stroke-width="2.4"/>')
    for r in sorted(c.p2 - c.unk):
        x, y, _ = pt(r)
        o.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="12" fill="none" stroke="{AMBER}" stroke-width="3.6"/>')
    for r in sorted(c.atp):
        x, y, _ = pt(r)
        o.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="7.5" fill="{SLATE}" stroke="#F7F8F5" stroke-width="1.4"/>')
    for p in reversed(rows):
        fill = RANK_FILL[min(p["rank"], 9) - 1]
        for r in sorted(p["res"]):
            x, y, _ = pt(r)
            o.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="7.5" fill="{fill}" stroke="#0B3F38" stroke-width="1.2"/>')
    for p in rows:
        vis = [r for r in p["res"] if r in c.P]
        mx = sum(pt(r)[0] for r in vis) / len(vis)
        my = sum(pt(r)[1] for r in vis) / len(vis)
        lab.append(dict(kind="rank", s=f"#{p['rank']}", x=mx, y=my - 14, anchor="middle"))

    def cen(res):
        xy = [pt(r) for r in res if r in c.P]
        return sum(a[0] for a in xy) / len(xy), sum(a[1] for a in xy) / len(xy)

    (ax, ay), (bx, by) = cen(c.atp), cen(c.p2)
    o.append(f'<line x1="{ax:.1f}" y1="{ay:.1f}" x2="{ax - 60:.1f}" y2="{py + 62:.1f}" stroke="{SLATE}" stroke-width="1.6"/>')
    lab.append(dict(kind="atp", s="ATP pocket (known)", x=ax - 60, y=py + 76, anchor="middle"))
    o.append(f'<line x1="{bx:.1f}" y1="{by:.1f}" x2="{bx + 60:.1f}" y2="{py + PH - 24:.1f}" stroke="{AMBER}" stroke-width="1.6"/>')
    lab.append(dict(kind="p2", s="Pocket 2", x=bx + 60, y=py + PH - 8, anchor="middle"))

    n = len(rows)
    bat = max(((jac(p["res"], c.atp, c.unk), p) for p in rows), key=lambda t: t[0])
    bp2 = max(((jac(p["res"], c.p2, c.unk), p) for p in rows), key=lambda t: t[0])
    cap = dict(n=n, atp=None if bat[0] < JAC else (bat[1]["rank"], bat[0]), atp_best=bat[0],
               p2_j=bp2[0], p2_rank=bp2[1]["rank"], p2_shared=len((bp2[1]["res"] - c.unk) & (c.p2 - c.unk)),
               p2_ref=bp2[1]["ref"], p2_ref_j=bp2[1]["j"])
    return o, lab, cap


def caption_lines(cap):
    n = cap["n"]
    lines = [f"{n} predicted pocket{'s' if n != 1 else ''}"]
    lines.append(f"ATP pocket: rank {cap['atp'][0]} (Jaccard {cap['atp'][1]:.2f})" if cap["atp"]
                 else f"ATP pocket: not found (best Jaccard {cap['atp_best']:.2f})")
    bold = len(lines)
    if cap["p2_j"] >= JAC:
        lines.append(f"Pocket 2: rank {cap['p2_rank']} of {n}, Jaccard {cap['p2_j']:.2f}")
        lines.append(f"{cap['p2_shared']} of 14 pocket-2 residues are in it")
        if cap["p2_ref"] and cap["p2_ref"] != "O14965_p2":
            lines.append(f"Counted for pocket {cap['p2_ref'].split('_p')[1]} (Jaccard {cap['p2_ref_j']:.2f})")
        else:
            lines.append("Counted for pocket 2")
    elif cap["p2_j"] == 0:
        lines += ["Pocket 2: not recovered", "no predicted pocket shares a residue with it"]
    else:
        lines += ["Pocket 2: not recovered", f"best: rank {cap['p2_rank']}, Jaccard {cap['p2_j']:.2f}"]
    return lines, bold


def seed_summary(c):
    def rec(prefix):
        return [max(jac(p["res"], c.p2, c.unk) for p in c.pk if p["method"] == f"{prefix} {s}") for s in ("s2026", "s2027", "s2028")]
    dc, ep = rec("DeepCoF-MCNN"), rec("ESM2+Probe+MCNN")
    p2r = max(jac(p["res"], c.p2, c.unk) for p in c.pk if p["method"] == "P2Rank")
    return dc, ep, p2r


# ------------------------------------------------------------------ ban day du
def build_full():
    c = Ctx(470)
    W = 1840
    o = [text(40, 58, "Aurora kinase A: where the predicted pockets fall", 36, 600),
         text(40, 94, "Boltz-2 apo structure, Cα trace. Predicted pocket numbers are ranks among all predicted pockets, ATP site included.", 22, 400, MUTED)]
    for i, (title, key) in enumerate(PANELS):
        px, py = 40 + i * 600, 126
        shapes, labs, cap = panel(c, title, key, px, py)
        o += shapes
        for L in labs:
            if L["kind"] == "title":
                o.append(text(L["x"], L["y"], L["s"], 26, 600))
            elif L["kind"] == "rank":
                o.append(text(L["x"], L["y"], L["s"], 24, 700, INK, "middle", halo=True))
            else:
                col = SLATE if L["kind"] == "atp" else AMBER
                o.append(text(L["x"], L["y"], L["s"], 22, 600, col, "middle", halo=True))
        lines, bold = caption_lines(cap)
        for k, s in enumerate(lines):
            o.append(text(px + 8, py + c.PH + 36 + 32 * k, s, 23, 600 if k == bold else 400, INK if k == bold else MUTED))
    dc, ep, p2r = seed_summary(c)
    note = (f"Pocket 2 recovered (Jaccard ≥ 0.25) in {sum(v >= JAC for v in dc)} of 3 seeds for DeepCoF-MCNN "
            f"({', '.join(f'{v:.2f}' for v in dc)}), {sum(v >= JAC for v in ep)} of 3 for ESM2+Probe+MCNN "
            f"({', '.join(f'{v:.2f}' for v in ep)}), and by none of the 9 P2Rank pockets (best {p2r:.2f}). "
            "The two MCNN models return a single pocket for AURKA, so rank 1 is the only rank. Seeds 2027 and 2028 are not drawn.")
    y0 = 126 + c.PH + 36 + 32 * 5 + 22
    for k, s in enumerate(textwrap.wrap(note, 150)):
        o.append(text(40, y0 + 32 * k, s, 22, 400, INK))
    y0 += 32 * k
    ly = y0 + 60
    o.append(f'<circle cx="52" cy="{ly - 7}" r="7.5" fill="{SLATE}"/>')
    o.append(text(70, ly, "ATP pocket residues (known, removed from the list)", 22, 400, MUTED))
    o.append(f'<circle cx="590" cy="{ly - 7}" r="11" fill="none" stroke="{AMBER}" stroke-width="3.6"/>')
    o.append(text(612, ly, "Pocket 2, reference (14 residues)", 22, 400, MUTED))
    o.append(f'<circle cx="940" cy="{ly - 7}" r="11" fill="none" stroke="{GREY}" stroke-width="2.4"/>')
    o.append(text(962, ly, "Pocket 3, reference (next to ATP)", 22, 400, MUTED))
    o.append(f'<circle cx="1310" cy="{ly - 7}" r="7.5" fill="{RANK_FILL[0]}" stroke="#0B3F38" stroke-width="1.2"/>')
    o.append(text(1328, ly, "Predicted pocket, #rank", 22, 400, MUTED))
    foot = ("Pale dotted backbone: pLDDT below 50. Pockets are formed on this structure from the 60 top-scoring residues "
            "(linked within 8 Å, at least 4 residues, at most 10 per pocket); P2Rank keeps its own pockets.")
    for k, s in enumerate(textwrap.wrap(foot, 165)):
        o.append(text(40, ly + 40 + 30 * k, s, 21, 400, FAINT))
    H = ly + 40 + 30 * k + 36
    head = (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" '
            f'font-family="Inter, \'Segoe UI\', Arial, sans-serif" role="img" '
            f'aria-label="Aurora kinase A Boltz-2 apo structure with the known ATP pocket, pocket 2 and the predicted pockets of three methods">'
            f'\n<rect width="{W}" height="{H}" fill="#F7F8F5"/>')
    return "\n".join([head] + o + ["</svg>"])


# ------------------------------------------------------------------ ban cho slide
def build_slide():
    """SVG chi co hinh (khong <text>) + mot slide HTML co nhan dat de len anh."""
    c = Ctx(450)
    VW, VH = 1760, c.PH
    k = 1664 / VW
    o, labs, caps = [], [], []
    for i, (title, key) in enumerate(PANELS):
        shapes, ls, cap = panel(c, title, key, i * 600, 0)
        o += shapes; labs += ls; caps.append(cap)
    svg = (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {VW} {VH}" width="{VW}" height="{VH}" role="img" '
           f'aria-label="Aurora kinase A with the known ATP pocket, pocket 2 and the predicted pockets of three methods">\n'
           + "\n".join(o) + "\n</svg>")
    OUT_PANELS.write_text(svg, encoding="utf-8")
    himg = round(VH * k)
    pins = []
    for L in labs:
        w = {"title": 420, "rank": 64, "atp": 300, "p2": 200}[L["kind"]]
        cls = {"title": "fg-t", "rank": "fg-rank", "atp": "fg-atp", "p2": "fg-p2"}[L["kind"]]
        left = L["x"] * k - (w / 2 if L["anchor"] == "middle" else 0)
        top = L["y"] * k - (30 if L["kind"] != "title" else 28) if True else 0
        align = "center" if L["anchor"] == "middle" else "left"
        pins.append(f'<p class="{cls}" style="left:{left:.0f}px; top:{top:.0f}px; width:{w}px; text-align:{align}">{esc(L["s"])}</p>')
    cap_html = []
    for cap in caps:
        n = cap["n"]
        near = f" (best Jaccard {cap['atp_best']:.2f})" if cap["atp_best"] >= 0.15 else ""
        atp = f"ATP pocket at rank {cap['atp'][0]}." if cap["atp"] else f"ATP pocket not found{near}."
        if cap["p2_j"] >= JAC:
            ref = cap["p2_ref"].split("_p")[1] if cap["p2_ref"] else "?"
            p2 = (f"Pocket 2: rank {cap['p2_rank']} of {n}, Jaccard {cap['p2_j']:.2f} "
                  f"({cap['p2_shared']} of 14 residues), counted for pocket {ref}.")
        else:
            p2 = "Pocket 2 not recovered: no pocket shares a residue." if cap["p2_j"] == 0 else \
                 f"Pocket 2 not recovered (best Jaccard {cap['p2_j']:.2f})."
        cap_html.append(f'<p class="body">{f"{n} pockets. " if n > 1 else ""}{atp} {p2}</p>')
    dc, ep, p2r = seed_summary(c)
    seeds = (f"Across three seeds, pocket 2 is recovered by DeepCoF-MCNN in {sum(v >= JAC for v in dc)} and by "
             f"ESM2+Probe+MCNN in {sum(v >= JAC for v in ep)} (Jaccard ≥ 0.25).")
    html = f"""<section id="aurka-figure">
<p class="eyebrow">Part 3 · AURKA</p>
<h2>AURKA: where the ranked pockets fall</h2>
<div style="position:relative; width:1664px; height:{himg}px">
<img src="__BLOB__" alt="Aurora kinase A Boltz-2 apo structure in three panels with the known ATP pocket, pocket 2 and the predicted pockets of DeepCoF-MCNN, ESM2+Probe+MCNN and P2Rank" style="width:1664px; height:{himg}px; object-fit:contain">
{chr(10).join(pins)}
</div>
<div class="fg-caps">
{chr(10).join(cap_html)}
</div>
<div class="fg-legend">
<div class="fg-item"><div class="lg-atp"></div><p class="note">ATP pocket residues (known)</p></div>
<div class="fg-item"><div class="lg-p2"></div><p class="note">Pocket 2, reference</p></div>
<div class="fg-item"><div class="lg-p3"></div><p class="note">Pocket 3, reference</p></div>
<div class="fg-item"><div class="lg-pred"></div><p class="note">Predicted pocket, #rank</p></div>
</div>
<p class="source">{esc(seeds)}</p>
<aside>Figure for the AURKA analysis. The structure is the Boltz-2 apo prediction of Aurora kinase A, drawn as a Cα trace, with the known ATP pocket (grey), pocket 2 (the 14-residue distal reference pocket, amber ring) and pocket 3 (the reference pocket next to ATP, thin grey ring). Predicted pockets are teal and numbered by rank among all predicted pockets. DeepCoF-MCNN and ESM2+Probe+MCNN return a single pocket for AURKA, so rank 1 is the only rank, and it sits between the ATP pocket and pocket 2. P2Rank returns nine pockets and none of them shares a residue with pocket 2. A pocket recovers a reference pocket when the Jaccard index of the residue sets is at least 0.25 after unknown residues are removed. For DeepCoF-MCNN seed 2026 the pocket shares 5 of the 14 residues of pocket 2 (Jaccard 0.26) but is counted for pocket 3, which it matches better (0.40). {esc(seeds)}</aside>
</section>
"""
    OUT_SLIDE.write_text(html, encoding="utf-8")
    print("wrote", OUT_PANELS, OUT_PANELS.stat().st_size, "bytes;", OUT_SLIDE)


if __name__ == "__main__":
    d, ca, pk, refs, atp, unk = load()
    check(pk, refs, atp, unk)
    if "--selftest" in sys.argv:
        pass
    elif "--slide" in sys.argv:
        build_slide()
    else:
        OUT_FULL.write_text(build_full(), encoding="utf-8")
        print("wrote", OUT_FULL, OUT_FULL.stat().st_size, "bytes")
