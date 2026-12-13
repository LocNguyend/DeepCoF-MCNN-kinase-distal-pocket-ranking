"""Figure 1 candidate, version 9 (2026-12-13): version 8 laid out in landscape.  Top row a, b and c (c without boxes), bottom row d, and the
question of the study in its own filled panel at the end of the reading path.  Panels a, b and d are those of version 8.
Output: figures_out/f01_kinase_biology_v9.{svg,pdf,png} and _provenance.json.
  python -X utf8 figures_code/f01_kinase_biology_v9.py [--selftest] [--force]
"""
import argparse, hashlib, json, pathlib, sys
import xml.etree.ElementTree as ET
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import f02_framework as F  # noqa: E402
from f02_framework import Fig, OUT, ROOT  # noqa: E402
from f01_kinase_biology import pcirc  # noqa: E402
from f01_kinase_biology_v5 import img, target, SHEET, TINTS  # noqa: E402
import f01_kinase_biology_v8 as V  # noqa: E402
import f01_kinase_biology_v5 as V5  # noqa: E402
V5.ICONS = V5.ICONS.parent / "icons_kinase_2d"                  # flat copies made by f01_icons_flat2d.py; every icon is drawn by V5.img

W, H, MM = 1900, 1270, 270                                 # 270 mm: width of a landscape journal page
FILL = "#0B6B50"                                           # panel of the question; white text on it
X = 1420                                                   # left edge of column c and of the question panel


def panel_c(f):
    V.title(f, X, 44, "c", "What the phosphate changes", 470)
    for ry, head, before, after, words in ((120, "switches the target on", dict(), dict(active=True, p=True), ("inactive", "active")),
                                           (342, "switches the target off", dict(active=True), dict(off=True, p=True), ("active", "inactive"))):
        f.text(X + 225, ry, head, 22, True, "middle", V.BLACK, maxw=440)
        for dx, kw, word in ((110, before, words[0]), (340, after, words[1])):
            target(f, X + dx, ry + 40, 100, **kw)
            f.text(X + dx, ry + 154, word, 22, kw.get("active", False), "middle", V.BLACK, maxw=150)
        V.line_arrow(f, X + 185, ry + 72, X + 265, ry + 72)
    f.text(X + 225, 564, "starts a chain", 22, True, "middle", V.BLACK, maxw=440)
    for i, t in enumerate((TINTS[0], TINTS[3], TINTS[4])):
        x = X + 50 + 112 * i
        img(f, "kinase_open", x, 594, 60, t)
        if i: pcirc(f, x + 23, 598, 12)
        V.line_arrow(f, x + 36, 630, x + 76, 630)
    V.nucleus(f, X + 400, 630, 24)
    f.text(X + 225, 716, "kinase after kinase", 22, False, "middle", V.BLACK, maxw=300)


def panel_question(f):
    x0, w, cy = X + 35, 390, 978
    V.line_arrow(f, 1380, 1140, x0 - 1, 1140)                                                # from "in another pocket"
    f.rect(x0, 892, w, 360, fill=FILL, stroke="none", sw=0, rx=22)
    cx = x0 + w // 2
    f.circ(cx, cy, 72, fill="#ffffff")
    h = img(f, "kinase_open", cx + 5, cy - 57, 96)
    f.circ(cx + 20, cy - 57 + h * 0.47, 18, stroke=V.BLUEB, sw=3, dash="5 3")
    for x, y in ((cx - 27, cy - 37), (cx - 30, cy + 38)):
        f.circ(x, y, 18, fill="#ffffff", stroke=V.GREENB, sw=3, dash="6 3"); f.text(x, y + 8, "?", 24, True, "middle", V.GREENB)
    for i, t in enumerate(("Can we find a", "drug pocket outside", "the ATP cleft?")):
        f.text(cx, 1110 + 43 * i, t, 34, True, "middle", "#ffffff", maxw=370)


def build():
    f = Fig()
    f.defs.extend(V.build().defs)                                                            # gradients of version 8
    f.add('<rect width="%d" height="%d" fill="#ffffff"/>' % (W, H))
    V.panel_a(f); V.panel_b(f); panel_c(f)
    f.add('<g transform="translate(0,-312)">'); V.panel_d(f, question=False); f.add('</g>')
    panel_question(f)
    return f


def svg_text(f):
    return ('<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="%dmm" height="%.2fmm" viewBox="0 0 %d %d" font-family="%s"><defs>%s</defs>' % (
        MM, MM * H / W, W, H, F.FONT, "".join(f.defs))) + "".join(f.o) + "</svg>"


def check():
    f = build(); txt = svg_text(f); ET.fromstring(txt)
    assert not f.warn, f.warn
    assert min(f.sizes) * MM / W / 0.3528 >= 7 and MM * H / W <= 185    # at least 7 pt on a landscape page, fits its height
    assert txt.count("<image") == 38, txt.count("<image")               # the same icons as version 8
    return f, txt


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true"); ap.add_argument("--force", action="store_true")
    a = ap.parse_args(); f, txt = check()
    if a.selftest:
        print("selftest OK: valid SVG %dx%d (%dx%.0f mm), %d text items, smallest %.1f pt" % (W, H, MM, MM * H / W, len(f.sizes), min(f.sizes) * MM / W / 0.3528)); return
    OUT.mkdir(exist_ok=True)
    stem = OUT / "f01_kinase_biology_v9"
    paths = [stem.with_suffix(e) for e in (".svg", ".pdf", ".png")] + [OUT / "f01_kinase_biology_v9_provenance.json"]
    if not a.force and any(p.exists() for p in paths): sys.exit("refusing to overwrite: " + ", ".join(p.name for p in paths if p.exists()))
    paths[0].write_text(txt, encoding="utf-8")
    import f03_aurka_structure3d as T
    T.render(paths[0], paths[2], paths[1], MM * H / W * 10, MM)
    prov = dict(figure="Protein kinase signalling and inhibitors (schematic), candidate Figure 1, landscape", script=pathlib.Path(__file__).name,
                renderer="headless Microsoft Edge",
                inputs={"BioRender flat icon sheet (AI draft, 2026-12-13, session 62388ad4-1cf6-47c9-8e22-0b524049b64c)": dict(path=str(SHEET.relative_to(ROOT)), sha256=hashlib.sha256(SHEET.read_bytes()).hexdigest())},
                notes=["icons are schematic, flattened to two colours (f01_icons_flat2d.py); colour tints are recolourings of one icon",
                       "to cite in the caption: phosphorylation activates or inactivates; ATP-site inhibitors hit many kinases and allosteric ones can be more selective"])
    paths[3].write_text(json.dumps(prov, indent=1, ensure_ascii=False), encoding="utf-8"); print("written:", ", ".join(p.name for p in paths))


if __name__ == "__main__":
    main()
