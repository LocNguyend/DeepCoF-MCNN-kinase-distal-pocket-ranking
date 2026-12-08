"""Shared helpers for the supplementary figures S3 to S7 (plain SVG from a script, rendered by headless Edge; see f02_framework.py and f03_aurka_structure3d.py).
Output of every figure: figures_out/<stem>.{svg,pdf,png} and <stem>_provenance.json; nothing is overwritten without --force."""
import hashlib, json, pathlib, re, sys
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import f02_framework as F  # noqa: E402
from f02_framework import Fig, INK, GREY, ROOT, PR, OUT, MANU, MINFONT  # noqa: E402

PAN = "#f4f6f9"          # light panel background
BAND = "#e8edf3"         # highlighted row band
SEED_FILL = "#d55e00"    # the model colour of DeepCoF-MCNN (one colour per model)


def sha(p): return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def rel(p): return str(pathlib.Path(p).resolve().relative_to(ROOT))


def svg_text(f, W, H):
    return ('<svg xmlns="http://www.w3.org/2000/svg" width="180mm" height="%.2fmm" viewBox="0 0 %d %d" font-family="%s"><defs>%s</defs>' % (
        180 * H / W, W, H, F.FONT, "".join(f.defs))) + '<rect width="%d" height="%d" fill="#ffffff"/>' % (W, H) + "".join(f.o) + "</svg>"


def md_table(path, first_header):
    """Rows (list of cell lists) of the first markdown table whose header line starts with first_header."""
    lines = pathlib.Path(path).read_text(encoding="utf-8").splitlines(); out = []; on = False
    for ln in lines:
        if not on and ln.startswith("| " + first_header): on = True; continue
        if on:
            if not ln.startswith("|"): break
            cells = [c.strip() for c in ln.strip().strip("|").split("|")]
            if set(cells[0]) <= set("-: "): continue
            out.append(cells)
    return out


def nice_ticks(lo, hi, step):
    import math
    a = math.ceil(lo / step - 1e-9) * step; t = []
    while a <= hi + 1e-9: t.append(round(a, 6)); a += step
    return t


def xaxis(f, x0, x1, y, lo, hi, ticks, label=None, grid_to=None, fmt="%.2f"):
    f.line(x0, y, x1, y, INK, 2)
    sx = lambda v: x0 + (v - lo) / (hi - lo) * (x1 - x0)
    for t in ticks:
        f.line(sx(t), y, sx(t), y + 8, INK, 2); f.text(sx(t), y + 32, fmt % t, 20, False, "middle", INK)
        if grid_to is not None: f.line(sx(t), grid_to, sx(t), y, "#d9dee5", 1.5)
    if label: f.text((x0 + x1) / 2, y + 62, label, 20, False, "middle", INK, maxw=x1 - x0 + 120)
    return sx


def finish(f, W, H, stem, prov, force, selftest_msg=None):
    txt = svg_text(f, W, H)
    import xml.etree.ElementTree as ET
    ET.fromstring(txt)
    assert not f.warn, f.warn
    assert min(f.sizes) >= MINFONT
    return txt


def write(txt, W, H, stem, prov, force):
    OUT.mkdir(exist_ok=True)
    paths = [OUT / (stem + e) for e in (".svg", ".pdf", ".png")] + [OUT / (stem + "_provenance.json")]
    if not force and any(p.exists() for p in paths): sys.exit("refusing to overwrite: " + ", ".join(p.name for p in paths if p.exists()))
    paths[0].write_text(txt, encoding="utf-8")
    import f03_aurka_structure3d as T
    T.render(paths[0], paths[2], paths[1], 180 * H / W * 10)
    paths[3].write_text(json.dumps(prov, indent=1, ensure_ascii=False), encoding="utf-8")
    print("written:", ", ".join(p.name for p in paths))
