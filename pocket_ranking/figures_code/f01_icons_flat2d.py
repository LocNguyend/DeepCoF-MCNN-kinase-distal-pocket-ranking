"""Flat 2D copies of the BioRender icons: every opaque pixel becomes either the fill or the outline colour of its object, so the shading bands disappear.
Shapes and transparency are unchanged.  Objects: the protein body and, where present, the purple drug.
Input: figures_assets/icons_kinase_flat/*.png.  Output: figures_assets/icons_kinase_2d/*.png (rewritten each run).
  python -X utf8 figures_code/f01_icons_flat2d.py
"""
import pathlib
import numpy as np
from PIL import Image

ASSETS = pathlib.Path(__file__).resolve().parents[1] / "figures_assets"


def flatten(a):
    """a: RGBA array. Returns the flat copy."""
    rgb = a[..., :3].astype(int); r, g, b = rgb[..., 0], rgb[..., 1], rgb[..., 2]
    lum = 0.299 * r + 0.587 * g + 0.114 * b
    opaque = a[..., 3] > 0
    purple = (r - g > 20) & (b - g > 40)
    out = a.copy()
    parts = [p for p in (opaque & purple, opaque & ~purple) if (p & (a[..., 3] > 250)).sum() >= 2000]
    for part in parts if len(parts) == 2 else [opaque]:   # a lone object also takes its soft edge pixels
        core = part & (a[..., 3] > 250)
        fill = np.median(rgb[core], axis=0)
        line = np.median(rgb[core & (lum <= np.percentile(lum[core], 4))], axis=0)
        lf, ll = (np.dot((0.299, 0.587, 0.114), c) for c in (fill, line))
        cut = ll + 0.4 * (lf - ll)                          # below the shading bands, above the outline
        out[part & (lum > cut), :3] = fill.round()
        out[part & (lum <= cut), :3] = line.round()
    return out


if __name__ == "__main__":
    dst = ASSETS / "icons_kinase_2d"; dst.mkdir(exist_ok=True)
    for p in sorted((ASSETS / "icons_kinase_flat").glob("*.png")):
        a = np.array(Image.open(p).convert("RGBA")); o = flatten(a)
        n = len(np.unique(o[o[..., 3] > 0][:, :3], axis=0))
        assert n <= 4 and (o[..., 3] == a[..., 3]).all(), (p.name, n)      # two colours per object, silhouette untouched
        Image.fromarray(o).save(dst / p.name); print(p.name, n, "colours")
