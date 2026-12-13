"""Cut a BioRender icon sheet (3 columns x 2 rows, plain white background) into transparent PNG icons.
Background = pixels connected to the cell border whose distance from the border colour is below 28 (queue-based fill; white inside an icon stays).
  python -X utf8 figures_code/f01_icons_cut.py figures_assets/biorender_kinase_sheet_2026-12-09.jpg figures_assets/icons_kinase kinase_open kinase_drug_cleft kinase_drug_distal substrate substrate_P kinase_off
"""
import sys, collections, pathlib
import numpy as np
from PIL import Image, ImageFilter

def cut(src, outdir, names, cols=3, rows=2):
    im = Image.open(src).convert("RGB"); W, H = im.size; out = pathlib.Path(outdir); out.mkdir(parents=True, exist_ok=True)
    res = []
    for k, nm in enumerate(names):
        c, r = k % cols, k // cols
        cell = np.asarray(im.crop((c * W // cols, r * H // rows, (c + 1) * W // cols, (r + 1) * H // rows))).astype(int)
        h, w, _ = cell.shape; bg = np.median(np.concatenate([cell[0], cell[-1], cell[:, 0], cell[:, -1]]), axis=0)
        far = np.abs(cell - bg).sum(2) > 28
        seen = np.zeros((h, w), bool); q = collections.deque()
        for x in range(w):
            for y in (0, h - 1):
                if not far[y, x] and not seen[y, x]: seen[y, x] = True; q.append((y, x))
        for y in range(h):
            for x in (0, w - 1):
                if not far[y, x] and not seen[y, x]: seen[y, x] = True; q.append((y, x))
        while q:
            y, x = q.popleft()
            for dy, dx in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                yy, xx = y + dy, x + dx
                if 0 <= yy < h and 0 <= xx < w and not seen[yy, xx] and not far[yy, xx]: seen[yy, xx] = True; q.append((yy, xx))
        alpha = Image.fromarray(((~seen) * 255).astype(np.uint8)).filter(ImageFilter.GaussianBlur(1.0))
        rgba = Image.fromarray(cell.astype(np.uint8)).convert("RGBA"); rgba.putalpha(alpha)
        bb = alpha.point(lambda v: 255 if v > 40 else 0).getbbox(); pad = 6
        rgba = rgba.crop((max(0, bb[0] - pad), max(0, bb[1] - pad), min(w, bb[2] + pad), min(h, bb[3] + pad)))
        rgba.save(out / (nm + ".png")); res.append((nm, rgba.size))
    return res

if __name__ == "__main__":
    for nm, sz in cut(sys.argv[1], sys.argv[2], sys.argv[3:]): print(nm, sz)
