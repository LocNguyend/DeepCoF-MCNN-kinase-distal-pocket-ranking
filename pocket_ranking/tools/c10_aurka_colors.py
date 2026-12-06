"""C10: hinh va slide AURKA dung cung bo mau voi trang 3D (c7). Chu da sua lay tu c9.

  python -I -X utf8 pocket_ranking/tools/c10_aurka_colors.py [--selftest]
Vao : (khong ghi de) c3_aurka_figure / c3_aurka_slide qua c9, va c3_aurka_panels_2026-12-01.svg
Ra  : c3_aurka_figure_2026-12-01_v3.svg, c3_aurka_panels_2026-12-01_v3.svg, c3_aurka_slide_2026-12-01_v3.html
Mau: trang = khe ATP, xanh duong = du doan khong duoc tinh, xanh la = du doan duoc tinh, cam day = pocket 2,
cam nhat = pocket 3. Moi hinh tron du doan duoc doi mau theo dung pocket cua no; script kiem tung hinh
(mau cu phai khop hang cua pocket) va doi chieu tap pocket duoc tinh voi c6.
"""
import json, pathlib, re, sys
from xml.etree import ElementTree as ET

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import c3_aurka_figure as F
import c9_aurka_slide_fix as T

RES = F.RES
GUESS, COUNTED, KEY, KEY_PALE, KEY_TEXT, ATP_FILL, ATP_LINE = "#3987E5", "#199E70", "#D95926", "#E39A7D", "#A8421A", "#FFFFFF", "#3A424D"
OLD_EDGE = "#0B3F38"
BALL_EDGE = "#14202B"
OUT_FIG = RES / "c3_aurka_figure_2026-12-01_v3.svg"
OUT_PAN = RES / "c3_aurka_panels_2026-12-01_v3.svg"
OUT_SLIDE = RES / "c3_aurka_slide_2026-12-01_v3.html"
PRED = re.compile(r'<circle cx="[\d.]+" cy="[\d.]+" r="7\.5" fill="(#[0-9A-F]{6})" stroke="' + OLD_EDGE + '" stroke-width="1\\.2"/>')


def one(s, old, new, n=1):
    assert s.count(old) == n, (old, s.count(old), n)
    return s.replace(old, new)


def ball_plan():
    """thu tu cac hinh tron du doan dung nhu F.panel ve: tung panel, pocket xep nguoc, residue tang dan"""
    d, ca, pk, refs, atp, unk = F.load()
    plan, counted = [], set()
    for _, key in F.PANELS:
        for p in reversed([p for p in pk if p["method"] == key]):
            if p["ref"]:
                counted.add((key, p["rank"], p["ref"]))
            plan += [(F.RANK_FILL[min(p["rank"], 9) - 1], COUNTED if p["ref"] else GUESS)] * len([r for r in p["res"] if r in ca])
    m = json.loads((RES / "c6_all_kinases_2026-12-01.json").read_text(encoding="utf-8"))["O14965"]["m"]
    want = {(key, p[0], p[3]) for _, key in F.PANELS for p in m[key]["pk"] if p[3]}
    assert counted == want and len(counted) == 3, (counted, want)
    return plan


def recolor(s, plan):
    it = iter(plan)

    def ball(m):
        old, new = next(it)
        assert m.group(1) == old, ("hinh tron khong khop pocket", m.group(1), old)
        return m.group(0).replace(f'fill="{old}" stroke="{OLD_EDGE}"', f'fill="{new}" stroke="{BALL_EDGE}"')

    head, sep, legend = s, "", ""
    if "Predicted pocket, #rank" in s:                       # hinh day du: dong chu giai nam cuoi
        i = s.rindex(f'<circle cx="52"')
        head, legend = s[:i], s[i:]
    head, n = PRED.subn(ball, head, count=len(plan))
    assert n == len(plan) and next(it, None) is None and not PRED.search(head), n
    s = head + legend
    # khe ATP: bi trang vien dam
    s, n = re.subn(r'r="7\.5" fill="' + F.SLATE + r'" stroke="#F7F8F5" stroke-width="1\.4"',
                   f'r="7.5" fill="{ATP_FILL}" stroke="{ATP_LINE}" stroke-width="2"', s)
    assert n == 19 * 3, n
    # pocket 3 (vong nhat) va pocket 2 (vong cam)
    s, n = re.subn(r'fill="none" stroke="' + F.GREY + r'" stroke-width="2\.4"', f'fill="none" stroke="{KEY_PALE}" stroke-width="2.6"', s)
    assert n >= 3, n
    s = s.replace(f'fill="none" stroke="{F.AMBER}" stroke-width="3.6"', f'fill="none" stroke="{KEY}" stroke-width="3.8"')
    s = s.replace(f'stroke="{F.AMBER}" stroke-width="1.6"', f'stroke="{KEY}" stroke-width="1.6"')
    s = s.replace(f'fill="{F.AMBER}"', f'fill="{KEY_TEXT}"')
    assert F.AMBER not in s
    return s


def figure(plan):
    s = recolor(T.fix_svg(), plan)
    # chu giai: bon muc + muc "duoc tinh"
    s, n = re.subn(r'<circle cx="52" cy="([\d.]+)" r="7\.5" fill="' + F.SLATE + '"/>',
                   lambda m: f'<circle cx="52" cy="{m[1]}" r="7.5" fill="{ATP_FILL}" stroke="{ATP_LINE}" stroke-width="2"/>', s)
    assert n == 1, n
    s = one(s, ">ATP pocket residues (known, removed from the list)</text>", ">White: known ATP pocket (given in advance)</text>")
    m = re.search(r'<circle cx="1310" cy="([\d.]+)" r="7\.5" fill="' + F.RANK_FILL[0] + '" stroke="' + OLD_EDGE + r'" stroke-width="1\.2"/>', s)
    label = re.search(r'<text x="1328\.0"[^>]*>Predicted pocket, #rank</text>', s)
    assert m and label
    blue = m.group(0).replace(f'cx="1310"', 'cx="1292"').replace(F.RANK_FILL[0], GUESS).replace(OLD_EDGE, BALL_EDGE)
    green = blue.replace('cx="1292"', 'cx="1640"').replace(GUESS, COUNTED)
    t_blue = label.group(0).replace('x="1328.0"', 'x="1308.0"').replace("Predicted pocket, #rank", "Blue: prediction, not counted")
    t_green = label.group(0).replace('x="1328.0"', 'x="1656.0"').replace("Predicted pocket, #rank", "Green: counted")
    s = s.replace(m.group(0), blue + "\n" + green).replace(label.group(0), t_blue + "\n" + t_green)
    # panel P2Rank co mot bi xanh la: phai noi vi sao
    base = re.search(r'<text x="1248\.0" y="760\.0"', s)
    assert base is None
    prev = re.search(r'<text x="1248\.0" y="728\.0"[^>]*>no predicted pocket shares a residue with it</text>', s)
    assert prev
    extra = prev.group(0).replace('y="728.0"', 'y="760.0"').replace("no predicted pocket shares a residue with it",
                                                                   "#7 (green) counts for pocket 6, not drawn")
    s = s.replace(prev.group(0), prev.group(0) + "\n" + extra)
    ET.fromstring(s.encode("utf-8"))
    return s


def slide():
    html = T.SRC.read_text(encoding="utf-8")
    for old, new, n in T.FIXES:
        html = one(html, old, new, n)
    html = one(html, "no pocket shares a residue.</p>", "no pocket shares a residue. #7 (green) counts for pocket 6.</p>")
    html = one(html, '<p class="fg-p2" style="', f'<p class="fg-p2" style="color:{KEY_TEXT}; ', 3)
    # o mau trong chu giai dinh nghia o CSS cua deck, nen ghi de ngay tai the
    dot = f"border-color:{BALL_EDGE}; background:"
    html = one(html, '<div class="lg-atp"></div><p class="note">ATP pocket residues (known)</p>',
               f'<div class="lg-atp" style="background:{ATP_FILL}; box-shadow:0 0 0 2px {ATP_LINE}"></div><p class="note">White: known ATP pocket</p>')
    html = one(html, '<div class="lg-p2"></div>', f'<div class="lg-p2" style="border-color:{KEY}"></div>')
    html = one(html, '<div class="lg-p3"></div>', f'<div class="lg-p3" style="border-color:{KEY_PALE}"></div>')
    html = one(html, '<div class="lg-pred"></div><p class="note">Predicted pocket, #rank</p></div>',
               f'<div class="lg-pred" style="{dot}{GUESS}"></div><p class="note">Prediction, not counted (#rank)</p></div>\n'
               f'<div class="fg-item"><div class="lg-pred" style="{dot}{COUNTED}"></div><p class="note">Prediction, counted</p></div>')
    html = one(html, "with the known ATP pocket (grey), pocket 2 (the 14-residue distal reference pocket, amber ring)",
               "with the known ATP pocket (white), pocket 2 (the 14-residue distal reference pocket, thick orange ring)")
    html = one(html, "(another reference pocket, thin grey ring)", "(another reference pocket, thin pale orange ring)")
    html = one(html, "Predicted pockets are teal and numbered",
               "Predicted pockets are blue, or green when counted for a reference pocket, and are numbered")
    html = one(html, "none of them shares a residue with pocket 2.",
               "none of them shares a residue with pocket 2. Its pocket 7 is green because it is counted for pocket 6, which is not drawn.")
    return html


def main():
    T.check()
    plan = ball_plan()
    panels = recolor((RES / "c3_aurka_panels_2026-12-01.svg").read_text(encoding="utf-8"), plan)
    ET.fromstring(panels.encode("utf-8"))
    fig, html = figure(plan), slide()
    print(f"selftest ok: {len(plan)} bi du doan dung pocket, 3 pocket duoc tinh khop c6, 57 bi ATP; ca hai SVG la XML hop le")
    if "--selftest" in sys.argv:
        return
    for path, text in ((OUT_FIG, fig), (OUT_PAN, panels), (OUT_SLIDE, html)):
        path.write_text(text, encoding="utf-8", newline="\n")
        print("wrote", path.name, path.stat().st_size, "bytes")


if __name__ == "__main__":
    main()
