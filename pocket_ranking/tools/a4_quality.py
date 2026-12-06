"""A4: bang CHAT LUONG cua tung entry cau truc, de quy tac R10 cua
pocket_ranking/02_rules_label_2026-12-01.md loc entry truoc khi gan nhan.

  python -I -X utf8 pocket_ranking/tools/a4_quality.py [--selftest]

Chi doc phan HEADER cua moi file (dung truoc "_atom_site."), lay:
  method      : _exptl.method (noi bang "+" neu entry co nhieu phuong phap)
  resolution  : gia tri dau tien khac "?" trong _refine.ls_d_res_high ->
                _reflns.d_resolution_high -> _em_3d_reconstruction.resolution
  r_free      : _refine.ls_R_factor_R_free (CHI ghi lai, R10 khong dung lam cua)

Khong dung read_cat() cua tools/c1_merge_typeIV58.py vi ham do giai nen ca file moi lan goi;
o day can 3 category tren ~4.400 file nen doc header mot lan roi tu tach (ho tro ca dang loop_
va dang key-value y nhu read_cat).
Du lieu ngoai (file cau truc): chi doc, khong bao gio chay hay import.
Ra: pocket_ranking/results/a4_quality_<date>.tsv
"""
import collections, csv, datetime, gzip, pathlib, re, sys

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DS = ROOT / "dataset_v2"
OUT = HERE.parent / "results"
TOK = re.compile(r"'[^']*'|\"[^\"]*\"|\S+")
RES_FIELDS = ("_refine.ls_d_res_high", "_reflns.d_resolution_high", "_em_3d_reconstruction.resolution")


def header(path):
    """Cac dong header cua mmCIF, dung ngay truoc bang toa do."""
    lines = []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("_atom_site."):
                break
            lines.append(line.rstrip("\n"))
    return lines


def vals(lines, key):
    """Moi gia tri cua mot item mmCIF, ca dang loop_ lan dang key-value; "?" va "." bi bo."""
    unq = lambda x: x[1:-1] if len(x) > 1 and x[0] in "\"'" and x[-1] == x[0] else x
    prefix = key.rsplit(".", 1)[0] + "."
    out = []
    for i, l in enumerate(lines):
        if not l.startswith(key):
            continue
        if i and lines[i - 1].strip() == "loop_" or (i and lines[i - 1].startswith(prefix) and _in_loop(lines, i)):
            names, j = [], i
            while j > 0 and lines[j - 1].startswith(prefix):      # ve dau khoi ten cot
                j -= 1
            while j < len(lines) and lines[j].startswith(prefix):
                names.append(lines[j].split()[0]); j += 1
            col = names.index(key)
            buf = []
            while j < len(lines) and not lines[j].startswith(("#", "loop_", "_")):
                buf += [unq(x) for x in TOK.findall(lines[j])]
                while len(buf) >= len(names):
                    out.append(buf[col]); buf = buf[len(names):]
                j += 1
        else:
            t = TOK.findall(l)
            out.append(unq(t[1]) if len(t) > 1 else "")
        break
    return [v for v in out if v not in ("?", ".", "")]


def _in_loop(lines, i):
    """Khoi ten cot bat dau ngay sau mot dong loop_."""
    j = i
    while j > 0 and lines[j - 1].startswith(lines[i].rsplit(".", 1)[0] + "."):
        j -= 1
    return j > 0 and lines[j - 1].strip() == "loop_"


def quality(path):
    h = header(path)
    res, src = None, ""
    for k in RES_FIELDS:
        v = vals(h, k)
        if v:
            try:
                res, src = float(v[0]), k
                break
            except ValueError:
                pass
    return dict(method="+".join(vals(h, "_exptl.method")) or "?",
                resolution="" if res is None else f"{res:g}", res_field=src,
                r_free=(vals(h, "_refine.ls_R_factor_R_free") or [""])[0])


def entry_paths():
    """id -> duong dan; entry co o ca hai folder thi lay ban o structures/ (y nhu a1)."""
    p = {q.name.split(".")[0]: q for q in (DS / "structures").glob("*.cif.gz")}
    for q in (DS / "structures_mut").glob("*.cif.gz"):
        p.setdefault(q.name.split(".")[0], q)
    return p


def selftest():
    one = lambda n: quality((DS / "structures" / f"{n}.cif.gz"))
    assert one("1Q8U")["resolution"] == "1.9", one("1Q8U")
    assert one("1KV1")["resolution"] == "2.5", one("1KV1")
    assert "X-RAY" in one("1Q8U")["method"], one("1Q8U")
    loop = ["loop_", "_exptl.entry_id", "_exptl.method", "1ABC 'X-RAY DIFFRACTION'", "1ABC 'NEUTRON DIFFRACTION'", "#"]
    assert vals(loop, "_exptl.method") == ["X-RAY DIFFRACTION", "NEUTRON DIFFRACTION"], vals(loop, "_exptl.method")
    kv = ["_refine.ls_d_res_high   2.46", "_refine.ls_R_factor_R_free ?"]
    assert vals(kv, "_refine.ls_d_res_high") == ["2.46"] and vals(kv, "_refine.ls_R_factor_R_free") == []
    print("selftest ok: doc duoc dang key-value va dang loop_, do phan giai 1Q8U 1,9 A va 1KV1 2,5 A")


def main():
    paths = entry_paths()
    OUT.mkdir(parents=True, exist_ok=True)
    today = datetime.date.today().isoformat()
    recs, bad = [], []
    for n, e in enumerate(sorted(paths)):
        try:
            q = quality(paths[e])
        except Exception as ex:                                   # entry loi (vd 9AAA) khong duoc lam dung ca lan chay
            bad.append(f"{e}: {type(ex).__name__}")
            q = dict(method="?", resolution="", res_field="", r_free="")
        recs.append(dict(id=e, folder=paths[e].parent.name, **q))
        if n % 500 == 499:
            print(f"{n + 1} / {len(paths)} entry", flush=True)
    f = OUT / f"a4_quality_{today}.tsv"
    with open(f, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(recs[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(recs)
    meth = collections.Counter(r["method"] for r in recs)
    nores = [r for r in recs if not r["resolution"]]
    res = sorted(float(r["resolution"]) for r in recs if r["resolution"])
    L = [f"A4 chat luong entry, {today}: {len(recs)} entry; bang {f.relative_to(ROOT).as_posix()}",
         "", "Phuong phap: " + "; ".join(f"{k} {v}" for k, v in meth.most_common()),
         f"Khong co do phan giai nao doc duoc: {len(nores)} entry" + (f" ({', '.join(r['id'] for r in nores[:20])}...)" if nores else ""),
         f"Do phan giai: min {res[0]:g}, trung vi {res[len(res) // 2]:g}, max {res[-1]:g} A",
         "", "So entry theo nguong (de quy tac R10 chon nguong, KHONG phai ket qua nhan):",
         ] + [f"  <= {t:g} A: {sum(1 for x in res if x <= t)} / {len(recs)}" for t in (2.0, 2.5, 3.0, 3.5, 4.0)] + [
         "", f"r_free doc duoc o {sum(1 for r in recs if r['r_free'])} / {len(recs)} entry; R10 CHI ghi lai, khong dung lam cua (xem ly do o A9)",
         f"Entry doc loi: {len(bad)}" + (f" ({'; '.join(bad)})" if bad else "")]
    (OUT / f"a4_summary_{today}.txt").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    selftest() if "--selftest" in sys.argv else main()
