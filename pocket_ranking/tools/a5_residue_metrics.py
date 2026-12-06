"""A5: tinh lai thuoc do MUC RESIDUE (macro/micro AUPR, AUROC) tren nhan nam trang thai cua giai doan A,
sau R9 (unknown-C) va R10 (loc chat luong cau truc). Residue unknown-A/B/C bi LOAI khoi moi thuoc do (R6
cua pocket_ranking/02_rules_label_2026-12-01.md), khong tinh la am.

  python -I -X utf8 a5_residue_metrics.py --root <goc du an> --labels <a1_label_states_*.tsv> NAME=pred.tsv [...]
  python -I -X utf8 a5_residue_metrics.py --root <goc du an> --selftest

Ham do dung lai NGUYEN tools/report_metrics.py (avg_precision, auroc, load_pred) nen so sanh duoc voi so
da cong bo o experiments/results/e1_scores_typeIV58_*.md. Khac e1_score_typeIV58.py dung mot cho: mau so.
  e1 (da cong bo): 58 protein, 35.188 residue, duong = cot pos cua c1_protein_labels_typeIV58.tsv.
  a5 (nhan moi)  : chi protein co in_curated=1, va chi residue co trang thai positive HOAC negative.
Vi mau so khac nhau, hai bang KHONG so sanh truc tiep duoc; bao canh nhau va noi ro mau so.

shortcut: khong bootstrap, khong khoang tin cay - bang nay chi de thay mau so moi doi so bao nhieu;
nang cap khi nao: neu con so nay vao bai thi them cluster bootstrap nhu endpoint pocket.
Ra: bang markdown tren stdout (va vao --out neu co).
"""
import argparse, csv, datetime, importlib.util, os, random, sys
from collections import defaultdict

FOLDS, DRAWS, SEED = "01234", 200, 2026


def load_rm(root):
    p = os.path.join(root, "tools", "report_metrics.py")
    spec = importlib.util.spec_from_file_location("rm", p)
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


def ranges(s):
    """{1,2,3,7} -> "1-3,7" (de file nhan gon, up len server duoc)."""
    s, out, i = sorted(s), [], 0
    while i < len(s):
        j = i
        while j + 1 < len(s) and s[j + 1] == s[j] + 1:
            j += 1
        out.append(f"{s[i]}-{s[j]}" if j > i else f"{s[i]}"); i = j + 1
    return ",".join(out)


def unranges(t):
    out = set()
    for p in t.split(","):
        if not p:
            continue
        a, _, b = p.partition("-")
        out |= set(range(int(a), int(b or a) + 1))
    return out


def read_labels(path):
    """length, pos, keep (positive + negative), cluster, fold; chi protein in_curated.
    Nhan dang ca a1_label_states_*.tsv (day du) lan a5_label_compact_*.tsv (dang khoang)."""
    rows = list(csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"))
    compact = "keep" in rows[0]
    length, pos, keep, cluster, fold = {}, {}, {}, {}, {}
    for r in rows:
        if not compact and r["in_curated"] != "1":
            continue
        u, L = r["uniprot"], int(r["length"])
        if compact:
            pos[u], keep[u] = unranges(r["pos"]), unranges(r["keep"])
        else:
            ids = lambda c: {int(x) for x in r[c].split(",") if x}
            pos[u] = ids("pos")
            keep[u] = set(range(1, L + 1)) - (ids("unknown_a") | ids("unknown_b") | ids("unknown_c"))  # R6
        length[u], cluster[u], fold[u] = L, r["cluster"], r["fold"]
        assert pos[u] <= keep[u] and max(keep[u]) <= L, u
    return length, pos, keep, cluster, fold


def write_compact(src, dst):
    length, pos, keep, cluster, fold = read_labels(src)
    rows = [dict(uniprot=u, length=length[u], cluster=cluster[u], fold=fold[u],
                 pos=ranges(pos[u]), keep=ranges(keep[u])) for u in sorted(length)]
    with open(dst, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
    assert read_labels(dst) == (length, pos, keep, cluster, fold), "ban gon khong khop ban day du"
    print(f"{dst}: {len(rows)} protein, {os.path.getsize(dst)} byte, doc lai khop ban day du")


def read_old_labels(root):
    """Nhan da cong bo: 58 protein, moi residue cua moi chuoi vao mau so (de tai dung so cua e1)."""
    ds = os.path.join(root, "dataset_v2")
    c1 = list(csv.DictReader(open(os.path.join(ds, "c1_protein_labels_typeIV58.tsv"), encoding="utf-8"), delimiter="\t"))
    sp = {r["uniprot"]: r for r in csv.DictReader(open(os.path.join(ds, "c4_split_k5_human58.tsv"), encoding="utf-8"), delimiter="\t")}
    length = {r["uniprot"]: int(r["length"]) for r in c1}
    pos = {r["uniprot"]: {int(i) for i in r["pos"].split(",") if i} for r in c1}
    keep = {u: set(range(1, L + 1)) for u, L in length.items()}
    return length, pos, keep, {u: sp[u]["cluster_id"] for u in length}, {u: sp[u]["outer_fold"] for u in length}


def flat(rm, units, pos, keep, pred):
    y, s = [], []
    for u in units:
        for p in sorted(keep[u]):
            y.append(1 if p in pos[u] else 0)
            s.append(pred[u][p - 1])
    return y, s


def cells(rm, pos, keep, cluster, fold, pred):
    units = sorted(keep)
    per = {}
    for u in units:
        y, s = flat(rm, [u], pos, keep, pred)
        per[u] = rm.avg_precision(y, s)
    by_cl = defaultdict(list)
    for u in units:
        by_cl[cluster[u]].append(per[u])
    y, s = flat(rm, units, pos, keep, pred)
    out = [sum(sum(v) / len(v) for v in by_cl.values()) / len(by_cl), sum(per.values()) / len(per),
           rm.avg_precision(y, s), rm.auroc(y, s)]
    for f in FOLDS:
        out.append(rm.avg_precision(*flat(rm, [u for u in units if fold[u] == f], pos, keep, pred)))
    out.append(rm.avg_precision(*flat(rm, [u for u in units if fold[u] != "0"], pos, keep, pred)))
    return out


def random_level(rm, lab, draws=DRAWS):
    """Muc ngau nhien: trung binh moi cot qua {draws} lan boc diem deu, seed {seed} - dung cach cua
    tools/e1_score_typeIV58.py de doc duoc bang nay giong het bang da cong bo."""
    length, pos, keep, cluster, fold = lab
    rng = random.Random(SEED)
    acc = None
    for _ in range(draws):
        pred = {u: [rng.random() for _ in range(length[u])] for u in sorted(length)}
        v = cells(rm, pos, keep, cluster, fold, pred)
        acc = v if acc is None else [a + b for a, b in zip(acc, v)]
    return [x / draws for x in acc]


COLS = ["macro AUPR by cluster", "macro AUPR by protein", "micro AUPR", "AUROC"] + \
       [f"micro AUPR fold {f}" for f in FOLDS] + ["micro AUPR without fold 0"]


def table(rows, head):
    L = [head, "", "| model | " + " | ".join(COLS) + " |", "|---" * (len(COLS) + 1) + "|"]
    for name, v in rows:
        L.append(f"| {name} | " + " | ".join("nan" if x != x else f"{x:.4f}" for x in v) + " |")
    return L


def selftest(root):
    rm = load_rm(root)
    length, pos, keep, cluster, fold = read_old_labels(root)
    assert len(length) == 58 and sum(len(v) for v in pos.values()) == 1295
    assert sum(len(v) for v in keep.values()) == 35188
    assert ranges({1, 2, 3, 7, 9, 10}) == "1-3,7,9-10" and unranges("1-3,7,9-10") == {1, 2, 3, 7, 9, 10}
    assert unranges(ranges(set(range(5, 40)) | {99})) == set(range(5, 40)) | {99}
    lab = (length, pos, keep, cluster, fold)
    r5 = random_level(rm, lab, draws=5)
    rate = sum(len(v) for v in pos.values()) / sum(len(v) for v in keep.values())
    assert abs(r5[2] - rate) < 0.01 and abs(r5[3] - 0.5) < 0.03, (r5[2], rate, r5[3])
    print("selftest ok: doc duoc nhan da cong bo (58 protein, 35.188 residue, 1.295 duong), ham do cua report_metrics, va ma khoang")
    return rm


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
    ap.add_argument("--labels")
    ap.add_argument("--out")
    ap.add_argument("--write-compact", dest="write_compact")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("preds", nargs="*")
    a = ap.parse_args()
    root = os.path.abspath(a.root)
    if a.selftest:
        selftest(root)
        return
    if a.write_compact:
        write_compact(a.labels, a.write_compact)
        return
    rm = load_rm(root)
    new = read_labels(a.labels)
    old = read_old_labels(root)
    rows_new, rows_old = [], []
    for spec in a.preds:
        name, path = spec.split("=", 1)
        for lab, rows in ((new, rows_new), (old, rows_old)):
            length, pos, keep, cluster, fold = lab
            pred = rm.load_pred(path, length)
            rows.append((name, cells(rm, pos, keep, cluster, fold, pred)))
    for lab, rows in ((new, rows_new), (old, rows_old)):
        rows.append((f"random scores (mean of {DRAWS} draws)", random_level(rm, lab)))
    today = datetime.date.today().isoformat()
    nL, nP, nK = len(new[0]), sum(len(v) for v in new[1].values()), sum(len(v) for v in new[2].values())
    oL, oP, oK = len(old[0]), sum(len(v) for v in old[1].values()), sum(len(v) for v in old[2].values())
    L = [f"A5 thuoc do muc residue, {today}, pocket_ranking/tools/a5_residue_metrics.py",
         f"Nhan moi: {os.path.basename(a.labels)}", ""] + \
        table(rows_new, f"## Nhan moi (sau R9 + R10): {nL} protein, {nK} residue vao mau so, {nP} duong "
                        f"({nP / nK:.2%}); residue unknown da bi loai theo R6") + [""] + \
        table(rows_old, f"## Nhan da cong bo, de doi chieu: {oL} protein, {oK} residue, {oP} duong ({oP / oK:.2%})") + \
        ["", "Hai bang KHONG so sanh truc tiep duoc: mau so khac nhau (so protein va so residue deu khac).",
         "Bang duoi phai trung so o experiments/results/e1_scores_typeIV58_*.md cho cung file du doan."]
    txt = "\n".join(L) + "\n"
    if a.out:
        open(a.out, "w", encoding="utf-8").write(txt)
    print(txt)


if __name__ == "__main__":
    main()
