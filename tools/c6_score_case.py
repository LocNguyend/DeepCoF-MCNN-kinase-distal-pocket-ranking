"""C6: quy tac cham diem cho ca danh gia AURKA, KHAI BAO TRUOC khi co model.

Ly do phai khai bao truoc: model cho diem tung residue, nen "model chi dung tui
2" khong co nghia gi cho den khi chot truoc lay bao nhieu residue va tinh dung
the nao. Chot sau khi thay ket qua thi nguoi doc coi la chon cho khop.

Chay KHONG tham so de IN RA ban khai bao (va cac bo residue no dung), truoc khi
co model:
  python -I -X utf8 tools/c6_score_case.py

Cham diem khi da co du doan (dinh dang giong report_metrics.py: TSV cot
uniprot, position, score):
  python -I -X utf8 tools/c6_score_case.py wt=wt.tsv \
      mut:T287A=m1.tsv mut:C290A=m2.tsv seed:2=s2.tsv seed:3=s3.tsv

=== BAN KHAI BAO ===

Dich: 14 residue cua TUI 2 cua AURKA (166-206). Doi chung: 56 residue cua TUI 1
(khe ATP, 137-291). Hai bo lay tu cung mot buoc gom tui voi c5 (Jaccard >= 0,5
tren toan bo 202 cau truc), nen khong co con so nao duoc chon rieng cho file nay.

A. Model co chi vao tui 2 khong?
   top-k precision va recall, k thuoc THANG {10, 15, 20, 30, 50}. Bao ca thang,
   KHONG chon mot k, nen khong co cho nao de chon cho khop. Kem AP (tui 2 la
   duong, toan protein la mau) va muc ky vong neu cham diem ngau nhien.

B. Model co UU TIEN tui 2 hon khe ATP khong?  <- phep thu phan biet
   AUROC cua residue tui 2 (duong) so voi residue tui 1 (am), bo residue thuoc
   ca hai. 0,5 = khong uu tien. Day la cho phan biet "model tim dung tui 2" voi
   "model tim ra khe nut de gan thuoc nhu moi model khac": mot model chi biet
   khe ATP se cho AUROC <= 0,5 o day du top-k o phan A co the van cao.

C. Doi chung am bang dot bien, dieu kien dat KHONG CO THAM SO.
   20 dang dot bien cua AURKA deu la dot bien nhan tao, va su that cau truc la
   tui khong dich chuyen khi dot bien (17_ muc 5d). Nen dap an KHONG DUOC doi.
   So hai phan bo Jaccard cua tap top-k: (M) tung dang dot bien so voi WT, va
   (S) tung seed cua model so voi WT. DAT khi median(M) >= median(S), tuc dot
   bien lam lech dap an khong hon chinh tinh ngau nhien cua model. Khong phai
   phat minh mot nguong.

D. Bang chung doc lap: 36 entry tinh thau, 32 ma ligand, >= 4 nhom nghien cuu,
   tat ca o residue 166-206 (17_ muc 5e). Khong can model, khong tinh o day.

KHONG gop residue thanh "vi tri", co chu y: tui 2 co khoang trong 16 residue
trong chuoi (183 -> 199) nen gop theo khoang cach chuoi se CHE tui 2 lam hai,
con gop theo khoang cach 3D can mot cau truc tham chieu va mot nguong, tuc hai
tham so tu do. Phan B tra loi duoc cau "tui nao thang" ma khong can gop.
shortcut: do do khong bao duoc "vi tri so 1 cua model la gi"; nang cap khi
buoc gop cua 15_ muc 3 duoc viet voi co cum toi thieu.
"""
import pathlib, statistics, sys
from collections import defaultdict

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from report_metrics import auroc, avg_precision    # noqa: E402

ACC = "O14965"
TARGET_POCKET = 2          # thu tu tui theo co lon giam dan, nhu c5 in ra
KS = (10, 15, 20, 30, 50)


def pockets_of(acc=ACC):
    """Bo residue cua tung tui, lay bang chinh ham cua c5 (nguong 0,5).

    c5 va b10 doc sys.argv ngay o muc module, nen phai dat argv truoc khi import
    roi tra lai; khong co cach nao khac ma khong sua hai file dang chay tot.
    """
    keep = sys.argv[:]
    sys.argv = ["c5", acc]
    try:
        import c5_split_label_by_pocket as c5
    finally:
        sys.argv = keep
    gs = c5.cluster(c5.copies_of(acc))
    ai = c5.atp_index(gs)
    out = []
    for g in gs:
        out.append(set().union(*(c["pos"] for c in g)))
    return out, ai


def topk(scores, k):
    """k vi tri diem cao nhat; dong diem thi lay vi tri nho hon, de tai lap."""
    return {p for p, _ in sorted(scores.items(), key=lambda kv: (-kv[1], kv[0]))[:k]}


def jaccard(a, b):
    return len(a & b) / len(a | b) if (a or b) else 1.0


def part_a(scores, target, length):
    rows = []
    for k in KS:
        t = topk(scores, k)
        hit = len(t & target)
        rows.append((k, hit, hit / len(target), hit / k, k / length))
    pos = sorted(scores)
    y = [1 if p in target else 0 for p in pos]
    s = [scores[p] for p in pos]
    return rows, avg_precision(y, s), len(target) / length


def part_b(scores, target, atp):
    tgt = target - atp
    neg = atp - target
    pos = sorted(tgt | neg)
    if not tgt or not neg:
        return float("nan"), len(tgt), len(neg)
    y = [1 if p in tgt else 0 for p in pos]
    s = [scores[p] for p in pos]
    return auroc(y, s), len(tgt), len(neg)


def part_c(wt, muts, seeds):
    rows = []
    for k in KS:
        w = topk(wt, k)
        M = [jaccard(topk(s, k), w) for s in muts.values()]
        S = [jaccard(topk(s, k), w) for s in seeds.values()]
        mm = statistics.median(M) if M else float("nan")
        ms = statistics.median(S) if S else float("nan")
        ok = None if not M or not S else mm >= ms
        rows.append((k, len(M), mm, len(S), ms, ok))
    return rows


def read_pred(path, acc=ACC):
    import csv
    out = {}
    with open(path, encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["uniprot"].upper() == acc:
                out[int(r["position"])] = float(r["score"])
    if not out:
        raise SystemExit(f"{path}: khong co dong nao cua {acc}")
    return out


def selftest():
    assert jaccard({1, 2, 3}, {2, 3, 4}) == 0.5
    assert topk({1: 0.9, 2: 0.9, 3: 0.1}, 2) == {1, 2}       # dong diem -> vi tri nho
    assert topk({1: 0.1, 2: 0.5, 3: 0.9}, 1) == {3}
    tgt, atp, L = {10, 11, 12, 13}, {50, 51, 52, 53}, 100
    # model hoan hao cho tui 2
    good = {p: (1.0 if p in tgt else 0.0) for p in range(1, L + 1)}
    rows, ap, base = part_a(good, tgt, L)
    assert rows[0][1] == 4 and rows[0][2] == 1.0, rows[0]     # k=10 lay het 4
    assert ap == 1.0 and abs(base - 0.04) < 1e-9
    a, nt, nn = part_b(good, tgt, atp)
    assert a == 1.0 and (nt, nn) == (4, 4)
    # model chi biet khe ATP: top-k co the trung vai cai, nhung phan B phai <= 0,5
    atponly = {p: (1.0 if p in atp else 0.0) for p in range(1, L + 1)}
    assert part_b(atponly, tgt, atp)[0] == 0.0
    # phan C: dot bien khong doi gi -> Jaccard 1,0, dat
    rows = part_c(good, {"m1": good}, {"s2": good})
    assert all(r[2] == 1.0 and r[4] == 1.0 and r[5] is True for r in rows)
    # dot bien lam lech nhieu hon seed -> khong dat
    shaken = {p: (1.0 if p in {70, 71, 72, 73} else 0.0) for p in range(1, L + 1)}
    rows = part_c(good, {"m1": shaken}, {"s2": good})
    assert rows[0][5] is False, rows[0]
    print("selftest ok")


def main():
    selftest()
    args = [a for a in sys.argv[1:] if "=" in a]
    pk, ai = pockets_of()
    if TARGET_POCKET - 1 >= len(pk):
        raise SystemExit(f"{ACC}: chi co {len(pk)} tui, khong co tui {TARGET_POCKET}")
    target = pk[TARGET_POCKET - 1]
    atp = pk[ai] if ai is not None else set()
    print(f"\n=== Bo residue da khai bao ({ACC}, nguong 0,5) ===")
    print(f"tui dich (tui {TARGET_POCKET}): {len(target)} residue -> "
          f"{','.join(map(str, sorted(target)))}")
    print(f"tui khe ATP (tui {'-' if ai is None else ai+1}): {len(atp)} residue -> "
          f"{','.join(map(str, sorted(atp)))}")
    print(f"thuoc ca hai (bo khoi phan B): "
          f"{','.join(map(str, sorted(target & atp))) or 'khong co'}")
    print(f"thang k: {KS}")
    if not args:
        print("\nChua co du doan nao. Ban khai bao o tren va trong docstring la "
              "ban phai chot TRUOC khi chay model.")
        return

    wt, muts, seeds = None, {}, {}
    for a in args:
        key, path = a.split("=", 1)
        if key.startswith("mut:"):
            muts[key[4:]] = read_pred(path)
        elif key.startswith("seed:"):
            seeds[key[5:]] = read_pred(path)
        else:
            wt = read_pred(path)
    if wt is None:
        raise SystemExit("thieu wt=<file>")
    L = max(max(wt), max((max(s) for s in list(muts.values()) + list(seeds.values())),
                         default=0))

    rows, ap, base = part_a(wt, target, L)
    print(f"\n=== A. Model co chi vao tui {TARGET_POCKET} khong? ===")
    print(f"{'k':>4s} {'trung':>6s} {'recall':>7s} {'precision':>10s} "
          f"{'recall neu ngau nhien':>22s}")
    for k, hit, rec, pre, exp in rows:
        print(f"{k:>4d} {hit:>6d} {rec:>7.2f} {pre:>10.2f} {exp:>22.2f}")
    print(f"AP = {ap:.3f} (muc co so neu ngau nhien = {base:.3f})")

    a, nt, nn = part_b(wt, target, atp)
    print(f"\n=== B. Co uu tien tui {TARGET_POCKET} hon khe ATP khong? "
          f"(phep thu phan biet) ===")
    print(f"AUROC tui {TARGET_POCKET} ({nt} residue) so voi khe ATP ({nn} residue) "
          f"= {a:.3f}   [0,5 = khong uu tien]")

    if muts or seeds:
        print("\n=== C. Doi chung am bang dot bien ===")
        print(f"{'k':>4s} {'n_mut':>6s} {'median J(mut,WT)':>17s} {'n_seed':>7s} "
              f"{'median J(seed,WT)':>18s} {'dat?':>5s}")
        for k, nm, mm, ns, ms, ok in part_c(wt, muts, seeds):
            print(f"{k:>4d} {nm:>6d} {mm:>17.3f} {ns:>7d} {ms:>18.3f} "
                  f"{'-' if ok is None else ('DAT' if ok else 'KHONG'):>5s}")
    else:
        print("\n=== C. chua co du doan cho dang dot bien hay seed nao ===")


if __name__ == "__main__":
    main()
