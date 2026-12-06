"""K12 buoc 2 (2026-12-05): huan luyen lai ESM2+Probe+MCNN va DeepCoF-MCNN tren nhan K1/K2. Quy tac: pocket_ranking/14_rules_label_scenarios_2026-12-05.md, muc S10.
  LOCAL  python -I -X utf8 pocket_ranking/tools/k12_train.py build      -> pocket_ranking/s1_data/k12_labels_{K1,K2}_2026-12-05.tsv
  SERVER (dat canh tools/s1_train_single_label.py; nhan copy vao s1_data/)
         python -I -X utf8 tools/k12_train.py selftest | train [--dry]
Khong sua s1_train_single_label.py: nap nguyen, chi doi ten file nhan (LABELS) va ham write (ghi experiments/pred_k12/<K>-<arm>.tsv, logs_k12/).
Split giu nguyen s1_split_single_2026-12-04.tsv. Khong residue nao bi che (keep = ca chuoi)."""
import csv, importlib.util, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
DATE = "2026-12-05"
SCEN = ("K1", "K2")
EXPECT = {"K1": (1419, 25673), "K2": (7974, 25673)}            # (duong, residue) tren 44 protein, S10


def lab_name(s): return f"k12_labels_{s}_{DATE}.tsv"


def rng(s):
    out = set()
    for t in filter(None, s.split(",")):
        a, _, b = t.partition("-")
        out |= set(range(int(a), int(b or a) + 1))
    return out


def pack(ps):
    s, out, i = sorted(set(ps)), [], 0
    while i < len(s):
        j = i
        while j + 1 < len(s) and s[j + 1] == s[j] + 1:
            j += 1
        out.append(str(s[i]) if i == j else f"{s[i]}-{s[j]}")
        i = j + 1
    return ",".join(out)


def tsv(p): return list(csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"))


def make_labels(s1rows, a1rows):
    """-> {K: [(uniprot, length, pos, keep)]}. Assert: duong cua file nhan duy nhat = duong a1; nam trang thai phu kin chuoi, khong chong nhau."""
    a1 = {r["uniprot"]: r for r in a1rows}
    out = {s: [] for s in SCEN}
    for r in s1rows:
        u, n = r["uniprot"], int(r["length"])
        A, B, C = ({int(x) for x in a1[u][k].split(",") if x} for k in ("unknown_a", "unknown_b", "unknown_c"))
        P, keep = rng(r["pos"]), rng(r["keep"])
        assert P == {int(x) for x in a1[u]["pos"].split(",") if x}, u
        assert not (keep & (A | B | C)) and not (A & B) and not (A & C) and not (B & C), u
        assert keep | A | B | C == set(range(1, n + 1)), u
        full = pack(range(1, n + 1))
        out["K1"].append((u, n, pack(P | A | C), full))
        out["K2"].append((u, n, pack(P | A | B | C), full))
    for s in SCEN:
        got = (sum(len(rng(p)) for _, _, p, _ in out[s]), sum(n for _, n, _, _ in out[s]))
        assert len(out[s]) == 44 and got == EXPECT[s], (s, got)
    return out


def build():
    R = os.path.join(HERE, "..", "results")
    lab = make_labels(tsv(os.path.join(HERE, "..", "s1_data", "s1_labels_single_2026-12-04.tsv")),
                      tsv(os.path.join(R, "a1_label_states_2026-12-01_pdbfull_res3.tsv")))
    od = os.path.join(HERE, "..", "s1_data")              # S10: s1_data/k12_labels_*; server doc tu s1.DS
    for s, rows in lab.items():
        with open(os.path.join(od, lab_name(s)), "w", encoding="utf-8", newline="\n") as o:
            o.write("uniprot\tlength\tpos\tkeep\n" + "".join(f"{u}\t{n}\t{p}\t{k}\n" for u, n, p, k in rows))
        print(s, EXPECT[s], "->", lab_name(s))


# ------------------------------------------------------------------ server
def load_s1():
    spec = importlib.util.spec_from_file_location("s1", os.path.join(HERE, "s1_train_single_label.py"))
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


def out_name(arm, s):
    """'S1-ESM2-MCNN+Q-p0.3-s2027-K1' -> 'K1-ESM2-MCNN+Q-p0.3-s2027' (ten file cham bang tien to 'K1-' cua k12_label_scenarios)."""
    assert arm.startswith("S1-") and arm.endswith("-" + s), arm
    return s + "-" + arm[3:-len(s) - 1]


def patch(s1, s):
    s1.LABELS = lab_name(s)

    def write(scores, log, arm):
        for d in ("pred_k12", "logs_k12"): os.makedirs(os.path.join(s1.EXP, d), exist_ok=True)
        name = out_name(arm, s)
        with open(os.path.join(s1.EXP, "pred_k12", f"{name}.tsv"), "w", encoding="utf-8", newline="") as o:
            w = csv.writer(o, delimiter="\t", lineterminator="\n"); w.writerow(["uniprot", "position", "score"])
            for u in sorted(scores):
                for i, v in enumerate(scores[u], 1): w.writerow([u, i, f"{float(v):.8f}"])
        import json
        json.dump(dict(log, k12_scenario=s, k12_labels=lab_name(s)), open(os.path.join(s1.EXP, "logs_k12", f"{name}.json"), "w", encoding="utf-8"), indent=1)
    s1.write = write


def jobs(s1, s):
    js = [s1.job("mcnn", g, sd) for g in ("Q", "SGQ") for sd in s1.SEEDS]
    return [j for j in js if not os.path.exists(os.path.join(s1.EXP, "pred_k12", out_name(s1.arm_name(**j) + "-" + s, s) + ".tsv"))]


def selftest():
    # nhan: tren du lieu nho tu dung
    s1rows = [dict(uniprot=f"U{i}", length="6", pos="2", keep="1-3") for i in range(44)]
    a1rows = [dict(uniprot=f"U{i}", pos="2", unknown_a="4", unknown_b="5", unknown_c="6") for i in range(44)]
    global EXPECT
    keep_exp, EXPECT = EXPECT, {"K1": (44 * 3, 44 * 6), "K2": (44 * 4, 44 * 6)}
    lab = make_labels(s1rows, a1rows)
    assert lab["K1"][0] == ("U0", 6, "2,4,6", "1-6") and lab["K2"][0] == ("U0", 6, "2,4-6", "1-6")
    EXPECT = keep_exp
    try:
        make_labels([dict(s1rows[0], keep="1-4")] + s1rows[1:], a1rows); raise SystemExit("khong bat duoc chong lan keep/unknown")
    except AssertionError:
        pass
    assert out_name("S1-ESM2-MCNN+SGQ-p0.3-s2028-K2", "K2") == "K2-ESM2-MCNN+SGQ-p0.3-s2028"
    assert out_name("S1-ESM2-MCNN+Q-p0.3-K1", "K1") == "K1-ESM2-MCNN+Q-p0.3"
    print("selftest ok (khong can torch): make_labels, out_name")
    if not os.path.exists(os.path.join(HERE, "s1_train_single_label.py")):
        return
    s1 = load_s1()
    split0 = open(os.path.join(s1.DS, s1.SPLIT), "rb").read()
    for s in SCEN:
        patch(s1, s)
        length, pos, keep, split = s1.load()
        assert len(length) == 44 and all(keep[u] == set(range(1, length[u] + 1)) for u in length), s
        assert (sum(len(pos[u]) for u in length), sum(length.values())) == EXPECT[s], s
        y, kp = s1.labels_vec("O14965", length, pos, keep)
        assert kp.all() and int(y.sum()) == len(pos["O14965"]), s
        names = [out_name(s1.arm_name(**j) + "-" + s, s) for j in [s1.job("mcnn", g, sd) for g in ("Q", "SGQ") for sd in s1.SEEDS]]
        assert names == [f"{s}-ESM2-MCNN+{g}-p0.3{x}" for g in ("Q", "SGQ") for x in ("", "-s2027", "-s2028")], names
    assert open(os.path.join(s1.DS, s1.SPLIT), "rb").read() == split0
    print("selftest ok (server): nhan K1/K2 nap qua s1.load, keep = ca chuoi, so duong dung S10, ten 12 arm, split khong doi")


def train(dry=False):
    s1 = load_s1()
    for s in SCEN:
        patch(s1, s)
        js = jobs(s1, s)
        print(s, len(js), "arm chua co", flush=True)
        s1.train(js, dry, tag="-" + s)


if __name__ == "__main__":
    a = sys.argv
    if "selftest" in a or "--selftest" in a: selftest()
    elif "build" in a: build()
    elif "train" in a: train("--dry" in a)
    else: print(__doc__)
