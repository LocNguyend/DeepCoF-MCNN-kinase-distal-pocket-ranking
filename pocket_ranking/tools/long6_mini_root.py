"""Dung thu muc goc nho (ROOT6) cho viec cham tap test doc lap, de dung nguyen van c1, d7 va e2 (--root ROOT6) ma khong sua dong nao cua chung.
Quy tac: pocket_ranking/11_rules_independent_test_long_2026-12-02.md, C4: vi tri viet theo so UniProt = vi tri trong cua so + dau cua so - 1.
CHAY TREN SERVER (CPU):  python -I -X utf8 pocket_ranking_in/long6_mini_root.py [--selftest | build | check]
build : doc long6_case (dac trung va cau truc cua chuoi cat) va diem <arm>_extra.tsv cua trainer h6, ghi long6_eval/:
          experiments/apo/structures/<acc>.cif   cau truc apo, label_seq_id va auth_seq_id cong them (dau cua so - 1)
          experiments/q/contacts/<acc>_F*_c*.tsv contact cua fragment, cot residue cong them nhu tren
          experiments/pred/<arm>.tsv             diem (uniprot = accession, position = so UniProt), cho 6 arm cua bang chinh (hai model x ba seed)
          pocket_ranking_in/c0_inputs_*.tsv      ban sao file dong goi cua b3_long6.py (nhan va pocket tham chieu)
check : CONTROL M4: diem fold 2 cua O14965_WT chay lai so voi diem out-of-fold da luu cua AURKA (O14965)
Chi doc long6_case va experiments/pred cua server; chi ghi long6_eval/."""
import csv, glob, os, shutil, sys

ROOT = "C:/jupyter/Luck/ATPbinding-botlz/boltz_e0"
CASE = ROOT + "/long6_case"
R6 = ROOT + "/long6_eval"
WINDOWS = {"P00533": (584, 1143), "Q9UM73": (964, 1523), "P08069": (808, 1367), "O14976": (1, 560), "Q9NSY1": (1, 560), "Q9Y5S2": (1, 560)}
ID = {a: f"{a}_w{b[0]}_{b[1]}" for a, b in WINDOWS.items()}
ARMS = [f"ESM2-MCNN+{g}-p0.3{s}" for g in ("Q", "SGQ") for s in ("", "-s2027", "-s2028")]
PREFIX = "long6-"                                  # ten arm cua cac lan chay h6: long6-<arm>
AURKA_FOLD = 2                                     # AURKA nam o phan test cua fold 2 (case_aurka)


def shift_cif(text, off):
    """Cong off vao label_seq_id va auth_seq_id cua moi dong ATOM/HETATM; giu nguyen xuong dong va moi cot khac."""
    out, names = [], []
    for line in text.split("\n"):
        if line.startswith("_atom_site."):
            names.append(line.strip()[len("_atom_site."):])
        elif names and line[:4] in ("ATOM", "HETA"):
            t = line.rstrip("\r").split(" ")
            if len(t) == len(names):
                for n in ("label_seq_id", "auth_seq_id"):
                    k = names.index(n)
                    if t[k] not in (".", "?"):
                        t[k] = str(int(t[k]) + off)
                line = " ".join(t) + ("\r" if line.endswith("\r") else "")
        out.append(line)
    return "\n".join(out)


def shift_tsv(text, col, off):
    """Cong off vao cot nguyen col (theo ten) cua bang tab-separated co dong tieu de."""
    rows = [l.rstrip("\r") for l in text.split("\n") if l.strip()]
    head = rows[0].split("\t")
    k = head.index(col)
    body = []
    for r in rows[1:]:
        t = r.split("\t"); t[k] = str(int(t[k]) + off); body.append("\t".join(t))
    return "\n".join(["\t".join(head)] + body) + "\n"


def read_extra(path):
    """<arm>_extra.tsv -> {id: {position: score}}"""
    out = {}
    for r in csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"):
        out.setdefault(r["uniprot"], {})[int(r["position"])] = float(r["score"])
    return out


def build():
    for sub in ("experiments/apo/structures", "experiments/q/contacts", "experiments/pred", "pocket_ranking_in", "external/p2rank_out"):
        os.makedirs(f"{R6}/{sub}", exist_ok=True)
    for a, (s, e) in WINDOWS.items():
        i = ID[a]
        src = f"{CASE}/experiments/apo/structures/{i}.cif"
        open(f"{R6}/experiments/apo/structures/{a}.cif", "w", encoding="utf-8", newline="").write(shift_cif(open(src, encoding="utf-8", newline="").read(), s - 1))
        fs = sorted(glob.glob(f"{CASE}/experiments/q/contacts/{i}_F*_c*.tsv"))
        assert len(fs) == 6, (a, len(fs))
        for f in fs:
            k = os.path.basename(f).replace(i, a, 1)
            open(f"{R6}/experiments/q/contacts/{k}", "w", encoding="utf-8", newline="").write(shift_tsv(open(f, encoding="utf-8", newline="").read(), "residue", s - 1))
    for arm in ARMS:
        ex = read_extra(f"{ROOT}/experiments/pred/{PREFIX}{arm}_extra.tsv")
        rows = []
        for a, (s, e) in WINDOWS.items():
            sc = ex[ID[a]]
            assert sorted(sc) == list(range(1, e - s + 2)), (arm, a, len(sc))
            rows += [(a, p + s - 1, f"{v:.8f}") for p, v in sorted(sc.items())]
        with open(f"{R6}/experiments/pred/{arm}.tsv", "w", encoding="utf-8", newline="") as o:
            w = csv.writer(o, delimiter="\t"); w.writerow(["uniprot", "position", "score"]); w.writerows(rows)
    for f in glob.glob(f"{ROOT}/pocket_ranking_in/long6/c0_inputs_*.tsv"):
        shutil.copy(f, f"{R6}/pocket_ranking_in/" + os.path.basename(f))
    print("build ok:", R6)


def check():
    """CONTROL M4. Diem fold AURKA_FOLD cua O14965_WT (chay lai qua toan chuoi) so voi diem out-of-fold da luu."""
    for arm in ARMS:
        stored = {}
        for r in csv.DictReader(open(f"{ROOT}/experiments/pred/{arm}.tsv", encoding="utf-8"), delimiter="\t"):
            if r["uniprot"] == "O14965":
                stored[int(r["position"])] = float(r["score"])
        rerun = {}
        for r in csv.DictReader(open(f"{ROOT}/experiments/pred/{PREFIX}{arm}_extra_folds.tsv", encoding="utf-8"), delimiter="\t"):
            if r["uniprot"] == "O14965_WT" and int(r["fold"]) == AURKA_FOLD:
                rerun[int(r["position"])] = float(r["score"])
        assert sorted(stored) == sorted(rerun) and stored, arm
        d = max(abs(stored[p] - rerun[p]) for p in stored)
        jac = {}
        for k in (10, 20, 50):
            a = set(sorted(stored, key=lambda p: (-stored[p], p))[:k]); b = set(sorted(rerun, key=lambda p: (-rerun[p], p))[:k])
            jac[k] = len(a & b) / len(a | b)
        print(f"{arm}: max |diff| {d:.6f}; Jaccard top-k " + ", ".join(f"{k}: {v:.3f}" for k, v in jac.items()))


def selftest():
    cif = "loop_\r\n_atom_site.group_PDB\r\n_atom_site.id\r\n_atom_site.label_seq_id\r\n_atom_site.auth_seq_id\r\nATOM 1 1 1\r\nATOM 2 2 2\r\n#\r\n"
    t = shift_cif(cif, 583)
    assert "ATOM 1 584 584\r\n" in t and "ATOM 2 585 585\r\n" in t and t.startswith("loop_\r\n") and t.endswith("#\r\n"), t
    assert shift_cif(cif, 0) == cif
    q = shift_tsv("residue\tf_fragment\tf_adp\n1\t0.5\tNA\n3\t0.0\tNA\n", "residue", 99)
    assert q == "residue\tf_fragment\tf_adp\n100\t0.5\tNA\n102\t0.0\tNA\n", q
    assert ID["P00533"] == "P00533_w584_1143" and len(ARMS) == 6 and ARMS[3] == "ESM2-MCNN+SGQ-p0.3"
    print("selftest ok")


if __name__ == "__main__":
    {"--selftest": selftest, "build": build, "check": check}.get(sys.argv[1] if len(sys.argv) > 1 else "", lambda: sys.exit(__doc__))()
