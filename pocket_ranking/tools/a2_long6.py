"""GENERADO por long6_make.py desde a2_newlig_check.py; no sua tay. Doi tap protein: long6_common.py."""
"""A2: kiem cho ho cua giai doan A sau khi tai them entry PDB (2026-12-01).

  python -I -X utf8 pocket_ranking/tools/a2_newlig_check.py [--selftest]

Cho ho: cac entry moi o dataset_v2/structures_mut/ KHONG co trong bang Kincore, nen khong co nhan
lop ligand (Type3 / Allosteric). Chung chi dung cho DO PHU (R4) va khong bao gio sinh positive. Neu
mot entry moi co ligand DRUG-LIKE theo R1 o mot site ma Kincore khong liet ke, residue do se bi goi
oan la negative.

Script nay chi LIET KE, khong gan nhan: cac ma thanh phan ligand trong entry moi dat filter R1
(10-50 nguyen tu nang, khong thuoc JUNK, lop chemcomp khac 'additive') va KHONG co trong tap
lig_code cua dataset_v2/b3_ligand_contacts.tsv. Quyet dinh xu ly chung la cua tac gia.

So nguyen tu nang dem tu chinh file (parse_atoms da bo H/D), theo tung ban sao ligand
(chuoi, auth_seq_id, ma thanh phan); mot ma lay so nguyen tu nang LON NHAT trong cac ban sao
(ban sao thieu nguyen tu khong duoc keo ma xuong duoi nguong 10).
shortcut: khong tinh tiep xuc 4,0 A voi protein, nen danh sach la CHAN TREN (gom ca ligand ngoi
xa protein, vi du o giao dien tinh the). Nang cap khi nao: neu danh sach du ngan thi chay
tools/b3_labels.py cho cac entry do de co tiep xuc that.

Du lieu ngoai (file cau truc): chi doc, khong bao gio chay hay import.
Ra: pocket_ranking/results/a2_newlig_<date>.tsv va in tom tat.
"""
import collections, csv, datetime, pathlib, re, sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from long6_common import MODE, N, patch_preamble   # ban sao long6: doi tap protein, xem long6_common.py
ROOT = HERE.parents[1]
DS = ROOT / "dataset_v2"
OUT = HERE.parent / "results_long6" / MODE
C1 = ROOT / "tools" / "c1_merge_typeIV58.py"

_src = patch_preamble(C1.read_text(encoding="utf-8").split("\nP = {}")[0])
G = {"__file__": str(C1), "__name__": "c1_preamble", "__builtins__": __builtins__}
exec(compile(_src, str(C1), "exec"), G)
parse_atoms, read_cat = G["parse_atoms"], G["read_cat"]
JUNK, CHEM, KEEP58 = G["JUNK"], G["CHEM"], G["KEEP58"]

WATER = {"HOH", "DOD"}


def druglike(code, n_heavy):
    """R1 cua 02_rules_label_2026-12-01.md, nhung so nguyen tu nang dem tu file thay vi tu b3."""
    return 10 <= n_heavy <= 50 and code not in JUNK and CHEM.get(code, "other") != "additive"


def copies(path):
    """-> {ma thanh phan: so nguyen tu nang lon nhat trong cac ban sao} cho ligand (HETATM, khong phai polymer)."""
    col = parse_atoms(path)
    n = collections.Counter()
    for i in range(len(col["label_comp_id"])):
        if col["group_PDB"][i] == "HETATM" and col["label_seq_id"][i] == "." and col["label_comp_id"][i] not in WATER:
            n[(col["auth_asym_id"][i], col["auth_seq_id"][i], col["label_comp_id"][i])] += 1
    best = collections.Counter()
    for (_, _, code), k in n.items():
        best[code] = max(best[code], k)
    return best


def selftest():
    assert druglike("STI", 30) and not druglike("STI", 9) and not druglike("STI", 51)
    assert not druglike("GOL", 20), "GOL trong JUNK"
    assert druglike("ATP", 31)                   # ATP qua R1; no bi loai boi lop ligand chu khong boi R1
    print("selftest ok: R1 dung nguong 10-50, bo JUNK")


def kincore_codes():
    """Moi ma ligand co nhan lop trong bang Kincore (MOI lop, khong chi Type3/Allosteric).
    Dung bang Kincore chu khong dung b3_ligand_contacts.tsv: file do chi giu hai lop Type3 va Allosteric,
    nen lay no lam moc thi moi chat uc che o khe ATP cung bi goi la 'khong co nhan', sai han cau hoi."""
    out = set()
    for fn in ("Human_Allgroups_Allspatials_Alldihedrals_All.tab", "Nonhuman_Allgroups_Allspatials_Alldihedrals_All.tab"):
        for r in csv.DictReader(open(DS / "kincore_tables" / fn, encoding="utf-8"), delimiter="\t", quoting=csv.QUOTE_NONE):
            for x in re.split(r"[,\s]+", r["Ligand"].strip()):
                if x:
                    out.add(x.split(":")[0])
    return out


def main():
    kin = kincore_codes()
    old = {p.name.split(".")[0] for p in (DS / "structures").glob("*.cif.gz")}
    man = DS / "structures_mut_manifest.tsv"
    ok = {r["id"] for r in csv.DictReader(open(man, encoding="utf-8"), delimiter="\t") if r["status"] == "ok"}
    new = sorted(i for i in ok if i not in old and (DS / "structures_mut" / f"{i}.cif.gz").exists())
    print(f"{len(new)} entry moi (khong co trong bang Kincore), tap lig_code cua Kincore: {len(kin)} ma")

    hit = collections.defaultdict(lambda: dict(entries=set(), heavy=0))
    skipped = []
    for n, e in enumerate(new):
        try:
            cp = copies(DS / "structures_mut" / f"{e}.cif.gz")
        except (ValueError, KeyError, AssertionError) as ex:     # vai entry thieu cot _atom_site (vi du occupancy)
            skipped.append((e, str(ex)[:60]))
            continue
        for code, k in cp.items():
            if code not in kin and druglike(code, k):
                hit[code]["entries"].add(e)
                hit[code]["heavy"] = max(hit[code]["heavy"], k)
        if n % 200 == 199:
            print(f"{n + 1} / {len(new)} entry, {len(hit)} ma moi", flush=True)

    OUT.mkdir(parents=True, exist_ok=True)
    today = datetime.date.today().isoformat()
    rows = sorted(({"lig_code": c, "n_heavy_max": d["heavy"], "n_entries": len(d["entries"]),
                    "chemcomp_class": CHEM.get(c, "other"), "entries": ",".join(sorted(d["entries"])[:20])}
                   for c, d in hit.items()), key=lambda r: -r["n_entries"])
    f = OUT / f"a2_newlig_{today}.tsv"
    with open(f, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()) if rows else ["lig_code"], delimiter="\t")
        w.writeheader(); w.writerows(rows)
    print(f"\n{len(rows)} ma thanh phan dat R1 nhung khong co trong tap ligand Kincore; "
          f"tong {sum(r['n_entries'] for r in rows)} (ma, entry). Bang: {f.relative_to(ROOT).as_posix()}")
    print("20 ma gap o nhieu entry nhat:")
    for r in rows[:20]:
        print(f"  {r['lig_code']}  {r['n_entries']} entry, {r['n_heavy_max']} nguyen tu nang, lop {r['chemcomp_class']}")
    print(f"\n{len(skipped)} entry khong doc duoc (thieu cot _atom_site): {skipped[:5]}")
    print("CHAN TREN: chua tinh tiep xuc 4,0 A voi protein, va chua biet site nao. Khong gan nhan gi o day.")


if __name__ == "__main__":
    selftest() if "--selftest" in sys.argv else main()
