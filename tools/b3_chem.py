"""Chemical class of every ligand code that passes the heavy-atom filter (name and formula from the RCSB chem-comp API).

  python -I -X utf8 b3_chem.py

Classes (explicit, reproducible rules; the lists are in this file):
  additive  crystallisation and buffer additives: an explicit code list, plus any C/H/O-only compound whose name says
            glycol, ethoxy, oxa-alkane, polyethylene, diol, glycerol, alcohol, acetate, formate ...
  natural   biological metabolites and cofactors: name contains phosphate, nucleoside, inositol, glutathione, sugar, lipid ...
  other     everything else; this is what the filter calls "drug-like" (a name-based approximation, to be reviewed by eye)
Writes dataset_v2/chemcomp_classes.tsv (code, name, formula, class). Public API, 0.15 s between calls, cache reused on rerun.
shortcut: names decide, no structure search; a few drugs with phosphate in the name would be called natural, so the list of the
ligands left in each tier protein is printed by b3_filter_recount.py for a visual check.
"""
import csv, json, pathlib, re, time, urllib.request

HERE = pathlib.Path(__file__).resolve().parent
V2 = HERE.parent / "dataset_v2"
JUNK = set("MG ZN CA MN NA K CL CD CO NI FE FE2 CU SO4 PO4 GOL EDO PEG PGE 1PE DMS ACT FMT BME EPE MES TRS IMD NO3 SCN IOD BR PG4 PGO P6G MPD BOG LDA".split())
ADD_CODES = set("PEG PGE 1PE 12P 15P 2PE 7PE 8PE PE3 PE4 PE5 PE6 PE7 PE8 PE9 PG4 PG5 PG6 P33 P3G P4G P6G PGO PDO MPD GOL EDO 1PG BU1 BU3 "
                "DMS FMT ACT ACY SO4 PO4 CIT FLC TAR MLI MLA EPE MES TRS BTB BCT BME DTT DTD TLA IPA EOH MOH PGR PGQ PGA 2OP".split())
ADD_NAME = re.compile(r"ETHYLENE GLYCOL|ETHOXY|[A-Z]AOXA[A-Z]|POLYETHYLENE|PROPANEDIOL|BUTANEDIOL|HEXANEDIOL|PENTANEDIOL|GLYCEROL|ETHANOL|PROPANOL|BUTANOL|DIOXANE|ACETATE|FORMATE|HEXANE|OCTANE|DECANE")
# upper-case IUPAC names of the old components; no re.I here, so mixed-case drug names do not match
NAT_NAME = re.compile(r"(?:ADP|ATP|GTP|GDP|NAD|NADP|FAD)|GUANOSINE|ADENOSINE|URIDINE|CYTIDINE|THYMIDINE|INOSITOL|GLUTATHIONE|COENZYME|FLAVIN|NICOTINAMIDE|"
                      r"HEME|PORPHYRIN|GLUCOSE|MANNOSE|GALACTOSE|SUCROSE|MALTOSE|TREHALOSE|FRUCTOSE|SPERMIDINE|SPERMINE|CHOLESTEROL|PALMIT|OLEIC|MYRIST|STEARIC|"
                      r"PHOSPHATIDYL|CITRATE|LACTATE|PYRUVATE|SUCCINATE|MONOPHOSPHATE|DIPHOSPHATE|TRIPHOSPHATE|HEXAKISPHOSPHATE", re.I)

rows = [r for r in csv.DictReader(open(V2 / "b3_ligand_contacts.tsv", encoding="utf-8"), delimiter="\t") if r["status"].startswith("ok")]
codes = sorted({r["lig_code"] for r in rows if 10 <= int(r["lig_atoms"]) <= 50 and r["lig_code"] not in JUNK and int(r["n_contact"]) >= 1})
cache_p = V2 / "chemcomp_cache.json"
cache = json.loads(cache_p.read_text(encoding="utf-8")) if cache_p.exists() else {}
for c in codes:
    if c in cache:
        continue
    try:
        j = json.load(urllib.request.urlopen(urllib.request.Request(f"https://data.rcsb.org/rest/v1/core/chemcomp/{c}", headers={"User-Agent": "literature-scan/1.0"}), timeout=30))
        cache[c] = [j["chem_comp"]["name"], j["chem_comp"]["formula"]]
    except Exception as e:
        cache[c] = ["?", "?"]
    time.sleep(0.15)
cache_p.write_text(json.dumps(cache), encoding="utf-8")


def klass(code, name, formula):
    els = set(re.findall(r"[A-Z][a-z]?", formula or ""))
    if code in ADD_CODES or (els and els <= {"C", "H", "O"} and ADD_NAME.search(name)):
        return "additive"
    if NAT_NAME.search(name):
        return "natural"
    return "other"


out = [(c, cache[c][0], cache[c][1], klass(c, *cache[c])) for c in codes]
with open(V2 / "chemcomp_classes.tsv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t"); w.writerow(["code", "name", "formula", "class"]); w.writerows(out)
import collections
print(f"{len(codes)} ligand codes classified; failures to fetch: {sum(1 for c in codes if cache[c][0] == '?')}")
print(dict(collections.Counter(o[3] for o in out)))
for k in ("additive", "natural"):
    print(k + ":", ", ".join(f"{o[0]} ({o[1][:22]})" for o in out if o[3] == k)[:900])
