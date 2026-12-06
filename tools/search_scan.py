"""Reproducible search for boltz_direction. Standard library only.

  python -I search_scan.py refs   # Crossref check of the 18 DOIs in the advisor file
  python -I search_scan.py scan   # topic queries: Europe PMC, OpenAlex, arXiv

Every call is appended to ../sources/search_log.tsv (date, db, query id, query, hits, retrieved).
Raw responses go to ../sources/. No key and no e-mail are sent (public pools).
shortcut: first page only (<=15 records per query), so hit counts are reported but results are
not exhaustive; upgrade to scripts/paginate.py of my-paper-lookup if a full walk is needed.
"""
import json, sys, time, datetime, urllib.parse, urllib.request, pathlib, re

ROOT = pathlib.Path(__file__).resolve().parent.parent
SRC = ROOT / "sources"
SRC.mkdir(exist_ok=True)
TODAY = datetime.date.today().isoformat()
UA = {"User-Agent": "literature-scan/1.0"}

REFS = {  # id: (claimed first author, claimed year, claimed title words, doi) from the advisor HTML
    1: ("Abramson", 2024, "Accurate structure prediction of biomolecular interactions with AlphaFold 3", "10.1038/s41586-024-07487-w"),
    2: ("Passaro", 2025, "Boltz-2 Towards Accurate and Efficient Binding Affinity Prediction", "10.1101/2025.06.14.659707"),
    3: ("ByteDance", 2025, "Protenix Advancing Structure Prediction Through a Comprehensive AlphaFold3 Reproduction", "10.1101/2025.01.08.631967"),
    4: ("Suzuki", 2026, "Biasing Conformational Sampling in AlphaFold 3 and Boltz-2 via Pair Representation Scaling", "10.1021/acs.jcim.6c02094"),
    5: ("DockFormer", 2024, "DockFormer Efficient Multi-Modal Receptor-Ligand Interaction Prediction using Pair Transformer", "10.1101/2024.11.25.625135"),
    6: ("Kanev", 2021, "KLIFS an overhaul after the first 5 years of supporting kinase research", "10.1093/nar/gkaa895"),
    7: ("Modi", 2022, "Kincore a web resource for structural classification of protein kinases and their inhibitors", "10.1093/nar/gkab920"),
    8: ("Kornev", 2006, "Surface comparison of active and inactive protein kinases identifies a conserved activation mechanism", "10.1073/pnas.0607656103"),
    9: ("Kuang", 2025, "SuperWater Predicting Water Molecule Positions on Protein Structures by Generative AI", "10.1038/s42004-025-01789-4"),
    10: ("Zamanos", 2024, "HydraProt A New Deep Learning Tool for Fast and Accurate Prediction of Water Molecule Positions for Protein Structures", "10.1021/acs.jcim.3c01559"),
    11: ("Anstine", 2025, "AIMNet2 a neural network potential to meet your neutral, charged, organic, and elemental-organic needs", "10.1039/D4SC08572H"),
    12: ("Cho", 2025, "Label-Free, Quantum-Mechanically Informed Scoring of Protein-Ligand Complexes with Machine-Learned Interatomic Potentials", "10.26434/chemrxiv.15006459"),
    13: ("Kovacs", 2025, "MACE-OFF Short-Range Transferable Machine Learning Force Fields for Organic Molecules", "10.1021/jacs.4c07099"),
    14: ("Meller", 2023, "Predicting locations of cryptic pockets from single protein structures using the PocketMiner graph neural network", "10.1038/s41467-023-36699-3"),
    15: ("Parra", 2016, "Protein Frustratometer 2 a tool to localize energetic frustration in protein molecules, now with electrostatics", "10.1093/nar/gkw304"),
    16: ("Su", 2024, "SaProt Protein Language Modeling with Structure-Aware Vocabulary", "10.1101/2023.10.01.560349"),
    17: ("Hayes", 2025, "Simulating 500 million years of evolution with a language model", "10.1126/science.ads0018"),
    18: ("Heinzinger", 2024, "Bilingual language model for protein sequence and structure", "10.1093/nargab/lqae150"),
}

# (id, purpose, AND-groups of OR-phrases searched in title/abstract, OpenAlex search text)
YEARS = " AND PUB_YEAR:[2023 TO 2026]"
COFOLD = ["Boltz", "Boltz-2", "cofolding", "co-folding", "AlphaFold3", "AlphaFold 3", "Chai-1", "Pairformer"]
SITE = ["binding site", "binding pocket", "pocket prediction", "binding residue", "ligand-binding"]
SCANS = [
    ("S1", "co-folding + kinase + ligand", [COFOLD, ["kinase"], ["ligand", "inhibitor"]], "co-folding kinase ligand Boltz AlphaFold3"),
    ("S2", "co-folding + kinase conformational state", [COFOLD, ["kinase"], ["DFG", "activation loop", "conformational state", "conformational diversity"]], "kinase conformational state DFG AlphaFold3 Boltz co-folding"),
    ("S3", "AlphaFold/Pairformer representation -> binding-site prediction", [["pair representation", "AlphaFold2 representation", "AlphaFold embeddings", "AF2BIND", "Pairformer", "single representation"], SITE], "AlphaFold pair representation ligand binding site prediction"),
    ("S4", "Boltz / co-folding + pocket or binding-site prediction", [COFOLD, SITE], "Boltz co-folding binding pocket prediction"),
    ("S5", "allosteric kinase ligands + co-folding / deep learning", [["kinase"], ["allosteric"], COFOLD + ["deep learning", "docking"]], "allosteric kinase ligands co-folding benchmark"),
    ("S6", "PLM + kinase + binding site", [["protein language model", "ESM-2", "ESM2"], ["kinase"], SITE], "protein language model kinase binding site residue prediction"),
    ("S7", "co-folding leakage / memorization / temporal split", [COFOLD, ["leakage", "memorization", "memorisation", "temporal split", "training cutoff", "physical plausibility", "generalization", "generalisation"], ["ligand", "protein-ligand"]], "co-folding memorization leakage protein-ligand"),
    ("S8", "Boltz-2 + kinase + affinity", [["Boltz-2", "Boltz"], ["kinase"], ["affinity", "potency", "selectivity"]], "Boltz-2 kinase binding affinity selectivity"),
    ("S9", "pair-representation scaling / conformational steering", [["pair representation", "Pairformer"], ["scaling", "steering", "biasing", "perturbation"], ["conformation", "conformational"]], "pair representation scaling conformational sampling AlphaFold Boltz"),
    ("S10", "co-folding model embeddings reused for a downstream task", [["Boltz", "AlphaFold3", "Pairformer", "Protenix"], ["embedding", "embeddings", "latent representation", "internal representation"], ["downstream", "transfer learning", "feature extraction", "frozen", "predict"]], "Pairformer embeddings downstream prediction transfer learning protein ligand"),
]


def epmc_query(groups):
    return " AND ".join("(" + " OR ".join(f'TITLE:"{p}" OR ABSTRACT:"{p}"' for p in g) + ")" for g in groups) + YEARS

ARXIV = [
    ("A1", 'all:Boltz AND all:kinase'),
    ("A2", 'all:"co-folding" AND all:"binding site"'),
]


def get(url, tries=3):
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=40) as r:
                return r.read().decode("utf-8", "replace")
        except Exception as e:  # 429/5xx: wait and retry, then report
            err = e
            time.sleep(2 * (i + 1))
    return json.dumps({"fetch_error": str(err)})


def log(db, qid, query, hits, got):
    with open(SRC / "search_log.tsv", "a", encoding="utf-8") as f:
        f.write(f"{TODAY}\t{db}\t{qid}\t{query}\t{hits}\t{got}\n")


def norm(s):
    return set(re.findall(r"[a-z0-9]+", s.lower()))


def refs():
    out = []
    for k, (au, yr, title, doi) in REFS.items():
        d = json.loads(get("https://api.crossref.org/works/" + urllib.parse.quote(doi, safe="")))
        time.sleep(0.4)
        m = d.get("message") if isinstance(d, dict) else None
        if not m:
            out.append((k, doi, "NOT FOUND IN CROSSREF", "", "", ""))
            log("crossref", f"R{k}", doi, 0, 0)
            continue
        t = (m.get("title") or [""])[0]
        a = ((m.get("author") or [{}])[0]).get("family", "") or ((m.get("author") or [{}])[0]).get("name", "")
        y = (m.get("issued", {}).get("date-parts") or [[None]])[0][0]
        c = (m.get("container-title") or [""])[0] or m.get("institution", [{}])[0].get("name", "")
        overlap = len(norm(title) & norm(t)) / max(1, len(norm(title)))
        out.append((k, doi, t[:95], a, y, f"{c} | title-overlap {overlap:.2f} | claimed {au} {yr}"))
        log("crossref", f"R{k}", doi, 1, 1)
    (SRC / "refs_crossref.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    for r in out:
        print(*r, sep="\t")


def scan():
    for qid, purpose, groups, oa in SCANS:
        q = epmc_query(groups)
        url = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode(
            {"query": q, "format": "json", "pageSize": 15, "resultType": "lite"})
        d = json.loads(get(url))
        (SRC / f"{qid}_europepmc.json").write_text(json.dumps(d, indent=1), encoding="utf-8")
        res = (d.get("resultList") or {}).get("result", [])
        if "errCode" in d or "resultList" not in d:
            print(qid, "EUROPEPMC ERROR", d.get("errMsg") or d.get("fetch_error"))
        log("europepmc", qid, q, d.get("hitCount", "ERR"), len(res))
        print(f"\n== {qid} [{purpose}] EuropePMC hitCount={d.get('hitCount')} (top {len(res)} by relevance)")
        for r in res:
            print(f"  {r.get('pubYear')}\t{r.get('source')}\t{r.get('citedByCount')}\t{(r.get('title') or '')[:110]}\t{r.get('doi')}")
        time.sleep(0.5)
        url = "https://api.openalex.org/works?" + urllib.parse.urlencode(
            {"search": oa, "filter": "from_publication_date:2023-01-01", "per-page": 10,
             "select": "id,doi,title,publication_year,cited_by_count,type"})
        d = json.loads(get(url))
        (SRC / f"{qid}_openalex.json").write_text(json.dumps(d, indent=1), encoding="utf-8")
        res = d.get("results", [])
        log("openalex", qid, oa, (d.get("meta") or {}).get("count", "ERR"), len(res))
        print(f"-- {qid} OpenAlex count={(d.get('meta') or {}).get('count')} (top {len(res)} by relevance)")
        for r in res:
            print(f"  {r.get('publication_year')}\t{r.get('type')}\t{r.get('cited_by_count')}\t{(r.get('title') or '')[:110]}\t{r.get('doi')}")
        time.sleep(0.5)
    for qid, q in ARXIV:
        time.sleep(3.2)  # arXiv: 1 request per 3 s
        x = get("https://export.arxiv.org/api/query?" + urllib.parse.urlencode({"search_query": q, "max_results": 10, "sortBy": "relevance"}))
        (SRC / f"{qid}_arxiv.xml").write_text(x, encoding="utf-8")
        n = re.search(r"<opensearch:totalResults[^>]*>(\d+)<", x)
        titles = re.findall(r"<entry>.*?<title>(.*?)</title>.*?<published>(\d{4})", x, flags=re.S)
        log("arxiv", qid, q, n.group(1) if n else "ERR", len(titles))
        print(f"\n== {qid} arXiv total={n.group(1) if n else 'ERR'}")
        for t, y in titles:
            print(f"  {y}\t{' '.join(t.split())[:120]}")


def abstracts(ids):
    """Title, first authors, venue, date and abstract for DOIs (Europe PMC) or arXiv ids (prefix 'arxiv:')."""
    out = {}
    for i in ids:
        if i.startswith("arxiv:"):
            time.sleep(3.2)
            x = get("https://export.arxiv.org/api/query?id_list=" + i[6:])
            e = re.search(r"<entry>(.*?)</entry>", x, flags=re.S)
            g = lambda tag: " ".join(re.sub(r"<[^>]+>", "", (re.search(f"<{tag}[^>]*>(.*?)</{tag}>", e.group(1), flags=re.S) or [0, ""])[1]).split()) if e else ""
            out[i] = {"title": g("title"), "date": g("published")[:10], "venue": "arXiv", "abstract": g("summary")}
        else:
            d = json.loads(get("https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode(
                {"query": f'DOI:"{i}"', "format": "json", "resultType": "core"})))
            r = ((d.get("resultList") or {}).get("result") or [{}])[0]
            out[i] = {"title": r.get("title"), "authors": (r.get("authorString") or "")[:90], "date": r.get("firstPublicationDate"),
                      "venue": (r.get("journalInfo") or {}).get("journal", {}).get("title") or (r.get("bookOrReportDetails") or {}).get("publisher"),
                      "abstract": re.sub(r"<[^>]+>", "", r.get("abstractText") or "")}
            time.sleep(0.4)
        log("abstract", i, i, 1, 1 if out[i].get("abstract") else 0)
    (SRC / "abstracts.json").write_text(json.dumps(out, indent=1, ensure_ascii=False), encoding="utf-8")
    for k, v in out.items():
        print(f"\n### {k}\n{v.get('title')} | {v.get('authors','')} | {v.get('venue')} | {v.get('date')}\n{(v.get('abstract') or 'NO ABSTRACT RETURNED')[:1500]}")


if __name__ == "__main__":
    {"refs": refs, "scan": scan}.get(sys.argv[1], lambda: abstracts(sys.argv[2:]))()
