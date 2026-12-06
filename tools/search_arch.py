"""Architecture-family search for 07_model_design.md (step 2 of the my-dl-model-design skill). Standard library only.

  python -I -X utf8 search_arch.py

Databases: Europe PMC (title and abstract, relevance order, 2022 on, core records so the abstract is returned), arXiv (all fields), OpenAlex (text search).
First page only (6 records per query and database); hit counts are reported but results are NOT exhaustive. No key and no e-mail are sent.
Each call is appended to ../sources/search_log.tsv; the records are saved in ../sources/arch_search_<date>.json.
Every record is read at abstract level only (read level A).
"""
import datetime, json, pathlib, re, time, urllib.parse, urllib.request
import xml.etree.ElementTree as ET

ROOT = pathlib.Path(__file__).resolve().parent.parent
TODAY = datetime.date.today().isoformat()
UA = {"User-Agent": "literature-scan/1.0"}
N = 6

QUERIES = [  # id, purpose, AND-groups of OR-phrases (Europe PMC); arXiv and OpenAlex use the plain text
    ("A1", "residue-level binding site head on a protein language model", [["binding site", "binding residue", "ligand-binding residue"], ["protein language model", "ESM-2", "ESM2", "language model"]], "binding site prediction protein language model residue-level"),
    ("A2", "pair representation of a structure model used for binding site prediction", [["pair representation", "pairwise representation"], ["AlphaFold", "Evoformer", "Pairformer"], ["binding", "pocket"]], "AlphaFold pair representation binding site prediction logistic regression"),
    ("A3", "graph network on a predicted structure with language-model embeddings", [["graph neural network", "graph attention", "GNN"], ["AlphaFold", "predicted structure", "ESMFold"], ["binding site", "pocket", "binding residue"], ["ESM", "language model"]], "graph neural network predicted structure ESM embeddings binding site"),
    ("A4", "allosteric site prediction by deep learning", [["allosteric"], ["deep learning", "neural network", "language model"], ["site", "pocket", "residue"]], "allosteric site prediction deep learning protein language model"),
    ("A5", "cryptic pocket prediction by a graph network", [["cryptic pocket", "cryptic site"], ["graph neural network", "deep learning", "machine learning"]], "cryptic pocket prediction graph neural network"),
    ("A6", "co-folding model representations used for a downstream residue task", [["Boltz", "Pairformer", "co-folding", "cofolding", "AlphaFold 3", "AlphaFold3"], ["embedding", "representation", "features"], ["downstream", "residue-level", "binding site", "pocket"]], "Boltz Pairformer representations downstream residue-level binding site"),
    ("A7", "fusing two protein representations with few labels", [["protein language model", "ESM-2"], ["structure", "AlphaFold"], ["fusion", "combining", "concatenat"], ["few labels", "low-data", "small dataset", "limited data", "linear probe"]], "fusing protein language model and structure features small dataset linear probe"),
    ("A8", "kinase-specific residue or pocket prediction with conformational state", [["kinase"], ["conformation", "DFG", "state"], ["deep learning", "language model", "neural network"], ["binding", "pocket", "inhibitor"]], "kinase conformational state deep learning pocket prediction language model"),
]


def get(url):
    return urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=60).read()


def epmc(groups):
    q = " AND ".join("(" + " OR ".join(f'(TITLE:"{p}" OR ABSTRACT:"{p}")' for p in g) + ")" for g in groups) + " AND (FIRST_PDATE:[2022-01-01 TO 2026-12-31])"
    u = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode({"query": q, "format": "json", "pageSize": N, "resultType": "core"})
    j = json.loads(get(u))
    recs = [dict(db="EuropePMC", id=r.get("doi") or r.get("id"), title=r.get("title"), year=r.get("pubYear"), src=r.get("source"), abstract=re.sub(r"<[^>]+>", "", r.get("abstractText") or "")) for r in j["resultList"]["result"]]
    return q, j.get("hitCount"), recs


def arxiv(text):
    q = " AND ".join(f'all:"{w}"' if " " in w else f"all:{w}" for w in text.split()[:0]) or "all:" + urllib.parse.quote(text)
    u = "http://export.arxiv.org/api/query?" + urllib.parse.urlencode({"search_query": "all:" + text, "max_results": N, "sortBy": "relevance"})
    root = ET.fromstring(get(u))
    ns = {"a": "http://www.w3.org/2005/Atom", "o": "http://a9.com/-/spec/opensearch/1.1/"}
    total = root.findtext("o:totalResults", namespaces=ns)
    recs = [dict(db="arXiv", id=e.findtext("a:id", namespaces=ns), title=" ".join((e.findtext("a:title", namespaces=ns) or "").split()), year=(e.findtext("a:published", namespaces=ns) or "")[:4], src="arXiv",
                 abstract=" ".join((e.findtext("a:summary", namespaces=ns) or "").split())) for e in root.findall("a:entry", ns)]
    return u, total, recs


def openalex(text):
    u = "https://api.openalex.org/works?" + urllib.parse.urlencode({"search": text, "per-page": N, "filter": "from_publication_date:2022-01-01"})
    j = json.loads(get(u))
    recs = []
    for r in j["results"]:
        inv = r.get("abstract_inverted_index") or {}
        words = {}
        for w, pos in inv.items():
            for p in pos:
                words[p] = w
        recs.append(dict(db="OpenAlex", id=r.get("doi") or r.get("id"), title=r.get("title"), year=r.get("publication_year"), src=(r.get("primary_location") or {}).get("source", {}) and (r["primary_location"]["source"] or {}).get("display_name"),
                         abstract=" ".join(words[k] for k in sorted(words))))
    return u, j["meta"]["count"], recs


out = []
log = open(ROOT / "sources" / "search_log.tsv", "a", encoding="utf-8")
for qid, purpose, groups, text in QUERIES:
    for name, fn, arg in (("europepmc", epmc, groups), ("arxiv", arxiv, text), ("openalex", openalex, text)):
        try:
            q, hits, recs = fn(arg)
        except Exception as e:                                   # a failed call is reported, not hidden
            print(f"{qid} {name}: FAILED {e}")
            log.write(f"{TODAY}\t{name}\t{qid}\tFAILED {e}\t0\t0\n")
            continue
        log.write(f"{TODAY}\t{name}\t{qid}\t{purpose}\t{hits}\t{len(recs)}\n")
        out.append(dict(qid=qid, purpose=purpose, db=name, hits=hits, query=q, records=recs))
        print(f"\n## {qid} {name} ({purpose}); hits {hits}")
        for r in recs:
            print(f"- [{r['year']}] {r['title']} | {r['id']} | {r['src']}\n    {r['abstract'][:260]}")
        time.sleep(3.2 if name == "arxiv" else 0.6)
log.close()
(ROOT / "sources" / f"arch_search_{TODAY}.json").write_text(json.dumps(out, ensure_ascii=False, indent=1), encoding="utf-8")
