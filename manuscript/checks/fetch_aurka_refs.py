"""Save the Europe PMC record (title, authors, journal, year, DOI, PMID, abstract) of the four references on AURKA (11 to 14) cited in the Introduction. Needs network; fill_aurka_case.py reads the saved file and needs none.
  python -I -X utf8 fetch_aurka_refs.py
"""
import json, pathlib, re, urllib.parse, urllib.request
PMIDS = {"11": "22864622", "12": "33451333", "13": "25175806", "14": "27339427"}
out = {}
for ref, pmid in PMIDS.items():
    u = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode({"query": f"EXT_ID:{pmid} AND SRC:MED", "format": "json", "resultType": "core"})
    r = json.load(urllib.request.urlopen(u, timeout=60))["resultList"]["result"][0]
    assert r["pmid"] == pmid
    out[ref] = {"pmid": pmid, "doi": r["doi"], "title": r["title"].rstrip("."), "authors": r["authorString"].rstrip("."), "journal": r["journalInfo"]["journal"]["title"], "year": int(r["pubYear"]),
                "abstract": re.sub(r"<[^>]+>", "", r["abstractText"])}
p = pathlib.Path(__file__).with_name("aurka_refs_europepmc_2026-11-28.json")
p.write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
print(p.name, {k: (v["year"], v["doi"], len(v["authors"].split(", "))) for k, v in out.items()})
