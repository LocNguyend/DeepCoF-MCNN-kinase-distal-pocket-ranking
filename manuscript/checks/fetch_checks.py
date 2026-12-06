# Record of the 2026-11-24 bibliographic checks for the Introduction (public metadata only).
import json, urllib.request, urllib.parse, datetime, re
DOIS = {
 "riedlova_jctc":"10.1021/acs.jctc.6c00427","gatlin_prosci":"10.1002/pro.70714","parikh_crps":"10.1016/j.xcrp.2026.103448",
 "skrinjar_nsmb":"10.1038/s41594-026-01797-5","obendorf_jcim":"10.1021/acs.jcim.6c02169","cafe_biorxiv":"10.64898/2026.07.19.739466",
 "boltz2_biorxiv":"10.1101/2025.06.14.659707","esm2_science":"10.1126/science.ade2574","kincore_nar":"10.1093/nar/gkab920",
 "af2bind_natmeth":"10.1038/s41592-026-03011-2"}
def get(url):
    req=urllib.request.Request(url,headers={"User-Agent":"manuscript-check/1.0"})
    with urllib.request.urlopen(req,timeout=40) as r: return r.read().decode("utf-8")
out={"checked_on":str(datetime.date.today()),"records":{}}
for key,doi in DOIS.items():
    rec={"doi":doi}
    try:
        m=json.loads(get("https://api.crossref.org/works/"+urllib.parse.quote(doi)))["message"]
        rec["crossref"]={"title":(m.get("title") or [""])[0],"container":(m.get("container-title") or [""])[0],
          "year":(m.get("issued",{}).get("date-parts") or [[None]])[0][0],
          "authors":[(a.get("given","")+" "+a.get("family","")).strip() for a in m.get("author",[])][:40],"type":m.get("type")}
    except Exception as e: rec["crossref"]="ERROR "+str(e)[:100]
    try:
        q=urllib.parse.quote('DOI:"%s"'%doi)
        j=json.loads(get("https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=%s&resultType=core&format=json"%q))
        r=(j.get("resultList",{}).get("result") or [None])[0]
        rec["europepmc"]=None if not r else {"id":r.get("id"),"source":r.get("source"),"pmid":r.get("pmid"),"title":r.get("title"),"abstract":re.sub(r"<[^>]+>","",r.get("abstractText","") or "")}
    except Exception as e: rec["europepmc"]="ERROR "+str(e)[:100]
    out["records"][key]=rec
try:
    x=get("http://export.arxiv.org/api/query?id_list=2610.17696")
    out["records"]["zpocket_arxiv"]={"arxiv":"2610.17696","title":re.search(r"<title>(.*?)</title>",x.split("<entry>")[1],re.S).group(1).strip(),
       "authors":re.findall(r"<name>(.*?)</name>",x),"published":re.search(r"<published>(.*?)</published>",x).group(1)}
except Exception as e: out["records"]["zpocket_arxiv"]="ERROR "+str(e)[:100]
json.dump(out,open("intro_checks_2026-11-24.json","w",encoding="utf-8"),indent=1,ensure_ascii=False)
for k,v in out["records"].items():
    cr=v.get("crossref") if isinstance(v,dict) else None
    print(k, "|", (cr if isinstance(cr,str) else (cr or {}).get("title") if cr else v.get("title")), "|", (cr or {}).get("year") if isinstance(cr,dict) else "", "|", (v.get("europepmc") or {}).get("pmid") if isinstance(v.get("europepmc"),dict) else v.get("europepmc"))
