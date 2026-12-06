import re, csv, glob, sys
REP=''
for f in sorted(glob.glob('claim_checks_*.md')):
    REP+=open(f,encoding='utf-8').read()+'\n'
# also tables of source files are in reports only partly; add the tagged Tables? no
TEXT={}
for l in open('manuscript_tagged.md',encoding='utf-8').read().split('\n'):
    m=re.search(r'\[claim:(C\d+)\]',l)
    if m: TEXT[m[1]]=re.sub(r'\s*\[(claim|evidence):[^\]]*\]','',l).strip()
rows=list(csv.DictReader(open('claims.csv',encoding='utf-8')))
def toks(t):
    t=re.sub(r'<[^>]+>','',t)
    t=re.sub(r'\[\d+(?:[,–-]\d+)*\]','',t)           # citations
    t=re.sub(r'(Table|Tables|Figure|Equation|Equations|Supplementary Table|fold|folds|seed|seeds|group|windows?|C|T|S|E|P|ESM-?|ESM2|Boltz-)\s*\d+','',t)
    out=[]
    for m in re.finditer(r'\d[\d,]*(?:\.\d+)?%?',t):
        s=m[0].rstrip(',')
        if re.fullmatch(r'\d{1,2}',s): continue
        out.append(s)
    return out
res={}
for r in rows:
    t=toks(TEXT[r['claim_id']])
    miss=[x for x in t if x not in REP and x.replace(',','') not in REP and x.rstrip('%') not in REP]
    res[r['claim_id']]=(r['section'],len(t),miss)
import json
json.dump(res,open('checks/_tok.json','w'))
from collections import Counter
c=Counter()
for k,(s,n,m) in res.items():
    c[(s, 'no_num' if n==0 else ('all_in_reports' if not m else 'missing'))]+=1
for k,v in sorted(c.items()): print(k,v)
