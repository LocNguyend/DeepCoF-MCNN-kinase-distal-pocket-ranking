import re, csv, glob, sys
sec = sys.argv[1]
cov={}
for f in sorted(glob.glob('claim_checks_*.md'))+sorted(glob.glob('checks/claim_checks_*.py')):
    t=open(f,encoding='utf-8').read()
    for m in re.finditer(r'C(\d{3})\s*[-–]\s*C?(\d{3})',t):
        a,b=int(m[1]),int(m[2])
        if 0<b-a<80:
            for i in range(a,b+1): cov.setdefault(f"C{i:03d}",set()).add(f)
    for m in re.finditer(r'\bC(\d{3})\b',t):
        cov.setdefault(f"C{m[1]}",set()).add(f)
TEXT={}
for l in open('manuscript_tagged.md',encoding='utf-8').read().split('\n'):
    m=re.search(r'\[claim:(C\d+)\]',l)
    if m: TEXT[m[1]]=re.sub(r'\s*\[(claim|evidence):[^\]]*\]','',l).strip()
rows=list(csv.DictReader(open('claims.csv',encoding='utf-8')))
for r in rows:
    if r['claim_id'] not in cov and r['section']==sec:
        print(f"{r['claim_id']} [{r['claim_kind']}] {TEXT[r['claim_id']][:int(sys.argv[2])]}")
