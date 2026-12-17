import json,ssl,certifi,urllib.request,html,re,time
from pathlib import Path
import run_exp2 as engine
D=Path('refs');D.mkdir(exist_ok=True)
ctx=ssl.create_default_context(cafile=certifi.where())
doi=['10.1038/ng.2553','10.1093/molbev/msab223','10.1038/s41594-023-00960-6','10.1038/s41467-024-51921-6','10.7554/eLife.44344','10.1186/s13072-019-0287-4','10.1093/nar/gky677','10.1038/s41598-019-45839-z','10.1038/s41467-023-40424-5','10.1093/nar/gkaa1087']
def get(k,u):
    p=D/(k+'.json')
    if not p.exists():
        p.write_bytes(urllib.request.urlopen(u,context=ctx,timeout=25).read())
        time.sleep(.5)
    return json.loads(p.read_bytes())
try:
    r=get('pmid36951126','https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:36951126%20AND%20SRC:MED&format=json')
    doi.append(r['resultList']['result'][0]['doi'])
except Exception as e: print(e)
data=[]
for i,d in enumerate(doi,1):
    try:
        m=get(str(i),'https://api.crossref.org/works/'+d)['message']
        assert m['DOI'].lower()==d.lower()
        row=dict(number=i,authors=', '.join(a.get('family','')+' '+''.join(w[:1] for w in a.get('given','').split()) for a in m['author'][:3])+(' et al.' if len(m['author'])>3 else ''),title=html.unescape(re.sub('<[^>]+>','',m['title'][0])),journal=m['container-title'][0],year=m['published']['date-parts'][0][0],volume=m.get('volume',''),pages=m.get('page',m.get('article-number','')),doi=d)
        print(row,flush=True)
        data.append(row)
    except Exception as e: print(i,d,e)
engine.table(D/'references.tsv',data)
