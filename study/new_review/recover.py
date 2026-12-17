"""Complete the Crossref run after validation failure and try the secondary Europe PMC endpoint."""
from review import *
def additional():
    for txt in ["PMC10164554","PMC3789077","PMC8557419","PMC11015026"]:
        if not (CACHE/(txt+".xml")).exists():
            fetch(txt+".html","https://pmc.ncbi.nlm.nih.gov/articles/"+txt+"/",lambda b: b"citation_title" in b)
    tree=json.loads((CACHE/"git.json").read_bytes())
    for item in tree["tree"]:
        path=item["path"]
        if path=="RNA-seq/get_nearest_TE.R" or path=="README.md":
            data=fetch(path.replace("/","_"),"https://raw.githubusercontent.com/MBrancoLab/Frost_2022_hTroph/"+tree["sha"]+"/"+enc.quote(path))
            if data: assert hashlib.sha1(f"blob {len(data)}\0".encode()+data).hexdigest()==item["sha"]
    for i in [7635695,7635696,7635701,7635702]: geo("GSM"+str(i))
    other=["31012843","37104570"]
    for txt in ["PMC6499241","PMC4271068"]:
        doc=document(txt)
        if doc is not None: other.append(doc.findtext(".//article-id[@pub-id-type='pmid']"))
    ids=set(other)
    for path in CACHE.glob("seed*_pubmed_pubmed_*.json"):
        for db in json.loads(path.read_bytes())["linksets"][0].get("linksetdbs",[]):
            ids.update(db["links"])
    ids=sorted(ids)
    for start in range(0,len(ids),100):
        group=",".join(ids[start:start+100])
        fetch("Pub_"+hashlib.sha256(group.encode()).hexdigest()[:10]+".xml",PUB+"efetch.fcgi?db=pubmed&retmode=xml&id="+group)

def resume():
    # Keep records of failed original attempts. Use valid selectable fields.
    rows=[]
    for n,q in enumerate(queries,1):
        for recent in [False,True]:
            code=f"Q{n}"+("_recent" if recent else "_all")
            for suffix in ["cross","posted"]:
                p=dict(query=q,rows=100,select="DOI,title,author,type,published,relation,abstract")
                filters=[]
                if recent: filters += [f"from-pub-date:{SINCE}",f"until-pub-date:{UNTIL}"]
                if suffix=="posted": filters+=["type:posted-content"]
                if filters: p["filter"]=",".join(filters)
                key=code+"_"+suffix
                msg=retrieve(key,CROSS,p).get("message",{})
                rows.append(dict(key=key,source="Crossref",query=q+" "+p.get("filter",""),available=msg.get("total-results","NA"),captured=len(msg.get("items",[])),rule="top 100 by relevance, not Boolean"))
            for suffix in ["epmc","ppr"]:
                key=code+"_"+suffix
                if (CACHE/(key+"0.json")).exists(): continue
                q2=q+(f" AND FIRST_PDATE:[{SINCE} TO {UNTIL}]" if recent else "")+(" AND SRC:PPR" if suffix=="ppr" else "")
                p=dict(query=q2,format="json",pageSize=1000,resultType="lite")
                total=0
                for page in range(10):
                    msg=retrieve(key+str(page),"https://www.ebi.ac.uk/europepmc/webservices/rest/search",p | {"synonym":"false"})
                    total+=len(msg.get("resultList",{}).get("result",[]))
                    if total>=msg.get("hitCount",0) or not msg.get("nextCursorMark"): break
                    p["cursorMark"]=msg["nextCursorMark"]
                rows.append(dict(key=key,source="Europe PMC",query=q2,available=msg.get("hitCount","NA"),captured=total,rule="no synonym expansion, first 10000 by relevance"))
            tsv("recovery.tsv",rows)
if __name__=="__main__":
    additional()
    resume()

