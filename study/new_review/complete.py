"""Retry only unavailable Crossref records and test documented EPMC POST endpoint."""
from review import *
def complete():
    missing = list(csv.DictReader(open("recovery.tsv",encoding="utf-8"),delimiter="\t"))
    for row in missing:
        if row["source"]!="Crossref" or row["available"]!="NA": continue
        key=row["key"]
        q=queries[int(key[1])-1]
        p=dict(query=q,rows=100,select="DOI,title,author,type,published,relation,abstract")
        filters=row["query"][len(q):].strip()
        if filters: p["filter"]=filters
        msg=retrieve(key,CROSS,p).get("message",{})
        row.update(available=msg.get("total-results","NA"),captured=len(msg.get("items",[])))
        time.sleep(2)
    for row in missing:
        if row["source"]!="Europe PMC" or row["available"]!="NA": continue
        url=EPMC+"searchPOST"
        p=dict(query=row["query"],format="json",resultType="lite",pageSize=1000)
        name=row["key"]+"0.json"
        try:
            with req.urlopen(req.Request(url,data=enc.urlencode(p).encode(),headers={"User-Agent":"TSCMetadataStudy/1.1"}),timeout=30) as f:
                data=f.read()
                msg=json.loads(data)
            (CACHE/name).write_bytes(data)
            event([name,url+" POST "+enc.urlencode(p),200,len(data),hashlib.sha256(data).hexdigest()])
            row.update(available=msg.get("hitCount","NA"),captured=len(msg.get("resultList",{}).get("result",[])),rule="searchPOST first 1000")
        except Exception as exc:
            event([name,url+" POST "+enc.urlencode(p),str(exc),"",""])
            break
    query_table={row["key"]:row for row in csv.DictReader(open("search.tsv",encoding="utf-8"),delimiter="\t")}
    query_table.update({row["key"]:row for row in missing})
    tsv("search_final.tsv",list(query_table.values()))
    fetch("extras.xml",PUB+"efetch.fcgi?db=pubmed&retmode=xml&id=36951126,38346993,31012843,37104570")
    fetch("PMC4271068.html","https://pmc.ncbi.nlm.nih.gov/articles/PMC4271068/", lambda s: b"citation_title" in s)
    for name in ["GSE208539","GSE204722"]: geo(name)
if __name__=="__main__": complete()

