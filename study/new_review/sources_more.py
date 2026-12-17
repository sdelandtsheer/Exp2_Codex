from review import *
for pmc in ("PMC10415281","PMC10861538","PMC13736139","PMC12587658","PMC12969887","PMC1781489","PMC6544436","PMC10250217"):
    fetch(pmc+".html","https://pmc.ncbi.nlm.nih.gov/articles/"+pmc+"/",lambda b: b"citation_title" in b)
for query in ["trophoblast stem cell AND H3K27ac AND H3K4me1 AND H3K4me3", "(hTSC OR mTSC) AND H3K27ac AND H3K4me1 AND H3K4me3"]:
    name="cohorts_"+str(len(query))
    result=retrieve(name,PUB+"esearch.fcgi",dict(db="gds",term=query,retmode="json",retmax=1000))
    ids=result.get("esearchresult",{}).get("idlist",[])
    print(query,len(ids))
    for j in range(0,len(ids),80):
        retrieve(name+"_summ"+str(j),PUB+"esummary.fcgi",dict(db="gds",id=",".join(ids[j:j+80]),retmode="json"))
for acc in ["GSM7635694","GSM7635700"]:
    # Verify file type and declared resolutions. Do not fetch matrices.
    source=(CACHE/(acc+".txt")).read_text(encoding="utf-8")
    url=re.search("ftp://[^\n]+hic",source).group().replace("ftp://","https://")
    try:
        with req.urlopen(req.Request(url,headers={"Range":"bytes=0-4095"}),timeout=30) as f:
            data=f.read(4096)
            name=acc+"_header.bin"
            event([name,url+" Range 0-4095",f.status,len(data),hashlib.sha256(data).hexdigest()])
            if data.startswith(b"HIC\0"): (CACHE/name).write_bytes(data)
    except Exception as e:
        event([acc+"_header.bin",url+" Range 0-4095",str(e),"",""])

