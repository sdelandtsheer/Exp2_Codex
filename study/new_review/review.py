"""Public evidence audit, Python 3.11+ standard library. Read README.md before rerun."""
import csv, datetime as dt, hashlib, io, json, os, re, sys, time, urllib.error, urllib.parse as enc, urllib.request as req, xml.etree.ElementTree as ET, zipfile
from pathlib import Path
from html import unescape

HOME = Path(__file__).resolve().parent
os.chdir(HOME)
CACHE = HOME / "records"
CACHE.mkdir(exist_ok=True)
now = lambda: dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")
queries = [
"(endogenous retrovirus OR endogenous retroviral OR transposable element) AND (placenta OR trophoblast) AND (convergent OR parallel OR orthologous OR co-option)",
"(ERV OR LTR) AND (trophoblast stem cell) AND (H3K27ac OR enhancer) AND (mouse OR rodent) AND (human OR primate)",
"(transposable element OR repeat) AND (orthologous gene OR syntenic) AND (regulatory turnover OR independent recruitment OR convergent regulation)",
"ZFP42 AND (trophoblast OR placenta) AND (LTR OR retrovirus)"]
SINCE, UNTIL = "2023-01-01", "2026-12-17"
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/"
CROSS = "https://api.crossref.org/works"
PUB = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
GEO = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc="
GIT = "https://api.github.com/repos/MBrancoLab/Frost_2022_hTroph/"
SEEDS = ["10.1038/s41594-023-00960-6","10.1038/s41467-024-51921-6","10.1038/ng.2553","10.1093/molbev/msab223","10.1038/s44319-024-00118-5"]
def tsv(name, rows, header=None):
    if not rows and not header: return
    with open(name,"w",encoding="utf-8",newline="") as stream:
        w=csv.DictWriter(stream,fieldnames=header or rows[0],delimiter="\t",lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

def clean(text):
    return " ".join(unescape(re.sub(r"<[^>]*>", "", text or "")).split())

def event(fields):
    path = HOME / ("fetch_" + sys.argv[1] + ".tsv")
    isnew=not path.exists()
    with path.open("a",encoding="utf-8",newline="") as stream:
        writer=csv.writer(stream,delimiter="\t",lineterminator="\n")
        if isnew: writer.writerow(["utc","file","url","result","bytes","sha256"])
        writer.writerow([now()]+fields)

def fetch(name,url,validate=None):
    path=CACHE/name
    if path.exists():
        return path.read_bytes()
    for attempt in range(2):
        time.sleep(2.0 if attempt else (0.46 if "ncbi.nlm" in url else 0.15))
        try:
            with req.urlopen(req.Request(url,headers={"User-Agent":"TSCMetadataStudy/1.1"}),timeout=45) as response:
                data=response.read()
                if not data: raise ValueError("empty response")
                if name.endswith(".json"): json.loads(data)
                if name.endswith(".xml"): ET.fromstring(data)
                if name.endswith(".xlsx") and not zipfile.is_zipfile(io.BytesIO(data)): raise ValueError("not a spreadsheet")
                if validate and not validate(data): raise ValueError("unexpected record")
                path.write_bytes(data)
                event([name,url,response.status,len(data),hashlib.sha256(data).hexdigest()])
                print(name,len(data),flush=True)
                return data
        except Exception as exc:
            err=exc.read(250).decode(errors="replace") if isinstance(exc,urllib.error.HTTPError) else ""
            event([name,url,clean(str(exc)+" "+err),"",""])
            print(name,exc,flush=True)
            if isinstance(exc,urllib.error.HTTPError) and exc.code in [400,403,404]: break
    return b""

def document(pmcid):
    data=fetch(pmcid+".xml",EPMC+pmcid+"/fullTextXML")
    if data: return ET.fromstring(data)
    return None

def records():
    doc=document("PMC10113160")
    for item in doc.iter("supplementary-material"):
        xlsx=item.find(".//media")
        if xlsx is None: continue
        name=xlsx.attrib.get("{http://www.w3.org/1999/xlink}href","")
        print(name)
        if name.endswith(".xlsx"):
            for url in [
                "https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fs41594-023-00960-6/MediaObjects/"+name,
                "https://pmc.ncbi.nlm.nih.gov/articles/PMC10113160/bin/"+name]:
                if fetch(name,url): break
    fetch("seacr.md","https://raw.githubusercontent.com/FredHutch/SEACR/master/README.md")
    fetch("seacr.sh","https://raw.githubusercontent.com/FredHutch/SEACR/master/SEACR_1.3.sh")
    tree=json.loads(fetch("git.json",GIT+"git/trees/main?recursive=1") or "{}")
    for item in tree.get("tree",[]):
        path=item["path"]
        if "ompar" in path and path.lower().endswith((".r",".rmd")):
            data=fetch(path.replace("/","_"),"https://raw.githubusercontent.com/MBrancoLab/Frost_2022_hTroph/"+tree["sha"]+"/"+enc.quote(path))
            if data: assert hashlib.sha1(f"blob {len(data)}\0".encode()+data).hexdigest()==item["sha"]
    for acc in ["GSE200761","GSE200763","GSE208361","GSE42207","GSE237677","GSM1035380","GSM7635694","GSM7635700","GSM7036266","GSM6043313","GSM6043321"]:
        geo(acc)
    for acc, pattern in [("GSE200761",r"(?:hTSC|mTSC),"),("GSE208361",r"(?:input|H3K27ac)"),("GSE42207",r"(?:input|H3K27ac)")]:
        data=fetch(acc+"_brief.txt",GEO+acc+"&targ=gsm&form=text&view=brief")
        for sample,title in re.findall(r"\^SAMPLE = (\w+)\s+!Sample_title = ([^\n]+)",data.decode(errors="replace")):
            print(sample,title)
            if re.search(pattern,title,re.I): geo(sample)
    for genome,link in [("hg38","https://www.gencodegenes.org/human/release_38.html"),("mm10","https://www.gencodegenes.org/mouse/release_M25.html")]:
        fetch(genome+".html",link)
        fetch(genome+"_chains.html","https://hgdownload.soe.ucsc.edu/goldenPath/"+genome+"/liftOver/")
        fetch(genome+"_repeat.html","https://genome.ucsc.edu/cgi-bin/hgTrackUi?db="+genome+"&g=rmsk")

def geo(acc):
    return fetch(acc+".txt",GEO+acc+"&targ=self&form=text&view=full",lambda s: b"= "+acc.encode() in s[:100])

if __name__=="__main__" and sys.argv[1]=="sources": records()


def retrieve(key,base,params):
    url=base+"?"+enc.urlencode(params)
    return json.loads(fetch(key+".json",url) or "{}")

def searches():
    rows=[]
    for number,query in enumerate(queries,1):
        for recent in [False,True]:
            code=f"Q{number}"+("_recent" if recent else "_all")
            q=query+(f" AND ({SINCE.replace('-','/')}:{UNTIL.replace('-','/')}[dp])" if recent else "")
            res=retrieve(code+"_pub",PUB+"esearch.fcgi",dict(db="pubmed",term=q,retmode="json",retmax=9999)).get("esearchresult",{})
            rows.append(dict(key=code+"_pub",source="PubMed",query=q,available=res.get("count","NA"),captured=len(res.get("idlist",[])),rule="PMID, database translation stored"))
            p=dict(query=query,rows=100,select="DOI,title,author,type,published,relation,abstract")
            if recent: p["filter"]=f"from-pub-date:{SINCE},until-pub-date:{UNTIL}"
            for suffix in ["cross","posted"]:
                if suffix=="posted": p["filter"]=(",".join([p.get("filter",""),"type:posted-content"])).lstrip(",")
                key=code+"_"+suffix
                msg=retrieve(key,CROSS,p).get("message",{})
                rows.append(dict(key=key,source="Crossref",query=query+" "+p.get("filter",""),available=msg.get("total-results","NA"),captured=len(msg.get("items",[])),rule="top 100 by relevance, not Boolean"))
            q=query+(f" AND FIRST_PDATE:[{SINCE} TO {UNTIL}]" if recent else "")
            for suffix in ["epmc","ppr"]:
                if suffix=="ppr": q+=" AND SRC:PPR"
                key=code+"_"+suffix
                p=dict(query=q,format="json",pageSize=1000,resultType="lite")
                total=0
                for page in range(10):
                    msg=retrieve(key+str(page),EPMC+"search",p)
                    total+=len(msg.get("resultList",{}).get("result",[]))
                    if total>=msg.get("hitCount",0) or not msg.get("nextCursorMark"): break
                    p["cursorMark"]=msg["nextCursorMark"]
                rows.append(dict(key=key,source="Europe PMC",query=q,available=msg.get("hitCount","NA"),captured=total,rule="first 10000 by relevance"))
            tsv("search.tsv",rows)
    ids=sorted({pid for path in CACHE.glob("Q*_pub.json") for pid in json.loads(path.read_bytes())["esearchresult"]["idlist"]})
    for start in range(0,len(ids),150):
        group=",".join(ids[start:start+150])
        fetch("Pub_"+hashlib.sha256(group.encode()).hexdigest()[:10]+".xml",PUB+"efetch.fcgi?db=pubmed&retmode=xml&id="+group)

def anchors():
    rows=[]
    for i,doi in enumerate(SEEDS):
        key="seed"+str(i+1)
        msg=retrieve(key+"_doi",CROSS+"/"+doi,{}).get("message",{})
        res=retrieve(key+"_pub",PUB+"esearch.fcgi",dict(db="pubmed",term=doi+"[doi]",retmode="json")).get("esearchresult",{})
        pid=(res.get("idlist",[])+[""])[0]
        if pid:
            data=fetch(key+".xml",PUB+"efetch.fcgi?db=pubmed&retmode=xml&id="+pid)
            pmc=ET.fromstring(data).findtext(".//ArticleId[@IdType='pmc']","") if data else ""
            if pmc: document(pmc)
        rows.append(dict(doi=doi,pmid=pid,pmcid=pmc if pid else "",title=(msg.get("title",[])+[""])[0],url="https://doi.org/"+doi))
        if i<2 and pid:
            for direction in ["citations","references"]:
                retrieve(key+"_"+direction,EPMC+"MED/"+pid+"/"+direction,dict(format="json",pageSize=1000))
                link="pubmed_pubmed_"+("citedin" if direction=="citations" else "refs")
                retrieve(key+"_"+link,PUB+"elink.fcgi",dict(dbfrom="pubmed",db="pubmed",linkname=link,id=pid,retmode="json"))
    tsv("anchors.tsv",rows)

if __name__=="__main__" and sys.argv[1]=="search":
    anchors()
    searches()

