"""Build deduplicated record and search membership tables from the local responses."""
from review import *
from collections import defaultdict, Counter
import unicodedata
def normalized(text):
    return "".join(c for c in unicodedata.normalize("NFKD",text.lower()) if c.isalnum())
def key(title,surname):
    return normalized(title)+"|"+normalized(surname)
def alltext(el):
    return clean("".join(el.itertext())) if el is not None else ""
def read(path): return json.loads(path.read_bytes())
def version(doi,kind):
    if kind=="posted-content" or doi.startswith(("10.1101/","10.21203/","10.20944/")):
        return "posted/preprint candidate"
    return kind
def pubmed():
    items={}
    for path in sorted(CACHE.glob("*.xml")):
        if path.name.startswith("PMC"): continue
        tree=ET.parse(path)
        for x in tree.findall("PubmedArticle"):
            pid=x.findtext("MedlineCitation/PMID","")
            doi=x.findtext("PubmedData/ArticleIdList/ArticleId[@IdType='doi']","").lower()
            items[pid]=dict(pmid=pid,doi=doi,pmc=x.findtext("PubmedData/ArticleIdList/ArticleId[@IdType='pmc']",""),
                title=alltext(x.find(".//ArticleTitle")),first=x.findtext(".//Author/LastName",""),
                date=x.findtext(".//PubDate/Year",x.findtext(".//ArticleDate/Year","")),
                text=alltext(x.find(".//Abstract")),version=version(doi,", ".join(a.text or "" for a in x.findall(".//PublicationType"))),related="")
    return items

def records():
    pm=pubmed()
    def bypid(pid):
        return pm.get(pid,dict(pmid=pid,doi="",pmc="",title="",first="",date="",text="",version="",related=""))
    for path in sorted(CACHE.glob("Q*_pub.json")):
        for pid in read(path)["esearchresult"]["idlist"]: yield path.stem,bypid(pid)
    for path in sorted(CACHE.glob("seed*_pubmed_pubmed_*.json")):
        for link in read(path)["linksets"][0].get("linksetdbs",[]):
            for pid in link["links"]: yield path.stem,bypid(pid)
    for path in sorted(CACHE.glob("seed*_pub.json")):
        for pid in read(path)["esearchresult"]["idlist"]: yield path.stem,bypid(pid)
    for path in sorted(CACHE.glob("seed*_references.json")):
        for r in read(path)["referenceList"]["reference"]:
            pid=r.get("id","") if r.get("source")=="MED" else ""
            v=bypid(pid)
            if not v["title"]:
                v=dict(v,title=r.get("title",""),first=r.get("authorString","").split(" ")[0],date=r.get("pubYear",""),version=r.get("citationType",""))
            yield path.stem,v
    for path in sorted([*CACHE.glob("Q*_cross.json"),*CACHE.glob("Q*_posted.json")]):
        for r in read(path)["message"]["items"]:
            doi=r.get("DOI","").lower()
            related=[]
            for relation in ["is-preprint-of","has-preprint","is-version-of","has-version"]:
                related.extend(i.get("id","").lower() for i in r.get("relation",{}).get(relation,[]) if i.get("id-type")=="doi")
            year=str(r.get("published",{}).get("date-parts",[[""]])[0][0])
            yield path.stem,dict(pmid="",doi=doi,pmc="",title=clean((r.get("title",[])+[""])[0]),first=(r.get("author",[])+[{}])[0].get("family",""),date=year,text=clean(r.get("abstract","")),version=version(doi,r.get("type","")),related="|".join(related))
    for path in sorted([*CACHE.glob("Q*_epmc*.json"),*CACHE.glob("Q*_ppr*.json")]):
        for r in read(path)["resultList"]["result"]:
            yield path.stem,dict(pmid=r.get("pmid",""),doi=r.get("doi","").lower(),pmc=r.get("pmcid",""),title=r.get("title",""),first=r.get("authorString","").split(" ")[0],date=r.get("pubYear",""),text="",version=r.get("source",""),related="")
    for pid in ["31012843","37104570","36951126","38346993"]:
        yield "targeted",bypid(pid)

def triage(v):
    words=" ".join([v["title"],v["text"]]).lower()
    if not words.strip(): return "unresolved","no title or abstract"
    same=re.search(r"placent|trophoblast|\b[hm]?tscs?\b|zfp42|syncytin|extra.embryon",words)
    te=re.search(r"retrovir|retrotranspos|\berv|transpos|rltr|mer41|long terminal repeat|\bltr|repetitive element|\bte[s]?\b",words)
    comp=re.search(r"ortholog|converge|exapt|co.opt|parallel|recruit|synten|lineage.spec|cross.spec|comparative|evolut|regulatory turnover",words)
    meth=re.search(r"enhancer|h3k27|regulat|cis.element|chromatin|h3k4|expression",words)
    if v["doi"] in SEEDS or v["pmid"] in {"31012843","36951126","38346993","37104570"}:
        return "source","protocol seed or provenance record"
    if te and same and meth: return ("priority" if comp else "secondary"),"placentation, element and regulatory terms"
    if te and same: return "context","element and placentation only"
    if te and comp and meth: return "related","regulatory element evolution, no placental terms in metadata"
    if same and comp and meth: return "related","placental regulatory evolution, no TE terms in metadata"
    return "screened out",("no co-occurrence of required concepts in title and abstract" if v["text"] else "no co-occurrence in title only, abstract missing")

def screen():
    # DOI first. Merge version links and exact normalized title plus first surname.
    entries=list(records())
    roots=list(range(len(entries)))
    def find(i):
        while i!=roots[i]:
            roots[i]=roots[roots[i]]
            i=roots[i]
        return i
    seen={}
    for i,(_,v) in enumerate(entries):
        labels=[]
        if v["doi"]: labels.append(("doi",v["doi"]))
        if v["pmid"]: labels.append(("pmid",v["pmid"]))
        if v["title"] and v["first"]: labels.append(("title-author",key(v["title"],v["first"])))
        for link in v["related"].split("|"):
            if link: labels.append(("doi",link))
        for label in labels:
            if label in seen: roots[find(i)]=find(seen[label])
            else: seen[label]=i
    members=defaultdict(list)
    for i,item in enumerate(entries): members[find(i)].append(item)
    hits=[]
    sums=[]
    counts=Counter()
    for j,cluster in enumerate(members.values(),1):
        unique=f"L{j:04}"
        for query,v in cluster:
            counts[query]+=1
            hits.append(dict(query=query,rank=counts[query],record=unique,**{k:i for k,i in v.items() if k!="text"}))
        best=max((v for _,v in cluster),key=lambda v:(bool(v["pmid"] and v["title"]),len(v["text"])))
        status,reason=triage(dict(best,text=" ".join(v["text"]+" "+v["title"] for _,v in cluster)))
        def union(k): return "|".join(sorted({v[k] for _,v in cluster if v[k]}))
        sums.append(dict(record=unique,screen=status,reason=reason,title=best["title"],doi=union("doi"),pmid=union("pmid"),pmc=union("pmc"),first=union("first"),year=union("date"),version=union("version"),related=union("related"),queries="|".join(sorted(set(k for k,_ in cluster)))))
    tsv("hits.tsv",hits)
    tsv("screen.tsv",sums)
    print(len(hits),len(sums),Counter(v["screen"] for v in sums),counts)
if __name__=="__main__":
    assert key("A & B","García")==key("A B","Garcia")
    assert triage(dict(title="Placenta ERV enhancer evolution",text="",doi="",pmid=""))[0]=="priority"
    screen()

