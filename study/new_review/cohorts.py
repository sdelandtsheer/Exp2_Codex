from review import *
import struct

# Read file header only. Record stored reference and all declared resolutions.
def process_header(file):
    s=io.BytesIO(file.read_bytes())
    def string():
        value=bytearray()
        while True:
            c=s.read(1)
            if not c: raise EOFError(file)
            if c==b"\0": return value.decode()
            value.extend(c)
    def integer(): return struct.unpack("<i",s.read(4))[0]
    assert string()=="HIC"
    version=integer()
    s.read(8)
    genome=string()
    if version>8: s.read(16)
    attrs=[(string(),string()) for _ in range(integer())]
    chroms=[(string(),s.read(8 if version>8 else 4)) for _ in range(integer())]
    bins=[integer() for _ in range(integer())]
    return dict(sample=file.name.split("_")[0],version=version,genome=genome,n_chrom=len(chroms),bp_bins=",".join(map(str,bins)))

def cohort_sources():
    for acc in ["GSE316712","GSE212265","GSE104695","GSE200759"]: geo(acc)
    for num in [6522548,6522549,6522558,7596519,7596520,6522578,9458912,9458913,9458914,9458915,2805972,2805974,2805975,2805976,2805977,6043300,6043301,6043302,6043303]: geo("GSM"+str(num))
    document("PMC6544436")

def metadata():
    rows=[]
    for file in sorted(CACHE.glob("GSM*.txt")):
        fields={}
        for line in file.read_text(encoding="utf-8").splitlines():
            if " = " not in line: continue
            k,v=line.split(" = ",1)
            key=k.replace("!Sample_","")
            fields[key]=(fields.get(key,"")+" | "+v).strip(" |")
        rows.append(dict(sample=file.stem,url=GEO+file.stem,**{k:fields.get(k,"") for k in ["series_id","title","organism_ch1","characteristics_ch1","library_strategy","relation","supplementary_file_1","data_processing"]}))
    tsv("accessions.tsv",rows)
    notes={
        "GSE316712":"B6 mouse stem series. Review line and files",
        "GSE316744":"Parent GSE316712",
        "GSE212267":"Parent GSE212265",
        "GSE212265":"Additional human panel. Check line against CT27",
        "GSE200763":"Parent discovery",
        "GSE200761":"Discovery",
        "GSE200759":"Frost ChIP, same study",
        "GSE104696":"Parent GSE104695",
        "GSE104695":"Additional mouse panel. Review line and files",
        "GSE50585":"Parent giant-cell data",
        "GSE50561":"Trophoblast giant cells, wrong state",
        "GSE42207":"Mouse sensitivity source, already used",
        "GSE18927":"BMP4-derived model rather than verified stem state",
        "GSE16368":"Placenta tissue, no verified TSC panel",
        "GSE16256":"BMP4-derived model rather than verified stem state"}
    summary=[]
    for p in CACHE.glob("cohorts_*_summ*.json"):
        msg=json.loads(p.read_bytes())["result"]
        for uid in msg["uids"]:
            r=msg[uid]
            summary.append(dict(search=p.name,accession=r["accession"],title=r["title"],taxon=r["taxon"],url=GEO+r["accession"],review=notes.get(r["accession"],"check manually")))
    tsv("cohorts.tsv",summary)
if __name__=="__main__":
    headers=[]
    for p in sorted(CACHE.glob("GSM7635*.txt")):
        url=re.search("ftp://[^\n]+hic",p.read_text(encoding="utf-8")).group().replace("ftp://","https://")
        file=CACHE/(p.stem+"_header256k.bin")
        if not file.exists():
            try:
                with req.urlopen(req.Request(url,headers={"Range":"bytes=0-262143"}),timeout=30) as f:
                    data=f.read(262144)
                    event([file.name,url+" Range 0-262143",f.status,len(data),hashlib.sha256(data).hexdigest()])
                    if data.startswith(b"HIC\0"): file.write_bytes(data)
            except Exception as e:
                event([file.name,url+" Range 0-262143",str(e),"",""])
        if file.exists():
            try: headers.append(process_header(file))
            except Exception as e: print("Unresolved HIC header",e,flush=True)
    print(headers,flush=True)
    tsv("hic_headers.tsv",headers)
    cohort_sources()
    metadata()

