"""Download GSE processed peaks plus GEO metadata and record checksums."""
import hashlib, gzip, json, os, sys, re, time, urllib.request, datetime
from pathlib import Path
here=Path(__file__).resolve().parent
os.chdir(here)
base=here.parents[1]
src=base/"new_review"/"records"
marks=["H3K27ac","H3K4me1","H3K4me3"]
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def get(filename,url):
    path=here/filename
    if not path.exists():
        for i in range(2):
            try:
                with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"TSCMetadataStudy/1.1"}),timeout=45) as f:
                    data=f.read()
                if path.suffix==".gz": assert gzip.decompress(data)
                else: assert filename.split(".")[0].encode() in data[:100]
                path.write_bytes(data)
                break
            except Exception as e:
                with open("failed_sources.tsv","a",encoding="utf-8") as fp: print(datetime.datetime.now(datetime.timezone.utc).isoformat(),url,str(e),file=fp,sep="\t")
                print(filename,e,flush=True)
                time.sleep(2)
    if path.exists():
        print(path.name,path.stat().st_size,flush=True)
        return dict(file=path.name,url=url,accessed_utc=datetime.datetime.fromtimestamp(path.stat().st_mtime,datetime.timezone.utc).isoformat(),sha256=sha(path),size=path.stat().st_size)
    return dict(file=path.name,url=url,error="unavailable")
if __name__=="__main__":
    manifest=[]
    for sp in ["m","h"]:
        for i,mark in enumerate(marks):
            if sp=="m":
                gsm="GSM"+str(9458912+i)
                url=f"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9458nnn/{gsm}/suppl/{gsm}_{mark}_bTSCs.bed.gz"
                source=gsm
            else:
                tail=["H3K27ac_TSC_comb.peak","TSC_H3K4me1_comb.final.peak","H3K4me3_TSC.peak"][i]
                url=f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE212nnn/GSE212265/suppl/GSE212265_{tail}.txt.gz"
                source="GSE212265"
            assert url.replace("https://","ftp://") in (src/(source+".txt")).read_text(encoding="utf-8")
            name=sp+mark+".gz"
            manifest.append(dict(species=sp,mark=mark,**get(name,url)))
            if Path(name).exists():
                with gzip.open(name,"rt") as f: print(f.readline().strip(),f.readline().strip(),flush=True)
            Path("processed_sources.json").write_text(json.dumps(manifest,indent=2))
    manifest.append(get("GSM9458915.txt","https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9458915&targ=self&form=text&view=full"))
    Path("processed_sources.json").write_text(json.dumps(manifest,indent=2))

