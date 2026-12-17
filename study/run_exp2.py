"""Exp_2. Run with Python 3.10+ and the standard library. No interactive input.

The parent process owns the final report. A worker can lose its network,
raise an error or exceed the time budget without losing the parent report.
Never treat this automatic report as a substitute for the evidence gates
and independent validation described in AGENTS.md.
"""
import bisect
import csv
import datetime as dt
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import random
import re
import shutil
import statistics
import subprocess
import sys
import time
import traceback
import urllib.request
from collections import Counter, defaultdict

ROOT = Path(__file__).resolve().parent
CACHE = ROOT / "cache"
SEED = 260616
ORIGINAL = {
  "hrna": [
    "Comparative_analysis/hTSC_RNA_RPKM.txt.gz",
    "28eb57d5ca630917caad798c4891ee1c24a57d45"
  ],
  "mrna": [
    "Comparative_analysis/mTSC_RNA_RPKM.txt.gz",
    "638a08484b2cbe7d9aea69d8f0be8195fb308d92"
  ],
  "orth": [
    "Comparative_analysis/orthologous_genes.txt.gz",
    "55244e77ad19e6743c9107586a4a9bae1a5fa793"
  ],
  "human": [
    "Annotations/H3K27ac_TEs.bed",
    "d0c97f9df28c0939489d76bce17c7e4dacb2a052"
  ],
  "mouse": [
    "Comparative_analysis/mTSC_H3K27ac_TEs.bed",
    "1e89f043f7e38294ca00682790fad5d09847c3d8"
  ]
}
REFERENCE_SHA256 = {
  "chain9": "4c69dc674336e86ffdf16a47e1f924f41960f9ad05c54596662d1f6814bb62db",
  "hH3K27ac": "13ae1397ffbb56381bb96dc355118da81d547c66a326e76e084bd0eda5a55802",
  "hH3K4me1": "97ff200b94277bc270d212289722f71cdcc9467c641e27f65a35d301719eb77c",
  "hH3K4me3": "74bf13c3e40e53f4f64757f27678c12041ed62cb0132566480a8a53711c66e45",
  "h_external": "5edf219f841b0f179ec863f70d999f317610f29933d9e0070fd4b5c5c01c86c3",
  "hchain": "48e49ae3a2cd28bfe9579a75a1633ff4665630bd1c7df83cdc37c51936405df5",
  "hgtf": "22020df0d3356e965868f4b193e89fa13e838b950a574349f7fcd461ac01c050",
  "hrmsk": "db60e6aa7ac175f8f5465cd01b48b550e67e1fb0fd828608d8343481867bb276",
  "hrna": "2cb33a1d48c556748bbc96ec39caff70da7b20099e2b336e4aeb0028441ff149",
  "hsizes": "e1d9152418038457a959e949d99c9caf7ae3e4f87cfbb4ffe7d8b9a54ba1202b",
  "human": "5c17b9da945446b20dffd1a057b891bc752e03c62645941b4732e11e5407080b",
  "mH3K27ac": "d7e2efbd72f963d15f290c6413a32db9b7ed3113c274c2d1303ca91040baf96d",
  "mH3K4me1": "f380dd36b290a3eb78446aa639caf1556a5e86d728a25b7181a9c84fdc2e1c25",
  "mH3K4me3": "848013ca7c7c726b183846478d2539ec3be2cb0abdef5ec6b699ab021b41b8a6",
  "m_external": "27306e0a91d35a379c9ee79c40eab202d3fa4a5f8fe876901888a2789b983695",
  "mchain": "052d7b150419f0ce93edf441674c797d017d463afdb619ccde8d8a2aa5824fd7",
  "mgtf": "e6c9704cb5832b8a1c71431ecac9ea30057377c72cdc9a12dc5d0405ab066d5a",
  "mouse": "7c928768131fd2c7f9ae317b8a1924307e155fcdf524b7e3b11152a08bd2696b",
  "mrmsk": "df05a29324acb52a2c04599f3b68a080f6604e94df7e2d531782438a90e13461",
  "mrna": "b2acf15bb8927f72643796faa8598a85b720db4fa905636393b0e08bac234799",
  "msizes": "55463d59f400b2c8260d100f4b521800ee773fa9711fe3f6dad9c7887db2574f",
  "orth": "ac42af90259d8ee4e4f28d2c42d7386b71bab5251670081fb8e6a1b79ca1689a"
}
SOURCE = "https://raw.githubusercontent.com/MBrancoLab/Frost_2022_hTroph/main/"
FTP = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE200nnn/GSE200761/suppl/"
UCSC = "https://hgdownload.soe.ucsc.edu/goldenPath/"
GTF = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_"
BUILD = {"h":"hg38", "m":"mm10"}
MARKS = ("H3K27ac", "H3K4me1", "H3K4me3")
# Stems describe the build, since mixing mm10 and mm39 silently corrupts distances.
FILES = {k:SOURCE+v[0] for k,v in ORIGINAL.items()}
for sp,b in BUILD.items():
    for mark in MARKS:
        FILES[sp+mark] = FTP+f"GSE200761_{sp}TSC_CutTag_{mark}_peaks.bed.gz"
    FILES[sp+"rmsk"] = UCSC+b+"/database/rmsk.txt.gz"
    FILES[sp+"sizes"] = UCSC+b+"/bigZips/"+b+".chrom.sizes"
FILES["hgtf"] = GTF+"human/release_38/gencode.v38.annotation.gtf.gz"
FILES["mgtf"] = GTF+"mouse/release_M25/gencode.vM25.annotation.gtf.gz"
# A local run needs no credentials. Unavailable resources are explicit missing data.
def stamp():
    return dt.datetime.now(dt.timezone.utc).isoformat()

def atomic(p, s):
    q = p.with_name(p.name+".tmp")
    q.write_text(s,encoding="utf-8")
    q.replace(p)

def dump(p, x):
    atomic(p,json.dumps(x,indent=2,ensure_ascii=False,allow_nan=False)+"\n")

def table(p, rows, fields=None):
    if fields is None:
        fields = list(rows[0]) if rows else ["no_rows"]
    temp = p.with_name(p.name+".tmp")
    with temp.open("w",encoding="utf-8",newline="") as out:
        wr = csv.DictWriter(out,fieldnames=fields,delimiter="\t",lineterminator="\n",extrasaction="ignore")
        wr.writeheader()
        wr.writerows(rows)
    temp.replace(p)

def digest(p):
    d = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda:f.read(1<<20),b""):
            d.update(chunk)
    return d.hexdigest()

def check(test, why):
    if not test:
        raise ValueError(why)

def fetch(key):
    """Use a content-checked cache. Do not mix results across changed releases."""
    p = CACHE/key
    u = FILES[key]
    rec = dict(key=key,url=u,access=stamp(),attempts=[],status="pending")
    ledger[key]=rec
    try:
        if not p.exists():
            if os.environ.get("EXP2_OFFLINE")=="1":
                raise OSError("Uncached input in offline run")
            urls=[u,u]
            if u.startswith(UCSC):
                urls.append(u.replace("hgdownload.soe.ucsc.edu","hgdownload.cse.ucsc.edu"))
            if u.startswith(FTP):
                urls.append("https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE200761&format=file&file="+u.split("/")[-1])
            for i,url in enumerate(urls):
                tmp=p.with_name(key+f".{os.getpid()}.part")
                try:
                    if i:
                        time.sleep(2**i)
                    req=urllib.request.Request(url,headers={"User-Agent":"Exp2-comparative-genomics/1.0"})
                    with urllib.request.urlopen(req,timeout=60) as r,tmp.open("wb") as w:
                        check(r.geturl().startswith("https://"),"insecure redirect")
                        length=r.headers.get("Content-Length")
                        shutil.copyfileobj(r,w,1<<20)
                    if length:
                        check(tmp.stat().st_size==int(length),"incomplete download")
                    with tmp.open("rb") as f:
                        first=f.read(32)
                    if u.endswith(".gz"):
                        check(first[:2]==b"\x1f\x8b","expected gzip")
                        with gzip.open(tmp,"rb") as f:
                            while f.read(1<<20):
                                pass
                    else:
                        check(first and b"<html" not in first.lower(),"invalid response")
                    rec["resolved"]=url
                    tmp.replace(p)
                    break
                except Exception as e:
                    rec["attempts"].append(str(e)[:220])
                    tmp.unlink(missing_ok=True)
            check(p.is_file(),key+" unavailable after retries")
        rec.update(bytes=p.stat().st_size,sha256=digest(p))
        rec["matches_initial_snapshot"]=rec["sha256"]==REFERENCE_SHA256[key]
        if key in ORIGINAL:
            blob=b"blob "+str(p.stat().st_size).encode()+b"\0"+p.read_bytes()
            check(hashlib.sha1(blob).hexdigest()==ORIGINAL[key][1],key+" differs from pinned authors' version")
        pin=CACHE/(key+".sha256")
        if pin.exists():
            check(pin.read_text().strip()==rec["sha256"],key+" differs from its first local snapshot")
        else:
            atomic(pin,rec["sha256"]+"\n")
        rec.update(status="verified")
        return p
    except Exception as e:
        rec.update(status="failed",reason=str(e)[:320])
        raise
    finally:
        dump(OUT/"sources.json",ledger)

def interval_index(rows):
    # Prefix maxima make even overlapping or nested intervals safe to query.
    ordered=sorted(rows)
    starts=[]; ends=[]; high=-1
    for a,b in ordered:
        starts.append(a)
        high=max(high,b)
        ends.append(high)
    return starts,ends

def contains(idx,x):
    a,b=idx
    i=bisect.bisect_right(a,x)-1
    return i>=0 and x<b[i]

def gap(idx,x):
    # Source audit uses the study's TSS point convention. We check the boundary.
    a,b=idx
    i=bisect.bisect_right(a,x)
    return max(0,min(x-b[i-1] if i else 10**10,a[i]-x if i<len(a) else 10**10))

def logchoose(n,k):
    return math.lgamma(n+1)-math.lgamma(k+1)-math.lgamma(n-k+1)

def mass(n,a,b):
    # Under conditional independence, the number positive in both species
    # follows a hypergeometric distribution, with both margins held constant.
    lo=max(0,a+b-n); hi=min(a,b)
    p=[math.exp(logchoose(a,k)+logchoose(n-a,b-k)-logchoose(n,b)) for k in range(lo,hi+1)]
    s=sum(p)
    return lo,[v/s for v in p]

def tilt(p,theta):
    # The common odds ratio tilts each cell distribution. Conditioning on the
    # margins makes their sum sufficient. Handle very small tails in log space.
    logs=[math.log(v)+i*math.log(theta) if v else -math.inf for i,v in enumerate(p)]
    top=max(logs)
    q=[math.exp(x-top) for x in logs]
    return [v/sum(q) for v in q]

def convolve(p,q):
    if len(q)==1:
        return p
    ans=[0.]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(q):
            ans[i+j]+=x*y
    return ans

def exact(groups):
    """Rows are (stratum size, human positive, mouse positive, both positive)."""
    groups=list(groups)
    n=a=b=k=offset=0
    p=[1.]
    for nn,aa,bb,kk in groups:
        lo,q=mass(nn,aa,bb)
        check(lo<=kk<=min(aa,bb),"impossible margins")
        n+=nn; a+=aa; b+=bb; k+=kk
        offset+=lo
        p=convolve(p,q)
    s=sum(p); check(abs(s-1)<1e-6,"null distribution failed normalization")
    p=[v/s for v in p]
    z=k-offset
    mu=sum(x*y/r for r,x,y,_ in groups)
    check(abs(sum(i*v for i,v in enumerate(p))+offset-mu)<1e-5,"incorrect mean")
    ans=dict(N=n,H=a,M=b,both=k,expected=mu,ratio=k/mu if mu else None,
             strata=len(groups),support=[offset,offset+len(p)-1],
             p_enrich=min(1.,sum(p[z:])),p_deplete=min(1.,sum(p[:z+1])))
    ans["p_two"]=min(1.,2*min(ans["p_enrich"],ans["p_deplete"]))
    ans.update(OR=None,lo95=None,hi95=None,power_OR2=None)
    if len(p)<2 or not p[z]:
        ans["resolution"]="degenerate_or_numeric"
        return ans
    # If tilted support approaches an underflowed tail, rebuild the convolution
    # using tilted stratum distributions instead of truncating the tail.
    def distribution(t):
        if all(p):
            return tilt(p,t)
        w=[1.]
        for nn,aa,bb,_ in groups:
            lo=max(0,aa+bb-nn)
            logs=[logchoose(aa,j)+logchoose(nn-aa,bb-j)+(j-lo)*math.log(t) for j in range(lo,min(aa,bb)+1)]
            maximum=max(logs)
            u=[math.exp(v-maximum) for v in logs]
            w=convolve(w,[v/sum(u) for v in u])
        return w
    def solve(fun):
        l,r=-16.,16.
        if fun(distribution(math.exp(l)))>=0:
            return 0.
        if fun(distribution(math.exp(r)))<=0:
            return None
        for _ in range(44):
            mid=(l+r)/2
            if fun(distribution(math.exp(mid)))>0:
                r=mid
            else:
                l=mid
        return math.exp((l+r)/2)
    ans["OR"]=solve(lambda q:sum(i*v for i,v in enumerate(q))-z)
    ans["lo95"]=solve(lambda q:sum(q[z:])-.025)
    ans["hi95"]=solve(lambda q:.025-sum(q[:z+1]))
    cut=len(p); tail=0.
    for j in range(len(p)-1,-1,-1):
        tail+=p[j]
        if tail>.025:
            break
        cut=j
    ans["power_OR2"]=sum(distribution(2.)[cut:])
    ans["resolution"]="finite_support"
    return ans

def test_engine():
    check(contains(interval_index([(1,7),(2,3)]),6),"nested interval")
    check(not contains(interval_index([(1,7)]),7),"BED right boundary")
    check(gap(interval_index([(9,17)]),4)==5,"distance")
    t=exact([(4,2,2,2),(4,2,2,2)])
    check(abs(t["p_enrich"]-1/36)<1e-10,"exact null")
    check(exact([(4,0,2,0)])["OR"] is None,"degenerate null")
    check(abs(exact([(4,2,2,1)])["OR"]-1)<1e-7,"centred odds")

def audit():
    # Keep raw multiplicities until the authors' benchmark has been reproduced.
    src={k:fetch(k) for k in ORIGINAL}
    with gzip.open(src["orth"],"rt",encoding="latin1") as f:
        pairs=[(r["Gene stable ID"],r["Mouse gene stable ID"]) for r in csv.DictReader(f,delimiter="\t")]
    count1,count2=Counter(a for a,b in pairs),Counter(b for a,b in pairs)
    pairs=[(a,b) for a,b in pairs if a and b and count1[a]==count2[b]==1]
    dat={}
    for sp,label in zip("hm",["human","mouse"]):
        intervals=defaultdict(list)
        with src[label].open() as f:
            for c,a,b,*rest in csv.reader(f,delimiter="\t"):
                intervals[c].append((int(a),int(b)))
        idx={c:interval_index(v) for c,v in intervals.items()}
        rna=defaultdict(list)
        with gzip.open(src[sp+"rna"],"rt",encoding="latin1") as f:
            for r in csv.DictReader(f,delimiter="\t"):
                chrom="chr"+r["Chromosome"]
                tss=int(r["End"] if r["Feature Strand"]=="-" else r["Start"])
                d=gap(idx.get(chrom,([],[])),tss)
                rna[r["ID"]].append({sp:r["ID"],sp+"name":r["Feature"],sp+"chr":chrom,
                    sp+"tss":tss,sp+"expr":float(r[sp+"TSC.bam"]),sp+"dist":d})
        dat[sp]=rna
    joined=[h|m for a,b in pairs for h in dat["h"][a] for m in dat["m"][b]]
    multiplicity=Counter((r["h"],r["m"]) for r in joined)
    unique=[r for r in joined if multiplicity[r["h"],r["m"]]==1]
    def baseline(rows,cut):
        return exact([(len(rows),sum(x["hdist"]<cut for x in rows),sum(x["mdist"]<cut for x in rows),
                       sum(max(x["hdist"],x["mdist"])<cut for x in rows))])
    both=[r for r in joined if max(r["hdist"],r["mdist"])<50000]
    table(OUT/"published_overlap.tsv",both)
    table(OUT/"unique_pairs.tsv",unique)
    results={"raw_50kb":baseline(joined,50000),"ambiguous_rows":len(joined)-len(unique),
             "unique_distinct_ids":len(multiplicity),
             "boundary_rows":sum(any(abs(x[k+"dist"]-50000)<=2 for k in "hm") for x in joined),
             "sensitivity":{str(d):baseline(unique,d) for d in [10000,25000,50000,100000]}}
    dump(OUT/"audit.json",results)
    check(len(both)==12 and any(r["hname"]=="ZFP42" for r in both) and not results["boundary_rows"],
          "published benchmark or boundary check failed")
    return unique

def refgenes(p,sizes):
    # GTF is one-based and closed. Store one zero-based base for the TSS.
    genes={}; promoters=defaultdict(set); tied=defaultdict(list)
    with gzip.open(p,"rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            v=line.rstrip().split("\t")
            ch=v[0]
            if ch not in sizes or v[2] not in ("gene","transcript"):
                continue
            start,end=int(v[3])-1,int(v[4])
            check(0<=start<end<=sizes[ch],"GTF out of assembly bounds")
            tss=start if v[6]=="+" else end-1
            promoters[ch].add(tss)
            if v[2]=="gene" and 'gene_type "protein_coding"' in v[8]:
                g=re.search(r'gene_id "([^".]+)',v[8]).group(1)
                check(g not in genes,"repeated reference gene")
                genes[g]=(ch,tss)
                tied[ch,tss].append(g)
    check(len(genes)>10000,"insufficient coding gene coverage")
    coords={c:sorted(x for cc,x in tied if cc==c) for c in sizes}
    pro={c:sorted(promoters[c]) for c in sizes}
    return genes,coords,pro,tied

def nearest(arr,x):
    i=bisect.bisect_left(arr,x)
    v=arr[max(i-1,0):i+1]
    if not v:
        return None,10**12
    if len(v)==2 and x-v[0]==v[1]-x:
        return None,abs(v[1]-x)
    y=min(v,key=lambda p:abs(p-x))
    return y,abs(x-y)

def assign(c,x,coords,pro,tied):
    t,d=nearest(coords[c],x)
    if t is None or d>=100000 or len(tied[c,t])!=1 or nearest(pro[c],x)[1]<=2000:
        return None
    return tied[c,t][0],d

def read_peaks(p,sizes):
    peaks=defaultdict(set)
    with gzip.open(p,"rt") as f:
        for row in f:
            if not row.strip() or row.startswith(("#","track","browser")):
                continue
            ch,s,e,*other=row.split()
            if ch not in sizes:
                continue
            s,e=int(s),int(e)
            check(0<=s<e<=sizes[ch],"invalid BED interval")
            peaks[ch].add((s,e))
    return {c:interval_index(peaks[c]) for c in sizes},peaks

def annotate(sp):
    p={k:fetch(sp+k) for k in ["sizes","gtf",*MARKS,"rmsk"]}
    with p['sizes'].open() as f:
        sizes={c:int(n) for c,n,*_ in csv.reader(f,delimiter="\t") if re.fullmatch("chr[1-9][0-9]?",c)}
    check(len(sizes)==(22 if sp=="h" else 19),"wrong chromosome dictionary")
    genes,coords,pro,tied=refgenes(p["gtf"],sizes)
    marks={}; metrics={}
    for m in MARKS:
        marks[m],peaks=read_peaks(p[m],sizes)
        metrics[m]=sum(map(len,peaks.values()))
        check(metrics[m]>=1000 and sum(bool(v) for v in peaks.values())>=len(sizes)-2,"sparse "+m)
        if m==MARKS[0]:
            ac=peaks
    # Keep only candidate nonrepeat peak midpoints. A streaming scan removes
    # all points covered by *any* RepeatMasker class without retaining the genome.
    bg={c:sorted({(a+b-1)//2 for a,b in ac[c]}) for c in sizes}
    covered=defaultdict(set)
    repeats=[]; scanned=0
    with gzip.open(p["rmsk"],"rt",encoding="latin1") as f:
        for row in f:
            v=row.split("\t")
            check(len(v)>=16,"unexpected rmsk table layout")
            c=v[5]
            if c not in sizes:
                continue
            a,b=int(v[6]),int(v[7]); scanned+=1
            check(0<=a<b<=sizes[c],"repeat out of assembly bounds")
            arr=bg[c]
            i=bisect.bisect_left(arr,a)
            while i<len(arr) and arr[i]<b:
                covered[c].add(arr[i]); i+=1
            if v[11]!="LTR" or v[12] not in {"ERV1","ERVK","ERVL"} or b-a<100:
                continue
            x=(a+b-1)//2
            target=assign(c,x,coords,pro,tied)
            if target is None:
                continue
            g,d=target
            ka,k1,k3=(contains(marks[m][c],x) for m in MARKS)
            repeats.append(dict(gene=g,chrom=c,start=a,end=b,dist=d,name=v[10],clade=v[12],
                                divergence=int(v[2]),ac=int(ka),me1=int(k1),me3=int(k3),
                                active=int(ka and k1 and not k3)))
    check(scanned>=100000 and len(repeats)>1000,"repeat coverage too low")
    peakbg=defaultdict(list)
    for c,arr in bg.items():
        for x in arr:
            if x in covered[c] or not contains(marks[MARKS[1]][c],x) or contains(marks[MARKS[2]][c],x):
                continue
            hit=assign(c,x,coords,pro,tied)
            if hit:
                peakbg[hit[0]].append(hit[1])
    table(OUT/f"{sp}_distal_erv.tsv",repeats)
    metrics.update(coding_genes=len(genes),repeat_rows=scanned,assigned_ERV=len(repeats),
                   active=sum(r["active"] for r in repeats),nonrepeat_peaks=sum(map(len,peakbg.values())))
    check(metrics["active"]>0 and metrics["nonrepeat_peaks"]>0,"no active chromatin calls")
    dump(OUT/f"{sp}_qc.json",metrics)
    by_gene=defaultdict(list)
    for r in repeats:
        by_gene[r["gene"]].append(r)
    return genes,by_gene,peakbg

def design(rows,both,window=50000,mode="main",omit=None):
    """Never select a radius, family or control based on the observed p value."""
    out=[]
    for r in rows:
        rec={"h":r["h"],"m":r["m"],"symbol":r["hname"]}
        bands=[]
        for sp in "hm":
            genes,sites,bg=both[sp]
            g=r[sp]
            if g not in genes:
                break
            c,tss=genes[g]
            possible=[a for a in sites.get(g,[]) if a["dist"]<window and (sp,a["name"])!=omit]
            if mode=="panel":
                possible=[a for a in possible if a["name"] in PANEL[sp]]
            if not possible:
                break
            active=[a for a in possible if (a["ac"] and not a["me3"] if mode=="ac" else a["active"])]
            n=len(possible)
            nonrep=sum(d<window for d in bg.get(g,[]))
            bands.extend([0 if n==1 else 1 if n<=4 else 2,int(nonrep>0)])
            if mode!="noexpr":
                bands.append(int(r[sp+"expr"]>-1))
            rec.update({sp+"chr":c,sp+"tss":tss,sp+"n":n,sp+"bg":nonrep,sp+"pos":int(bool(active)),
                        sp+"families":",".join(sorted({a["name"] for a in active})),
                        sp+"expr":r[sp+"expr"]})
        else:
            rec["stratum"]="".join(map(str,bands))
            out.append(rec)
    return out

PANEL={"h":set("LTR10A LTR10F LTR23 LTR2B LTR3A LTR7C LTR8 LTR8B MER11D MER21A MER31A MER39 MER39B MER41A MER41B MER41C MER61D MER61E".split()),
       "m":set("RLTR13B1 RLTR13B2 RLTR13B3 RLTR13B4 RLTR13D5".split())}

def thin(rows):
    # Select representatives without reading their activity labels. No two
    # retained windows overlap on either genome at the primary 50 kb radius.
    cells=defaultdict(list); out=[]
    for r in sorted(rows,key=lambda a:hashlib.sha256((str(SEED)+a["h"]).encode()).hexdigest()):
        q=[(r[sp+"chr"],r[sp+"tss"]) for sp in "hm"]
        if any(abs(x-y)<100000 for j,(c,x) in enumerate(q)
               for delta in (-1,0,1) for y in cells[j,c,x//100000+delta]):
            continue
        for j,(c,x) in enumerate(q):
            cells[j,c,x//100000].append(x)
        out.append(r)
    return out

def summarize(rows,save=False):
    cells=defaultdict(lambda:[0,0,0,0])
    for r in rows:
        a,b=r["hpos"],r["mpos"]
        x=cells[r["stratum"]]
        x[0]+=1; x[1]+=a; x[2]+=b; x[3]+=a*b
    if save:
        table(OUT/"strata.tsv",[dict(stratum=k,N=n,H=a,M=b,both=o,expected=a*b/n)
                                for k,(n,a,b,o) in sorted(cells.items())])
    return exact(cells.values())

def expanded(rows,both):
    cohort=design(rows,both)
    check(len(cohort)>0,"no shared opportunities")
    table(OUT/"opportunities.tsv",cohort)
    hits=[r for r in cohort if r["hpos"] and r["mpos"]]
    table(OUT/"coincident.tsv",hits,list(cohort[0]))
    ans={"main":summarize(cohort,True)}
    dump(OUT/"models.json",ans)
    for key,selection in [
        ("window25",design(rows,both,25000)),("window100",design(rows,both,100000)),
        ("no_expression_conditioning",design(rows,both,mode="noexpr")),
        ("ac_without_me1_requirement",design(rows,both,mode="ac")),
        ("published_families_harmonized",design(rows,both,mode="panel")),
        ("nonoverlap",thin(cohort)),("without_ZFP42",[x for x in cohort if x["symbol"]!="ZFP42"])]:
        ans[key]=summarize(selection)
        dump(OUT/"models.json",ans)
    # A leave-one-chromosome-out check is descriptive. Use conditional expected
    # overlap again after each deletion, never the full-data expectation.
    leave=[]
    for sp in "hm":
        totals=defaultdict(Counter)
        for r in cohort:
            for label in ("ALL",r[sp+"chr"]):
                v=totals[label,r["stratum"]]
                v.update(N=1,H=r["hpos"],M=r["mpos"],O=r["hpos"]*r["mpos"])
        for c in sorted({r[sp+"chr"] for r in cohort}):
            reduced=[totals["ALL",k]-totals[c,k] for k in {r["stratum"] for r in cohort}]
            e=sum(v["H"]*v["M"]/v["N"] for v in reduced if v["N"])
            leave.append(dict(species=sp,omitted=c,observed=sum(v["O"] for v in reduced),expected=e))
    table(OUT/"delete_chr.tsv",leave)
    return ans

for sp,other in (("h","RheMac10"),("m","Rn6")):
    b=BUILD[sp]
    FILES[sp+"chain"]=UCSC+b+"/liftOver/"+b+"To"+other+".over.chain.gz"

def flank_scan(sp,annotation):
    """A chain gap is a structural clue. Missing alignments never count as gains."""
    genes,by_gene,bg=annotation
    chain=fetch(sp+"chain")
    sites=[r for group in by_gene.values() for r in group if r["dist"]<50000]
    wanted=defaultdict(set)
    def probes(x):
        a,b=x["start"],x["end"]
        return (a-150,a-50,(a+b-1)//2,b+49,b+149)
    for r in sites:
        wanted[r["chrom"]].update(probes(r))
    wanted={k:sorted(v) for k,v in wanted.items()}
    mapping=defaultdict(dict)
    seen=0
    with gzip.open(chain,"rt") as f:
        for line in f:
            if not line.strip():
                continue
            if line.startswith("chain "):
                _,score,c,size,ts,x,stop,q,qs,strand,y,end,idx=line.split()
                check(ts=="+","unexpected target strand")
                x,y,qs=int(x),int(y),int(qs)
                probes_c=wanted.get(c,[])
                i=bisect.bisect_left(probes_c,x)
                seen+=1
                continue
            v=line.split()
            n=int(v[0])
            while i<len(probes_c) and probes_c[i]<x+n:
                pos=probes_c[i]
                if pos>=x:
                    val=y+pos-x
                    m=mapping[c]
                    m[pos]=None if pos in m else (idx,q,strand,val if strand=="+" else qs-1-val)
                i+=1
            if len(v)==3:
                x+=n+int(v[1]); y+=n+int(v[2])
    check(seen>0,"empty chain file")
    narrow=defaultdict(list)
    for r in sites:
        m=mapping[r["chrom"]]
        a,b,mid,d,e=probes(r)
        status="unresolved"; target=""; span=""
        if all(m.get(p) is not None for p in (a,b,d,e)):
            hits=[m[p] for p in (a,b,d,e)]
            if len({x[:3] for x in hits})==1:
                u,v,w,z=[t[-1] for t in hits]
                span=abs(w-v)-1
                target=f"{hits[0][1]}:{min(v,w)+1}-{max(v,w)}:{hits[0][2]}"
                if 85<=abs(v-u)<=115 and 85<=abs(z-w)<=115:
                    if mid not in m and 60<=span<=140:
                        status="short_gap_candidate"
                        narrow[r["gene"]].append(r)
                    elif m.get(mid) and m[mid][:3]==hits[0][:3]:
                        status="aligned_midpoint"
        r.update(outgroup=status,target_interval=target,between_inner_anchors=span)
    table(OUT/f"{sp}_outgroup.tsv",sites)
    return genes,narrow,bg


# These checks were added after seeing the screen. Keep their labels exploratory.
FILES.update(h_external="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE208nnn/GSE208361/suppl/GSE208361_hTSC_H3K27AC.peak.txt.gz",
             chain9=UCSC+"mm10/liftOver/mm10ToMm9.over.chain.gz",
             m_external="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE42nnn/GSE42207/suppl/GSE42207_RAW.tar")

def validate_chips(rows,by):
    import tarfile
    def load(f):
        beds=defaultdict(list)
        for line in f:
            if line.startswith((b"#",b"track",b"browser")) or not line.strip():
                continue
            c,a,b,*_=line.decode().split()
            if re.fullmatch("chr[1-9][0-9]?",c):
                beds[c].append((int(a),int(b)))
        check(len(beds)>=19 and sum(map(len,beds.values()))>1000,"missing validation peaks")
        return {c:interval_index(r) for c,r in beds.items()}
    with gzip.open(fetch("h_external"),"rb") as f:
        hp=load(f)
    # Stream one known member, never extract an archive into the workspace.
    with tarfile.open(fetch("m_external"),"r:*") as tf:
        member=tf.getmember("GSM1035380_ts_h3k27ac_broad_peaks.bed.gz")
        check(member.isfile() and member.size<50000000,"invalid validation file")
        with gzip.GzipFile(fileobj=tf.extractfile(member)) as f:
            mp=load(f)
    query=defaultdict(set)
    for rs in by["m"][1].values():
        for r in rs:
            if r["dist"]<50000:
                query[r["chrom"]].add((r["start"]+r["end"]-1)//2)
    query={c:sorted(v) for c,v in query.items()}
    mapped=defaultdict(dict)
    with gzip.open(fetch("chain9"),"rt") as f:
        for ln in f:
            if not ln.strip():
                continue
            if ln.startswith("chain "):
                _,score,c,size,ts,x,stop,q,qs,strand,y,end,idx=ln.split()
                check(ts=="+","mm10 chain orientation")
                x,y,qs=int(x),int(y),int(qs)
                probes=query.get(c,[])
                i=bisect.bisect_left(probes,x)
                continue
            v=ln.split(); n=int(v[0])
            while i<len(probes) and probes[i]<x+n:
                pos=probes[i]
                if pos>=x:
                    val=y+pos-x
                    m=mapped[c]
                    m[pos]=None if pos in m else (q,val if strand=="+" else qs-1-val)
                i+=1
            if len(v)==3:
                x+=n+int(v[1]); y+=n+int(v[2])
    fresh={}; flow=Counter()
    for sp in "hm":
        genes,sites,bg=by[sp]
        new=defaultdict(list)
        for g,rs in sites.items():
            for r in rs:
                if r["dist"]>=50000:
                    continue
                x=(r["start"]+r["end"]-1)//2
                loc=(r["chrom"],x) if sp=="h" else mapped[r["chrom"]].get(x)
                if not loc or loc[0] not in (hp if sp=="h" else mp):
                    flow[sp+"_unresolved"]+=1
                    continue
                active=contains((hp if sp=="h" else mp)[loc[0]],loc[1])
                new[g].append(r|dict(active=int(active)))
                flow[sp+"_callable"]+=1
                flow[sp+"_ac"]+=int(active)
        fresh[sp]=(genes,new,bg)
    cohort=design(rows,fresh)
    check(cohort,"no ChIP verification cohort")
    table(OUT/"external_pairs.tsv",cohort)
    dump(OUT/"external_flow.json",dict(flow))
    dump(OUT/"external.json",{"ChIP H3K27ac":summarize(cohort),"ChIP nonoverlap":summarize(thin(cohort))})

def matched_controls(rows,by):
    # Assign same-gene nonrepeat points blind to peak calls. Candidate orientation
    # alternates deterministically. Each point can be used once in its genome.
    tests={}; calls={}
    for sp in "hm":
        genes,sites,bg=by[sp]
        with (CACHE/(sp+"sizes")).open() as f:
            sizes={c:int(n) for c,n,*_ in csv.reader(f,delimiter="\t") if re.fullmatch("chr[1-9][0-9]?",c)}
        _,coords,pro,tied=refgenes(CACHE/(sp+"gtf"),sizes)
        marks=[read_peaks(CACHE/(sp+k),sizes)[0] for k in MARKS]
        def options(r):
            x=(r["start"]+r["end"]-1)//2
            direction=1 if (x%2==0) else -1
            return [x+s*d*direction for d in (2000,3000,4000,5000) for s in (1,-1)]
        want=defaultdict(set)
        for g,rs in sites.items():
            for r in rs:
                if r["dist"]<50000:
                    want[r["chrom"]].update(options(r))
        points={c:sorted(v) for c,v in want.items()}
        banned=defaultdict(set)
        with gzip.open(CACHE/(sp+"rmsk"),"rt",encoding="latin1") as f:
            for ln in f:
                v=ln.split("\t",8); c=v[5]
                if c not in points:
                    continue
                arr=points[c]; a,b=int(v[6]),int(v[7])
                i=bisect.bisect_left(arr,a)
                while i<len(arr) and arr[i]<b:
                    banned[c].add(arr[i]); i+=1
        pairs=[]; tab=defaultdict(list); comp=defaultdict(list)
        for g,rs in sorted(sites.items()):
            for r in rs:
                if r["dist"]>=50000:
                    continue
                c=r["chrom"]
                for pos in options(r):
                    if pos in banned[c] or not 0<=pos<sizes[c]:
                        continue
                    target=assign(c,pos,coords,pro,tied)
                    if not target or target[0]!=g or target[1]>=50000:
                        continue
                    banned[c].add(pos)
                    ka,k1,k3=(contains(idx[c],pos) for idx in marks)
                    score=int(ka and k1 and not k3)
                    tab[g].append(r)
                    comp[g].append(r|dict(active=score))
                    pairs.append(dict(gene=g,chrom=c,erv_start=r["start"],erv_end=r["end"],
                                      control=pos,erv_active=r["active"],control_active=score))
                    break
        table(OUT/f"{sp}_matches.tsv",pairs)
        calls[sp]=(genes,tab,bg)
        tests[sp]=(genes,comp,bg)
    paired=design(rows,calls)
    placebo=design(rows,tests)
    check(len(paired)>0 and [r["h"] for r in paired]==[r["h"] for r in placebo],"pairing failed")
    # Keep double-discordant genes. Each species is positive either at an
    # ERV or at a control, never both. This is a different estimand.
    discord=[r for r,z in zip(paired,placebo) if r["hpos"]!=z["hpos"] and r["mpos"]!=z["mpos"]]
    dump(OUT/"controls.json",{"Matched ERV":summarize(paired),"Nearby nonrepeat":summarize(placebo),
                              "Double discordant":summarize(discord)})
    dump(OUT/"contrast.json",spatial(paired,placebo))
    table(OUT/"double_discordant.tsv",discord,list(paired[0]))


def excess(rows):
    # Residual covariance in shared positives per 1,000 pairs. Re-estimate
    # every cell margin after each deletion, including in the controls.
    groups=defaultdict(lambda:[0,0,0,0])
    for r in rows:
        a,b=r["hpos"],r["mpos"]
        x=groups[r["stratum"]]
        x[0]+=1; x[1]+=a; x[2]+=b; x[3]+=a*b
    return 1000*sum(o-a*b/n for n,a,b,o in groups.values())/len(rows)

def spatial(first,second=None):
    if second is not None:
        check([(x["h"],x["m"],x["stratum"]) for x in first]==[(x["h"],x["m"],x["stratum"]) for x in second],
              "paired comparison needs identical opportunity strata")
    def score(i):
        value=excess([first[j] for j in i])
        return value if second is None else value-excess([second[j] for j in i])
    centre=score(range(len(first)))
    result={"per_1000":centre,"pairs":len(first)}
    for sp in "hm":
        k=sp+"chr"
        parts=sorted(set(r[k] for r in first))
        scores={c:score([i for i,x in enumerate(first) if x[k]!=c]) for c in parts}
        # Conventional delete-group jackknife. Chromosomes differ in size.
        # Treat these t ranges as stability checks, never exact coverage.
        j=len(parts)
        check(j>2,"too few chromosome groups")
        se=statistics.stdev(scores.values())*(j-1)/math.sqrt(j)
        crit=2.101 if j>=19 else 4.303
        result[sp]=dict(jackknife_se=se,low=centre-crit*se,high=centre+crit*se,by_chrom=scores)
    return result

def spatial_report(item):
    return " ".join(f"{k} deletion range {item[k]['low']:.2f} to {item[k]['high']:.2f}." for k in "hm")

def robust_core(rows,by):
    cohort=design(rows,by)
    dump(OUT/"spatial.json",spatial(cohort))
    # Count distinct positive neighborhoods per family. Omit the ten most
    # represented repeat labels separately in each genome and rebuild risk sets.
    influence=[]
    for sp in "hm":
        abundance=Counter(f for r in cohort for f in r[sp+"families"].split(",") if f)
        for fam,num in sorted(abundance.items(),key=lambda x:(-x[1],x[0]))[:10]:
            reduced=design(rows,by,omit=(sp,fam))
            influence.append(dict(species=sp,repName=fam,positive_genes=num,
                                  retained=len(reduced),excess_per_1000=excess(reduced)))
    table(OUT/"leave_repeat.tsv",influence)

def record(stage,status,detail):
    with (OUT/"events.jsonl").open("a",encoding="utf-8") as f:
        f.write(json.dumps(dict(time=stamp(),stage=stage,status=status,detail=detail))+"\n")

def attempt(name,task):
    record(name,"started","")
    try:
        x=task()
        record(name,"complete","")
        return x
    except Exception as e:
        atomic(OUT/(name+".trace.txt"),traceback.format_exc())
        record(name,"failed",str(e)[:320])
        return None

def worker():
    CACHE.mkdir(exist_ok=True)
    test_engine()
    record("self_test","complete","Boundary and conditional probability checks passed")
    rows=attempt("benchmark",audit)
    if rows is None:
        return
    by={sp:attempt("annotation_"+sp,lambda:annotate(sp)) for sp in "hm"}
    if any(v is None for v in by.values()):
        record("genome","unavailable","One or both annotation sets missing")
        return
    res=attempt("genome",lambda:expanded(rows,by))
    if res is None:
        return
    attempt("spatial",lambda:robust_core(rows,by))
    def evolutionary():
        supported={sp:flank_scan(sp,by[sp]) for sp in "hm"}
        subset=design(rows,supported)
        check(len(subset)>0,"no jointly eligible short-gap neighborhoods")
        table(OUT/"flank_cohort.tsv",subset)
        dump(OUT/"flank_model.json",summarize(subset))
    attempt("external",lambda:validate_chips(rows,by))
    attempt("outgroups",evolutionary)
    attempt("controls",lambda:matched_controls(rows,by))

def readjson(f):
    p=OUT/f
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else {}

def fmt(x):
    return "NA" if x is None else f"{x:.4g}"

def result_table(models):
    s=["| Comparison | Pairs | H | M | Both | Expected | OR | 95% limits | Two-sided p | Power at OR 2 |",
       "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for k,v in models.items():
        upper="unbounded" if v["hi95"] is None and v["lo95"] is not None else fmt(v["hi95"])
        s.append(f"| {k.replace('_',' ')} | {v['N']} | {v['H']} | {v['M']} | {v['both']} | {v['expected']:.3f} | {fmt(v['OR'])} | {fmt(v['lo95'])} to {upper} | {fmt(v['p_two'])} | {fmt(v['power_OR2'])} |")
    return "\n".join(s)

def plot(name,models):
    # A small editable vector graphic. Each row has its own horizontal scale,
    # expressed as observed divided by expected, so windows remain comparable.
    import html
    ceiling=max([1.5]+[1.12*(v["ratio"] or 0) for v in models.values()])
    x=lambda r:300+430*r/ceiling
    h=106+len(models)*43
    s=[f'<svg xmlns="http://www.w3.org/2000/svg" width="830" height="{h}" viewBox="0 0 830 {h}">',
       '<rect width="100%" height="100%" fill="white"/>',
       '<g font-family="sans-serif" fill="#162e4a" font-size="15">',
       '<text x="16" y="25" font-size="18">Shared neighborhoods · observed / expected</text>']
    for i,(label,v) in enumerate(models.items()):
        y=60+43*i
        lab=html.escape(label.replace("_"," "))
        s.append(f'<text x="16" y="{y+5}">{lab}</text>')
        if v["ratio"] is not None:
            s.append(f'<rect x="300" y="{y-11}" width="{x(v["ratio"])-300}" height="22" fill="#287c81"/>')
        s.append(f'<text x="753" y="{y+5}">{fmt(v["ratio"])}</text>')
    s.extend([f'<path d="M{x(1)} 36 V{h-48}" stroke="#b0462b" stroke-width="2" stroke-dasharray="4,3"/>',
              f'<text x="16" y="{h-18}">Dashed line = null expectation. Counts, uncertainty and model definitions are in REPORT.md.</text>',
              '</g></svg>'])
    atomic(OUT/name,"\n".join(s))

def finish(code,reason):
    log=OUT/"events.jsonl"
    events=[]
    if log.exists():
        for ln in log.read_text(encoding="utf-8").splitlines():
            try:
                events.append(json.loads(ln))
            except ValueError:
                continue
    ok={e["stage"] for e in events if e["status"]=="complete"}
    auditres=readjson("audit.json")
    models=readjson("models.json")
    flank=readjson("flank_model.json")
    src=readjson("sources.json")
    label="TECHNICAL_FAILURE"
    claim="No interpretable biological comparison was completed."
    if "benchmark" in ok:
        label="BENCHMARK_ONLY"
        claim="The selected-family benchmark was reproduced. The expanded hypothesis remains untested."
    if "genome" in ok:
        main=models["main"]; sens=models["nonoverlap"]
        label="INCONCLUSIVE"
        claim="The adjusted comparison cannot distinguish a substantial excess from smaller effects."
        if main["resolution"]=="finite_support" and sens["resolution"]=="finite_support":
            if main["lo95"]>1 and sens["both"]>sens["expected"]:
                label="PROVISIONAL_EXCESS"
                claim="The conditional screen suggests excess co-occurrence of chromatin-marked ERV neighborhoods."
            elif main["hi95"] is not None and main["hi95"]<1 and sens["both"]<sens["expected"]:
                label="PROVISIONAL_DEFICIT"
                claim="The conditional screen suggests fewer shared neighborhoods than the stratified reference."
            elif main["hi95"] is not None and main["hi95"]<2 and main["lo95"]<=1 and main["power_OR2"]>=.8:
                label="BOUNDED_SCREEN"
                claim="The model-based interval excludes a doubling of conditional odds. Smaller effects remain possible."
    if code:
        label="INTERRUPTED_"+label
    state=dict(status=label,worker_return=code,termination=reason,claim=claim,
               benchmark="benchmark" in ok,expanded="genome" in ok,outgroups="outgroups" in ok,
               release="internal analysis only",independent_origin="unresolved",utc=stamp())
    state["changed_inputs"]=[k for k,v in src.items() if v.get("matches_initial_snapshot")==False]
    if state["changed_inputs"]:
        state["release"]="changed snapshot, separate version required"
    state["specificity"]="unresolved"
    if "controls" in ok and all(readjson("contrast.json")[k]["low"]>0 for k in "hm"):
        state["specificity"]="provisional positive paired contrast"
    state["external_check"]="complete" if "external" in ok else "unavailable"
    dump(OUT/"decision.json",state)
    s=["# Shared ERV-associated chromatin in human and mouse trophoblast","",
       f"**Run disposition — {label}**","","## Abstract","",claim,
       "The analysis distinguishes gene-neighborhood recurrence from independent regulatory recruitment. A proximity signal cannot establish enhancer function, the target gene or selection.","",
       "## Scientific background","",
       "Frost et al. identified 12 genes near selected active elements in both species. We ask how often this should occur given the marginal frequencies, then condition on local opportunities in a broader assay-matched analysis.","",
       "## Methods","",
       "The benchmark uses the published BioMart table, SeqMonk gene starts and selected-family intervals. We retain source multiplicities for reproduction, then discard stable-ID pairs with multiple joined rows. The distance rule is strictly below 50 kb. Other radii are sensitivity checks.",
       "The planned expanded design uses hg38 and mm10 autosomal coding TSSs, distal ERV fragment midpoints and matched CUT&Tag peak sets. It fixes human and mouse positive totals within strata defined by ERV opportunities, nonrepeat chromatin and expression. It conditions on observed margins and convolves hypergeometric laws. Intervals invert equal-tailed tests under a common odds ratio. Power is conditional on the margins. These calculations assume exchangeability. Spatial dependence can invalidate the uncertainty estimates.","",
       "## Results",""]
    if "benchmark" in ok:
        main=auditres["sensitivity"]["50000"]
        s.extend([f"The published comparison yielded {auditres['raw_50kb']['both']} shared rows. After excluding {auditres['ambiguous_rows']} ambiguous joined rows, {main['N']:,} pairs remained. At 50 kb we observed {main['both']} against {main['expected']:.3f} expected under naive independence. The upper-tail probability was {main['p_enrich']:.4f}. This is a descriptive benchmark.",""])
        panel={k+" bp":v for k,v in auditres["sensitivity"].items()}
        s.extend([result_table({"Published rows":auditres["raw_50kb"]}|panel),"",
                  "![Selected-family distance sensitivity](benchmark.svg)",""])
        plot("benchmark.svg",panel)
    else:
        s.extend(["The benchmark did not pass. No dependent comparison is interpreted.",""])
    if "genome" in ok:
        s.extend(["### Opportunity-conditioned screen","",result_table(models),"",
                  "![Adjusted sensitivity](screen.svg)",""])
        plot("screen.svg",models)
    else:
        s.extend(["The genome-wide screen did not complete. Partial tables, if present, are diagnostic only.",""])
    if "spatial" in ok:
        t=readjson("spatial.json")
        s.extend(["### Spatial sensitivity","",f"Excess per 1,000 pairs was {t['per_1000']:.3f}. "+spatial_report(t)+" These approximate jackknife intervals delete human (h) or mouse (m) chromosomes separately. They do not account for all forms of dependence. See leave_repeat.tsv for family influence.",""])
    if "external" in ok:
        s.extend(["### Separate H3K27ac ChIP peak sets","",result_table(readjson("external.json")),"",
                  "GSE208361 human and GSE42207 mouse peaks were mapped to the same opportunity frame. Mouse points without a unique mm9 position were removed. The ChIP readout uses acetylation alone and reuses the discovery covariates. It tests assay robustness, with no claim of independent evolutionary replication.",""])
    if "controls" in ok:
        s.extend(["### Exploratory specificity check","",result_table(readjson("controls.json")),"",
                  "For each ERV midpoint we sought an unused nonrepeat point 2–5 kb away assigned to the same gene. We restricted both arms to successful matches. The final row conditions on genes with activity in exactly one of the two sets in each species. Agreement in this row asks whether the two species favor ERV sites over local controls in the same genes. This contrast loses power and does not directly test the difference between the two odds ratios.",""])
        t=readjson("contrast.json")
        stable=all(t[k]["low"]>0 for k in "hm")
        text="Both ranges favor ERVs. Confirmation in other data is needed." if stable else "These checks do not establish ERV-specific excess."
        s.extend(["### Direct paired contrast","",f"Subtracting the nonrepeat observed-minus-expected overlap from its ERV counterpart gave {t['per_1000']:.3f} extra shared positives per 1,000 matched pairs. "+spatial_report(t)+" These are approximate chromosome jackknife intervals with unequal group sizes. "+text,""])
    if "outgroups" in ok:
        s.extend(["### Outgroup alignment sensitivity","",result_table({"Shorter aligned flank span":flank}),"",
                  "A short span is consistent with an insertion or a deletion in the comparison lineage. Independent origins need stronger evidence.",""])
    else:
        s.extend(["The outgroup contrast is unresolved. No polarized gain is claimed.",""])
    s.extend(["## Discussion and limitations","",
       "Selected repeat families, annotation changes, promoter assignments, correlated neighborhoods and differential mappability can alter the overlap. Expression adjustment can also remove an effect of an active element. The two species represent a single evolutionary comparison. Non-detection cannot exclude locus-specific recruitment. Independent data, calibrated spatial controls and ancestry checks are required before drawing a general evolutionary conclusion.","",
       "## Execution record and recovery","",f"Worker return {code}. {reason}. The following snapshots changed relative to the reference run — {state['changed_inputs']}.",""])
    for e in events:
        s.append("- "+e["time"]+" · "+e["stage"]+" · "+e["status"]+" "+e["detail"])
    for k in FILES:
        v=src.get(k,{})
        if v.get("status")!="verified":
            s.append("- "+k+" · "+v.get("status","not reached")+" · "+v.get("reason","See stage history."))
    s.extend(["","Re-run the same source with unavailable public inputs restored. Keep first-run checksums intact. No missing biological value was set to zero.","",
       "## Data, code and attribution","",
       "See sources.json for retrieval attempts and hashes, integrity.tsv for run files and the supplied program for the exact transformations. This run uses public processed records. Source terms apply. Authorship, competing interests and funding have not been inferred.","",
       "- [Frost et al. 2023](https://doi.org/10.1038/s41594-023-00960-6)",
       "- [Source repository](https://github.com/MBrancoLab/Frost_2022_hTroph)",
       "- [GSE200761](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE200761)",
       "- [Additional human ChIP data](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE208361)",
       "- [Additional mouse ChIP data](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE42207)",
       "- [Chuong et al. 2013](https://doi.org/10.1038/ng.2553)",
       "- [Primate and rodent placentae](https://doi.org/10.1093/molbev/msab223)",
       "- [Regulatory transposable elements in ENCODE](https://doi.org/10.1038/s41467-024-51921-6)",""])
    atomic(OUT/"REPORT.md","\n".join(s))
    table(OUT/"integrity.tsv",[dict(file=p.name,sha256=digest(p),bytes=p.stat().st_size)
        for p in sorted(OUT.iterdir()) if p.is_file() and p.name!="integrity.tsv"])

def main():
    global OUT,ledger
    ledger={}
    if len(sys.argv)==3 and sys.argv[1]=="--worker":
        OUT=Path(sys.argv[2])
        worker()
        return
    OUT=ROOT/"runs"/(dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%S%fZ"))
    OUT.mkdir(parents=True)
    atomic(OUT/"REPORT.md","# Exp_2\n\nRun initiated. If this is all that remains, the supervisor was interrupted. No inference is valid.\n")
    code=1; reason="Worker failed to initialize"
    try:
        dump(OUT/"environment.json",dict(python=sys.version,platform=sys.platform,start=stamp(),seed=SEED,
             script_sha256=digest(Path(__file__)),planned_inputs=FILES,offline=os.environ.get("EXP2_OFFLINE")=="1"))
        with (OUT/"worker.log").open("w",encoding="utf-8") as log:
            proc=subprocess.run([sys.executable,str(Path(__file__).resolve()),"--worker",str(OUT)],
                                stdout=log,stderr=subprocess.STDOUT,stdin=subprocess.DEVNULL,timeout=14400)
        code=proc.returncode
        reason="Worker returned normally" if code==0 else "Worker interrupted, see worker.log"
    except subprocess.TimeoutExpired:
        code=124; reason="Four-hour core computation deadline reached"
    except Exception as e:
        reason=str(e)
    finally:
        try:
            finish(code,reason)
        except Exception:
            atomic(OUT/"REPORT.md","# Exp_2 · reporting exception\n\nNo inference authorized. Review the event journal, worker log and input ledger.\n\n"+reason+"\n\n    "+traceback.format_exc().replace("\n","\n    "))
            code=1
    print(OUT/"REPORT.md")
    if code or not readjson("decision.json").get("expanded"):
        sys.exit(2)

if __name__=="__main__":
    main()
