"""Frozen position-only design. No mark columns enter candidate selection."""
import os
for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[key]="1"
from pathlib import Path
import sys, platform, hashlib, gzip, struct, bisect, itertools, json, csv
from collections import defaultdict, Counter
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
BASE = OUT.parents[1]
CACHE, COV, PRIMARY = BASE/"cache", BASE/"covariates", BASE/"audit"/"analysis"
sys.path.insert(0,str(BASE))
import run_exp2 as engine
check = engine.check
SPECS = json.loads((OUT/"freeze.json").read_text())
RANGES = {"n":(2000,5000), "f":(10000,25000)}
FMT = dict(sep="\t",index=False,compression={"method":"gzip","compresslevel":1,"mtime":0})

def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def verified(sp):
    hashes = {}
    refs = json.loads((PRIMARY/"sources.json").read_text())
    for suff in ("sizes","gtf","rmsk"):
        key = sp+suff
        hashes[key] = digest(CACHE/key)
        check(hashes[key]==refs[key]["sha256"],"cache hash "+key)
    for suff in (".2bit","mask.gz","umap.gz"):
        key = sp+suff
        hashes[key] = digest(COV/key)
        check(hashes[key]==(COV/(key+".sha256")).read_text().strip(),"covariate hash "+key)
    for key in ("opportunities",sp+"_distal_erv",sp+"_matches"):
        hashes[key] = digest(PRIMARY/(key+".tsv"))
    return hashes

class Intervals:
    """Union membership and half-open base counts on vector queries."""
    def __init__(self, blocks):
        union = []
        for a,b in sorted(blocks):
            if union and union[-1][1]>=a:
                if b>union[-1][1]:
                    union[-1][1] = b
            else:
                union.append([a,b])
        self.a,self.b = np.array(union+[[10**12,10**12]],dtype=np.int64).T
        self.prefix = np.r_[0,np.cumsum(self.b-self.a)]
    def has(self,x):
        j = np.searchsorted(self.b,x,side="right")
        return x>=self.a[j]
    def before(self,x):
        j = np.searchsorted(self.b,x,side="right")
        return self.prefix[j]+np.maximum(0,x-self.a[j])
    def bases(self,x):
        return self.before(x+101)-self.before(x-100)

def beds(path):
    by = defaultdict(list)
    with gzip.open(path,"rt") as f:
        for line in f:
            if not line.strip() or line.startswith(("track","#","browser")):
                continue
            c,a,b,*_ = line.split()
            by[c].append((int(a),int(b)))
    return by

class Genome:
    """UCSC 2bit. N runs are excluded, repeat-masked bases retain GC content."""
    def __init__(self,path):
        self.f = path.open("rb")
        sig = self.f.read(4).hex()
        check(sig in ("4327411a","1a412743"),"2bit signature")
        self.endian = "<" if sig=="4327411a" else ">"
        check(self.number()==0,"2bit version")
        count = self.number()
        self.number()
        self.offset = {}
        for _ in range(count):
            c = self.f.read(self.f.read(1)[0]).decode()
            self.offset[c] = self.number()
    def number(self):
        return struct.unpack(self.endian+"I",self.f.read(4))[0]
    def blocks(self):
        count = self.number()
        def arr():
            return struct.unpack(self.endian+str(count)+"I",self.f.read(count*4))
        return [(a,a+n) for a,n in zip(arr(),arr())]
    def chrom(self,c,size):
        self.f.seek(self.offset[c])
        check(self.number()==size,"2bit size")
        bad = self.blocks()
        self.blocks()
        self.number()
        self.data = self.f.read((size+3)//4)
        return bad
    def gc(self,x):
        return gc_count(self.data,x)

GC_MASK = sum(1<<(2*j) for j in range(201))
def gc_count(data,x):
    a,b = x-100,x+101
    packed = int.from_bytes(data[a//4:(b+3)//4],"big")
    return ((packed>>(2*((-b)%4))) & GC_MASK).bit_count()

def repeat_groups(sp,sizes):
    seen = set()
    with gzip.open(CACHE/(sp+"rmsk"),"rt",encoding="latin1") as f:
        for c,group in itertools.groupby(f,key=lambda l:l.split("\t",6)[5]):
            if c not in sizes:
                continue
            check(c not in seen,"noncontiguous repeat chromosome")
            seen.add(c)
            blocks = []
            for line in group:
                v = line.split("\t",8)
                blocks.append((int(v[6]),int(v[7])))
            yield c,Intervals(blocks)
            del blocks
    check(seen==set(sizes),"missing repeat chromosome")

def valid_mask(x,bad,umap,size):
    return (x>=100)&(x+101<=size)&(bad.bases(x)==0)&umap.has(x)

def gc_values(genome,x):
    return np.fromiter((genome.gc(t) for t in x.tolist()),dtype=np.int64,count=len(x))

def make_candidates(sites,c,genome,size,repeats,bad,umap,coords,promoters):
    x = sites.mid.to_numpy()
    t = sites.tss.to_numpy()
    ok = valid_mask(x,bad,umap,size)
    ex = np.full(len(x),-1,dtype=np.int64)
    ex[ok] = gc_values(genome,x[ok])
    em = umap.bases(x)
    sites["eligible"],sites["egc"],sites["emap"] = ok,ex,em
    sites["ed"] = d = abs(t-x)
    # Strict inequalities to both neighbouring coding starts reject exact ties.
    coding = np.array([-10**12,*coords[c],10**12],dtype=np.int64)
    j = np.searchsorted(coding,t)
    check(np.all(coding[j]==t),"assignment TSS missing")
    left = np.maximum((coding[j-1]+t)//2+1,t-49999)
    right = np.minimum((coding[j+1]+t-1)//2,t+49999)
    promoter = Intervals([(p-2000,p+2001) for p in promoters[c]])
    def allowed(i,p):
        return ((p>=left[i])&(p<=right[i])&~promoter.has(p)&~repeats.has(p)
                &valid_mask(p,bad,umap,size))
    # Evaluate the frozen historical match without changing its coordinates.
    p = sites.old.to_numpy()
    keep = (p>=0)&ok&allowed(np.arange(len(x)),p)
    sites["old_mask"] = keep
    od = abs(t-p)
    om = umap.bases(p)
    og = np.full(len(x),-1,dtype=np.int64)
    og[keep] = gc_values(genome,p[keep])
    sites["ogc"],sites["omap"],sites["od"] = og,om,od
    sites["old_caliper"] = keep&(abs(od-d)<=5000)&(abs(og-ex)<=10)&(abs(om-em)<=10)
    choices = {}
    for arm,(lower,upper) in RANGES.items():
        step = np.arange(lower,upper+1,100,dtype=np.int64)
        step = np.r_[-step,step]
        # Filter by the distance caliper before querying masks and sequence.
        u = np.flatnonzero(ok)
        p = x[u,None]+step
        delta = abs(t[u,None]-p)-d[u,None]
        r,k = np.where((abs(delta)<=5000)&(p>=left[u,None])&(p<=right[u,None]))
        i,p = u[r],p[r,k]
        raw_counts = np.bincount(i,minlength=len(x))
        keep = allowed(i,p)
        i,p = i[keep],p[keep]
        eligible_counts = np.bincount(i,minlength=len(x))
        mp = umap.bases(p)
        gc = gc_values(genome,p)
        keep = (abs(mp-em[i])<=10)&(abs(gc-ex[i])<=10)
        i,p,gc,mp = i[keep],p[keep],gc[keep],mp[keep]
        sites[arm+"_geometry"] = raw_counts
        sites[arm+"_mask"] = eligible_counts
        sites[arm+"_candidates"] = np.bincount(i,minlength=len(x))
        offers = defaultdict(list)
        for ii,pt,g,m,dg,dm,dd in zip(i.tolist(),p.tolist(),gc.tolist(),mp.tolist(),
                                    (gc-ex[i]).tolist(),(mp-em[i]).tolist(),
                                    (abs(p-t[i])-d[i]).tolist()):
            offers[ii].append((pt,g,m,dg,dm,dd))
        choices[arm] = offers
    return choices

def cost(option,total):
    # Integer arithmetic is the frozen objective multiplied by 20,000.
    def weight(q):
        return 7 if q>0 else 1 if q<0 else 4
    _,_,_,dg,dm,dd = option
    return (2500*abs(dg)*weight(dg*total[0])+1000*abs(dm)*weight(dm*total[1])+
            abs(dd)*weight(dd*total[2]),option[0])

def choose(sites,choices):
    used = set()
    chosen = {arm:np.full((len(sites),3),-1,dtype=np.int64) for arm in "nf"}
    n,f = sites.n_candidates.to_numpy(),sites.f_candidates.to_numpy()
    for armset in ("nf","n"):
        totals = {arm:[0]*3 for arm in armset}
        # Input rows are sorted by gene, interval start, end and source row.
        if armset=="nf":
            order = sorted(np.flatnonzero((n>0)&(f>0)),key=lambda i:(min(n[i],f[i]),n[i]+f[i],i))
        else:
            order = sorted(np.flatnonzero((n>0)&(chosen["n"][:,0]<0)),key=lambda i:(n[i],i))
        for i in order:
            selected = {}
            for arm in armset:
                z = min((o for o in choices[arm][i] if o[0] not in used),
                        key=lambda o:cost(o,totals[arm]),default=None)
                if z is None:
                    break
                selected[arm] = z
            else:
                for arm,z in selected.items():
                    check(z[0] not in used,"position reuse")
                    used.add(z[0])
                    chosen[arm][i] = z[:3]
                    for j in range(3):
                        totals[arm][j] += z[j+3]
    for arm in "nf":
        p,gc,mp = chosen[arm].T
        sites[arm],sites[arm+"gc"],sites[arm+"map"] = p,gc,mp
        sites[arm+"d"] = np.where(p<0,-1,abs(sites.tss-p))
    check((sites.f.lt(0)|sites.n.ge(0)).all(),"far missing near")
    return sites

def verify_sites(sites,c,genome,size,rep,bad,umap,coords,pro,tied):
    # Independent use of the original engine verifies assignment at every chosen point.
    for arm in ("n","f","o"):
        pick = sites[sites.old_mask] if arm=="o" else sites[sites[arm]>=0]
        if not len(pick):
            continue
        p = pick["old" if arm=="o" else arm].to_numpy()
        lo,hi = RANGES["n" if arm=="o" else arm]
        distance = abs(p-pick.mid)
        check(distance.between(lo,hi).all() and (distance%100==0).all(),"off grid")
        check(not rep.has(p).any() and valid_mask(p,bad,umap,size).all(),"control masks")
        check(np.array_equal(gc_values(genome,p),pick[arm+"gc"]),"GC check")
        check(np.array_equal(umap.bases(p),pick[arm+"map"]),"Umap check")
        for pt,g,d in zip(p.tolist(),pick.gene,pick[arm+"d"]):
            check(engine.assign(c,pt,coords,pro,tied)==(g,d) and d<50000,"wrong gene")
        if arm!="o":
            for k,cap in (("gc",10),("map",10),("d",5000)):
                check((abs(pick["e"+k]-pick[arm+k])<=cap).all(),"caliper")

def positions(sp):
    print(sp,"hashes and annotation",engine.stamp(),flush=True)
    metadata = dict(start=engine.stamp(),freeze=digest(OUT/"freeze.json"),script=digest(Path(__file__)),
                    python=sys.version,platform=platform.platform(),pandas=pd.__version__,numpy=np.__version__,
                    inputs=verified(sp))
    sizes = {c:int(n) for c,n in (ln.split() for ln in (CACHE/(sp+"sizes")).read_text().splitlines())
             if c.startswith("chr") and c[3:].isdigit()}
    genes,coords,pro,tied = engine.refgenes(CACHE/(sp+"gtf"),sizes)
    genome = Genome(COV/(sp+".2bit"))
    blacklist = beds(COV/(sp+"mask.gz"))
    maps = beds(COV/(sp+"umap.gz"))
    # Select only coordinates and IDs. Activity labels and backgrounds are read in score.py.
    pairs = pd.read_csv(PRIMARY/"opportunities.tsv",sep="\t",usecols=[sp,sp+"tss",sp+"chr",sp+"n"])
    er = pd.read_csv(PRIMARY/(sp+"_distal_erv.tsv"),sep="\t",usecols=["chrom","start","end","gene","dist"])
    er["source_line"] = er.index+2
    er = er[(er.dist<50000)&er.gene.isin(pairs[sp])].copy()
    check(len(er)==pairs[sp+"n"].sum(),"source count")
    keys = ["chrom","gene","start","end"]
    old = pd.read_csv(PRIMARY/(sp+"_matches.tsv"),sep="\t",usecols=["chrom","gene","erv_start","erv_end","control"])
    old = old.rename(columns=dict(erv_start="start",erv_end="end",control="old"))
    for d in (er,old):
        d["ordinal"] = d.groupby(keys).cumcount()
    er = er.merge(old,how="left",on=keys+["ordinal"],validate="one_to_one")
    er["old"] = er.old.fillna(-1).astype(int)
    er["tss"] = er.gene.map(pairs.set_index(sp)[sp+"tss"])
    er["mid"] = (er.start+er.end-1)//2
    check((abs(er.mid-er.tss)==er.dist).all(),"TSS discrepancy")
    result = []
    for c,rep in repeat_groups(sp,sizes):
        sites = er[er.chrom==c].sort_values(["gene","start","end","source_line"]).reset_index(drop=True)
        if not len(sites):
            continue
        ns = genome.chrom(c,sizes[c])
        bad,umap = Intervals(ns+blacklist[c]),Intervals(maps[c])
        cand = make_candidates(sites,c,genome,sizes[c],rep,bad,umap,coords,pro)
        choose(sites,cand)
        del cand
        verify_sites(sites,c,genome,sizes[c],rep,bad,umap,coords,pro,tied)
        print(sp,c,len(sites),int((sites.n>=0).sum()),int((sites.f>=0).sum()),flush=True)
        result.append(sites)
    genome.f.close()
    all_sites = pd.concat(result,ignore_index=True)
    check(len(all_sites)==len(er),"dropped input")
    dest = OUT/(sp+"_design.tsv.gz")
    all_sites.to_csv(dest,**FMT)
    metadata.update(finish=engine.stamp(),output=digest(dest))
    engine.dump(OUT/(sp+"_design.json"),metadata)

def fixtures():
    mask = Intervals([(0,3),(2,6),(7,10)])
    check(mask.has(np.array([-1,0,5,6,7,10])).tolist()==[False,True,True,False,True,False],"mask edges")
    check(mask.before(8)==7,"prefix")
    pattern = [0,2,1,1,3,2,3,1]*35
    packed = bytes(sum(pattern[t+j]<<(6-2*j) for j in range(4)) for t in range(0,len(pattern),4))
    for x in range(100,160):
        check(gc_count(packed,x)==sum(k%2 for k in pattern[x-100:x+101]),"packed GC")
    check(cost((0,0,0,-1,0,0),[2,0,0])<cost((0,0,0,1,0,0),[2,0,0]),"cost direction")
    d = pd.DataFrame(dict(n_candidates=[1,2],f_candidates=[1,0],tss=[9800,9800]))
    def offer(pt):
        return pt,100,201,0,0,0
    choose(d,{"n":{0:[offer(7000)],1:[offer(7000),offer(7200)]},"f":{0:[offer(17000)]}})
    check(list(d.n)==[7000,7200] and list(d.f)==[17000,-1],"no reuse")
    print("Design fixtures passed",flush=True)

if __name__=="__main__":
    fixtures()
    for sp in sys.argv[1:] or "hm":
        if sp!="--test":
            check(sp in ("h","m"),"species")
            positions(sp)
