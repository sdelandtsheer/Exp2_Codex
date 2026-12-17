"""Mask, balance and spatial comparator extensions."""
import run_exp2 as eng, validation as v
from collections import defaultdict
import pandas as pd,numpy as np
from pathlib import Path
import gzip,struct,bisect,itertools,sys,hashlib
v.BASE=Path('audit/analysis')
C=Path('covariates')
O=Path('matched')
O.mkdir(exist_ok=True)
def write(t,name):t.to_csv(O/(name+'.tsv'),sep='\t',index=False)
def bed(f):
    ans=defaultdict(list)
    for line in gzip.open(C/f,'rt'):
        if line.startswith(('track','#')):continue
        c,a,b,*_=line.split()
        ans[c].append((int(a),int(b)))
    return ans
def merge(rows):
    x=[]
    for a,b in sorted(rows):
        if not x or a>x[-1][1]:x.append((a,b))
        else:x[-1]=(x[-1][0],max(b,x[-1][1]))
    return x
class Mask:
    """Cumulative interval union. Query count of bases in [a,b)."""
    def __init__(self,rows):
        self.x=[];self.y=[];self.z=[0]
        for a,b in merge(rows):
            self.x.append(a);self.y.append(b);self.z.append(self.z[-1]+b-a)
    def before(self,x):
        j=bisect.bisect_right(self.y,x)
        return self.z[j]+(max(0,x-self.x[j]) if j<len(self.x) else 0)
    def count(self,a,b):return self.before(b)-self.before(a)
    def has(self,x):
        i=bisect.bisect_right(self.x,x)-1
        return i>=0 and x<self.y[i]
class Genome:
    """Read GC and N runs without expanding whole chromosomes into strings."""
    def __init__(self,s):
        p=C/(s+'.2bit')
        assert hashlib.file_digest(p.open('rb'),'md5').hexdigest()==(C/(s+'.md5')).read_text().strip()
        self.f=p.open('rb')
        self.e='<' if self.f.read(4).hex()=='4327411a' else '>'
        assert self.val()==0
        n=self.val();self.val()
        self.offset={}
        for i in range(n):
            key=self.f.read(self.f.read(1)[0]).decode()
            self.offset[key]=self.val()
    def val(self):return struct.unpack(self.e+'I',self.f.read(4))[0]
    def runs(self):
        n=self.val()
        def arr():return struct.unpack(self.e+str(n)+'I',self.f.read(4*n))
        return [(a,a+l) for a,l in zip(arr(),arr())]
    def chrom(self,c,size):
        self.f.seek(self.offset[c])
        assert self.val()==size
        n=self.runs();self.runs();self.val()
        packed=self.f.read((size+3)//4)
        # 2bit encodes T,C,A,G as 0,1,2,3. GC uses the low bit.
        def gc(x):
            a=x-100;b=x+101
            z=int.from_bytes(packed[a//4:(b+3)//4],'big')
            return ((z>>(2*((-b)%4))) & GC_MASK).bit_count()/201
        return gc,n
GC_MASK=sum(1<<(2*i) for i in range(201))
def repeat_chunks(sp,sizes):
    seen=set()
    with gzip.open(eng.CACHE/(sp+'rmsk'),'rt',encoding='latin1') as f:
        for c,group in itertools.groupby(f,key=lambda l:l.split('\t',6)[5]):
            if c not in sizes:continue
            if c in seen: raise ValueError('Noncontiguous chromosome '+c)
            seen.add(c)
            intervals=[];others=[];erv=[]
            for l in group:
                z=l.split('\t',13)
                a,b=int(z[6]),int(z[7]);intervals.append((a,b))
                if z[11] in {'LINE','SINE','DNA'} and b-a>=100:others.append(((a+b-1)//2,b-a))
                if z[11]=='LTR' and z[12] in {'ERV1','ERVK','ERVL'}:erv.append((a,b))
            yield c,intervals,sorted(others),erv
    assert seen==set(sizes)
def process(s,df):
    sizes={c:int(n) for c,n in (l.split() for l in (eng.CACHE/(s+'sizes')).read_text().splitlines()) if c[3:].isdigit() and c.startswith('chr')}
    genome=Genome(s)
    genes,coords,pro,tied=eng.refgenes(eng.CACHE/(s+'gtf'),sizes)
    marks=[eng.read_peaks(eng.CACHE/(s+k),sizes)[0] for k in eng.MARKS]
    ac=eng.read_peaks(eng.CACHE/(s+'H3K27ac'),sizes)[1]
    bb=bed(s+'mask.gz');um=bed(s+'umap.gz')
    data=v.get_table(s+'_matches')
    data['mid']=(data.erv_start+data.erv_end-1)//2
    er=v.get_table(s+'_distal_erv')
    data=data.merge(er[['chrom','start','end','gene','divergence']].drop_duplicates(['chrom','start','end','gene']),left_on=['chrom','erv_start','erv_end','gene'],right_on=['chrom','start','end','gene'],validate='many_to_one')
    records=[];background=[]
    for c,reps,other,erv in repeat_chunks(s,sizes):
        seq,ns=genome.chrom(c,sizes[c])
        bad=Mask(ns+bb[c]);unique=Mask(um[c])
        repeat=Mask(reps);supply=Mask(erv)
        exclude=Mask(reps+ns+bb[c])
        def subtract():
            for a,b in merge(um[c]):
                j=bisect.bisect_right(exclude.y,a)
                while j<len(exclude.x) and exclude.x[j]<b:
                    if a<exclude.x[j]:yield a,exclude.x[j]
                    a=max(a,exclude.y[j]);j+=1
                if a<b:yield a,b
        callable_bg=Mask(subtract())
        def status(x):
            return int(eng.contains(marks[0][c],x) and eng.contains(marks[1][c],x) and not eng.contains(marks[2][c],x))
        rows=data[data.chrom==c]
        loc=sorted(set(rows.mid)|set(rows.control))
        peaks=[]
        for a,b in sorted(ac[c]):
            mid=(a+b-1)//2
            j=bisect.bisect_left(loc,a)
            if callable_bg.has(mid) and status(mid) and (j==len(loc) or loc[j]>=b):peaks.append((a,b,mid))
        peakmid=[p[2] for p in peaks]
        chromgenes=set(df.loc[df[s+'chr']==c,s])
        for g in sorted(chromgenes):
            t=genes[g][1]
            covered=hits=0
            for l,r in [(t-100000,t-50000),(t+50000,t+100000)]:
                covered+=callable_bg.count(l,r)
                hits+=sum(a>=l and b<=r for a,b,_ in peaks[bisect.bisect_left(peakmid,l):bisect.bisect_left(peakmid,r)])
            density=bisect.bisect_right(coords[c],t+50000)-bisect.bisect_left(coords[c],t-50000)
            background.append(dict(gene=g,callable=covered,hits=hits,perMb=1e6*hits/covered if covered else np.nan,density=density,bases=supply.count(t-50000,t+50000)))
        def features(x):
            if x<100 or x+101>sizes[c] or bad.count(x-100,x+101)>0 or not unique.has(x):return None
            return seq(x),unique.count(x-100,x+101)/201
        used=set(rows.control)
        for row in rows.sort_values(['gene','mid']).itertuples():
            g=row.gene
            if g not in chromgenes:continue
            x=row.mid;nc=row.control;t=genes[g][1];dist=abs(x-t)
            ex=features(x);cx=features(nc)
            if not ex or not cx:continue
            length=row.end-row.start
            record=dict(gene=g,chrom=c,mid=x,near=nc,e=row.erv_active,c=row.control_active,div=row.divergence,length=length,ed=dist,cd=abs(nc-t),egc=ex[0],cgc=cx[0],emap=ex[1],cmap=cx[1])
            for mode in ('far','te'):
                if mode=='far':opts=((x+sign*d,length) for d in range(10000,25001,500) for sign in (-1,1))
                else:opts=other[bisect.bisect_left(other,(t-50000,)):bisect.bisect_left(other,(t+50000,))]
                best=None
                for pos,L in opts:
                    d=abs(pos-t);delta=abs(d-dist)
                    if delta>5000 or d>=50000 or pos in used:continue
                    if mode=='far' and repeat.has(pos):continue
                    if mode=='te' and abs(L-length)>.2*length:continue
                    z=features(pos)
                    if not z or abs(z[0]-ex[0])>.05 or abs(z[1]-ex[1])>.05:continue
                    hit=eng.assign(c,pos,coords,pro,tied)
                    if not hit or hit[0]!=g:continue
                    cost=delta/5000+abs(z[0]-ex[0])/.05+abs(z[1]-ex[1])/.05+abs(L-length)/(.2*length)
                    cand=(cost,pos,d,L,z)
                    if best is None or cand<best:best=cand
                if best:
                    _,pos,d,L,z=best
                    used.add(pos)
                    record.update({mode:status(pos),mode+'pos':pos,mode+'d':d,mode+'gc':z[0],mode+'map':z[1],mode+'length':L})
            records.append(record)
        print(eng.stamp(),c,len(records),flush=True)
    write(pd.DataFrame(records),s+'_points')
    write(pd.DataFrame(background),s+'_background')
if __name__=='__main__':
    test=Mask([(0,3),(1,5),(9,12)])
    assert test.count(2,10)==4 and test.has(4) and not test.has(5)
    df=v.make_matches(v.get_table('opportunities'))
    for s in sys.argv[1:] or 'hm': process(s,df)
