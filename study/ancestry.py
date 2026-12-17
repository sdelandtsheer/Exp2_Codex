"""Conservative bidirectional flank screen for all opportunities. No sequence reconstruction."""
from pathlib import Path
import run_exp2 as engine,chain_data as data, gzip, csv, sys, bisect, time
from collections import defaultdict, Counter
D=data.D
A=Path('audit/analysis')
O=Path('history')
O.mkdir(exist_ok=True)
def project(fn,queries):
    # Each query is a 150-bp half-open flank. Require one chain and aligned inner base.
    out={}
    index={c:sorted(items) for c,items in queries.items()}
    with gzip.open(fn,'rb') as f:
        block=[]
        for line in f:
            if line.startswith(b'chain '):
                _,_,ch,_,ts,x,end,q,size,strand,y,_,idn=line.split()
                assert ts==b'+'
                rows=index.get(ch,[])
                x=int(x)
                left=bisect.bisect_left(rows,(x-149,))
                stop=bisect.bisect_left(rows,(int(end),))
                if left==stop:continue
                y=int(y);size=int(size)
                sign=1 if strand==b'+' else -1
                token=(idn,q,sign)
            elif left<stop and line.strip():
                v=line.split()
                length=int(v[0])
                while left<stop and rows[left][0]+150<=x:left+=1
                j=left
                while j<stop and rows[j][0]<x+length:
                    a,k=rows[j]
                    b=a+150
                    lo,hi=max(x,a),min(b,x+length)
                    inner=a if k%2 else b-1
                    if k not in out:out[k]=[token,0,None]
                    z=out[k]
                    if z[0]!=token:z[0]=None
                    z[1]+=hi-lo
                    if lo<=inner<hi:
                        value=y+inner-x
                        z[2]=value if sign==1 else size-1-value
                    j+=1
                if len(v)==3:
                    x+=length+int(v[1])
                    y+=length+int(v[2])
    return {k:z for k,z in out.items() if z[0] and 120<=z[1]<=150 and z[2] is not None}
def events(ff,rr,loci):
    q=defaultdict(list)
    for i,(c,a,b,_,_) in enumerate(loci):q[c].extend([(a-150,2*i),(b,2*i+1)])
    f=project(ff,q)
    reverse=defaultdict(list)
    candidates={}
    for i in range(len(loci)):
        x,y=f.get(2*i),f.get(2*i+1)
        if not x or not y or x[0]!=y[0]:continue
        (_,c,sign),_,u=x
        v=y[2]
        if (v-u)*sign<=0:continue
        left,right=sorted([u,v])
        candidates[i]=(c,left+1,right,sign)
        reverse[c].extend([(left-149,2*i),(right,2*i+1)])
    del f,q
    r=project(rr,reverse)
    for i,(c,l,h,sign) in candidates.items():
        x,y=r.get(2*i),r.get(2*i+1)
        ch,a,b,_,_=loci[i]
        if not x or not y or x[0]!=y[0] or x[0][1:]!=(ch,sign):continue
        j,k=sorted([x[2],y[2]])
        if abs(j-(a-1))<=20 and abs(k-b)<=20:yield i,c,l,h,sign
def overlapping(p,projected,typ):
    # Reject gaps even in the flanks. Retain all overlapping RepeatMasker labels.
    index=defaultdict(list)
    for i,c,l,h,sign in projected:
        pad=150 if typ=='gap' else 0
        index[c].append((l-pad,h+pad,i))
    starts={};ends={}
    for c,t in index.items():
        t.sort(); starts[c]=[v[0] for v in t]; ends[c]=[]
        mx=-1
        for a,b,i in t:
            mx=max(mx,b);ends[c].append(mx)
    found=defaultdict(list)
    with gzip.open(p,'rb') as f:
        for line in f:
            v=line.split(b'\t',12)
            c=v[1 if typ=='gap' else 5]
            if c not in starts:continue
            a,b=map(int,v[2:4] if typ=='gap' else v[6:8])
            j=bisect.bisect_right(ends[c],a)
            t=index[c]
            while j<len(t) and t[j][0]<b:
                l,h,i=t[j]
                if h>a:found[i].append((a,b,v[10],v[9]) if typ!='gap' else True)
                j+=1
    return found
def evaluate(sp,other):
    source=engine.BUILD[sp]
    sister=other==data.outgroups[source][0]
    ff=engine.CACHE/(sp+'chain') if sister else D/data.chain(source,other)[0]
    rr=D/data.chain(other,source)[0]
    rmsk=D/(other+'_rmsk.gz')
    if other in engine.BUILD.values():rmsk=engine.CACHE/('mrmsk' if sp=='h' else 'hrmsk')
    gap=D/(other+'_gap.gz')
    name=O/(sp+'_'+other+'.tsv')
    if name.exists():return True
    if not (gap.exists() and rmsk.exists()) and not Path('branches/done').exists():return False
    if not all(p.exists() for p in (ff,rr)):return False
    print(engine.stamp(),'start',sp,other,flush=True)
    loci=[]
    genes={r[sp] for r in csv.DictReader((A/'opportunities.tsv').open(),delimiter='\t')}
    with (A/(sp+'_outgroup.tsv')).open() as f:
        for r in csv.DictReader(f,delimiter='\t'):
            if r['gene'] in genes:loci.append((r['chrom'].encode(),int(r['start']),int(r['end']),r['name'].encode(),r['gene']))
    dest=list(events(ff,rr,loci))
    gaps=overlapping(gap,dest,'gap') if gap.exists() else None
    reps=overlapping(rmsk,dest,'rmsk') if rmsk.exists() else None
    report=[]
    for i,c,l,h,sign in dest:
        chr0,a,b,label,g=loci[i]
        occ=reps.get(i,[]) if reps is not None else []
        state='unknown'
        reason='missing_mask'
        if gaps is not None and reps is not None:
            if i in gaps:reason='assembly_gap'
            elif h-l<=20 and not occ:state='callable_empty';reason='short_reciprocal_interval'
            elif len(occ)==1 and occ[0][2]==label and abs(occ[0][0]-l)<=20 and abs(occ[0][1]-h)<=20:
                reason='same_label_check_strand'
            elif occ:reason='occupied_or_nested'
            else:reason='sequence_unclassified'
        report.append(dict(index=i,chrom=chr0.decode(),start=a,end=b,gene=g,label=label.decode(),target=c.decode(),left=l,right=h,orientation=sign,state=state,reason=reason,occupants=','.join(x[2].decode() for x in occ),target_strand=occ[0][3].decode() if len(occ)==1 else ''))
    engine.table(name,report)
    print(engine.stamp(),sp,other,len(loci),len(dest),Counter(r['reason'] for r in report),flush=True)
    return True
if __name__=='__main__':
    t=O/'test.chain.gz'
    with gzip.open(t,'wb') as f:f.write(b'chain 10 chr1 5000 + 0 5000 chr1 5000 + 0 5000 1\n5000\n')
    assert list(events(t,t,[(b'chr1',1000,1300,b'ERV','g')]))==[(0,b'chr1',1000,1300,1)]
    with gzip.open(t,'wb') as f:f.write(b'chain 10 chr1 5000 + 0 5000 chr1 5000 - 0 5000 1\n5000\n')
    assert list(events(t,t,[(b'chr1',1000,1300,b'ERV','g')]))==[(0,b'chr1',3700,4000,-1)]
    todo=[(s,data.outgroups[engine.BUILD[s]][j]) for j in range(4) for s in 'hm']
    while todo:
        for args in list(todo):
            if evaluate(*args):todo.remove(args)
        if not todo or Path('branches/done').exists():break
        time.sleep(20)
    print('missing',todo)
