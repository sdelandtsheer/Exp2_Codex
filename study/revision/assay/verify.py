"""Independent check of every alternative track assignment and a sample of shared draws."""
from assay import base, marks, np, pd, v, gzip, here, json, digest_check
from itertools import accumulate
from collections import defaultdict
from bisect import bisect_right

def index(path,offset):
    raw=defaultdict(list)
    with gzip.open(path,"rt") as f:
        for line in f:
            if not line.strip() or line.startswith(("track","browser","#")): continue
            c,a,b,*_=line.split()
            raw[c].append((int(a)-offset,int(b)))
    indexes={}
    for c,values in raw.items():
        a,b=zip(*sorted(values))
        indexes[c]=(a,list(accumulate(b,max)))
    return indexes
def hit(mark,c,x):
    left,right=mark[c]
    i=bisect_right(left,x)-1
    return i>=0 and x<right[i]

def compute(df,ix,cols):
    view=df.iloc[ix]
    x,y=cols
    agg=view.groupby("stratum").agg(H=(x,"sum"),M=(y,"sum"),N=(x,"size"))
    return (view[x].mul(view[y]).sum()-(agg.H*agg.M/agg.N).sum())*1000/len(view)

def run():
    digest_check()
    x=pd.read_csv("regional_calls.tsv",sep="\t",dtype=dict(stratum=str))
    y=pd.read_csv("matched_calls.tsv",sep="\t",dtype=dict(stratum=str))
    checked=0
    for sp in "hm":
        reg=v.get_table(sp+"_distal_erv")
        reg=reg.loc[(reg.dist<50000)&reg.gene.isin(x[sp])]
        mat=v.get_table(sp+"_matches")
        mat=mat.loc[mat.gene.isin(y[sp])]
        for offset in range(2 if sp=="h" else 1):
            acetyl,mono,tri=[index(sp+mk+".gz",offset) for mk in marks]
            for arm,frame,records in [("regional",x,reg),("erv",y,mat),("control",y,mat)]:
                calls=set()
                for r in records.itertuples(index=False):
                    if arm=="regional": point=(r.start+r.end-1)//2
                    elif arm=="erv": point=(r.erv_start+r.erv_end-1)//2
                    else: point=r.control
                    c=r.chrom
                    if hit(acetyl,c,point) and hit(mono,c,point) and not hit(tri,c,point):
                        calls.add(r.gene)
                assert np.array_equal(frame[sp].isin(calls),frame[sp+"_"+arm+"_alt"+("1" if offset else "")])
                checked+=len(records)
    res=np.load("bootstrap.npz")
    s=res["draws"]
    assert s.shape==(10000,6,4)
    assert np.allclose(s[:,:,3],s[:,:,1]-s[:,:,2],atol=1e-10,rtol=0)
    rng=np.random.default_rng(20261216)
    n=x.component.nunique()
    maxerr=0.
    cases=[("original","original"),("original","alt"),("alt","original"),("alt","alt"),("alt1","original"),("alt1","alt")]
    for b in range(12):
        count=np.bincount(rng.integers(n,size=n),minlength=n)
        ix=np.repeat(x.index,count[x.component])
        iy=np.repeat(y.index,count[y.component])
        for k,(h,m) in enumerate(cases):
            full=compute(x,ix,("h_regional_"+h,"m_regional_"+m))
            erv=compute(y,iy,("h_erv_"+h,"m_erv_"+m))
            ctr=compute(y,iy,("h_control_"+h,"m_control_"+m))
            maxerr=max(maxerr,float(np.max(np.abs(s[b,k]-np.array([full,erv,ctr,erv-ctr])))))
    assert maxerr<1e-9
    report=dict(site_memberships_recomputed=checked,comparison="all substituted gene labels after midpoint queries with prefix maxima",draws_repeated_as_literal_rows=12,scenarios=6,max_error=maxerr,all_direct_differences_checked=True)
    (here/"verification.json").write_text(json.dumps(report,indent=2))
    print(report)
if __name__=="__main__": run()

