"""Frozen assay substitution. All outputs local to this directory."""
from collect import *
for var in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS","VECLIB_MAXIMUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[var]="1"
import numpy as np
import pandas as pd
import scipy
sys.path.insert(0,str(base))
import validation as v
v.BASE=base/"audit"/"analysis"
seed=20261216
draws=10000
def write(rows,filename):
    pd.DataFrame(rows).to_csv(filename+".tsv",index=False,sep="\t",lineterminator="\n")
def digest_check():
    for path, digest in json.loads((here/"freeze.json").read_text())["hashes"].items():
        assert sha(base/path)==digest,path

def intersections(a,b,pts):
    """Count covering intervals at each point, including overlaps and nested peaks."""
    return np.searchsorted(np.sort(a),pts,side="right")>np.searchsorted(np.sort(b),pts,side="right")

def fixture():
    # Boundaries, ties, nesting, touching intervals and a gap.
    a=np.array([9,2,4,10,16]); b=np.array([11,8,6,13,17])
    p=np.arange(20)
    assert np.array_equal(intersections(a,b,p),[any(x<=t<y for x,y in zip(a,b)) for t in p])
    # Explicit weighted pair replication vs compact margin calculation.
    s=np.array([0,0,1,1,1,2])
    u=np.array([1.,0,0,1,1,0])
    z=np.array([0.,1,1,1,1,1])
    w=np.array([2.,3,1,0,1,1])
    calc=score(s,[(u,z,u*z)],w)[0]
    idx=np.repeat(np.arange(len(s)),w.astype(int))
    expect=sum(u[idx[s[idx]==k]].sum()*z[idx[s[idx]==k]].mean() for k in np.unique(s[idx]))
    assert abs(calc-1000*((u[idx]*z[idx]).sum()-expect)/len(idx))<1e-8

def readsizes(sp):
    sizes={r.split()[0]:int(r.split()[1]) for r in (base/"cache"/(sp+"sizes")).read_text().splitlines() if r.split()[0][3:].isdigit()}
    assert len(sizes)==(22 if sp=="h" else 19)
    return sizes

def peak_table(path,sizes,sp,tag,mark,report):
    records=[]
    n=0
    with gzip.open(path,"rt") as f:
        for row in f:
            if row.startswith(("track","browser","#")) or not row.strip(): continue
            n+=1
            ch,s,e,*_=row.split()
            if ch not in sizes: continue
            s,e=int(s),int(e)
            assert 0<=s<e<=sizes[ch],(path,ch,s,e)
            records.append((ch,s,e))
    unique=sorted(set(records))
    x=pd.DataFrame(unique,columns=["chr","a","b"])
    assert len(x)>=1000 and set(x.chr)==set(sizes)
    report.append(dict(species=sp,source=tag,mark=mark,file=path.name,rows=n,nonautosomal=n-len(records),duplicates=len(records)-len(x),unique_autosomal=len(x),chromosomes=x.chr.nunique(),median_width=float(np.median(x.b-x.a))))
    return x

def labels(points,tables,one_based=False):
    matrix=[]
    for peaks in tables:
        called=np.zeros(len(points),bool)
        for chrom,indices in points.groupby("chrom").indices.items():
            track=peaks.loc[peaks.chr==chrom]
            a,b=track.a.to_numpy()-int(one_based),track.b.to_numpy()
            assert a.min()>=0
            called[indices]=intersections(a,b,points.point.to_numpy()[indices])
        matrix.append(called)
    return np.stack(matrix+[matrix[0]&matrix[1]&~matrix[2]],axis=1).astype(int)

def concordance(a,b):
    return dict(total=len(a),original=int(a.sum()),replacement=int(b.sum()),retained=int((a*b).sum()),
                lost=int((a*(1-b)).sum()),gained=int(((1-a)*b).sum()),neither=int(((1-a)*(1-b)).sum()))

def score(s,terms,w):
    den=np.maximum(np.bincount(s,w),1.)
    return np.array([1000*((w*pair).sum()-(np.bincount(s,w*h)*np.bincount(s,w*m)/den).sum())/w.sum() for h,m,pair in terms])
def term(a,b):
    h=a.astype(float)
    m=b.astype(float)
    return h,m,h*m

def calculate():
    digest_check()
    fixture()
    x=v.get_table("opportunities").reset_index(drop=True)
    y=v.make_matches(x.copy())
    key=x[["h","m"]].copy()
    key["ix"]=np.arange(len(x))
    iy=y[["h","m"]].merge(key,on=["h","m"],validate="one_to_one",sort=False).ix.to_numpy()
    assert len(iy)==len(y) and np.array_equal(x.h.to_numpy()[iy],y.h.to_numpy())
    g=v.clusters(x)
    n=len(np.bincount(g))
    s0=pd.factorize(x.stratum)[0]
    s1=pd.factorize(y.stratum)[0]
    stats=dict(utc_start=datetime.datetime.now(datetime.timezone.utc).isoformat(),python=sys.version,numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__,code_sha256=sha(here/"assay.py"),freeze_sha256=sha(here/"freeze.json"),seed=seed,draws=draws,regional=len(x),matched=len(y),unmatched=len(x)-len(y),components=n,largest_component=int(np.bincount(g).max()),matched_components=int(len(set(g[iy]))),matched_only_components=int(len(set(v.clusters(y)))),regional_strata=len(set(s0)),matched_strata=len(set(s1)))
    print(stats,flush=True)
    qc=[]
    changes=[]
    counts=[]
    results={}
    for sp in "hm":
        sizes=readsizes(sp)
        old=[peak_table(base/"cache"/(sp+mark),sizes,sp,"discovery",mark,qc) for mark in marks]
        alt=[peak_table(here/(sp+mark+".gz"),sizes,sp,"replacement",mark,qc) for mark in marks]
        if sp=="h":
            previous=peak_table(base/"cache"/"h_external",sizes,"h","prior_ChIP","H3K27ac",qc)
            shared=previous.merge(alt[0],on=["chr","a","b"],validate="one_to_one")
            stats["human_prior_ChIP_exact_shared_intervals"]=len(shared)
            stats["human_prior_ChIP_N"]=len(previous)
            stats["human_alt_ChIP_N"]=len(alt[0])
        regional=v.get_table(sp+"_distal_erv")
        matched=v.get_table(sp+"_matches")
        distances=regional.dist<50000
        reg=regional.loc[distances&regional.gene.isin(x[sp])].copy()
        mat=matched.loc[matched.gene.isin(y[sp])].copy()
        assert np.array_equal(reg.groupby("gene").size().loc[x[sp]].values,x[sp+"n"].values)
        assert np.array_equal(mat.groupby("gene").size().loc[y[sp]].values,y[sp+"_n"].values)
        counts.append(dict(species=sp,regional_source=len(regional),source_lt50kb=int(distances.sum()),regional_bilateral=len(reg),matched_source=len(matched),matched_bilateral=len(mat),opportunity_loss_to_matching=len(reg)-len(mat),assay_coordinate_loss=0))
        reg["point"]=(reg.start+reg.end-1)//2
        erv=mat.copy()
        erv["point"]=(mat.erv_start+mat.erv_end-1)//2
        ctrl=mat.copy()
        ctrl["point"]=mat.control
        all_points=pd.concat([z[["chrom","point"]] for z in [reg,erv,ctrl]],ignore_index=True)
        assert all_points.point.ge(0).all() and (all_points.point<all_points.chrom.map(sizes)).all()
        point_calls=dict(original=labels(all_points,old),alt=labels(all_points,alt))
        if sp=="h": point_calls["alt1"]=labels(all_points,alt,True)
        start=0
        for arm,frame,sites,original,nam in [("regional",x,reg,"active",sp+"pos"),("erv",y,erv,"erv_active",sp+"_e"),("control",y,ctrl,"control_active",sp+"_c")]:
            stop=start+len(sites)
            old_calls=point_calls["original"][start:stop]
            assert np.array_equal(old_calls[:,3],sites[original]),(sp,arm)
            if arm=="regional":
                assert np.array_equal(old_calls[:,:3],sites[["ac","me1","me3"]].values)
            for tag,data in point_calls.items():
                tmp=data[start:stop]
                calls=pd.Series(tmp[:,3]).groupby(sites.gene.values).max().loc[frame[sp]].to_numpy()
                if tag=="original":
                    assert np.array_equal(calls,frame[nam]),(sp,nam)
                else:
                    for col,mk in enumerate(marks+["three_mark"]):
                        changes.append(dict(species=sp,scenario=tag,arm=arm,unit="site",mark=mk,**concordance(old_calls[:,col],tmp[:,col])))
                    changes.append(dict(species=sp,scenario=tag,arm=arm,unit="gene",mark="three_mark",**concordance(frame[nam].to_numpy(),calls)))
                results[sp,arm,tag]=calls
            start=stop
        assert start==len(all_points)
    write(qc,"peak_qc")
    write(counts,"site_attrition")
    write(changes,"call_transitions")
    scenarios=[("discovery","original","original"),("mouse_B6","original","alt"),("human_CT27_ChIP","alt","original"),("both","alt","alt"),("human_start_minus_one","alt1","original"),("both_start_minus_one","alt1","alt")]
    t0=[]
    t1=[]
    xout=x[["h","m","symbol","stratum"]].copy()
    yout=y[["h","m","symbol","stratum"]].copy()
    xout["component"]=g
    yout["component"]=g[iy]
    for (sp,arm,tag),values in results.items():
        tab=xout if arm=="regional" else yout
        tab[sp+"_"+arm+"_"+tag]=values
    write(xout,"regional_calls")
    write(yout,"matched_calls")
    totals=[]
    for name,h,m in scenarios:
        for arm,terms,frame in [("regional",t0,x),("erv",t1,y),("control",t1,y)]:
            a,b=results["h",arm,h],results["m",arm,m]
            terms.append(term(a,b))
            check=frame.assign(A=a,B=b).groupby("stratum").agg(H=("A","sum"),M=("B","sum"),N=("A","size"))
            ex=(check.H*check.M/check.N).sum()
            joint=int((a*b).sum())
            totals.append(dict(scenario=name,arm=arm,N=len(frame),H=int(sum(a)),M=int(sum(b)),joint=joint,expected=ex,R=1000*(joint-ex)/len(frame),informative_cells=int(((check.H>0)&(check.H<check.N)&(check.M>0)&(check.M<check.N)).sum())))
    write(totals,"margins")
    def score_all(w):
        regional=score(s0,t0,w)
        arms=score(s1,t1,w[iy]).reshape(-1,2)
        return np.column_stack((regional,arms[:,0],arms[:,1],arms[:,0]-arms[:,1]))
    obs=score_all(np.ones(len(x)))
    assert np.allclose(obs[:,:3].ravel(),[row["R"] for row in totals],atol=1e-9,rtol=0)
    rng=np.random.default_rng(seed)
    boot=np.empty((draws,len(scenarios),4))
    for j in range(draws):
        w=np.bincount(rng.integers(n,size=n),minlength=n)[g].astype(float)
        boot[j]=score_all(w)
    assert np.isfinite(boot).all()
    metrics=["regional","matched_ERV","matched_nonrepeat","direct"]
    np.savez_compressed("bootstrap.npz",metrics=metrics,scenarios=[z[0] for z in scenarios],estimates=obs,draws=boot)
    out=[]
    for ix,(name,h,m) in enumerate(scenarios):
        for k,metric in enumerate(metrics):
            low,high=np.quantile(boot[:,ix,k],[.025,.975])
            lo,hi=np.quantile(boot[:,ix,k]-boot[:,0,k],[.025,.975])
            row=dict(scenario=name,metric=metric,estimate=obs[ix,k],low=low,high=high,change=obs[ix,k]-obs[0,k],change_low=lo,change_high=hi)
            out.append(row)
            if k in [0,3]:print(name,metric,*[round(item,4) for item in list(row.values())[2:]],flush=True)
    write(out,"estimates")
    stats["utc_end"]=datetime.datetime.now(datetime.timezone.utc).isoformat()
    (here/"run.json").write_text(json.dumps(stats,indent=2))
if __name__=="__main__": calculate()

