"""Independent statistical audit. Run from the archive root after installing the
versions in requirements.txt, with `python validation.py`. Inputs are all local.
"""
from pathlib import Path
import math
import json
import itertools
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from scipy.stats.contingency import odds_ratio

HERE=Path(__file__).resolve().parent
BASE=HERE/'analysis'
RNG=np.random.default_rng(260616)

def get_table(name):
    return pd.read_csv(BASE/(name+'.tsv'),sep='\t',dtype={'stratum':str})

def vstats(x,names):
    # The stratum code is sufficient here. Rebuild margins instead of reading them.
    stat=x.groupby("stratum")[list(names)].sum()
    N=x.groupby("stratum").size().to_numpy()
    a,b=stat.to_numpy().T
    k=int((x[names[0]]*x[names[1]]).sum())
    distribution=np.array([1.])
    for n,h,m in zip(N,a,b):
        distribution=np.convolve(distribution,hypergeom.pmf(np.arange(min(h,m)+1),n,h,m))
    return dict(observed=k,expected=float((a*b/N).sum()),p_upper=float(distribution[k:].sum()))

def make_matches(df):
    # Match each species separately, using the original lookup in the published
    # run. Recompute the middle bin from matched fragment counts for each gene.
    keys=[]
    for sp in 'hm':
        sites=get_table(sp+'_matches')
        attr=sites.groupby('gene').agg(e=('erv_active','max'),c=('control_active','max'),n=('control','size'))
        df=df.merge(attr.add_prefix(sp+'_'),left_on=sp,right_index=True,validate='one_to_one')
        df[sp+'amount']=np.select([df[sp+'_n']==1,df[sp+'_n']<=4],[0,1],2)
        df[sp+'other']=(df[sp+'bg']>0).astype(int)
        df[sp+'exp']=(df[sp+'expr']>-1).astype(int)
        keys.extend(sp+t for t in ['amount','other','exp'])
    df['stratum']=df[keys].astype(str).agg(''.join,axis=1)
    return df.reset_index(drop=True)

def clusters(df):
    # Transitive closure of overlapping 100 kb windows in either species.
    parent=np.arange(len(df))
    def root(i):
        while parent[i]!=i:
            parent[i]=parent[parent[i]]; i=parent[i]
        return i
    for sp in 'hm':
        for c,r in df.groupby(sp+'chr'):
            t=r[sp+'tss'].sort_values()
            i=t.index.to_numpy()
            for j in np.flatnonzero(np.diff(t.to_numpy())<100000):
                parent[root(i[j])]=root(i[j+1])
    return np.unique([root(i) for i in range(len(df))],return_inverse=True)[1]

def bootstrap(df,names):
    # Redraw whole linked components. Use the same draws for both arms and
    # re-estimate every stratum margin after resampling. Empty strata drop out.
    g=clusters(df); size=np.bincount(g); nc=len(size)
    s=pd.factorize(df.stratum)[0]
    terms=[(df[h].to_numpy(dtype=float),df[m].to_numpy(dtype=float)) for h,m in names]
    def score(w):
        den=np.bincount(s,w)
        vals=[]
        for h,m in terms:
            obs=(w*h*m).sum()
            ex=(np.bincount(s,w*h)*np.bincount(s,w*m)/np.maximum(den,1)).sum()
            vals.append(1000*(obs-ex)/w.sum())
        return vals[0]-sum(vals[1:])
    obs=score(np.ones(len(g)))
    draws=np.array([score(np.bincount(RNG.integers(nc,size=nc),minlength=nc)[g]) for _ in range(2000)])
    return dict(components=int(nc),max_size=int(max(size)),rows=len(df),excess_per_1000=obs,
                low=float(np.quantile(draws,.025)),high=float(np.quantile(draws,.975))),draws

def shift(df,names):
    # Shift mouse residuals in chromosomal order within opportunity stratum.
    # Cache the score of every possible rotation for the group. This avoids
    # constructing an enormous matrix of permuted labels.
    residuals={}
    for h,m in names:
        for var in [h,m]:
            residuals[var]=(df[var]-df.groupby('stratum')[var].transform('mean')).to_numpy()
    draws=np.zeros(9999); obs=0.; eligible=0
    for key,rows in df.groupby(['mchr','stratum']):
        ix=rows.mtss.sort_values().index.to_numpy()
        if len(ix)<2:
            continue
        eligible+=len(ix)
        values=np.zeros(len(ix))
        for j,(h,m) in enumerate(names):
            # Circular cross-correlation gives all offsets. Offset zero is observed.
            a,b=residuals[h][ix],residuals[m][ix]
            values+=(1 if j==0 else -1)*np.fft.ifft(np.fft.fft(a)*np.conj(np.fft.fft(b))).real
        obs+=values[0]
        draws+=values[RNG.integers(len(ix),size=len(draws))]
    # Fixed singletons add the same constant to every value and disappear on centering.
    centre=draws.mean()
    p=(1+sum(abs(draws-centre)>=abs(obs-centre)-1e-10))/(1+len(draws))
    return dict(movable=eligible,coverage=eligible/len(df),p_two=float(p)),draws

def main():
    report={}
    x=get_table('opportunities')
    y=make_matches(x.copy())
    dist={}
    for tag,df,names in [('screen',x,[('hpos','mpos')]),('specificity',y,[('h_e','m_e'),('h_c','m_c')])]:
        test=[vstats(df,n) for n in names]
        saved=json.loads((BASE/('models.json' if tag=='screen' else 'controls.json')).read_text())
        for got,label in zip(test,['main'] if tag=='screen' else ['Matched ERV','Nearby nonrepeat']):
            v=saved[label]
            assert got['observed']==v['both'] and abs(got['expected']-v['expected'])<1e-7
            assert abs(got['p_upper']-v['p_enrich'])<1e-7
        bk,draws=bootstrap(df,names)
        st,sim=shift(df,names)
        report[tag]=dict(audit=test,bootstrap=bk,rotations=st)
        dist[tag+'_boot']=draws
        dist[tag+'_shift']=sim
    # A separate exact one-stratum implementation from SciPy.
    bench=json.loads((BASE/'audit.json').read_text())['sensitivity']['50000']
    n,h,m,k=[bench[q] for q in ['N','H','M','both']]
    est=odds_ratio([[k,h-k],[m-k,n-h-m+k]],kind='conditional')
    assert abs(est.statistic-bench['OR'])<1e-6
    report["scipy_benchmark_or"]=float(est.statistic)
    (HERE/'validation.json').write_text(json.dumps(report,indent=2)+'\n')
    np.savez_compressed(HERE/'resampling.npz',**dist)
    print(json.dumps(report,indent=2))

# Version 1.1. Use these tests to challenge the specificity interpretation.
# The historical audit above keeps its own RNG, output names and results.
def matched_residuals(x, code, weights):
    """Residual co-occurrence per 1,000 pairs after refitting all margins.

    The fifth contrast asks a separate question. Does the preference for
    ERVs over controls recur at corresponding genes in both species?
    """
    den = np.bincount(code, weights)
    total = weights.sum()
    h, m, c, d = x
    # Differences are signed floats. Subtracting unsigned binary data wraps.
    def cov(u, v):
        a = np.bincount(code, weights*u)
        b = np.bincount(code, weights*v)
        return 1000*((weights*u*v).sum() - (a*b/np.maximum(den, 1.)).sum())/total
    ee, cc = cov(h, m), cov(c, d)
    pref = cov(h-c, m-d)
    return np.array([ee,cc,ee-cc,pref])

def activity_audit(frame):
    # All variants use the SAME matched rows. Only the adjustment set changes.
    x = frame[["h_e","m_e","h_c","m_c"]].to_numpy(dtype=float).T.copy()
    ones = np.ones(len(frame))
    group = clusters(frame)
    nodes = np.bincount(group)
    if len(nodes)<2:
        raise ValueError("A single linked component cannot supply a bootstrap")
    bands = frame.stratum.to_numpy()
    if any(len(s)!=6 or not s.isdigit() for s in bands):
        raise ValueError("Bad stratum key. Expected two species times three bins.")
    specs = {"original":(0,1,2,3,4,5), "omit_activity":(0,2,3,5),
             "opportunities_only":(0,3)}
    labels = ["ERV","control","direct","preference"]
    codes = {k:np.unique(["".join(s[j] for j in idx) for s in bands],
                        return_inverse=True)[1] for k,idx in specs.items()}
    est = {k:matched_residuals(x,v,ones) for k,v in codes.items()}
    # Invariant: preference equals EE + CC - EC - CE. This catches accidental
    # reversal of the ordering of the two human or the two mouse columns.
    for k,v in codes.items():
        cross = matched_residuals(x[[0,3,2,1]],v,ones)
        if abs(est[k][3]-(est[k][0]+est[k][1]-cross[0]-cross[1]))>1e-8:
            raise ValueError("Incorrect crossed comparison")
    saved=json.loads((BASE/"contrast.json").read_text())["per_1000"]
    if abs(est["original"][2]-saved)>1e-7:
        raise ValueError("Original paired contrast failed independent reconstruction")
    draws=10000
    rand=np.random.default_rng(20261216)
    samples={k:np.empty((draws,len(labels))) for k in specs}
    for b in range(draws):
        weight=np.bincount(rand.integers(len(nodes),size=len(nodes)),
                           minlength=len(nodes))[group].astype(float)
        for k,v in codes.items():
            samples[k][b]=matched_residuals(x,v,weight)
    results=[]
    def record(k,target,calc,boot):
        lo,hi=np.quantile(boot,[.025,.975])
        results.append(dict(adjustment=k,statistic=target,estimate=float(calc),
                           lower=float(lo),upper=float(hi)))
    for k in codes:
        for i,col in enumerate(labels):
            record(k,col,est[k][i],samples[k][:,i])
    # Sharing the resampled components also makes the change in estimates paired.
    for k in ("omit_activity","opportunities_only"):
        record(k,"direct_minus_original",est[k][2]-est["original"][2],
               samples[k][:,2]-samples["original"][:,2])
    output=pd.DataFrame(results)
    output.to_csv(HERE/"specificity.tsv",sep="\t",index=False)
    np.savez_compressed(HERE/"specificity_resamples.npz",**samples)
    # This table exposes the information actually available for the interaction.
    states=["neither","control_only","ERV_only","both"]
    h,m,c,d=x
    def state(a,b):
        return np.array(states)[(2*a+b).astype(int)]
    four=pd.crosstab(state(h,c),state(m,d)).reindex(index=states,columns=states,fill_value=0)
    four.to_csv(HERE/"paired_states.tsv",sep="\t",index_label="human_by_mouse")
    if four.values.sum()!=len(frame):
        raise ValueError("Inconsistent state table")
    quality=(len(nodes)>=30 and max(nodes)<=.2*len(frame))
    return dict(n=len(frame),components=len(nodes),largest=int(max(nodes)),
                double_discordant=int(((h!=c)&(m!=d)).sum()),
                stable_bootstrap_layout=bool(quality),seed=20261216,replicates=draws,
                columns=labels,results=results)

def peak_sharing(frame):
    """Audit shared peak spans and a separate, exploratory localization endpoint.

    Count a shared peak only when a single interval covers both coordinates.
    Use the original call files and all matched positions for localization.
    """
    import gzip, hashlib, re
    ledger=json.loads((BASE/"sources.json").read_text())
    output={}
    localized=frame.copy()
    for sp in "hm":
        t=get_table(sp+"_matches")
        t=t[t.gene.isin(frame[sp])].copy().reset_index(drop=True)
        mid=(t.erv_start+t.erv_end-1)//2
        a=np.minimum(mid,t.control).to_numpy()
        b=np.maximum(mid,t.control).to_numpy()
        both=(t.erv_active.eq(1)&t.control_active.eq(1)).to_numpy()
        same=np.ones(len(t),dtype=bool)
        widths=[]; wide=0
        # The field-6 span can contain tied maxima. A narrow-span hit is
        # an operational endpoint. We do not infer inactivity from a miss.
        for mark in ("H3K27ac","H3K4me1"):
            name=sp+mark
            path=HERE/"cache"/name
            if hashlib.sha256(path.read_bytes()).hexdigest()!=ledger[name]["sha256"]:
                raise ValueError("Peak cache differs from run ledger for "+name)
            with gzip.open(path,"rt") as f:
                intervals={}
                for row in f:
                    if not row.strip() or row.startswith(("#","track","browser")):
                        continue
                    ch,left,right,*tail=row.split()
                    if not re.fullmatch("chr[1-9][0-9]?",ch):
                        continue
                    l,r=int(left),int(right)
                    if mark=="H3K27ac":
                        mz=re.fullmatch(re.escape(ch)+r":(\d+)-(\d+)",tail[2])
                        if mz is None:
                            raise ValueError("No compatible maximum interval in BED")
                        lo,hi=map(int,mz.groups())
                        if not l<=lo<hi<=r:
                            raise ValueError("Maximum interval outside peak")
                        widths.append(r-l); wide+=int(hi-lo>250)
                    else:
                        lo,hi=l,r
                    intervals.setdefault(ch,[]).append((l,r,lo,hi))
            shared=np.zeros(len(t),dtype=bool)
            for chrom,indices in t.groupby("chrom").indices.items():
                peaks=sorted(intervals.get(chrom,[]))
                if not peaks:
                    raise ValueError("Missing canonical chromosome in peak audit")
                starts,ends,lo,hi=np.array(peaks).T
                i=np.searchsorted(starts,a[indices],side="right")-1
                shared[indices]=(i>=0)&(np.maximum.accumulate(ends)[i]>b[indices])
                if mark!="H3K27ac":
                    continue
                if np.any(ends[:-1]>starts[1:]):
                    raise ValueError("Ambiguous H3K27ac parent peak")
                for lab,point in [("erv",mid),("control",t.control)]:
                    pos=point.to_numpy()[indices]
                    j=np.searchsorted(starts,pos,side="right")-1
                    distance=np.maximum(lo[j]-pos,pos-hi[j]+1)
                    near=(j>=0)&(pos<ends[j])&((hi[j]-lo[j])<=250)&(distance<=500)
                    marked=t[lab+"_active"].to_numpy()[indices]==1
                    t.loc[indices,lab+"_local"]=(near&marked).astype(int)
            same &= shared
        output[sp]=dict(matched_positions=len(t),jointly_marked=int(both.sum()),
                       same_peak_in_each_mark=int((same&both).sum()),
                       median_ac_width_bp=float(np.median(widths)),n_peaks=len(widths),
                       maxima_spanning_over_250_bp=wide)
        calls=t.groupby("gene")[["erv_local","control_local"]].max()
        for arm,lab in [("_e","erv_local"),("_c","control_local")]:
            vals=localized[sp].map(calls[lab])
            if vals.isna().any() or (vals>localized[sp+arm]).any():
                raise ValueError("Localization calls inconsistent with original labels")
            localized[sp+arm]=vals.astype(int)
    # Reuse the pre-existing strata and all paired genes. Keep the localized
    # readout separate from the historical chromatin endpoint.
    x=localized[["h_e","m_e","h_c","m_c"]].to_numpy(dtype=float).T.copy()
    s=pd.factorize(frame.stratum)[0]
    group=clusters(frame)
    count=int(group.max()+1)
    rng=np.random.default_rng(20261216)
    scores=matched_residuals(x,s,np.ones(len(frame)))
    draws=np.empty((10000,4))
    for j in range(len(draws)):
        w=np.bincount(rng.integers(count,size=count),minlength=count)[group].astype(float)
        draws[j]=matched_residuals(x,s,w)
    fit={}
    for i,k in enumerate(["ERV","control","direct","preference"]):
        low,high=np.quantile(draws[:,i],[.025,.975])
        fit[k]=dict(per_1000=float(scores[i]),lower=float(low),upper=float(high))
    counts={}
    for label,hh,mm in [("ERV",x[0],x[1]),("control",x[2],x[3])]:
        counts[label]={"human":int(hh.sum()),"mouse":int(mm.sum()),"both":int((hh*mm).sum())}
    localized[["h","m","h_e","m_e","h_c","m_c","stratum"]].to_csv(
        HERE/"localized.tsv",sep="\t",index=False)
    np.save(HERE/"localization_resamples.npy",draws)
    output["localized"]={"counts":counts,"estimates":fit}
    return output

def stress_test():
    # Keep an explicit result even if the optional peak files were omitted.
    x=make_matches(get_table("opportunities"))
    result=activity_audit(x)
    try:
        result["peak_sharing"]=peak_sharing(x)
    except Exception as e:
        result["peak_sharing"]={"status":"unavailable","reason":str(e)}
    (HERE/"specificity.json").write_text(json.dumps(result,indent=2)+"\n")
    print("Paired sensitivity audit complete. See specificity.json.")

if __name__=='__main__':
    main()
    stress_test()
