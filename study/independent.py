"""Numerically separate checks, conditional estimators, linked components and locus influence."""
import csv, json, itertools, math
from pathlib import Path
import numpy as np, pandas as pd
from scipy.special import softmax
from scipy.optimize import brentq
from scipy.stats import hypergeom
import run_exp2 as engine,validation as v
A=Path('audit')
v.BASE=A/'analysis'
O=Path('checks')
O.mkdir(exist_ok=True)
def write(t,name): t.to_csv(O/(name+'.tsv'),sep='\t',index=False)
def recheck(rows,enumerate_all=False):
    prob=np.array([1.])
    k=offset=0
    for n,h,m,z in rows:
        l=max(h+m-n,0)
        if enumerate_all:
            pm=np.bincount([sum(i<h for i in pick) for pick in itertools.combinations(range(n),m)])[l:].astype(float)
        else:
            pm=hypergeom.pmf(np.arange(l,min(h,m)+1),n,h,m)
        prob=np.convolve(prob,pm/pm.sum())
        k+=z
        offset+=l
    grid=np.arange(len(prob))+offset
    logp=np.log(prob,where=prob>0,out=np.full_like(prob,-np.inf))
    f=lambda x:softmax(logp+grid*x)
    root=lambda fun:math.exp(brentq(lambda x:fun(f(x)),-22,22))
    ans=dict(both=k,expected=prob@grid,p_enrich=prob[grid>=k].sum(),p_deplete=prob[grid<=k].sum())
    if len(grid)>1 and min(grid)<k<max(grid):
        ans.update(OR=root(lambda p:p@grid-k),lo95=root(lambda p:p[grid>=k].sum()-.025),hi95=root(lambda p:p[grid<=k].sum()-.025))
    ref=engine.exact(rows)
    for name,val in ans.items(): assert abs(val-ref[name])<(1e-5 if name in ['OR','lo95','hi95'] else 1e-7),(name,val,ref)
    return {k:float(w) for k,w in ans.items()}
results={}
for case,rows in dict(degenerate=[(3,3,1,1)],rare=[(18,2,2,2)],tilted=[(7,3,3,2),(6,2,4,2)]).items():
    results[case]=recheck(rows,True)
    if case=='degenerate':assert engine.exact(rows)['OR'] is None
x=v.get_table('opportunities')
y=v.make_matches(x.copy())
g=x.assign(both=x.hpos*x.mpos).groupby('stratum').agg(N=('h','size'),H=('hpos','sum'),M=('mpos','sum'),both=('both','sum'))
assert g.equals(v.get_table('strata').set_index('stratum')[list(g)])
results['primary']=recheck(g.to_numpy().tolist())
results['informative']=int(((g.H>0)&(g.M>0)&(g.H<g.N)&(g.M<g.N)).sum())
assert x.h.is_unique and x.m.is_unique
for key,frame,cols in [('primary',x,[('hpos','mpos')]),('paired',y,[('h_e','m_e'),('h_c','m_c')])]:
    sizes=np.bincount(v.clusters(frame))
    write(pd.DataFrame({'component':np.arange(len(sizes)),'size':sizes}),key+'_components')
    z=frame.loc[frame.groupby(['mchr','stratum']).h.transform('size')>1].reset_index(drop=True)
    stats,draws=v.shift(z,cols)
    np.save(O/(key+'_mobile.npy'),draws)
    results[key+'_mobile']=stats
    # Delete one gene and recompute the affected stratum margins exactly.
    influences=[]
    for a,b in cols:
        grp=frame.groupby('stratum')
        n=grp.h.transform('size')
        h,m=grp[a].transform('sum'),grp[b].transform('sum')
        t=frame[a]*frame[b]
        full=t.sum()-(h*m/n/n).sum()
        dropped=full-t+h*m/n-((h-frame[a])*(m-frame[b])/(n-1).clip(lower=1))
        influences.append(1000*dropped/(len(frame)-1))
    w=frame[['h','m','symbol']].copy()
    w['leave_one_out']=influences[0]-sum(influences[1:])
    write(w,key+'_influence')
    results[key+'_range']=[float(w.leave_one_out.min()),float(w.leave_one_out.max())]
for s in 'hm':
    t=v.get_table(s+'_matches')
    assert not t.duplicated(['chrom','control']).any()
    t=t[t.gene.isin(y[s]) & t.erv_active.eq(1) & t.control_active.eq(1)].copy()
    a=(t.erv_start+t.erv_end-1)//2
    both=np.ones(len(t),bool)
    stats={'both':len(t)}
    for m in ['H3K27ac','H3K4me1']:
        bed=pd.read_csv('cache/'+s+m,compression='gzip',sep='\t',header=None,usecols=[0,1,2])
        shared=np.zeros(len(t),bool)
        for c,i in t.groupby('chrom').indices.items():
            B=bed[bed[0]==c].sort_values(1)
            lo,hi=np.minimum(a.iloc[i],t.control.iloc[i]),np.maximum(a.iloc[i],t.control.iloc[i])
            j=np.searchsorted(B[1].values,lo,side='right')-1
            shared[i]=(j>=0)&(np.maximum.accumulate(B[2].values)[j]>hi.values)
        stats[m]=int(shared.sum())
        both &=shared
    stats['same_both']=int(both.sum())
    results[s+'_sharing']=stats
    assert stats['same_both']==json.loads((A/'specificity.json').read_text())['peak_sharing'][s]['same_peak_in_each_mark']
for name in ['specificity_resamples.npz','localization_resamples.npy']:
    a=np.load(A/name)
    if name.endswith('.npz'):assert all(np.isfinite(a[n]).all() for n in a.files)
    else:assert np.isfinite(a).all()
engine.dump(O/'independent.json',results)
print(json.dumps(results,indent=2))
