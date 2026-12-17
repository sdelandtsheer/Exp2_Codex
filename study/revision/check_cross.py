"""Second read of cell counts and diagnostic for unequal mouse marginal totals.

After seeing the B6 count attenuation, thin the discovery mouse-positive set
uniformly without replacement to its B6 total, retaining all original genes.
This is a measurement-scale illustration, never a biological null.
"""
import numpy as np,pandas as pd
from pathlib import Path
import sys
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent))
import run_exp2 as engine
def score(t,group,h,m):
    tab=t.assign(joint=t[h]*t[m]).groupby(group).agg(n=(h,'size'),a=(h,'sum'),b=(m,'sum'),k=('joint','sum'))
    return tab,1000*(tab.k-tab.a*tab.b/tab.n).sum()/len(t)
data=pd.read_csv('assay/regional_calls.tsv',sep='\t',dtype={'stratum':str})
scenarios=['discovery','mouse_B6','human_CT27_ChIP','both']
records=[]
for j,s in enumerate(scenarios):
    u='h_regional_'+('alt' if j>1 else 'original')
    w='m_regional_'+('alt' if j%2 else 'original')
    tab,val=score(data,'stratum',u,w)
    result=engine.exact(list(tab.itertuples(index=False,name=None)))
    assert abs(val-pd.read_csv('assay/estimates.tsv',sep='\t').query('scenario==@s and metric=="regional"').estimate.iloc[0])<1e-8
    records.append(dict(panel=s,R=val,**result))
pd.DataFrame(records).to_csv('cross/regional_OR.csv',index=False)
print(pd.DataFrame(records)[['panel','N','H','M','both','expected','R','OR','lo95','hi95','power_OR2']])
contrasts=pd.read_csv('cross/contrasts.csv')
for name in ['original','rematch','intersection']:
    f=pd.read_csv('cross/'+name+'.csv')
    for r in contrasts[contrasts.frame==name].itertuples():
        i,j=divmod(scenarios.index(r.scenario),2)
        def est(arm):return score(f,'group','h'+arm+str(i),'m'+arm+str(j))[1]
        assert abs(est('e')-est(r.control)-r.D)<1e-8
# Post-hoc simultaneous sensitivity for four within-fragment changes.
changes=pd.read_csv('cross/changes.csv')
x=np.load('cross/draws.npz')['intersection']
delta=x[:,4:8]-x[:,8:12]
se=delta.std(axis=0,ddof=1)
point=changes.rematch_minus_original.values
critical=np.quantile(np.max(abs(delta-point)/se,axis=1),.95)
changes['simultaneous_low']=point-critical*se;changes['simultaneous_high']=point+critical*se
changes.to_csv('cross/paired_bands.csv',index=False)
print(changes)
m0=data.m_regional_original==1
rate=data.groupby('stratum').h_regional_original.transform('mean')
res=(data.h_regional_original-rate)[m0].values
n=int(data.m_regional_alt.sum())
rng=np.random.default_rng(2026121703)
a=np.array([rng.choice(res,n,replace=False).sum()*1000/len(data) for _ in range(10000)])
assert abs(res.sum()*1000/len(data)-records[0]['R'])<1e-8
mean=records[0]['R']*n/len(res)
assert abs(mean-a.mean())<.03
np.save('cross/thinning.npy',a)
print('Thinning',n,mean,np.quantile(a,[.025,.975]))
pd.DataFrame([dict(seed=2026121703,draws=len(a),retained=n,source=len(res),analytic=mean,mean=a.mean(),lo=np.quantile(a,.025),hi=np.quantile(a,.975))]).to_csv('cross/thinning.csv',index=False)
