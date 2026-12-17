"""Cross the matching designs with both replacement panels, retaining exact site support."""
from pathlib import Path
import numpy as np,pandas as pd,sys
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent))
import validation as v
v.BASE=D.parent/'audit/analysis'
O=D/'cross';O.mkdir(exist_ok=True)
def rd(p):return pd.read_csv(D/p,sep='\t',dtype={'stratum':str})
def overlapping(p,s,pos):
    bed=pd.read_csv(p,compression='gzip',sep='\t',header=None,usecols=[0,1,2],comment='#')
    z=np.zeros(len(pos),dtype=int)
    for chrom,indices in s.groupby(s).indices.items():
        b=bed[bed[0]==chrom].sort_values(1)
        j=np.searchsorted(b[1].values,pos[indices],side='right')-1
        z[indices]=(j>=0)&(np.maximum.accumulate(b[2].values)[j]>pos[indices])
    return z
def design(s):
    t=rd('match/'+s+'_design.tsv.gz')
    assert np.array_equal((t.start+t.end-1)//2,t.mid)
    for i,base in enumerate([D.parent/'cache',D/'assay']):
        for a,k in zip('eno',['mid','n','old']):
            arr=t[k].values
            ac,me,veto=[overlapping(base/(s+mark+('.gz' if i else '')),t.chrom,arr) for mark in ['H3K27ac','H3K4me1','H3K4me3']]
            t[s+a+str(i)]=ac*me*(1-veto)
            t.loc[t[k]<0,s+a+str(i)]=-1
    return t
def cohort(sites,x,key):
    y=x.copy()
    for s,t in sites.items():
        ix=dict(original=t.old.ge(0),rematch=t.n.ge(0),intersection=t.n.ge(0)&t.old.ge(0))[key]
        g=t[ix].groupby('gene')
        y=y.join(g[[s+a+str(i) for a in 'eno' for i in [0,1]]].max(),on=s,how='inner')
        n=y[s].map(g.size())
        y[s+'sites']=n
        y[s+'code']=np.select([n==1,n<=4],[0,1],2)*4+(y[s+'bg']>0)*2+(y[s+'expr']>-1)*1
    y['group']=12*y.hcode+y.mcode
    return y
def score(t,names):
    code=pd.factorize(t.group)[0]
    x=t[['h'+a+str(i) for a in names for i in (0,1)]].values.T.astype(float)
    y=t[['m'+a+str(i) for a in names for i in (0,1)]].values.T.astype(float)
    assert min(x.min(),y.min())>=0
    def calculate(w):
        den=np.maximum(1,np.bincount(code,w))
        hx=np.array([np.bincount(code,w*r) for r in x]).reshape(len(names),2,-1)
        my=np.array([np.bincount(code,w*r) for r in y]).reshape(len(names),2,-1)
        exp=(hx/den)@my.transpose(0,2,1)
        obs=(x*w).reshape(len(names),2,-1)@y.reshape(len(names),2,-1).transpose(0,2,1)
        return (obs-exp).reshape(-1)*1000/w.sum()
    return calculate
scenarios=['discovery','mouse_B6','human_CT27_ChIP','both']
def main():
    x=v.get_table('opportunities')
    x['component']=v.clusters(x)
    n=x.component.max()+1
    sites={s:design(s) for s in 'hm'}
    rows=[];draws={};details=[]
    for key,arms in [('original','eo'),('rematch','en'),('intersection','eon')]:
        t=cohort(sites,x,key)
        t.to_csv(O/(key+'.csv'),index=False)
        fn=score(t,arms)
        point=fn(np.ones(len(t)))
        if key=='original':
            a=rd('assay/matched_calls.tsv').set_index('h').loc[t.h]
            assert np.array_equal(t.component,a.component)
            for s in 'hm':
                for i,mode in enumerate(['original','alt']):
                    for arm,label in zip('eo',['erv','control']):
                        assert np.array_equal(t[s+arm+str(i)],a[s+'_'+label+'_'+mode]),(s,i,arm)
            prior=rd('assay/estimates.tsv')
            assert np.allclose(point[:4]-point[4:],prior[prior.metric=='direct'].estimate.values[:4],atol=1e-8)
        if key=='rematch':
            a=rd('match/wide_pairs.tsv.gz').set_index('h').loc[t.h]
            for s in 'hm':
                for arm in 'en':assert np.array_equal(t[s+arm+'0'],a[s+'_'+arm+'_b'])
            assert abs(point[0]-point[4]-.69471479869)<1e-8
        rng=np.random.default_rng(20261216)
        ix=t.component.values
        res=np.stack([fn(np.bincount(rng.integers(n,size=n),minlength=n)[ix].astype(float)) for _ in range(10000)])
        draws[key]=res
        for arm in arms[1:]:
            start=4*arms.index(arm)
            e=point[:4]-point[start:start+4]
            b=res[:,:4]-res[:,start:start+4]
            sd=b.std(axis=0,ddof=1)
            critical=np.quantile(np.max(np.abs((b-e)/sd),axis=1),.95)
            for j,scenario in enumerate(scenarios):
                lo,hi=np.quantile(b[:,j],[.025,.975])
                dlo,dhi=np.quantile(b[:,j]-b[:,0],[.025,.975])
                rows.append(dict(frame=key,control=arm,scenario=scenario,N=len(t),H=t.hsites.sum(),M=t.msites.sum(),RE=point[j],RC=point[start+j],D=e[j],lo=lo,hi=hi,delta=e[j]-e[0],change_low=dlo,change_high=dhi,band_low=e[j]-critical*sd[j],band_high=e[j]+critical*sd[j]))
        if key=='intersection':
            for j,scenario in enumerate(scenarios):
                val=point[4+j]-point[8+j]
                lo,hi=np.quantile(res[:,4+j]-res[:,8+j],[.025,.975])
                details.append(dict(scenario=scenario,rematch_minus_original=val,low=lo,high=hi))
    np.savez_compressed(O/'draws.npz',**draws)
    pd.DataFrame(rows).to_csv(O/'contrasts.csv',index=False)
    pd.DataFrame(details).to_csv(O/'changes.csv',index=False)
    print(pd.DataFrame(rows).round(3).to_string(index=False),pd.DataFrame(details))
if __name__=='__main__':main()
