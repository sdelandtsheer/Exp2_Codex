"""Decompose the additive contrast without selecting genes by chromatin state."""
from pathlib import Path
import sys, gzip, hashlib, json
from collections import defaultdict
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
import validation as v
A=ROOT/'audit'
v.BASE=A/'analysis'
O=Path(__file__).resolve().parent/'partition'
O.mkdir(exist_ok=True)
def write(t,k):
    t.to_csv(O/(k+'.csv'),index=False,float_format='%.12g')
def peak_test(frame,s):
    t=v.get_table(s+'_matches')
    t=t.loc[t.gene.isin(frame[s])].reset_index(drop=True)
    mid=(t.erv_start+t.erv_end-1)//2
    both=t.erv_active.eq(1)&t.control_active.eq(1)
    same=np.ones(len(t),bool)
    for mark in ['H3K27ac','H3K4me1']:
        p=ROOT/'cache'/(s+mark)
        assert hashlib.file_digest(p.open('rb'),'sha256').hexdigest()==json.loads((v.BASE/'sources.json').read_bytes())[s+mark]['sha256']
        # Query actual shared parent interval identities using chromosome-wise vectorized bounds.
        bed=pd.read_csv(p,compression='gzip',sep='\t',usecols=[0,1,2],header=None)
        for chrom,ix in t.groupby('chrom').indices.items():
            b=bed.loc[bed[0]==chrom].sort_values(1)
            lo=np.minimum(mid.values[ix],t.control.values[ix]);hi=np.maximum(mid.values[ix],t.control.values[ix])
            j=np.searchsorted(b[1].values,lo,side='right')-1
            same[ix]&=(j>=0)&(np.maximum.accumulate(b[2].values)[j]>hi)
    shared=both&same
    assert shared.sum()==json.loads((A/'specificity.json').read_bytes())['peak_sharing'][s]['same_peak_in_each_mark']
    # Retain ALL matched position pairs, including those with shared peaks as ties.
    t['shared']=shared.astype(int)
    t['distinct_E']=t.erv_active*(1-t.shared)
    t['distinct_C']=t.control_active*(1-t.shared)
    u=t.groupby('gene')[['distinct_E','distinct_C','shared','erv_active','control_active']].max().loc[frame[s]]
    assert np.array_equal(u.erv_active.values,frame[s+'_e'])
    assert np.array_equal(u.control_active.values,frame[s+'_c'])
    assert (u[['distinct_E','shared']].max(axis=1)==u.erv_active).all()
    assert (u[['distinct_C','shared']].max(axis=1)==u.control_active).all()
    return u.reset_index(drop=True)
def encode(e,c):
    return 2*np.asarray(e,dtype=int)+np.asarray(c,dtype=int)
# order neither, control only, ERV only, both
states=['neither','control','ERV','both']
def summarize(M):
    ee=float(M[2:,2:].sum());cc=float(M[1::2,1::2].sum())
    a=M[2,2]-M[1,1]
    b=M[2,3]-M[1,3]
    c=M[3,2]-M[3,1]
    assert abs(a+b+c-(ee-cc))<1e-8
    return np.array([ee,cc,ee-cc,a,b,c,b+c,M[3,3]])
def calc(h,m,strata,w):
    n=len(w)
    matrix=np.bincount(strata*16+4*h+m,weights=w,minlength=(strata.max()+1)*16).reshape(-1,4,4)
    exp=np.einsum('ij,ik->jk',matrix.sum(axis=2),matrix.sum(axis=1)/np.maximum(1,matrix.sum(axis=(1,2)))[:,None])
    obs=matrix.sum(axis=0)
    assert abs(obs.sum()-exp.sum())<1e-7
    return obs,exp,summarize((obs-exp)*(1000/w.sum()))
def run():
    assert np.allclose(summarize(np.eye(4)),[2,2,0,0,0,0,0,1])
    assert np.allclose(calc(np.array([1,2]),np.array([3,3]),np.array([0,1]),np.ones(2))[2],0)
    f=v.make_matches(v.get_table('opportunities'))
    x=pd.read_csv(A/'localized.tsv',sep='\t',dtype={'stratum':str})
    assert x[['h','m','stratum']].equals(f[['h','m','stratum']])
    out=f[['h','m','stratum']].copy()
    distinct={s:peak_test(f,s) for s in 'hm'}
    for s in 'hm':
        for name,t in [('broad',f),('localized',x)]:
            out[name+s]=encode(t[s+'_e'],t[s+'_c'])
        out['unshared'+s]=encode(distinct[s].distinct_E,distinct[s].distinct_C)
        out['shared'+s]=distinct[s].shared
        out[s+'chr']=f[s+'chr'];out[s+'tss']=f[s+'tss']
    g=v.clusters(f);out['component']=g
    write(out,'gene_states')
    strata=pd.factorize(f.stratum)[0]
    matrices=[];res=[];boot={}
    for name in ['broad','localized','unshared']:
        h,m=out[name+'h'].values,out[name+'m'].values
        obs,exp,point=calc(h,m,strata,np.ones(len(g)))
        if name=='broad':assert np.array_equal(obs,pd.read_csv(A/'paired_states.tsv',sep='\t',index_col=0).values)
        for i,j in np.ndindex(4,4):
            matrices.append([name,states[i],states[j],obs[i,j],exp[i,j],1000*(obs[i,j]-exp[i,j])/len(f)])
        nc=g.max()+1;rng=np.random.default_rng(20261216)
        z=np.empty((10000,len(point)))
        for b in range(len(z)):
            w=np.bincount(rng.integers(nc,size=nc),minlength=nc)[g].astype(float)
            z[b]=calc(h,m,strata,w)[2]
        boot[name]=z
        if name!='unshared':
            check=np.load(A/'specificity_resamples.npz')['original'] if name=='broad' else np.load(A/'localization_resamples.npy')
            assert np.allclose(z[:,:3],check[:,:3],atol=1e-8,rtol=0)
        for i,k in enumerate(['ERV','control','D','both_informative','human_only','mouse_only','one_informative','both_tied']):
            res.append([name,k,summarize(obs)[i],summarize(exp)[i],point[i],*np.quantile(z[:,i],[.025,.975])])
    write(pd.DataFrame(matrices,columns=['readout','human','mouse','observed','expected','excess_per_1000']),'cells')
    r=pd.DataFrame(res,columns=['readout','term','observed','expected','per1000','low','high'])
    write(r,'estimates')
    np.savez_compressed(O/'paired_draws.npz',**boot)
    print(r.round(4).to_string(index=False))
if __name__=='__main__':run()
