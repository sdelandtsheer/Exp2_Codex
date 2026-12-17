"""Additional readback and attribution checks on the de novo outputs."""
from pathlib import Path
import pandas as pd,numpy as np, json
import run_exp2 as eng,validation as v
v.BASE=Path('audit/analysis')
x=v.get_table('opportunities')
z=v.make_matches(x.copy())
t=pd.read_csv('history/ancestry_states.tsv',sep='\t',low_memory=False)
def current(k):return json.loads(Path(k).read_bytes())
def read(k):return pd.read_csv(k,sep='\t',keep_default_na=False)
report=read('reproduction.tsv')
assert len(report)==26 and report['first'].eq(report['second']).all()
assert all(eng.digest(v.BASE/f.file)==f.first for f in report.itertuples())
base=read('new_review/benchmark_ids.tsv')
B=v.get_table('published_overlap')
for r in base.itertuples():
    q=B[(B.h==r.human_id)&(B.m==r.mouse_id)]
    assert len(q)==1 and q.hdist.iloc[0]==r.human_distance and q.mdist.iloc[0]==r.mouse_distance
assert len(B)==len(base)==12
for i,s in enumerate('hm'):
    f=t[t.source==eng.BUILD[s]].reset_index(drop=True)
    assert len(f)==[62700,83266][i]
    assert len(f)==x[s+'n'].sum()
    assert z[s+'_n'].sum()==[52023,75487][i]
    for r in read('history/comparisons.tsv').itertuples():
        if r.source!=eng.BUILD[s]:continue
        assert (f[r.target]=='P').sum()==r.compatible and (f[r.target]=='E').sum()==r.empty
        u=read('history/'+s+'_'+r.target+'.tsv')
        assert len(u)==r.reciprocal
        assert (u.gene.values==f.gene.values[u['index']]).all()
        assert (u.state.values=='callable_empty').sum()==r.empty
    fields=[['rheMac10','calJac3','mm10','canFam3'],['rn6','cavPor3','hg38','canFam3']][i]
    for k,j in [('near',1),('deep',2),('complete',4)]:
        sub=f[f[fields[:j]].ne('?').all(axis=1)]
        x[s+k+'n']=x[s].map(sub.groupby('gene').size()).fillna(0).astype(int)
        x[s+k+'p']=x[s].map(sub.groupby('gene').active.max()).fillna(0).astype(int)
tiers={}
for k in ['near','deep','complete']:
    rows=[]
    for r in x.to_dict('records'):
        if not (r['h'+k+'n'] and r['m'+k+'n']):continue
        bands=[]
        for s in 'hm':
            n=r[s+k+'n']
            bands.extend([0 if n==1 else 1 if n<5 else 2,int(r[s+'bg']>0),int(r[s+'expr']>-1)])
        rows.append(dict(hpos=r['h'+k+'p'],mpos=r['m'+k+'p'],stratum=''.join(map(str,bands))))
    tiers[k]=eng.summarize(rows) if rows else dict(N=0,reason='No joint opportunity')
    assert len(rows)==int(read('history/tiers.tsv').set_index('tier').loc[k,'both'])
eng.dump(Path('history/tier_models.json'),tiers)
print('tier models',tiers)
# Independent arithmetic for masked and alternative paired comparisons.
for r in read('matched/contrasts.tsv').itertuples():
    m=read('matched/'+r.subset+'_pairs.tsv')
    assert len(m)==r.pairs
    cols=['h_op','m_op']
    if r.scheme!='opportunity':cols+=['h_on','m_on']
    if r.scheme=='original':cols+=['h_bg','m_bg']
    if r.scheme=='annulus':cols+=['h_ann','m_ann']
    def reestimate(arm):
        h,m1='h_'+arm,'m_'+arm
        g=m.groupby(cols)
        return 1000*((m[h]*m[m1]).sum()-(g[h].sum()*g[m1].sum()/g.size()).sum())/len(m)
    assert abs(reestimate('e')-reestimate(r.control)-r.direct)<1e-8
hits=x[(x.hpos==1)&(x.mpos==1)].copy()
e=v.get_table('external_pairs')
hits=hits.merge(e[['h','m','hpos','mpos']],how='left',on=['h','m'],suffixes=('','_chip'))
hits['both_gene_chip']=(hits.hpos_chip+hits.mpos_chip==2).where(hits.hpos_chip.notna())
hits['status']='No supported gain attribution'
hits.sort_values(['both_gene_chip','h'],ascending=[False,True]).to_csv('checks/coincident_evidence.tsv',sep='\t',index=False)
assert len(hits)==254
print('Core and sensitivity readback passed')
