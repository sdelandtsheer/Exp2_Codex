"""Evaluate placement ambiguity on a fixed species tree without forcing absent calls."""
import itertools,functools,gzip,csv,sys
import pandas as pd,numpy as np
from pathlib import Path
import run_exp2 as eng,chain_data as data,validation as v
v.BASE=Path('audit/analysis');O=Path('history')
taxa=['hg38','rheMac10','calJac3','mm10','rn6','cavPor3','canFam3']
# Internal nodes ordered as HR, primates, MR, rodents, Euarchontoglires, root.
edges=[(7,0),(7,1),(8,7),(8,2),(9,3),(9,4),(10,9),(10,5),(11,8),(11,10),(12,11),(12,6)]
names=taxa+['HR','primates','MR','rodents','EU','root']
@functools.lru_cache(None)
def solve(pattern,focus,cost):
    best=999; histories=0; origin=set()
    for internal in itertools.product((0,1),repeat=6):
        x=[{'P':1,'E':0}.get(y) for y in pattern]+list(internal)
        # An unknown terminal can copy its parent at zero cost. Both root states allowed.
        value=sum((cost if x[b] else 1) for a,b in edges if x[b]!=None and x[a]!=x[b])
        if value>best:continue
        if value<best:best=value;histories=0;origin=set()
        histories+=1
        node=focus
        for parent,child in edges:
            if node==child and x[parent]:node=parent
        origin.add(names[node])
    return best,histories,','.join(sorted(origin))
assert solve('PEEEEEE',0,1)[2]=='hg38'
assert solve('P??????',0,1)[2]=='root'
def annotate(sp,x):
    frame=v.get_table(sp+'_outgroup')
    frame=frame.loc[frame.gene.isin(x[sp])].reset_index(drop=True)
    label=eng.BUILD[sp]
    keys={(r.chrom,r.start,r.end,r.name) for r in frame.itertuples()}
    orient={}
    for line in gzip.open(eng.CACHE/(sp+'rmsk'),'rt',encoding='latin1'):
        a=line.split('\t',11); key=(a[5],int(a[6]),int(a[7]),a[10])
        if key in keys:orient[key]=a[9] if key not in orient else '?'
    assert len(orient)==len(keys)
    frame['strand']=[orient[r.chrom,r.start,r.end,r.name] for r in frame.itertuples()]
    frame['source']=label
    for t in taxa:frame[t]='P' if t==label else '?'
    counts=[]
    for t in data.outgroups[label]:
        z=pd.read_csv(O/(sp+'_'+t+'.tsv'),sep='\t').set_index('index')
        assert (z.start==frame.loc[z.index,'start']).all() and (z.gene==frame.loc[z.index,'gene']).all()
        source=frame.loc[z.index,'strand']
        expected=source.where(z.orientation.eq(1),source.map({'+':'-','-':'+'}))
        P=(z.reason=='same_label_check_strand') & (expected==z.target_strand)
        E=z.state=='callable_empty'
        frame.loc[z.index[P],t]='P'
        frame.loc[z.index[E],t]='E'
        counts.append(dict(source=label,target=t,loci=len(frame),reciprocal=len(z),compatible=P.sum(),empty=E.sum(),unknown=len(frame)-P.sum()-E.sum()))
    frame['states']=frame[taxa].agg(''.join,axis=1)
    frame['length']=frame.end-frame.start
    return frame,counts
def main():
    x=v.get_table('opportunities')
    frames=[];checks=[];evidence=[];summary=[]
    for sp in 'hm':
        frame,counts=annotate(sp,x)
        focus=0 if sp=='h' else 3
        checks+=counts
        placements={}
        for pat,n in frame.states.value_counts().items():
            res=[solve(pat,focus,k) for k in (1,2,5)]
            placements[pat]=[q[2] for q in res]
            for k,(b,i,o) in zip((1,2,5),res):
                evidence.append(dict(source=eng.BUILD[sp],pattern=pat,loci=n,gain_cost=k,cost=b,minimizers=i,origin=o))
        for j,cost in enumerate((1,2,5)):frame['gain_'+str(cost)]=frame.states.map({k:a[j] for k,a in placements.items()})
        # A stable mapping scenario is not an independent family-history verification.
        permitted=['hg38','HR','primates'] if sp=='h' else ['mm10','MR','rodents']
        stable=(frame.gain_1==frame.gain_2)&(frame.gain_1==frame.gain_5)&frame.gain_1.isin(permitted)
        destinations=data.outgroups[eng.BUILD[sp]]
        frame['scenario']=stable & frame[destinations].ne('?').all(axis=1)
        frame['polarity']='unresolved'
        for var,values in [('family',frame.name),('length',frame.length//100),('divergence',frame.divergence//50),('activity',frame.active)]:
            for k,i in frame.groupby(values).groups.items():
                a=frame.loc[i]
                summary.append(dict(genome=sp,factor=var,level=k,n=len(a),aligned=(a.outgroup=='aligned_midpoint').sum(),gap=(a.outgroup=='short_gap_candidate').sum(),unresolved=(a.outgroup=='unresolved').sum(),complete=a[destinations].ne('?').all(axis=1).sum(),stable_scenario=a.scenario.sum()))
        for tier,test in [('scenario',frame.scenario),('complete',frame[destinations].ne('?').all(axis=1)),('near',frame[destinations[0]]!='?'),('deep',frame[destinations[:2]].ne('?').all(axis=1))]:
            x[sp+tier]=x[sp].isin(frame.loc[test,'gene'])
        frames.append(frame)
    allrows=pd.concat(frames,ignore_index=True)
    allrows.to_csv(O/'ancestry_states.tsv',sep='\t',index=False)
    for n,r in [('branch_support',evidence),('attrition',summary),('comparisons',checks)]:eng.table(O/(n+'.tsv'),r)
    tiers=[dict(tier=k,h=x['h'+k].sum(),m=x['m'+k].sum(),both=(x['h'+k]&x['m'+k]).sum()) for k in ['near','deep','complete','scenario']]
    eng.table(O/'tiers.tsv',tiers)
    print(checks,tiers)
    print(allrows.groupby(['source','outgroup']).size())
if __name__=='__main__':main()
