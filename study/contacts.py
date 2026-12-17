"""Cross-tabulate called loop endpoints. Retain only distinct, equal-distance bins."""
import pandas as pd
from pathlib import Path
import run_exp2 as engine
D=Path('matched')
t=pd.read_csv('new_review/stem_loops.tsv',sep='\t')
sites=pd.read_csv(D/'h_points.tsv',sep='\t')
df=sites.merge(pd.read_csv(D/'masked_pairs.tsv',sep='\t')[['h','htss']],left_on='gene',right_on='h')
out=[]
for width in [5000,10000]:
    loops=set()
    for r in t.itertuples():
        if r.width1==r.width2==width and str(r.chr1)==str(r.chr2):
            assert r.start1%width==r.start2%width==0
            loops.add(('chr'+str(r.chr1),min(r.start1,r.start2)//width,max(r.start1,r.start2)//width))
    for label in ['near','farpos','tepos']:
        x=df[df[label].notna()].copy()
        p=x.htss//width;a=x.mid//width;b=x[label].astype(int)//width
        # Both endpoints distinct from promoter. Record identical candidate bins separately.
        keep=(p!=a)&(p!=b)&((p-a).abs()==(p-b).abs())
        same=int((keep&(a==b)).sum())
        def linked(j):return [int((c,min(k,l),max(k,l)) in loops) for c,k,l in zip(x.chrom,p,j)]
        x['A']=linked(a);x['B']=linked(b)
        for group,mask in [('resolvable',keep&(a!=b)),('all_distinct', (p!=a)&(p!=b)&(a!=b)&((x.ed-x['cd' if label=='near' else label[:-3]+'d']).abs()<=5000))]:
            y=x[mask]
            for arm,u in [('eligible',y),('marked_ERV',y[y.e==1])]:
                out.append(dict(width=width,control=label,filter=group,opportunities=arm,source=len(x),same_bin=same,n=len(u),genes=u.gene.nunique(),ERV_links=u.A.sum(),control_links=u.B.sum(),joint_links=(u.A*u.B).sum(),distinct_E_genes=u.loc[u.A==1,'gene'].nunique(),distinct_C_genes=u.loc[u.B==1,'gene'].nunique()))
engine.table(D/'loops.tsv',out)
print(pd.DataFrame(out).query("opportunities=='eligible'").to_string(index=False))
