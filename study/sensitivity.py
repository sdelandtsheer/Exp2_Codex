"""Paired sensitivity to masks, farther controls and cross-fitted nuisance models."""
from matching import *
from sklearn.model_selection import GroupKFold,GridSearchCV
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
def read(n):return pd.read_csv(O/(n+'.tsv'),sep='\t')
def grouping(d,span):
    z=d.copy()
    # Double the linkage radius for 100 kb annuli.
    for s in 'hm':z[s+'tss']=z[s+'tss']*100000/span
    return v.clusters(z)
def score(df,ctrl,scheme,band):
    a=df[['h_e','m_e','h_'+ctrl,'m_'+ctrl]].to_numpy(dtype=float).T
    op=[s+'_op' for s in 'hm'];exp=[s+'_on' for s in 'hm']
    adjustment={'original':op+exp+['h_bg','m_bg'],'omit_bg':op+exp,'opportunity':op,'annulus':op+exp+['h_ann','m_ann']}
    st=df.groupby(adjustment[scheme]).ngroup().to_numpy()
    label=grouping(df,band)
    nc=label.max()+1
    stat=lambda w:v.matched_residuals(a,st,w)
    e,c,d,u=stat(np.ones(len(df)))
    rng=np.random.default_rng(20261216)
    boots=[stat(np.bincount(rng.integers(nc,size=nc),minlength=nc)[label].astype(float))[2] for _ in range(2000)]
    lo,hi=np.quantile(boots,[.025,.975])
    return dict(control=ctrl,scheme=scheme,pairs=len(df),joint_e=int((a[0]*a[1]).sum()),joint_c=int((a[2]*a[3]).sum()),erv=e,comparison=c,direct=d,lo=lo,hi=hi,components=nc,largest=max(np.bincount(label)))
def rich(df):
    # All transformations and regularization selection occur inside training folds.
    group=grouping(df,200000)
    calibration=[];fits=[]
    for s in 'hm':
        for arm in ['e','c']:
            features=['n','div','length','density','bases','perMb',arm+'d',arm+'gc',arm+'map']
            X=df[[s+'_'+k for k in features]+[s+'expr',s+'bg']].to_numpy(dtype=float)
            y=df[s+'_'+arm].to_numpy()
            predictions=np.zeros(len(y))
            for j,(a,b) in enumerate(GroupKFold(5).split(X,y,group)):
                assert not set(group[a])&set(group[b])
                model=make_pipeline(StandardScaler(),LogisticRegression(max_iter=1000))
                search=GridSearchCV(model,{'logisticregression__C':[.01,.1,1,10]},cv=GroupKFold(3),scoring='neg_log_loss',n_jobs=1)
                search.fit(X[a],y[a],groups=group[a])
                predictions[b]=search.predict_proba(X[b])[:,1]
                fits.append(dict(species=s,arm=arm,fold=j,C=search.best_params_['logisticregression__C'],n=len(b)))
                df.loc[b,'fold']=j
            df[s+arm+'res']=y-predictions
            for k in [s+'chr',s+'_op']:
                for key,ix in df.groupby(k).indices.items():
                    calibration.append(dict(species=s,arm=arm,variable=k,level=key,n=len(ix),predicted=predictions[ix].mean(),observed=y[ix].mean(),brier=((y[ix]-predictions[ix])**2).mean()))
    write(pd.DataFrame(calibration),'performance');write(pd.DataFrame(fits),'penalties')
    write(df,'modeled_pairs')
    return [1000*(df['h'+k+'res']*df['m'+k+'res']).mean() for k in 'ec']
def main():
    stats=[];balance=[]
    for mode in ['masked','far','te']:
        df=v.get_table('opportunities')
        parts={}
        for s in 'hm':
            x=read(s+'_points')
            if mode!='masked':x=x[x[mode].notna()].copy()
            parts[s]=x
            cols=['e','c']+([] if mode=='masked' else [mode])
            agg={k:'max' for k in cols}
            agg.update({k:'mean' for k in ['cd','ed','egc','cgc','emap','cmap','div','length']})
            t=x.groupby('gene').agg(agg)
            t['n']=x.groupby('gene').size()
            t=t.join(read(s+'_background').set_index('gene')).dropna(subset=['perMb'])
            t['op']=np.select([t.n==1,t.n<=4],[0,1],2)
            t['ann']=t.perMb.gt(0).astype(int)
            df=df.join(t.add_prefix(s+'_'),on=s,how='inner')
            df[s+'_on']=(df[s+'expr']>-1).astype(int)
            df[s+'_bg']=(df[s+'bg']>0).astype(int)
        df=df.reset_index(drop=True)
        for s in 'hm':
            x=parts[s][parts[s].gene.isin(df[s])]
            for ctrl in ['c']+([] if mode=='masked' else [mode]):
                for k in ['d','map','gc']+(['length'] if ctrl=='te' else []):
                    one=x['e'+k if k!='length' else k];two=x[ctrl+k]
                    sd=np.sqrt((one.var()+two.var())/2)
                    balance.append(dict(subset=mode,species=s,arm=ctrl,covariate=k,n=len(x),erv=one.mean(),control=two.mean(),smd=(one.mean()-two.mean())/sd if sd else np.nan))
        for ctrl in ['c']+([] if mode=='masked' else [mode]):
            for scheme in (['original','omit_bg','opportunity','annulus'] if mode=='masked' else ['original']):
                stats.append(dict(subset=mode,**score(df,ctrl,scheme,200000 if mode=='masked' else 100000)))
        write(df,mode+'_pairs')
        if mode=='masked':
            e,c=rich(df)
            eng.dump(O/'crossfit.json',dict(erv=e,control=c,difference=e-c,pairs=len(df)))
        write(pd.DataFrame(stats),'contrasts')
        write(pd.DataFrame(balance),'balance')
    print(pd.DataFrame(stats).to_string(index=False))
if __name__=='__main__':main()
