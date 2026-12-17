"""Independent table checks and supplementary two-peak sharing counts."""
from score import *
from math import isclose

def test_controls(sp):
    design = pd.read_csv(OUT/(sp+"_design.tsv.gz"),sep="\t")
    calls = pd.read_csv(OUT/(sp+"_marks.tsv.gz"),sep="\t")
    d = design.merge(calls,on=["gene","chrom","source_line"],validate="one_to_one")
    # Compare overlapping historical control records to the study's earlier GC
    # and Umap extraction, which used a separate matching implementation.
    old = pd.read_csv(BASE/"matched"/(sp+"_points.tsv"),sep="\t",
                      usecols=["gene","mid","near","egc","cgc","emap","cmap"])
    p = d[d.old_mask].merge(old,left_on=["gene","mid","old"],right_on=["gene","mid","near"],
                            validate="one_to_one",suffixes=("","_prev"))
    check(len(p)==len(old)==(d.old_mask&d.gene.isin(old.gene)).sum(),"old positions")
    for new,prior in (("egc","egc_prev"),("ogc","cgc"),("emap","emap_prev"),("omap","cmap")):
        check(np.max(abs(p[new]/201-p[prior]))<1e-10,"old covariates")
    sizes = {c:int(n) for c,n in (ln.split() for ln in (CACHE/(sp+"sizes")).read_text().splitlines())
             if c.startswith("chr") and c[3:].isdigit()}
    idx = [engine.read_peaks(CACHE/(sp+mark),sizes)[0] for mark in engine.MARKS]
    # Given lower point u and upper point v, max right endpoint over starts <= u
    # must exceed v for one called interval to cover both points.
    for arm in "nfo":
        d[arm+"_dual"] = False
        for c,ii in d.groupby("chrom").indices.items():
            pos = d[POINT[arm]].to_numpy()[ii]
            mid = d.mid.to_numpy()[ii]
            same = (pos>=0)
            for mark in idx[:2]:
                starts,ends = [np.asarray(x) for x in mark[c]]
                j = np.searchsorted(starts,np.minimum(pos,mid),side="right")-1
                same &= (j>=0)&(np.maximum(pos,mid)<ends[j])
            d.loc[ii,arm+"_dual"] = same
    for c,ii in d.groupby("chrom").indices.items():
        for arm,key in POINT.items():
            p = d[key].to_numpy()[ii]
            result = np.fromiter((int(engine.contains(idx[0][c],t) and engine.contains(idx[1][c],t)
                                    and not engine.contains(idx[2][c],t)) if t>=0 else -1
                                  for t in p.tolist()),dtype=int)
            check(np.array_equal(result,d[arm+"_b"].to_numpy()[ii]),"point calls")
    return d

def main():
    verified = {sp:test_controls(sp) for sp in "hm"}
    checks,sharing = [],[]
    estimates = pd.read_csv(OUT/"estimates.tsv",sep="\t")
    for name,arms in COHORTS.items():
        f = pd.read_csv(OUT/(name+"_pairs.tsv.gz"),sep="\t")
        for sp,d in verified.items():
            sub = d[select(d,name)&d.gene.isin(f[sp])]
            check(np.array_equal(f[sp+"_sites"],f[sp].map(sub.groupby("gene").size())),"site counts")
            for arm in arms:
                for ep in "bl":
                    key = arm+"_"+ep
                    check(np.array_equal(f[sp+"_"+key],f[sp].map(sub.groupby("gene")[key].max())),"gene call")
                if arm!="e":
                    both = (sub.e_b==1)&(sub[arm+"_b"]==1)
                    sharing.append(dict(cohort=name,species=sp,arm=ARMS[arm],sites=len(sub),
                                   joint_broad=int(both.sum()),same_ac_and_me1=int((both&sub[arm+"_dual"]).sum())))
        data = np.load(OUT/(name+"_draws.npz"))
        for r in estimates[estimates.cohort==name].itertuples():
            draw = data[r.adjustment+"_"+r.endpoint+"_"+r.metric]
            check(len(draw)==10000,"draw count")
            check(np.allclose(np.quantile(draw,[.025,.975]),[r.lower,r.upper],atol=1e-10,rtol=0),"quantiles")
        lab = f.component.to_numpy()
        nc = lab.max()+1
        rng = np.random.default_rng(SPECS["seed"])
        for index in range(-1,4):
            w = np.ones(len(f)) if index<0 else np.bincount(rng.integers(nc,size=nc),minlength=nc)[lab].astype(float)
            for arm in arms[1:]:
                for ep,endpoint in (("b","broad"),("l","localized")):
                    for scheme in (("full","omit_bg","opportunity") if ep=="b" else ("full",)):
                        X = f[[s+"_"+a+"_"+ep for a in ("e",arm) for s in "hm"]].to_numpy(dtype=float).T
                        ref = v.matched_residuals(X,f[scheme].to_numpy(),w)
                        for j,target in enumerate(("R_ERV","R_"+ARMS[arm],"D_"+ARMS[arm])):
                            if index<0:
                                row = estimates[(estimates.cohort==name)&(estimates.adjustment==scheme)&
                                    (estimates.endpoint==endpoint)&(estimates.metric==target)]
                                value = row.estimate.item()
                            else:
                                value = data[scheme+"_"+endpoint+"_"+target][index]
                            check(isclose(ref[j],value,abs_tol=1e-9),"independent reconstruction")
        if name=="common":
            for endpoint in ("full_broad_","full_localized_","omit_bg_broad_","opportunity_broad_"):
                check(np.allclose(data[endpoint+"D_far_minus_D_near"],
                    data[endpoint+"D_far"]-data[endpoint+"D_near"],atol=1e-9,rtol=0),"paired differences")
        checks.append(dict(cohort=name,sites_to_genes="passed",point_estimates="passed",
                      replayed_draws=4,percentiles="passed",draws=10000))
    save(checks,"checks")
    save(sharing,"dual_sharing")
    print("All checks passed.")
    print(pd.DataFrame(sharing).to_string(index=False))

if __name__=="__main__":
    main()
