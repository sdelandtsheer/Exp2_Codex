"""Verify fixed supports before opening peaks. Score and resample within support."""
from rematch import *
import re
import validation as v

COHORTS = {
    "wide":"en", "common":"enf", "same_side":"en", "old_mask":"eo","old_caliper":"eo"
}
ARMS = {"e":"ERV","n":"near","f":"far","o":"original"}
POINT = {"e":"mid","n":"n","f":"f","o":"old"}

def save(rows,name):
    pd.DataFrame(rows).to_csv(OUT/(name+".tsv"),sep="\t",index=False)

def select(x,cohort):
    if cohort=="common":
        return x.f>=0
    if cohort=="wide":
        return x.n>=0
    if cohort=="same_side":
        return (x.n>=0)&((x.mid>x.tss)==(x.n>x.tss))
    return x[cohort]

def balance(x,cohort,s,arm,diag,geom):
    p = x[POINT[arm]]
    name = ARMS[arm]
    for unit,z in (("position",x),("gene",x.groupby("gene").mean(numeric_only=True))):
        for k,scale in (("gc",201),("map",201),("d",1)):
            a,b = z["e"+k]/scale,z[arm+k]/scale
            sd = ((a.var()+b.var())/2)**.5
            delta = a-b
            smd = delta.mean()/sd if sd else 0. if a.mean()==b.mean() else np.nan
            diag.append(dict(cohort=cohort,species=s,arm=name,unit=unit,covariate=k,count=len(z),
                         erv=a.mean(),control=b.mean(),smd=smd,flag=not abs(smd)<.1,
                         abs_median=delta.abs().median(),abs_max=delta.abs().max()))
    same = (x.mid>x.tss)==(p>x.tss)
    if name=="far":
        check(not same.any(),"same side violates distance caliper")
    for label,idx in (("all",np.ones(len(x),bool)),("same",same),("opposite",~same)):
        d = abs(p[idx]-x.mid[idx])
        a,b = x.ed[idx],x[arm+"d"][idx]
        geom.append(dict(cohort=cohort,species=s,arm=name,side=label,n=len(d),fraction=len(d)/len(x),
                         genes=x.gene[idx].nunique(),min_sep=d.min(),p25_sep=d.quantile(.25),
                         median_sep=d.median(),p75_sep=d.quantile(.75),max_sep=d.max(),
                         median_erv_tss=a.median(),median_control_tss=b.median(),
                         median_abs_delta=abs(a-b).median(),max_abs_delta=abs(a-b).max()))

def layout(tables,source):
    stats,flow,diag,geometry = [],[],[],[]
    for s,x in tables.items():
        stages = {
            "all":np.ones(len(x),bool),"erv_mask":x.eligible,"near_geometry":x.n_geometry>0,
            "near_mask":x.n_mask>0,"near_caliper":x.n_candidates>0,"near_retained":x.n>=0,
            "far_geometry":x.f_geometry>0,"far_mask":x.f_mask>0,"far_caliper":x.f_candidates>0,
            "both_have_options":(x.n_candidates>0)&(x.f_candidates>0),"both_retained":x.f>=0,
            "original":x.old>=0,"original_mask":x.old_mask,"original_caliper":x.old_caliper
        }
        for name,keep in stages.items():
            stats.append(dict(species=s,stage=name,sites=int(keep.sum()),genes=x.gene[keep].nunique()))
        check(len(x)==source[s+"n"].sum(),"input sites")
        check(not x.loc[x.n>=0,["chrom","n"]].duplicated().any(),"duplicated near")
        both = pd.concat([x.loc[x[a]>=0,["chrom",a]].rename(columns={a:"p"}) for a in "nf"])
        check(not both.duplicated().any(),"reused controls")
    design = {}
    for cohort,arms in COHORTS.items():
        f = source.copy()
        sets = {}
        desc = dict(cohort=cohort,primary=len(f))
        for s,x in tables.items():
            sets[s] = x[select(x,cohort)].copy()
            desc[s+"_sites"] = len(sets[s])
            desc[s+"_genes"] = sets[s].gene.nunique()
            f = f[f[s].isin(sets[s].gene)]
        f = f.reset_index(drop=True)
        for s in "hm":
            z = sets[s]
            z = z[z.gene.isin(f[s])]
            desc[s+"_sites_retained"] = len(z)
            for arm in arms[1:]:
                balance(z,cohort,s,arm,diag,geometry)
            sizes = z.groupby("gene").size()
            n = f[s].map(sizes)
            check(n.ge(1).all(),"empty opportunity")
            f[s+"_sites"] = n
            f[s+"_op"] = np.where(n==1,0,np.where(n<=4,1,2))
            f[s+"_expr"] = (f[s+"expr"]>-1).astype(int)
            f[s+"_activity"] = (f[s+"bg"]>0).astype(int)
        f["component"] = v.clusters(f)
        desc["pairs"] = len(f)
        desc["retention"] = len(f)/len(source)
        desc["components"] = f.component.nunique()
        desc["largest"] = f.component.value_counts().max()
        flow.append(desc)
        design[cohort] = f
    save(stats,"site_flow")
    save(flow,"flow")
    save(diag,"balance")
    save(geometry,"geometry")
    print(pd.DataFrame(flow).to_string(index=False),flush=True)
    b = pd.DataFrame(diag)
    print("Maximum absolute SMD",b.groupby(["cohort","unit"]).smd.apply(lambda z:z.abs().max()),flush=True)
    return design

def mark_sites(s,x,meta):
    """Call all arms after saving the covariate-only balance audit."""
    led = json.loads((PRIMARY/"sources.json").read_text())
    indices = {}
    for mark in engine.MARKS:
        path = CACHE/(s+mark)
        sha = digest(path)
        check(sha==led[s+mark]["sha256"],"peak checksum")
        meta["peaks"][s+mark] = sha
        peaks = defaultdict(list)
        with gzip.open(path,"rt") as source:
            for line in source:
                if not line.strip() or line.startswith(("track","browser","#")):
                    continue
                c,left,right,*tail = line.split()
                if not re.fullmatch("chr[1-9][0-9]?",c):
                    continue
                a,b = int(left),int(right)
                lo,hi = a,b
                if mark=="H3K27ac":
                    match = re.fullmatch(re.escape(c)+r":(\d+)-(\d+)",tail[2])
                    check(match is not None,"SEACR format")
                    lo,hi = map(int,match.groups())
                    check(a<=lo<hi<=b,"maximum span out of bounds")
                peaks[c].append((a,b,lo,hi))
        indices[mark] = {}
        for c,values in peaks.items():
            l,r,lo,hi = np.array(sorted(values)).T
            if mark=="H3K27ac":
                check(np.all(r[:-1]<=l[1:]),"ambiguous ac interval")
            indices[mark][c] = l,np.maximum.accumulate(r),lo,hi
    cols = {a+suffix:np.full(len(x),-1,dtype=np.int64) for a in POINT for suffix in ("_b","_l","_peak")}
    for c,ii in x.groupby("chrom").indices.items():
        for arm,key in POINT.items():
            p = x[key].to_numpy()[ii]
            good = p>=0
            active = good.copy()
            for mark in engine.MARKS:
                left,right,lo,hi = indices[mark][c]
                j = np.searchsorted(left,p,side="right")-1
                inside = (j>=0)&(p<right[j])
                active &= ~inside if mark=="H3K4me3" else inside
                if mark=="H3K27ac":
                    local = inside&((hi[j]-lo[j])<=250)&(np.maximum(lo[j]-p,p-hi[j]+1)<=500)
                    cols[arm+"_peak"][ii[inside]] = j[inside]
            cols[arm+"_b"][ii[good]] = active[good]
            cols[arm+"_l"][ii[good]] = (local&active)[good]
    for key,vals in cols.items():
        x[key] = vals
    old = pd.read_csv(PRIMARY/(s+"_matches.tsv"),sep="\t")
    rerun = x[x.old>=0].merge(old,left_on=["gene","chrom","old"],right_on=["gene","chrom","control"],
                                how="left",validate="one_to_one")
    check((rerun.e_b==rerun.erv_active).all() and (rerun.o_b==rerun.control_active).all(),"old label check")
    check((x.e_l<=x.e_b).all(),"localized definition")
    x[["source_line","chrom","gene",*cols]].to_csv(OUT/(s+"_marks.tsv.gz"),**FMT)

def paired_frame(frame,cohort,tables,sharing):
    arms = COHORTS[cohort]
    for s,x in tables.items():
        z = x[select(x,cohort)&x.gene.isin(frame[s])]
        for arm in arms[1:]:
            a = (z.e_b==1)&(z[arm+"_b"]==1)
            shared = a&(z.e_peak==z[arm+"_peak"])
            sharing.append(dict(cohort=cohort,species=s,arm=ARMS[arm],sites=len(z),joint_broad=a.sum(),
                                same_ac_peak=shared.sum(),erv_broad=z.e_b.sum(),control_broad=z[arm+"_b"].sum(),
                                erv_local=z.e_l.sum(),control_local=z[arm+"_l"].sum()))
        fields = [a+"_"+end for a in arms for end in "bl"]
        check(z[fields].isin([0,1]).all().all(),"missing calls")
        frame = frame.join(z.groupby("gene")[fields].max().add_prefix(s+"_"),on=s,validate="one_to_one")
    return frame

def codes(f,adjust):
    parts = {"full":["op","expr","activity"],"omit_bg":["op","expr"],"opportunity":["op"]}[adjust]
    return np.unique(f[[s+"_"+p for s in "hm" for p in parts]].to_numpy(),axis=0,return_inverse=True)[1]

def features(data,code,arms,mode):
    result = []
    for arm in arms:
        key = "_"+arm+"_"+mode
        h,m = [data[s+key].to_numpy().astype(bool) for s in "hm"]
        result.append((np.flatnonzero(h),np.flatnonzero(m),np.flatnonzero(h&m),code[h],code[m]))
    return result

def statistic(weights,code,terms):
    total = weights.sum()
    den = np.bincount(code,weights)
    out = []
    for h,m,j,hc,mc in terms:
        a = np.bincount(hc,weights[h],minlength=len(den))
        b = np.bincount(mc,weights[m],minlength=len(den))
        out.append(1000*(weights[j].sum()-(a*b/np.maximum(den,1)).sum())/total)
    return out

def bootstrap(f,name,estimates,counts):
    arms = COHORTS[name]
    cluster = f.component.to_numpy()
    nc = int(cluster.max()+1)
    check(nc>1,"not enough clusters")
    rng = np.random.default_rng(SPECS["seed"])
    draws = SPECS["replicates"]
    k = len(arms)
    ones = np.ones(len(f))
    models = {}
    for scheme in ("full","omit_bg","opportunity"):
        code = codes(f,scheme)
        f[scheme] = code
        terms = features(f,code,arms,"b")
        if scheme=="full":
            terms += features(f,code,arms,"l")
        point = np.array(statistic(ones,code,terms))
        for i,(h,m,j,hc,mc) in enumerate(terms):
            exp = (np.bincount(hc,minlength=code.max()+1)*np.bincount(mc,minlength=code.max()+1)/np.bincount(code)).sum()
            check(abs(1000*(len(j)-exp)/len(f)-point[i])<1e-8,"expectation")
            counts.append(dict(cohort=name,adjustment=scheme,endpoint="broad" if i<k else "localized",
                               arm=ARMS[arms[i%k]],N=len(f),H=len(h),M=len(m),joint=len(j),expected=exp))
        models[scheme] = (code,terms,point,np.empty((draws,len(terms))))
    f.to_csv(OUT/(name+"_pairs.tsv.gz"),**FMT)
    for i in range(draws):
        w = np.bincount(rng.integers(nc,size=nc),minlength=nc)[cluster].astype(float)
        for scheme,(code,terms,point,draw) in models.items():
            draw[i] = statistic(w,code,terms)
    saved = {}
    def report(scheme,endpoint,label,values):
        lower,upper = np.quantile(values[1:],[.025,.975])
        estimates.append(dict(cohort=name,adjustment=scheme,endpoint=endpoint,metric=label,N=len(f),
                              estimate=values[0],lower=lower,upper=upper))
        saved["_".join((scheme,endpoint,label))] = values[1:]
    for scheme,(code,terms,point,draw) in models.items():
        values = np.vstack((point,draw)).T
        for label,offset in ([("broad",0),("localized",k)] if scheme=="full" else [("broad",0)]):
            for i,arm in enumerate(arms):
                report(scheme,label,"R_"+ARMS[arm],values[offset+i])
                if i:
                    d = values[offset]-values[offset+i]
                    report(scheme,label,"D_"+ARMS[arm],d)
                    if offset:
                        report(scheme,"localized_minus_broad","D_"+ARMS[arm],d-values[0]+values[i])
                    if scheme!="full":
                        report(scheme,"broad_minus_full","D_"+ARMS[arm],d-saved["full_broad_D_"+ARMS[arm]+"_all"])
                    elif offset==0:
                        saved["full_broad_D_"+ARMS[arm]+"_all"] = d
            if k==3:
                report(scheme,label,"D_far_minus_D_near",values[offset+1]-values[offset+2])
    np.savez_compressed(OUT/(name+"_draws.npz"),**{k:v for k,v in saved.items() if not k.endswith("_all")})
    print("Completed",name,engine.stamp(),flush=True)

def fixtures():
    code = np.array([0,0,0,1,1,1])
    y = pd.DataFrame(dict(h_e_b=[0,1,1,1,0,1],m_e_b=[1,0,1,0,1,1],
                          h_n_b=[1,0,1,0,0,0],m_n_b=[0,1,0,0,1,1]))
    for w in (np.ones(6),np.array([2.,0,1,0,0,0])):
        z = np.array(statistic(w,code,features(y,code,"en","b")))
        ref = v.matched_residuals(y.to_numpy(dtype=float).T,code,w)
        check(np.allclose(z,ref[:2]) and np.isclose(z[0]-z[1],ref[2]),"weighted fixture")
    f = pd.DataFrame(dict(hchr=["a"]*4,mchr=["a"]*4,htss=[1,2,300000,500000],mtss=[1,200000,201000,500000]))
    check(v.clusters(f).tolist()==[0,0,0,1],"transitive components")
    print("Scoring fixtures passed",flush=True)

def main():
    fixtures()
    if sys.argv[1:]==["--test"]:
        return
    meta = dict(started=engine.stamp(),script=digest(Path(__file__)),rules=digest(OUT/"freeze.json"),
                peaks={},attachments={},environment=dict(python=sys.version,pandas=pd.__version__,numpy=np.__version__))
    tables = {}
    for sp in "hm":
        details = json.loads((OUT/(sp+"_design.json")).read_text())
        path = OUT/(sp+"_design.tsv.gz")
        check(details["freeze"]==meta["rules"] and details["output"]==digest(path),"design changed")
        check(details["script"]==digest(OUT/"rematch.py"),"matching code changed")
        for key in ("opportunities",sp+"_matches"):
            check(details["inputs"][key]==digest(PRIMARY/(key+".tsv")),"source changed")
        tables[sp] = pd.read_csv(path,sep="\t")
        meta["attachments"][sp] = details["output"]
    source = pd.read_csv(PRIMARY/"opportunities.tsv",sep="\t",
                         usecols=[s+k for s in "hm" for k in ("","chr","tss","expr","bg","n")])
    frames = layout(tables,source)
    meta["pre_score"] = engine.stamp()
    meta["balance_hash"] = digest(OUT/"balance.tsv")
    engine.dump(OUT/"scoring.json",meta)
    for sp in "hm":
        mark_sites(sp,tables[sp],meta)
    estimates,counts,sharing = [],[],[]
    for name,f in frames.items():
        df = paired_frame(f,name,tables,sharing)
        bootstrap(df,name,estimates,counts)
        save(estimates,"estimates")
        save(counts,"counts")
        save(sharing,"sharing")
    meta.update(completed=engine.stamp(),status="complete",seed=SPECS["seed"],draws=SPECS["replicates"])
    engine.dump(OUT/"scoring.json",meta)

if __name__=="__main__":
    main()
