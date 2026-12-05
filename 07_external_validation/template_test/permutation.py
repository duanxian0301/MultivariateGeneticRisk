import csv,hashlib,json,math,itertools,os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
from scipy.stats import kendalltau,rankdata
D=Path("PHASE3Q"); W=D/"work"; L=Path("PHASE3L"); P=Path("PHASE3P_R")
F=[f"F{i}" for i in (1,2,3,4,5,6,7,8,10)]
B=10000; SEED=31720261204; ALPHA=.05
METRIC=("Pearson","Kendall","Cosine","WeightedDirection")
def read(p):
    with open(p,encoding="utf-8-sig",newline="") as h:
        return list(csv.DictReader(h,delimiter="\t"))
def emit(p,rs):
    cols=list(dict.fromkeys(k for r in rs for k in r))
    with open(p,"w",encoding="utf-8",newline="") as h:
        w=csv.DictWriter(h,fieldnames=cols,delimiter="\t",lineterminator="\n");w.writeheader();w.writerows(rs)
def sha(p):
    with open(p,"rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def py(v):
    if isinstance(v,np.generic):return v.item()
    return v
ref=read(L/"objects/ref.tsv")
ri={r["SNP"]:i for i,r in enumerate(ref)}
nref=len(ref); assert nref==1124348
name=[r["trait"] for r in read(L/"evidence/frozen_traits.tsv")]
assert len(name)==84
t0=read(P/"work/query_manifest.tsv")
tt=[x["trait"] for x in t0]; assert len(tt)==25==len(set(tt))
tix=[name.index(t) for t in tt]
Lmat=np.loadtxt(L/"objects/L.tsv")
inputs=read(P/"PHASE3P_R_LOCUS_REPLICATION.tsv")
summary={r["group"]:r for r in read(P/"PHASE3P_R_FACTOR_SUMMARY.tsv")}
base=read(L/"PHASE3L_410_LOCUS_DETAIL.tsv")
data=[r for r in inputs if r["scope"]=="PRIMARY_AXIS_CLUMP"]
assert len(data)==493*25 and len(base)==493 and len({r["locus_id"] for r in base})==410
frozen={(r["factor"],r["locus_id"]):r for r in base}
by=defaultdict(dict)
point={}
bad=set()
for r in inputs:
    require_ok=r["qc_status"]=="OK" and r["MATCH"]=="EXACT" and r["build"]=="GRCh37"
    assert require_ok
    s=r["SNP"]; t=r["trait"]; k=ri[s]; v=ref[k]
    assert (r["CHR"],r["BP"],r["A1"],r["A2"])==(v["CHR"],v["BP"],v["A1"],v["A2"])
    assert {r["REF"],r["ALT"]}=={v["A1"],v["A2"]}
    assert np.isclose(float(r["source_Z_beta_SE"]),float(r["beta_external_A1"])/float(r["SE_external"]),rtol=1e-12,atol=1e-14)
    pkey=(s,t)
    idv=tuple(r[c] for c in ("beta_external_A1","SE_external","P_external","P_betaSE_QC","P_inconsistent_source_count") if c in r)
    if pkey in point:assert point[pkey]==idv
    point[pkey]=idv
    if r["P_betaSE_QC"]=="0":bad.add(pkey)
    if r["scope"]!="PRIMARY_AXIS_CLUMP":continue
    k=(r["factor"],r["locus_id"])
    assert r["SNP"]==frozen[k]["factor_lead_SNP"] and t not in by[k]
    by[k][t]=r
assert len(bad)==11 and len(by)==493
maf={}
snps=sorted({r["factor_lead_SNP"] for r in base})
ind=np.array([ri[s] for s in snps],dtype=int)
af=np.zeros(len(snps))
for t in name:
    # Identically harmonized effect-allele frequency stored by Phase 3L.
    x=np.memmap(L/"objects/input"/(t+".bin"),mode="r",dtype="<f8",shape=(nref,3))
    aa=x[ind,2];assert np.all(np.isfinite(aa)) and np.all((aa>=0)&(aa<=1))
    af+=aa/84
maf.update(zip(snps,np.minimum(af,1-af)))
shared={r["locus_id"] for r in read(L/"PHASE3L_72_SHARED_SIGNALS.tsv")}
assert len(shared)==72
def pearson(x,y):
    a=x-x.mean();b=y-y.mean();den=np.linalg.norm(a)*np.linalg.norm(b)
    return float(a@b/den) if den else np.nan
def metrics(beta,se,loading,w):
    a=pearson(beta,loading)
    b=kendalltau(beta,loading,variant="b").statistic
    z=beta/se; u=loading/se
    c=float(z@u/(np.linalg.norm(z)*np.linalg.norm(u)))
    m=(beta!=0)&(loading!=0)
    d=float(np.sum(w[m]*((beta[m]>0)==(loading[m]>0)))/np.sum(w[m]))
    return np.array((a,b,c,d))
def direction_reverse(v):
    x=np.array(v,copy=True)
    x[...,:3]*=-1;x[...,3]=1-x[...,3]
    return x
profiles={}
audit=[]
weights={}
checked=defaultdict(list)
old=read(P/"PHASE3P_R_EFFECT_PATTERN.tsv")
old={(r["factor"],r["locus_id"]):r for r in old if r["row_type"]=="LOCUS_DESCRIPTIVE" and r["scope"]=="PRIMARY_AXIS_CLUMP"}
for k,r in frozen.items():
    f,l=k;s=r["factor_lead_SNP"];bb=float(r["factor_lead_BETA"]); se=float(r["factor_lead_SE"])
    assert bb!=0 and se>0
    q=by[k];assert set(q)==set(tt)
    xx=np.array([float(q[t]["beta_external_A1"]) for t in tt])
    es=np.array([float(q[t]["SE_external"]) for t in tt])
    z=np.array([float(q[t]["source_Z_beta_SE"]) for t in tt])
    a=int(f[1:])-1;u=Lmat[tix,a]
    w=np.array([float(q[t]["loading_weight"]) for t in tt]); wc=np.array([int(q[t]["core_frozen_P84_top5"]) for t in tt],dtype=bool)
    if f in weights:assert np.array_equal(weights[f][0],w) and np.array_equal(weights[f][1],wc)
    else:weights[f]=(w,wc)
    oldval=np.array([float(old[k][m]) for m in ("Pearson_expected_beta","Kendall_expected_beta","cosine_external_Z_vs_expected_Z","weighted_direction_fraction")])
    exp=np.array([float(q[t]["expected_factor_beta"]) for t in tt])
    assert np.allclose(exp,u*bb,rtol=1e-10,atol=1e-15)
    mt=metrics(xx,es,exp,w)
    assert np.max(abs(mt-oldval))<1e-12
    canon=next((x for x in ref[ri[s]:ri[s]+1]),None)
    profiles[k]=dict(locus=l,SNP=s,chr=int(canon["CHR"]),bp=int(canon["BP"]),factor=f,
       beta=xx,se=es,z=z,direction=1 if bb>0 else -1,abs_Z=abs(bb/se),MAF=float(maf[s]),
       clump_size=int(r["clump_total_members"]),n_comp=int(len(xx)),shared=l in shared,flag=any((s,t) in bad for t in tt))
    checked[f].append(mt)
for f in F:
    x=np.stack(checked[f]);r=summary[f]; aa=x.mean(axis=0)
    expect=[float(r[m]) for m in ("Pearson_expected_beta_avg","Kendall_expected_beta_avg","cosine_external_Z_vs_expected_Z_avg","weighted_direction_fraction_avg")]
    assert np.max(abs(aa-expect))<1e-12
    assert int(r["expected_pattern_support_familywise"])==int(float(r["Pearson_expected_beta_95_family_low"])>0)
    d=float(r["random_weighted_dir_p95"])
    audit.append(dict(factor=f,n=len(x),outcome_match_max_abs=float(np.max(abs(aa-expect))),P3R_direction_avg=float(aa[3]),
          P3R_random_single_SNP_p95=d,delta=float(aa[3]-d),higher_than_random_single_SNP_P95=int(aa[3]>d),
          original_jackknife_familywise=r["expected_pattern_support_familywise"]))
assert [r["factor"] for r in audit if r["higher_than_random_single_SNP_P95"]]==["F2"]
emit(W/"existing_stat_AUDIT.tsv",audit)
emit(W/"source_P_QC_exclusions.tsv",[
    dict(SNP=s,trait=t,affected_primary_rows=sum(x["SNP"]==s and x["trait"]==t for x in data),
         primary_factors=";".join(sorted({r["factor"] for r in data if r["SNP"]==s and r["trait"]==t})))
    for s,t in sorted(bad)])
# Reproduce the original *single-SNP* reference p95 from the original vector-valued control cache.
controls=read(P/"work/null_targets.tsv")
assert len(controls)==2000
nv={r["SNP"]:i for i,r in enumerate(controls)}
Z=np.full((len(nv),25),np.nan)
for j,t in enumerate(tt):
    for r in read(P/"work"/"queries"/("null_"+t+".tsv")):
        if r["status"]=="OK":Z[nv[r["SNP"]],j]=float(r["beta_A1"])/float(r["SE_EUR"])
assert np.isfinite(Z).all()
g=np.load("PHASE3M/work/primary_beta_se_p.npz")
assert np.array_equal(g["ids"][np.array([ri[r["SNP"]] for r in controls])],np.array([r["SNP"] for r in controls]))
for f in F:
    ax=int(f[1:])-1; w=weights[f][0]
    j=np.array([ri[r["SNP"]] for r in controls])
    exp=np.sign(g[f][j,0])[:,None]*np.sign(Lmat[tix,ax])[None,:]
    active=(exp!=0)&(Z!=0)
    p=((exp*Z>0)&active)@w / (active@w)
    assert abs(float(np.quantile(p,.95))-float(summary[f]["random_weighted_dir_p95"]))<1e-12
def rank_coords(a):
    cols=np.array([[p["abs_Z"],p["MAF"],math.log1p(p["clump_size"])] for p in a],float)
    assert np.isfinite(cols).all()
    return np.stack([rankdata(x,method="average")/(len(a)+1) for x in cols.T],axis=1)
def strata(a):
    # All analysed profiles are complete. This also safely handles future masks.
    groups=[]
    for count in sorted({r["n_comp"] for r in a}):
        block=np.array([i for i,r in enumerate(a) if r["n_comp"]==count])
        rank=rank_coords(a)
        block=block[np.argsort(rank[block,0],kind="stable")]
        nb=max(1,round(len(block)/24))
        for band in np.array_split(block,nb):
            avail=list(band)
            pieces=max(1,round(len(avail)/6))
            sizes=[len(x) for x in np.array_split(np.array(avail),pieces)]
            for k in sizes:
                coords=rank[avail,:]
                dist=np.sum((coords[:,None,:]-coords[None,:,:])**2*np.array([2.,1.,1.]),axis=2)
                seedpos=int(np.argmin(np.sort(dist,axis=1)[:,:k].sum(axis=1)))
                choices=sorted(range(len(avail)),key=lambda i:(dist[seedpos,i],avail[i]))[:k]
                idx=sorted(avail[i] for i in choices)
                groups.append(np.array(idx))
                chosen=set(idx);avail=[v for v in avail if v not in chosen]
    assert sorted(np.concatenate(groups))==list(range(len(a)))
    return groups
def match_qc(a,groups):
    r=rank_coords(a)
    all_dist=np.abs(r[:,None,:]-r[None,:,:])
    buf=[]; med=[]
    for q in groups:
        if len(q)<2:continue
        d=all_dist[np.ix_(q,q)]
        ix=np.triu_indices(len(q),1)
        buf.extend(d[ix])
        med.append(float(np.max(r[q,0])-np.min(r[q,0])))
    gd=np.mean(buf,axis=0) if buf else np.array([np.nan]*3)
    ud=all_dist[np.triu_indices(len(a),1)].mean(axis=0) if len(a)>1 else np.array([np.nan]*3)
    return gd,ud,max(med,default=np.nan)
def holm(values):
    arr=np.asarray(values,dtype=float)
    n=len(arr); order=np.argsort(arr,kind="stable")
    out=np.empty(n); out[order]=np.minimum(1,np.maximum.accumulate((n-np.arange(n))*arr[order]))
    return out
mode_all=["PRIMARY","A_REMOVE_P_QC_LOCUS_VECTORS","B_CORE_P84_TOP5_ONLY","C_EXCLUDE_SHARED_72","D_TOP5_AVAILABLE_F3_F7"]
R=[]; null=[]; manifest=[]
for mode in mode_all:
    batch=[]
    for fac in F:
        if mode.startswith("D_") and fac not in {"F3","F7"}:continue
        ww,core=weights[fac]; j=int(fac[1:])-1
        use=np.arange(25)
        if mode.startswith("B"):use=np.flatnonzero(core)
        if mode.startswith("D"):use=np.argsort(-ww,kind="stable")[:5]
        use=np.sort(use)
        allp=sorted((r for k,r in profiles.items() if k[0]==fac),key=lambda a:(a["chr"],a["bp"],a["locus"]))
        a=[r for r in allp if not(mode.startswith("A") and r["flag"]) and not(mode.startswith("C") and r["shared"])]
        nr=len(a); c=len({r["chr"] for r in a})
        rr=dict(scenario=mode,factor=fac,n_axis_locus=nr,n_omitted=len(allp)-nr,n_chr=c,trait_count=len(use),
            original_P84_core_covered=int(core.sum()),selected_traits=";".join(tt[i] for i in use),
            selected_as_fraction_of_25_absolute_weights=float(np.sum(ww[use])/np.sum(ww)),
            selected_as_fraction_of_25_squared_weights=float(np.sum(ww[use]**2)/np.sum(ww**2)),
            main_exchangeability_scope="WITHIN_AXIS_DISCOVERY_MATCHED_CLUMPS_CONDITIONAL_ON_SIGNED_ALLELE_CODING",
            LD_score_status="NO_PER_SNP_LDSCORE_IN_ALLOWED_PHASE_OUTPUTS; CLUMP_MEMBER_COUNT_USED_SEPARATELY",
            n_P_inconsistent_locus_vectors_remaining=sum(r["flag"] for r in a))
        # For short core panels only report a descriptive direction.
        if len(use)>0 and nr>0:
            u=Lmat[np.asarray(tix)[use],j]
            d=[]
            for r in a:
                w=ww[use];beta=r["beta"][use]
                v=(beta!=0)&(u!=0)
                if v.any():d.append(float(np.sum(w[v]*((beta[v]*u[v]*r["direction"])>0))/np.sum(w[v])))
            if d:rr["core_or_panel_direction_description"]=float(np.mean(d))
        if len(use)>=4 and nr:
            u0=Lmat[np.asarray(tix)[use],j]
            observed=np.stack([metrics(x["beta"][use],x["se"][use],u0*x["direction"],ww[use]) for x in a])
            for im,metric in enumerate(METRIC):
                mu=float(np.mean(observed[:,im]))
                if np.isfinite(mu):rr[metric+"_observed"]=mu
        if len(use)<4 or nr<10 or c<4:
            rr.update(status="NOT_EVALUABLE",reason="Fewer than 4 predeclared traits, 10 distinct loci, or 4 chromosomes")
            batch.append(rr);continue
        groups=strata(a)
        gg,uu,worst=match_qc(a,groups)
        sign=np.array([r["direction"] for r in a]); combos=1
        for ix0 in groups:
            combos*=math.comb(len(ix0),int(np.sum(sign[ix0]>0)))
        rr.update(n_strata=len(groups),smallest_stratum=min(map(len,groups)),largest_stratum=max(map(len,groups)),
            n_distinct_sign_allocations=str(combos),
            sign_mixed_loci=sum(len(k) for k in groups if len(set(sign[k]))>1),
            matched_absZ_rank_discrepancy=float(gg[0]),unmatched_absZ_rank_discrepancy=float(uu[0]),
            matched_MAF_rank_discrepancy=float(gg[1]),unmatched_MAF_rank_discrepancy=float(uu[1]),
            matched_clump_size_rank_discrepancy=float(gg[2]),unmatched_clump_size_rank_discrepancy=float(uu[2]),
            max_within_stratum_absZ_rank_span=worst)
        for q,k in enumerate(groups):
            for i in k:
                r=a[i]
                manifest.append(dict(scenario=mode,factor=fac,stratum=q+1,locus_id=r["locus"],SNP=r["SNP"],CHR=r["chr"],
                     abs_discovery_Z=r["abs_Z"],MAF=r["MAF"],selected_clump_member_n=r["clump_size"],
                     n_comp=r["n_comp"],source_P_QC_flag=int(r["flag"]),effect_polarity=r["direction"]))
        if min(map(len,groups))<4 or combos<180 or gg[0]>uu[0] or sum(gg<=uu)<2:
            rr.update(status="NOT_EVALUABLE",reason="Insufficient within-stratum sign allocations or no covariate matching gain")
            batch.append(rr);continue
        u=Lmat[np.asarray(tix)[use],j]
        q=np.stack([metrics(r["beta"][use],r["se"][use],u,ww[use]) for r in a])
        if not np.isfinite(q).all():
            rr.update(status="NOT_EVALUABLE",reason="Nonfinite dimension-matched metrics")
            batch.append(rr);continue
        sq=np.where((sign<0)[:,None],direction_reverse(q),q).mean(axis=0)
        seed=np.random.SeedSequence([SEED,mode_all.index(mode),j])
        rng=np.random.default_rng(seed)
        val=np.zeros((B,4))
        fixed=0
        # Uniform independently drawn within-stratum permutations, never split beta/SE/Z.
        for ix0 in groups:
            order=np.argsort(rng.random((B,len(ix0))),axis=1)
            donor=ix0[order]
            fixed+=int(np.sum(donor==ix0[None,:]))
            v=q[donor]
            val+=np.where((sign[ix0]<0)[None,:,None],direction_reverse(v),v).sum(axis=1)/nr
        rr["mean_fixed_pair_fraction_in_null"]=fixed/(B*nr)
        rr["status"]="EVALUABLE_SIGNED_TEMPLATE_ONLY";rr["permutations"]=B
        rr["strict_same_polarity_null_identifiability"]="DEGENERATE_ALL_FOUR_MEANS_UNCHANGED"
        for i,k in enumerate(METRIC):
            y=val[:,i]; obs=float(sq[i])
            a1,a2,a3=np.quantile(y,[.025,.95,.975])
            ng=int(np.sum(y>obs+1e-12));nt=int(np.sum(abs(y-obs)<=1e-12)); pg=(1+ng+nt)/(B+1)
            rr.update({k+"_observed":obs,k+"_null_mean":float(y.mean()),k+"_null_CI_low":float(a1),k+"_null_CI_high":float(a3),
                       k+"_null_p95":float(a2),k+"_obs_minus_null_mean":obs-float(y.mean()),k+"_obs_minus_null_p95":obs-float(a2),
                       k+"_p_empirical_GE":pg,k+"_p_strict_GT_requested":(1+ng)/(B+1),k+"_ties":nt})
        for ii,v in enumerate(val):
            null.append(dict(scenario=mode,factor=fac,draw=ii+1,**{k:float(x) for k,x in zip(METRIC,v)}))
        batch.append(rr)
    p=holm([r.get("Pearson_p_empirical_GE",1.) for r in batch]+([1.]*(9-len(batch))))
    for r,v in zip(batch,p):
        r["Pearson_Holm_9_conservative"]=float(v) if r["status"].startswith("EVALUABLE") else ""
        r["signed_template_support"]=int(v<.05 and r["status"].startswith("EVALUABLE"))
    R.extend(batch)
emit(D/"PHASE3Q_NULL_DISTRIBUTION.tsv",null)
emit(D/"PHASE3Q_FACTOR_RESULTS.tsv",[r for r in R if r["scenario"]=="PRIMARY"])
emit(D/"PHASE3Q_SENSITIVITY.tsv",[r for r in R if r["scenario"]!="PRIMARY"])
emit(W/"matching_strata.tsv",manifest)
(W/"run_metrics.json").write_text(json.dumps(dict(seed=SEED,iterations=B,
    n_records_affected=len(bad),n_unique_flagged_snps=len({s for s,t in bad}),
    n_unique_primary_pairs_affected=len({(r["factor"],r["locus_id"]) for r in data if r["P_betaSE_QC"]=="0"}),
    n_null_draw_rows=len(null),
    scenarios={m:{r["factor"]:[r["status"],r["Pearson_Holm_9_conservative"],r["signed_template_support"]] for r in R if r["scenario"]==m} for m in mode_all}),
    indent=2,default=py),encoding="utf-8")
print([(r["scenario"],r["factor"],r["status"],r.get("Pearson_Holm_9_conservative")) for r in R],flush=True)
