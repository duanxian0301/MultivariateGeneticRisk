import csv, json, math
from pathlib import Path
from collections import defaultdict,Counter
import numpy as np
from scipy.stats import chi2, kendalltau, t, norm
D=Path("PHASE3P_R"); W=D/"work"; Q=W/"queries"; L=Path("PHASE3L")
F=["F1","F2","F3","F4","F5","F6","F7","F8","F10"]
TH=5e-8
def read(p):
    with open(p,encoding="utf-8-sig",newline="") as f:return list(csv.DictReader(f,delimiter="\t"))
def write(p,rr):
    cs=list(dict.fromkeys(k for r in rr for k in r))
    with p.open("w",encoding="utf-8",newline="") as f:
        d=csv.DictWriter(f,fieldnames=cs,delimiter="\t",lineterminator="\n");d.writeheader();d.writerows(rr)
def require(check,description):
    if not check:raise RuntimeError(description)
traits=[r["trait"] for r in read("PHASE3O/PHASE3O_DOWNLOAD_PLAN.tsv") if r["resource_id"]=="PAN_UKB"]
ntraits=len(traits);assert ntraits==25
names=[r["trait"] for r in read(L/"evidence/frozen_traits.tsv")]
jj=np.array([names.index(t) for t in traits])
LM=np.loadtxt(L/"objects/L.tsv")
S=np.loadtxt("PHASE3O/work/S.tsv")
std=LM/np.sqrt(np.diag(S))[:,None]
core={k:set(np.argsort(-np.abs(std[:,int(k[1:])-1]),kind="stable")[:5]) for k in F}
index={k:i for i,k in enumerate(np.load("PHASE3M/work/primary_beta_se_p.npz")["ids"])}
G=np.load("PHASE3M/work/primary_beta_se_p.npz")
GS={f:G[f] for f in F}
MB={k:np.memmap(L/"objects"/"input"/(k+".bin"),mode="r",dtype="<f8",shape=(len(index),3)) for k in traits}
def numeric(r,k):
    try:return float(r[k])
    except (ValueError,KeyError,TypeError):return float("nan")
def safe(x):return float(x) if np.isfinite(x) else ""
def read_group(tag):
    rt={}
    for t0 in traits:
        path=Q/(tag+"_"+t0+".tsv")
        if not path.is_file():raise FileNotFoundError(path)
        for r in read(path):
            d=rt.setdefault(r["SNP"],{})
            require(t0 not in d,"Several queries for a trait/SNP pair")
            d[t0]=r
    require(all(len(r)==25 for r in rt.values()),"Missing trait outputs")
    return rt
def robust(v,w):
    good=np.isfinite(v)&np.isfinite(w)
    a=v[good];b=w[good]
    if len(a)<4 or min(np.std(a),np.std(b))==0:return np.nan,np.nan
    return float(np.corrcoef(a,b)[0,1]),float(kendalltau(a,b).statistic)
def unit(v,w):
    good=np.isfinite(v)&np.isfinite(w)
    a=v[good];b=w[good]
    n=np.linalg.norm(a)*np.linalg.norm(b)
    return float(a@b/n) if n else float("nan")
def base_row(r,tag,t0,s,a,j):
    out=dict(scope=tag,locus_id=r.get("locus_id",""),factor=r.get("factor",""),SNP=s,trait=t0,
         CHR=a["CHR"],BP=a["BP"],build="GRCh37",MATCH="EXACT",
         external_source="Pan-UKB EUR IRNT",external_N=a["N_EUR"],N_scope="TRAIT_MANIFEST",
         REF=a.get("REF",""),ALT=a.get("ALT",""),A1=a["target_A1"],A2=a["target_A2"],
         beta_external_A1=a.get("beta_A1",""),SE_external=a.get("SE_EUR",""),
         P_external=a.get("P_EUR",""),source_neglog10P=a.get("beta_neglog10_P_source",""),
         P_betaSE_QC=a.get("P_check",""),qc_status=a["status"],original_marginal_beta=MB[t0][j,0])
    return out
def pack(vec,s):
    a=np.array([numeric(vec[k],"beta_A1") if vec[k]["status"]=="OK" else np.nan for k in traits])
    se=np.array([numeric(vec[k],"SE_EUR") if vec[k]["status"]=="OK" else np.nan for k in traits])
    orig=np.array([MB[k][index[s],0] for k in traits])
    return a,se,orig
def extract(r,tag,dat,lead_spec="factor_lead_SNP"):
    s=r[lead_spec]; ff=r.get("factor"); j=index[s]; v=dat[s]
    bb,se,ob=pack(v,s)
    axis=int(ff[1:])-1 if ff else None
    if axis is None: pred=ob; weight=np.repeat(1.,25)
    else:
        coef=float(GS[ff][j,0])
        pred=LM[jj,axis]*coef
        weight=np.abs(std[jj,axis])
    z=bb/se; pz=pred/se
    expP,expK=robust(bb,pred)
    obsP,obsK=robust(bb,ob)
    use=np.isfinite(z)&np.isfinite(pz)&(pred!=0)&(bb!=0)
    signs=np.equal((bb[use]>0),(pred[use]>0))
    tot=np.sum(weight[use])
    weighted=float(np.sum(weight[use]*signs)/tot) if tot else np.nan
    same=int(np.count_nonzero(signs))
    valid=np.isfinite(z)&np.isfinite(pz)
    zz=z[valid]; pp=pz[valid]; denom=pp@pp
    residual=float(np.sqrt(np.mean((zz-pp*((zz@pp)/denom))**2))) if denom else np.nan
    dd={}
    nb=493*25 if tag=="PRIMARY_AXIS_CLUMP" else 410*25 if tag=="CANONICAL_CLUMP" else 8*25
    for i,t0 in enumerate(traits):
        raw=v[t0]
        out=base_row(r,tag,t0,s,raw,j)
        ui=float(z[i]); pb=float(pred[i]); core_trait=bool(axis is not None and jj[i] in core[ff])
        ok=(raw["status"]=="OK") and raw.get("P_check")=="1"
        px=numeric(raw,"P_EUR")
        sign_eval=bool(np.isfinite(ui) and bb[i]!=0 and pb!=0)
        expected=bool(sign_eval and pb*bb[i]>0)
        observed=bool(np.isfinite(ui) and ob[i]*bb[i]>0)
        pbonf=min(1,px*nb) if ok else ""
        if not sign_eval: label="NOT_EVALUABLE"
        elif not expected: label="DIRECTION_DISCORDANT"
        elif ok and px<TH:label="GWS_DIRECTION_CONCORDANT"
        elif ok and pbonf<=.05:label="BONFERRONI_DIRECTION_CONCORDANT"
        elif ok and px<.05:label="NOMINAL_DIRECTION_CONCORDANT"
        else:label="DIRECTION_ONLY"
        out.update(expected_factor_beta=pb,loading_weight=float(weight[i]),core_frozen_P84_top5=int(core_trait),
                   source_Z_beta_SE=safe(ui),expected_direction=int(expected) if sign_eval else "",observed_marginal_direction=int(observed) if np.isfinite(ui) else "",
                   frozen_family_size=nb,multiplicity_Bonf=pbonf,
                   directional_GWS=int(label=="GWS_DIRECTION_CONCORDANT"),directional_Bonf=int(ok and pbonf<=.05 and expected),
                   directional_nominal=int(ok and px<.05 and expected),evidence_class=label,phase3L_GWS_P=r.get("factor_lead_P",""),
                   p_exclusion_if_mismatch=int(raw.get("P_check")=="0"))
        dd[t0]=out
    p0=dict(scope=tag,locus_id=r.get("locus_id",""),factor=ff or "",SNP=s,
       CHR=int(v[traits[0]]["CHR"]),BP=int(v[traits[0]]["BP"]),n_comparable_25=int(valid.sum()),
       n_direction_eval=int(use.sum()),direction_equal=same,direction_fraction=same/use.sum() if use.any() else "",
       weighted_direction_fraction=safe(weighted),Pearson_expected_beta=safe(expP),Kendall_expected_beta=safe(expK),
       Pearson_observed_beta=safe(obsP),Kendall_observed_beta=safe(obsK),cosine_external_Z_vs_expected_Z=safe(unit(z,pz)),
       direction_fitted_unweighted_Z_residual_RMS=safe(residual),
       n_GWS_concordant=sum(q["directional_GWS"] for q in dd.values()),
       n_Bonf_concordant=sum(q["directional_Bonf"] for q in dd.values()),
       n_nominal_concordant=sum(q["directional_nominal"] for q in dd.values()),
       n_core_GWS_concordant=sum(q["directional_GWS"] and q["core_frozen_P84_top5"] for q in dd.values()),
       P_inconsistent_source_count=sum(q["p_exclusion_if_mismatch"] for q in dd.values()))
    return list(dd.values()),p0
def ci_mean(rr,metric,alpha):
    good=[r for r in rr if r[metric]!=""]
    if not good:return (float("nan"),)*(3)+ (0,)
    chc=np.array([int(r["CHR"]) for r in good])
    vals=np.array([float(r[metric]) for r in good])
    cs=np.unique(chc); n=len(cs)
    p=float(vals.mean())
    if n<4:return p,np.nan,np.nan,n
    d=np.array([vals[chc!=c].mean() for c in cs])
    e=np.sqrt((n-1)/n*np.sum((d-d.mean())**2))
    z=t.isf(alpha/2,n-1)*e
    return p,p-z,p+z,n
def cov_qc(null):
    input0=read(W/"null_targets.tsv")
    assert len(input0)==2000
    rs=[]; zz=[]
    for r in input0:
        v=null[r["SNP"]]
        z=np.array([numeric(v[k],"beta_A1")/numeric(v[k],"SE_EUR") if v[k]["status"]=="OK" else np.nan for k in traits])
        if np.isfinite(z).all():zz.append(z);rs.append(r)
    Z=np.array(zz); assert Z.shape[1]==25
    train=np.array([r["fold"]=="TRAIN" for r in rs]); strict=np.array([float(r["max_abs_INTERV_25_Z"])<=1.5 for r in rs])
    Zt=Z[train]; Zh=Z[~train]; Zs=Z[train&strict]
    R=np.corrcoef(Zt,rowvar=False)
    V=np.cov(Zt,rowvar=False)
    H=np.corrcoef(Zh,rowvar=False)
    S=np.corrcoef(Zs,rowvar=False)
    r1=np.corrcoef(Zt[::2],rowvar=False);r2=np.corrcoef(Zt[1::2],rowvar=False)
    eig=np.linalg.eigvalsh(V); ve=np.linalg.eigvalsh(R)
    q=np.einsum("ni,ni->n",Zh,np.linalg.solve(V,Zh.T).T)
    ref=np.quantile(q,[.5,.95,.99]); emp=np.mean(q>chi2.isf(.05,25)); emp01=np.mean(q>chi2.isf(.01,25))
    gate=bool(len(rs)>=1800 and len(Zh)>=450 and np.max(abs(r1-r2))<=.16 and eig.min()>=.02
              and eig.max()/eig.min()<=100 and .025<=emp<=.075)
    sb=dict(controls_requested=2000,complete=len(rs),train=len(Zt),heldout=len(Zh),strict_train=len(Zs),
        marginal_Z_variance_min=float(np.diag(V).min()),marginal_Z_variance_max=float(np.diag(V).max()),
        train_max_abs_offdiag=float(np.max(abs(R-np.eye(25)))),train_split_max_corr_delta=float(np.max(abs(r1-r2))),
        train_heldout_max_corr_delta=float(np.max(abs(R-H))),strict_train_max_corr_delta=float(np.max(abs(R-S))),
        covariance_min_eigen=float(eig.min()),covariance_condition=float(eig.max()/eig.min()),correlation_min_eigen=float(ve.min()),
        heldout_nominal_0_05=float(emp),heldout_nominal_0_01=float(emp01),heldout_quantiles=ref.tolist(),
        heldout_expected_chi2_quantiles=chi2.ppf([.5,.95,.99],25).tolist(),external_numerical_QC_gate=gate,
        sampling_covariance_identified=False,joint_inference="WITHHELD_NULL_EFFECT_NOT_VERIFIABLE")
    write(W/"null_Z_correlation.tsv",[dict(trait=tt,**{v:x for v,x in zip(traits,row)}) for tt,row in zip(traits,R)])
    write(W/"null_Z_covariance.tsv",[dict(trait=tt,**{v:x for v,x in zip(traits,row)}) for tt,row in zip(traits,V)])
    write(W/"null_heldout_calibration.tsv",[dict(SNP=x["SNP"],CHR=x["CHR"],diagnostic_Q=v) for x,v in zip([r for r in rs if r["fold"]!="TRAIN"],q)])
    (W/"cov_summary.json").write_text(json.dumps(sb,indent=2),encoding="utf-8")
    base={}
    # The reference orientation uses independent INTERVAL marginal-effect estimates and fixed C loadings.
    for f in F:
        ax=int(f[1:])-1
        n0=np.array([index[r["SNP"]] for r in rs]); gy=GS[f][n0,0]
        Zp=np.sign(gy)[:,None]*np.sign(LM[jj,ax])[None,:]
        nz=(Z!=0)&(Zp!=0)
        weights=np.abs(std[jj,ax])
        con=(Z*Zp>0)&nz
        p=np.sum(con,axis=1)/np.maximum(nz.sum(axis=1),1)
        w=np.sum(con*weights,axis=1)/np.sum(nz*weights,axis=1)
        base[f]=dict(random_2000_null_enriched_n=len(rs),random_direction_fraction=float(np.mean(p)),
                     random_weighted_direction_fraction=float(np.mean(w)),random_weighted_dir_p95=float(np.quantile(w,.95)))
    return sb,base
def main():
    dat=read_group("locus")
    null=read_group("null")
    cov,base=cov_qc(null)
    frozen=read(L/"PHASE3L_410_LOCUS_DETAIL.tsv")
    assert len(frozen)==493
    rows=[]; pat=[]
    for a in frozen:
        z,w=extract(a,"PRIMARY_AXIS_CLUMP",dat)
        rows.extend(z);pat.append(w)
    # Canonical locus leads are an explicitly separate descriptive family.
    by={r["locus_id"]:r for r in frozen}
    canonical=[]
    for loc,a in by.items():
        a0={k:v for k,v in a.items() if k!="factor"}
        z,w=extract(a0,"CANONICAL_CLUMP",dat,"locus_lead_SNP")
        rows.extend(z);canonical.append(w)
    cp=[];crows=[]
    for a in read("PHASE3O/work/frozen_candidate_panel.tsv"):
        b=dict(locus_id=a["locus_id"],factor=a["genetic_factor"],factor_lead_SNP=a["genetic_lead"],factor_lead_P=a["genetic_P"])
        z,w=extract(b,"PRIORITY_CANDIDATE",dat)
        crows.extend(z);cp.append(w)
    write(D/"PHASE3P_R_LOCUS_REPLICATION.tsv",rows)
    write(D/"PHASE3P_R_CANDIDATE_VALIDATION.tsv",crows)
    mult=[r|dict(joint_P="",joint_P_Bonf="",heterogeneity_P="",joint_and_heterogeneity_status=cov["joint_inference"],
        assay="WEIGHTED_DIRECTION_AND_DESCRIPTIVE_PATTERN_ONLY") for r in pat]
    write(D/"PHASE3P_R_MULTITRAIT_TESTS.tsv",mult)
    shared={r["locus_id"] for r in read(L/"PHASE3L_72_SHARED_SIGNALS.tsv")}
    summ=[]
    def count(v,i): return len({r["locus_id"] for r in v if int(r[i])>0})
    allpat=pat+canonical+cp
    table=[dict(row_type="LOCUS_DESCRIPTIVE",**x) for x in allpat]
    for k,rt in [("P84_410_AXIS_ASSOCIATIONS",pat),("CANONICAL_410",canonical),("SHARED_72",[r for r in pat if r["locus_id"] in shared])]+[(f,[r for r in pat if r["factor"]==f]) for f in F]:
        out=dict(group=k,rows=len(rt),unique_clumps=len({r["locus_id"] for r in rt}),GWS_direction_clumps=count(rt,"n_GWS_concordant"),
                 Bonf_direction_clumps=count(rt,"n_Bonf_concordant"),nominal_direction_clumps=count(rt,"n_nominal_concordant"),
                 GWS_core_direction_clumps=count(rt,"n_core_GWS_concordant"),n_loci_with_25=int(sum(r["n_comparable_25"]==25 for r in rt)),
                 n_loci_any_inconsistent_source_P=int(sum(r["P_inconsistent_source_count"]>0 for r in rt)),
                 joint_support="NOT_EVALUABLE")
        for m in ("Pearson_expected_beta","Kendall_expected_beta","Pearson_observed_beta","Kendall_observed_beta",
                  "direction_fraction","weighted_direction_fraction","cosine_external_Z_vs_expected_Z"):
            a,lo,hi,n=ci_mean(rt,m,.05)
            a0,lo0,hi0,n0=ci_mean(rt,m,.05/9)
            out.update({m:k0 for m,k0 in [(m+"_avg",safe(a)),(m+"_chr95_low",safe(lo)),(m+"_chr95_high",safe(hi)),
                (m+"_95_family_low",safe(lo0)),(m+"_95_family_high",safe(hi0)),("chr_blocks",n)]})
        if k in F:out.update(base[k])
        out["expected_pattern_support_familywise"]=int(k in F and isinstance(out["Pearson_expected_beta_95_family_low"],(float,int)) and out["Pearson_expected_beta_95_family_low"]>0)
        table.append(dict(row_type="CHROMOSOME_JACKKNIFE_SUMMARY",**out))
        summ.append(out)
    write(D/"PHASE3P_R_EFFECT_PATTERN.tsv",table)
    write(D/"PHASE3P_R_FACTOR_SUMMARY.tsv",summ)
    (W/"candidate_summary.json").write_text(json.dumps(cp,indent=2),encoding="utf-8")
    print("cov",cov,flush=True)
    print([(r["group"],r["GWS_direction_clumps"],r["Bonf_direction_clumps"],r["expected_pattern_support_familywise"]) for r in summ])
if __name__=="__main__":main()
