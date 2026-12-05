from collections import defaultdict
from pathlib import Path
import os,sys,json,math
import numpy as np
from scipy.special import log_ndtr
from c5_extract import read,write
out=Path.cwd(); root=out.parent
source=root/"C4_C5_RESCUE_RELAXED_GATE"
sys.path.insert(0,str(source/"AUDIT"));os.chdir(source)
from pan_ld import needed,stock,group,pairs,match
zz=np.load("LOCAL_CACHE/eur_genotypes.npz")
geno=dict(zip(zz["ids"],zz["geno"]))
target={(r["trait"],r["SNP"]):r for r in read("AUDIT/PAN_TARGET_OUTCOMES.tsv") if r["status"]=="OK" and r["P_check"]=="1"}
mask=defaultdict(list)
for r in read("AUDIT/C4_MASKS.tsv"):mask[r["axis"],r["trait"],r["definition"],r["score"]].append(r["SNP"])
cover={(r["axis"],r["trait"],r["definition"],r["score"]):r for r in read("C4_COVERAGE.tsv")}
cand={x["SNP"]:x for v in group.values() for x in v}
src={(r["axis"],r["trait"],r["definition"],r["contrast"],r["reference"]):r for r in read("C4_SCORE_COMPARISON.tsv")}
stable=list(read("AUDIT/ROBUST_CONTRASTS.tsv"))
assert len(stable)==13
loadings={(f'F{r["factor"]}',r["trait_id"]):float(r["pattern"]) for r in read(root/"PHASE3J/PHASE3J_FACTOR_LOADINGS.tsv") if r["model"]=="C" and r["dataset"]=="full_nearPD"}
bits={}
labels={"A":"A_published","B":"B_genetic","C":"C_shared","D":"D_additional","E":"E_single"}
contrasts={"B_minus_A":("B","A"),"CD_minus_C":("C","D"),"D_given_C":("C","D"),"B_minus_E":("B","E"),"CD_minus_E":("C","D","E")}
def covariance(ids,ref):
    if ref=="EUR489":
        M=np.stack([geno[i]*(1 if cand[i]["A1"]==stock[i]["ALT"] else -1) for i in ids])
        return M@M.T
    L=np.zeros((len(ids),len(ids)))
    ind={s:i for i,s in enumerate(ids)}
    for b,x,y,s,t in needed(ids):
        if b not in bits:
            d={}
            for dir in ("LOCAL_CACHE/ld_entries","LOCAL_CACHE/alternate_transport/ld_entries"):
                p=Path(dir)/f"{b}.json"
                if p.exists():
                    extra=json.loads(p.read_text())
                    assert all(abs(d[k]-extra[k])<=1e-12 for k in d.keys()&extra.keys())
                    d.update(extra)
            bits[b]=d
        k=f"{x},{y}"
        if k not in bits[b]:return
        L[ind[s],ind[t]]=L[ind[t],ind[s]]=bits[b][k]
    return L
def plan(a,t,d):
    return {code:mask[a,t,d,groupname] for code,groupname in labels.items()}
def raw(a,t,k):
    g=labels["C" if k=="C0" else "D" if k=="D0" else k]
    return {r["SNP"]:r for r in group[g,match[a] if k=="A" else t if k=="E" else a]}
def contrib(a,t,k,s):
    f=float(stock[s]["AF"])
    return float(raw(a,t,k)[s]["beta"])**2*2*f*(1-f)
def logp(z):
    return -(math.log(2)+float(log_ndtr(-abs(z))))/math.log(10)
def calc(a,t,mm,keys,ref,mode):
    if not all(mm[k] for k in keys): return {"status":"NE_COVERAGE"},None
    ids=list(dict.fromkeys(j for k in keys for j in mm[k]))
    M=covariance(ids,ref)
    if M is None:return {"status":"NE_LD_ENTRIES"},None
    if len(M)==0 or np.min(np.linalg.eigvalsh(M)) < -1e-6:return {"status":"NE_NON_PSD"},None
    G=np.array([math.sqrt(2*float(stock[s]["AF"])*(1-float(stock[s]["AF"])))*math.sqrt(M[i,i]) for i,s in enumerate(ids)])
    R=M/(np.sqrt(M.diagonal())[:,None]*np.sqrt(M.diagonal())[None,:])
    tt=[target[t,s] for s in ids]
    z=np.array([float(h["beta_ALT"])/float(h["SE_EUR"]) for h in tt])
    b=np.array([float(h["beta_ALT"]) for h in tt])*G
    d=np.array([float(h["SE_EUR"]) for h in tt])*G
    N={int(x["N_EUR"]) for x in tt}
    assert len(N)==1
    n=N.pop()
    weights={}
    for k in keys:
        c={s:float(r["beta"])*(1 if r["A1"]==stock[s]["ALT"] else -1) for s,r in raw(a,t,k).items() if s in mm[k]}
        orient=np.sign(loadings[a,t])*(-1 if k=="A" and a in ("F5","F10") else 1) if k!="E" else 1
        weights[k]=np.array([c.get(s,0) for s in ids])*G*orient
    if "C" in keys and "D" in keys:weights["CD"]=weights["C"]+weights["D"]
    if "C0" in keys and "D0" in keys:weights["CD0"]=weights["C0"]+weights["D0"]
    vars={k:float(w@R@w) for k,w in weights.items()}
    if min(vars.values())<=1e-12:return {"status":"NE_ZERO_VARIANCE"},None
    unit={k:w/math.sqrt(vars[k]) for k,w in weights.items()}
    if mode in unit:
        L=unit[mode]; comparator=None
    elif mode=="D_given_C":
        rho=float(unit["D"]@R@unit["C"])
        v=1-rho*rho
        if v<=1e-8:return {"status":"NE_COLLINEAR"},None
        L=(unit["D"]-rho*unit["C"])/math.sqrt(v); comparator=unit["C"]
    else:
        left,right={"B_minus_A":("B","A"),"CD_minus_C":("CD","C"),"B_minus_E":("B","E"),"CD_minus_E":("CD","E"),"CD_equal_minus_C":("CD0","C")}[mode]
        L=unit[left]-unit[right]; comparator=unit[right]
    sv=float(L@R@L)
    if sv<=1e-8:return {"status":"NE_COLLINEAR"},None
    est=float(L@z); se=math.sqrt(sv)
    bm=float(L@b)
    bse=math.sqrt(float((L*d)@R@(L*d)))
    theta=est/math.sqrt(n); mse=se/math.sqrt(n)
    rel="NE"
    if comparator is not None and mode!="D_given_C":
        refval=float(comparator@z)/math.sqrt(n)
        refse=math.sqrt(float(comparator@R@comparator)/n)
        if refval>=.01 and refval>3*refse:rel=theta/refval
    values=dict(status="ESTIMATED_TRUNCATED_SUMMARY_SCORE",n_snps=len(ids),target_N_manifest=n,
       score_LD_variance=vars.get(mode,"NE"),association_index=theta,index_SE=mse,index_CI_low=theta-1.959964*mse,index_CI_high=theta+1.959964*mse,
       Z=est/se,neglog10_P=logp(est/se),approx_IRNT_moment=bm,approx_IRNT_SE=bse,
       approx_IRNT_CI_low=bm-1.959964*bse,approx_IRNT_CI_high=bm+1.959964*bse,
       relative_index_difference_if_positive_base=rel,association_units="LD-standardized GWAS Z / sqrt(phenotype manifest N); approximate IRNT moments shown separately")
    if comparator is not None and mode!="D_given_C":
        u=L+comparator; v=comparator
        t1=float(u@z)/math.sqrt(n); t0=float(v@z)/math.sqrt(n)
        grad=2*(t1*u-t0*v)/math.sqrt(n)
        idx_sq=t1*t1-t0*t0; idx_sq_se=math.sqrt(float(grad@R@grad))
        values.update(squared_proxy_delta=idx_sq,squared_proxy_delta_SE=idx_sq_se,
            squared_proxy_model_CI_low=idx_sq-1.959964*idx_sq_se,squared_proxy_model_CI_high=idx_sq+1.959964*idx_sq_se)
    return values,(ids,unit,vars)
rows=[]; fair=[]; ev=[]
for a,t in pairs:
    for dd,ref in (("prefix80","Pan_EUR"),("prefix90","Pan_EUR"),("prefix80","EUR489"),("prefix90","EUR489"),("available","EUR489")):
        mm=plan(a,t,dd)
        kk={"A":("A",),"B":("B",),"C":("C",),"D":("D",),"CD":("C","D"),"E":("E",),**contrasts}
        for mode,keys in kk.items():
            v,_=calc(a,t,mm,keys,ref,mode)
            row=dict(axis=a,trait=t,definition=dd,reference=ref,score_or_comparison=mode,**v)
            for k in keys:
                c=cover[a,t,dd,labels[k]]
                row.update({f"{k}_source_SNPs":c["n_full"],f"{k}_retained_SNPs":c["n_kept"],f"{k}_squared_weight_coverage":c["weight2_coverage"]})
            if mode in ("B_minus_A","CD_minus_C","D_given_C","D","E"):
                tag={"B_minus_A":"B_vs_A","CD_minus_C":"C_plus_D_vs_C","D_given_C":"D_given_C","D":"additional_only","E":"E_single_baseline"}[mode]
                sr=src.get((a,t,dd,tag,ref))
                if sr and sr["Z"]!="NE":
                    assert "Z" in v and abs(v["Z"]-float(sr["Z"]))<1e-7,(a,t,mode,dd,ref,v.get("Z"),sr["Z"])
                row["prior_52_Holm_P"]=sr.get("Holm_52","NE") if sr else "NE"
                row["prior_52_neglog10_Holm_P"]=sr.get("neglog10_Holm_52","NE") if sr else "NE"
            rows.append(row)
    mm=plan(a,t,"prefix80")
    for mode,keys in list(contrasts.items())[:3]:
        required={s for k in keys for s in mm[k]}
        ideas={}
        if all(mm[k] for k in keys):
            if mode=="B_minus_A":
                inter=sorted(set(mm["A"])&set(mm["B"]))
                ideas["common_SNPs"]=({"A":inter,"B":inter},"same SNPs; retained source weights")
                n=min(len(mm[k]) for k in keys)
                equal={k:sorted(mm[k],key=lambda s:(-contrib(a,t,k,s),s))[:n] for k in keys}
                ideas["equal_SNP_count"]=(equal,"same count per score; discovery weight order")
            if mode=="CD_minus_C":
                k="C"
                n=len(mm[k])
                combined=sorted(required,key=lambda s:(-sum(contrib(a,t,k1,s) for k1 in keys if s in mm[k1]),s))[:n]
                # Using the exact same independent denominator as the retained C score.
                if combined:
                    m0={"C":mm["C"],"C0":sorted(set(combined)&set(mm["C"])),"D0":sorted(set(combined)&set(mm["D"]))}
                    v,_=calc(a,t,m0,("C","C0","D0"),"Pan_EUR","CD_equal_minus_C")
                    fair.append(dict(axis=a,trait=t,contrast=mode,design="equal_SNP_count_fixed_combo",n_shared=len(mm["C"]),n_combo=len(combined),
                        note="Top discovery squared weights in the sum, with fixed coefficients; different C subset in the capped composite",**v))
            if mode=="D_given_C":
                nn=min(len(mm[k]) for k in keys)
                ideas["equal_SNP_count_conditional"] = ({k:sorted(mm[k],key=lambda s:(-contrib(a,t,k,s),s))[:nn] for k in keys},"Same count per score; discovery weight order")
            tops={max(mm[k],key=lambda s:(contrib(a,t,k,s),s)) for k in keys}
            ideas["delete_largest_weight"] = ({k:[s for s in mm[k] if s not in tops] for k in keys},";".join(sorted(tops)))
            for c in sorted({stock[s]["CHR"] for s in required},key=int):
                ideas["delete_chr_"+c]=({k:[s for s in mm[k] if stock[s]["CHR"]!=c] for k in keys},"Indicated chromosome removed from both sides")
        for design,(sub,note) in ideas.items():
            if design=="equal_SNP_count_fixed_combo":
                fair.append(dict(axis=a,trait=t,contrast=mode,design=design,status="NE_ESTIMAND_CHANGED",note="Forcing same size drops part of the fixed C contribution. Fixed-size B/A evaluated separately."));continue
            if design=="common_SNPs" and len(sub.get("A",[]))<2:
                fair.append(dict(axis=a,trait=t,contrast=mode,design=design,status="NE_COMMON_SNP_LT2",n_snps=len(sub.get("A",[])),note=note));continue
            v,_=calc(a,t,sub,keys,"Pan_EUR",mode)
            counts={f"n_{k}":len(sub[k]) for k in keys}
            weights={f"fraction_{k}_of_primary_mask_weight":sum(contrib(a,t,k,s) for s in sub[k])/sum(contrib(a,t,k,s) for s in mm[k]) for k in keys}
            fair.append(dict(axis=a,trait=t,contrast=mode,design=design,note=note,**counts,**weights,**v))
        if not ideas:fair.append(dict(axis=a,trait=t,contrast=mode,design="all_sensitivities",status="NE_PRIMARY_COVERAGE"))
    for rr1,rr2 in (("B","A"),("CD","C"),("B","E"),("CD","E")):
        def fetch(k):
            return next(x for x in rows if x["axis"]==a and x["trait"]==t and x["definition"]=="prefix80" and x["reference"]=="Pan_EUR" and x["score_or_comparison"]==k)
        x,y=map(fetch,(rr1,rr2))
        cc=fetch({"B_vs_A":"B_minus_A","CD_vs_C":"CD_minus_C","B_vs_E":"B_minus_E","CD_vs_E":"CD_minus_E"}[f"{rr1}_vs_{rr2}"])
        ev.append(dict(axis=a,trait=t,estimand=f"{rr1}_vs_{rr2}",calibrated_R2_change="NE",partial_R2="NE",
           model_SE_squared_proxy=cc.get("squared_proxy_delta_SE","NE"),proxy_model_CI_low=cc.get("squared_proxy_model_CI_low","NE"),proxy_model_CI_high=cc.get("squared_proxy_model_CI_high","NE"),
           index_squared_diff=x["association_index"]**2-y["association_index"]**2 if "association_index" in x and "association_index" in y else "NE",
           IRNT_moment_squared_diff=x["approx_IRNT_moment"]**2-y["approx_IRNT_moment"]**2 if "approx_IRNT_moment" in x and "approx_IRNT_moment" in y else "NE",
           interpretation="Squared summary-association proxies only; no calibrated phenotype residual variance / mixed-model moment conversion"))
    cond=next(x for x in rows if x["axis"]==a and x["trait"]==t and x["definition"]=="prefix80" and x["reference"]=="Pan_EUR" and x["score_or_comparison"]=="D_given_C")
    ev.append(dict(axis=a,trait=t,estimand="D_given_C",calibrated_R2_change="NE",partial_R2="NE",index_squared_diff=cond["association_index"]**2 if "association_index" in cond else "NE",
        IRNT_moment_squared_diff=cond["approx_IRNT_moment"]**2 if "approx_IRNT_moment" in cond else "NE",
        interpretation="Squared incremental association proxy; conditional phenotype residual variance unobserved"))
# Separate exploratory family of 78 marginal scores. Existing contrast correction remains unchanged.
ok=[x for x in rows if x["reference"]=="Pan_EUR" and x["definition"]=="prefix80" and x["score_or_comparison"] in ("A","B","C","D","CD","E") and "Z" in x]
running=0
for i,x in enumerate(sorted(ok,key=lambda k:-k["neglog10_P"])):
    v=max(0,x["neglog10_P"]-math.log10(78-i))
    running=v if i==0 else min(running,v)
    x["marginal_78_neglog10_Holm_P"]=running
    x["marginal_78_Holm_P"]=10**-running if running<323 else "below_float_range"
bx=[x for x in rows if x["reference"]=="Pan_EUR" and x["definition"]=="prefix80" and x["score_or_comparison"] in ("B_minus_E","CD_minus_E") and "Z" in x]
run=None
for i,x in enumerate(sorted(bx,key=lambda k:-k["neglog10_P"])):
    v=max(0,x["neglog10_P"]-math.log10(26-i))
    run=v if run is None else min(run,v)
    x["baseline_26_neglog10_Holm_P"]=run
    x["baseline_26_Holm_P"]=10**-run if run<323 else "below_float_range"
for x in rows:
    if "neglog10_P" in x:
        k=x["neglog10_P"]
        x["P"]=10**-k if k<323 else "below_float_range"
write(out/"01_C4_COMPLETE_EFFECT_SIZES.tsv",rows)
write(out/"02_C4_EXPLAINED_VARIANCE.tsv",ev)
for x in rows:
    if x["score_or_comparison"] in ("B_minus_A","CD_minus_C","D_given_C"):
        fair.append(dict(axis=x["axis"],trait=x["trait"],contrast=x["score_or_comparison"],design=x["definition"]+"_"+x["reference"],status=x["status"],
            association_index=x.get("association_index","NE"),index_SE=x.get("index_SE","NE"),Z=x.get("Z","NE"),neglog10_P=x.get("neglog10_P","NE"),prior_52_neglog10_Holm_P=x.get("prior_52_neglog10_Holm_P","NE")))
write(out/"03_C4_ROBUSTNESS_AND_FAIRNESS.tsv",fair)
write(out/"AUDIT/C4_UPSTREAM_STABLE_ROWS.tsv",stable)
print(len(rows),len(ev),len(fair),len(ok))
