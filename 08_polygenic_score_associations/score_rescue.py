from collections import defaultdict
import json,math
from pathlib import Path
import numpy as np
from scipy.special import log_ndtr
from rescue_inputs import read,write,ROOT
from pan_ld import stock,needed,group,pairs,match
C=Path("LOCAL_CACHE")
def pval(z):return math.erfc(abs(z)/math.sqrt(2))
a=np.load(C/"eur_genotypes.npz")
gen=dict(zip(a["ids"],a["geno"]))
loads={(f'F{r["factor"]}',r["trait_id"]):float(r["pattern"]) for r in read(ROOT/"PHASE3J/PHASE3J_FACTOR_LOADINGS.tsv") if r["model"]=="C" and r["dataset"]=="full_nearPD"}
if not all(k in loads for k in pairs):
    raise ValueError("Missing signed frozen core loading")
masks=defaultdict(list)
for r in read("AUDIT/C4_MASKS.tsv"):masks[r["axis"],r["trait"],r["definition"],r["score"]].append(r["SNP"])
targets={(x["trait"],x["SNP"]):x for x in read("AUDIT/PAN_TARGET_OUTCOMES.tsv") if x["status"]=="OK" and x["P_check"]=="1"}
cache={}
def matrix(ids,which):
    G=np.stack([gen[s] for s in ids]); full=G@G.T
    if which=="EUR489":return full,0
    p={s:i for i,s in enumerate(ids)}
    if which=="EUR489_band":
        ans=np.zeros_like(full)
    else:
        ans=np.zeros_like(full)
    missing=0
    for b,r,c,s,t in needed(ids):
        i,j=p[s],p[t]
        if which=="EUR489_band":
            v=full[i,j]*(1 if stock[s]["ALT"]==candidates[s]["A1"] else -1)*(1 if stock[t]["ALT"]==candidates[t]["A1"] else -1)
        else:
            if b not in cache:
                fp=C/"ld_entries"/f"{b}.json"
                cache[b]=json.loads(fp.read_text()) if fp.exists() else {}
                alt=C/"alternate_transport"/"ld_entries"/f"{b}.json"
                if alt.exists():
                    extra=json.loads(alt.read_text())
                    for k,v in extra.items():
                        if k in cache[b] and abs(cache[b][k]-v)>1e-12:
                            raise ValueError(f"Official route mismatch {b} {k}")
                        cache[b][k]=v
            v=cache[b].get(f"{r},{c}")
            if v is None:
                missing+=1;continue
        ans[i,j]=ans[j,i]=v
    if missing:return None,missing
    assert min(ans.diagonal())>0
    return ans,0
candidates={r["SNP"]:r for rows in group.values() for r in rows}
def holm(rows):
    for method in {"Pan_EUR","EUR489","EUR489_band"}:
        for d in {"prefix80","prefix90","available"}:
            rr=[r for r in rows if r["reference"]==method and r["definition"]==d and r["contrast"] in {"B_vs_A","additional_only","C_plus_D_vs_C","D_given_C"} and r["P"]!="NE"]
            h=-math.inf
            for i,r in enumerate(sorted(rr,key=lambda r:-r["neglog10_P"])):
                h=max(h,min(0.0,math.log(52-i)-math.log(10)*r["neglog10_P"]))
                r["Holm_52"]=math.exp(h) if h>-745 else "below_float_range"
                r["neglog10_Holm_52"]=-h/math.log(10)
out=[];qc=[];variance=[]
for axis,trait in pairs:
    direction=np.sign(loads[axis,trait])
    for d in ("prefix80","prefix90","available"):
        for kind in ("Pan_EUR","EUR489","EUR489_band"):
            scores={g:masks.get((axis,trait,d,g),[]) for g in ("A_published","B_genetic","C_shared","D_additional","E_single")}
            # Each contrast may be evaluable even when unrelated score blocks are pending.
            configs={"B_vs_A":("B_genetic","A_published"),"additional_only":("D_additional",),"C_plus_D_vs_C":("C_shared","D_additional"),
                "D_given_C":("C_shared","D_additional"),"E_single_baseline":("E_single",)}
            for contrast,keys in configs.items():
                ids=list(dict.fromkeys(s for g in keys for s in scores[g]))
                r=dict(axis=axis,trait=trait,reference=kind,definition=d,contrast=contrast,n_union=len(ids),estimate="NE",SE="NE",Z="NE",P="NE",Holm_52="NE")
                if not all(scores[g] for g in keys):
                    r["status"]="NE_COVERAGE";out.append(r);continue
                mat,missing=matrix(ids,kind)
                if mat is None:
                    r.update(status="NE_REQUIRED_OFFICIAL_LD_CELLS",missing_cells=missing);out.append(r);continue
                ev=np.linalg.eigvalsh(mat); eig=float(ev[0]); sds=np.sqrt(mat.diagonal());R=mat/(sds[:,None]*sds[None,:])
                if eig< -1e-6:
                    r.update(status="NE_LD_NON_PSD",min_eigen=eig);out.append(r);continue
                r.update(min_eigen=eig,condition=float(ev[-1]/max(eig,1e-16)))
                Zvec=[];w={}
                for j,s in enumerate(ids):
                    target=targets[trait,s]
                    allele=stock[s]["ALT"] if kind!="EUR489" else candidates[s]["A1"]
                    orient=1 if allele==target["ALT"] else -1
                    Zvec.append(float(target["beta_ALT"])/float(target["SE_EUR"])*orient)
                for g in keys:
                    lookup={x["SNP"]:x for x in group[g,match[axis] if g=="A_published" else trait if g=="E_single" else axis]}
                    ww=np.zeros(len(ids))
                    for j,s in enumerate(ids):
                        if s not in scores[g]:continue
                        x=lookup[s];alt=stock[s]["ALT"] if kind!="EUR489" else candidates[s]["A1"]
                        f=float(stock[s]["AF"])
                        orient=1 if x["A1"]==alt else -1
                        sign=1 if g=="E_single" else direction*(-1 if g=="A_published" and axis in ("F5","F10") else 1)
                        ww[j]=float(x["beta"])*math.sqrt(2*f*(1-f))*sds[j]*orient*sign
                    w[g]=ww
                    v=float(ww@R@ww)
                    fullrows=group[g,match[axis] if g=="A_published" else trait if g=="E_single" else axis]
                    coeff={x["SNP"]:float(x["beta"])*float(x["EUR_SD"])*(1 if x["A1"]==candidates[x["SNP"]]["A1"] else -1) for x in fullrows}
                    def var_489(snp):
                        if not snp:return np.nan
                        u=sum((coeff[s]*gen[s] for s in snp),start=np.zeros(489))
                        return float(u@u)
                    den=var_489(list(coeff)); ratio489=var_489(scores[g])/den if den>0 else "NE"
                    pan_full="NE"
                    if kind=="Pan_EUR" and all(s in stock for s in coeff):
                        markers=list(coeff); M,_=matrix(markers,"Pan_EUR")
                        if M is not None:
                            W=np.array([float(next(z["beta"] for z in fullrows if z["SNP"]==s))*math.sqrt(2*float(stock[s]["AF"])*(1-float(stock[s]["AF"])))*(1 if candidates[s]["A1"]==stock[s]["ALT"] else -1) for s in markers])
                            vd=float(W@M@W)
                            if vd>0:pan_full=v/vd
                    variance.append(dict(axis=axis,trait=trait,definition=d,reference=kind,score=g,n=len(scores[g]),LD_variance=v,variance_coverage_EUR489=ratio489,official_LD_variance_coverage=pan_full))
                def norm(x):
                    v=float(x@R@x)
                    return x/math.sqrt(v) if v>0 else x*math.nan
                k0=w[keys[0]]; n0=norm(k0);z0=float(n0@Zvec)
                if len(keys)==1:
                    L=n0
                else:
                    k1=w[keys[1]];n1=norm(k1);z1=float(n1@Zvec)
                    rho=float(n0@R@n1);r.update(score1_Z=z0,score2_Z=z1,score_rho=rho,
                        score1_LD_variance=float(k0@R@k0),score2_LD_variance=float(k1@R@k1),
                        score12_LD_covariance=float(k0@R@k1))
                    if contrast=="B_vs_A":L=n0-n1
                    if contrast=="C_plus_D_vs_C":
                        n2=norm(k0+k1);L=n2-n0;r["C_plus_D_Z"]=float(n2@Zvec);r["C_plus_D_LD_variance"]=float((k0+k1)@R@(k0+k1))
                    if contrast=="D_given_C":L=n1-rho*n0
                se2=float(L@R@L)
                if not math.isfinite(se2) or se2<1e-8:
                    r["status"]="NE_SCORE_COLLINEARITY";out.append(r);continue
                estimate=float(L@Zvec); se=math.sqrt(se2); z=estimate/se
                flip=np.ones(len(L));flip[::2]=-1
                assert abs(float((L*flip)@(np.array(Zvec)*flip))-estimate)<1e-9
                assert abs(float((L*flip)@((flip[:,None]*R)*flip[None,:])@(L*flip))-se2)<1e-9
                logp=math.log(2)+float(log_ndtr(-abs(z)))
                r.update(status="EXPLORATORY_SUMMARY_ASSOCIATION",estimate=estimate,SE=se,Z=z,
                    P=math.exp(logp) if logp>-745 else "below_float_range",neglog10_P=-logp/math.log(10))
                out.append(r)
                if kind=="Pan_EUR":
                    un,_=matrix(ids,"EUR489")
                    rr=np.array([1 if stock[s]["ALT"]==candidates[s]["A1"] else -1 for s in ids])
                    un=un*rr[:,None]*rr[None,:]
                    local=float(L@un@L)
                    qc.append(dict(axis=axis,trait=trait,definition=d,contrast=contrast,n=len(ids),min_eigen_cov=eig,variance_reference=float(L@R@L),variance_EUR489_unbanded=local,EAF_HWE_and_official_residual_diagonal="Applied",max_abs_within_matrix_delta=float(abs(R-un).max()),flip_invariance="PASS"))
holm(out)
write("C4_SCORE_COMPARISON.tsv",out)
by_key={(r["axis"],r["trait"],r["definition"],r["contrast"],r["reference"]):r for r in out}
for r in qc:
    k=(r["axis"],r["trait"],r["definition"],r["contrast"])
    pan=by_key[k+("Pan_EUR",)]; eur=by_key[k+("EUR489",)]; band=by_key[k+("EUR489_band",)]
    r.update(Pan_Z=pan["Z"],EUR489_Z=eur["Z"],EUR489_band_Z=band["Z"],Pan_neglog10_Holm=pan.get("neglog10_Holm_52","NE"),
             EUR489_neglog10_Holm=eur.get("neglog10_Holm_52","NE"),EUR489_band_neglog10_Holm=band.get("neglog10_Holm_52","NE"))
write("C4_LD_SENSITIVITY.tsv",qc)
write("C4_LD_VARIANCE.tsv",list({(r["axis"],r["trait"],r["definition"],r["reference"],r["score"]):r for r in variance}.values()))
print([(k,d,sum(r["P"]!="NE" for r in out if r["reference"]==k and r["definition"]==d)) for k in ("Pan_EUR","EUR489","EUR489_band") for d in ("prefix80","prefix90","available")])
