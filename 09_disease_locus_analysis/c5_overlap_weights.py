from collections import defaultdict
import math, numpy as np
from scipy.optimize import minimize
from scipy.special import expit
from rescue_inputs import PRE,read,write
d=defaultdict(list)
for r in read(PRE/"07_C5_LOCUS_EVIDENCE.tsv"):d[r["endpoint"],r["group"],r["clump"]].append(r)
ends=sorted({e for e,g,k in d})
ref=ends[0]
mapping={(g,k):max(rs,key=lambda r:(float(r["discovery_abs_Z"]),r["lead"])) for (e,g,k),rs in d.items() if e==ref}
both={k for g,k in mapping if ("additional",k) in mapping and ("shared",k) in mapping}
base=[]
for (g,k),r in mapping.items():
    if k in both or r["CHR"]=="6" and 25000000<=int(r["GRCh37_position"])<=34000000:continue
    try:c=[float(r["MAF"]),math.log1p(float(r["L2"])),math.log1p(float(r["discovery_abs_Z"])),math.log(float(r["clump_size"]))]
    except (ValueError,KeyError):continue
    if np.all(np.isfinite(c)):base.append((g,k,r["axis"],int(r["CHR"]),r["lead"],c))
vars=np.array([r[-1] for r in base]);vv=(vars-vars.mean(0))/vars.std(0)
cats=sorted({r[2] for r in base}); a=np.array([r[0]=="additional" for r in base],dtype=float)
X=np.column_stack([np.ones(len(a)),vv,vv**2,*[[float(r[2]==k) for r in base] for k in cats[1:]]]); chrom=np.array([r[3] for r in base])
def propensity(ix):
    x,y=X[ix],a[ix]
    def objective(b):
        q=x@b
        return float(np.sum(np.logaddexp(0,q)-y*q)),x.T@(expit(q)-y)
    fit=minimize(objective,np.zeros(X.shape[1]),jac=True,method="BFGS",options={"maxiter":450,"gtol":1e-6})
    if np.linalg.norm(fit.jac)>3e-4:raise ValueError("propensity gradient")
    return expit(x@fit.x)
def calcul(ix, yy):
    p=propensity(ix)
    ix=ix[(p>=.10)&(p<=.90)]
    if len(ix)==0:return
    p=propensity(ix); ai=a[ix]; w=np.where(ai==1,1-p,p); ca=chrom[ix]
    v=X[ix,1:]; aa=ai==1; bb=~aa
    if min(aa.sum(),bb.sum())<2:return
    def eff(v):return float(v.sum()**2/(v@v))
    ess=[eff(w[ii]) for ii in (aa,bb)]
    denom=np.maximum(np.sqrt(.5*(v[aa].var(0)+v[bb].var(0))),1e-8)
    mx=np.average(v[aa],axis=0,weights=w[aa]);my=np.average(v[bb],axis=0,weights=w[bb])
    smd=float(max(abs(mx-my)/denom)); cz=np.unique(ca)
    maxshare=max(sum(w[(ca==c)&ii])/sum(w[ii]) for c in cz for ii in (aa,bb))
    m={"n_additional":int(sum(aa)),"n_shared":int(sum(bb)),"ESS_additional":ess[0],"ESS_shared":ess[1],
        "max_abs_SMD":smd,"n_chr":len(cz),"max_chr_share":maxshare}
    if yy is None:return m
    if min(ess)<30 or smd>.25 or len(cz)<12 or maxshare>.25:return m
    z=yy[ix]
    ma=np.average(z[aa],weights=w[aa]);mb=np.average(z[bb],weights=w[bb])
    psi=np.where(aa,w/sum(w[aa])*(z-ma),-w/sum(w[bb])*(z-mb))
    u=np.array([sum(psi[ca==c]) for c in cz]); rng=np.random.default_rng(44185)
    sur=rng.choice([-1,1],size=(10000,len(u)))@u
    m.update(mean_additional=float(ma),mean_shared=float(mb),gap=float(ma-mb),P_wild=(1+sum(sur>=ma-mb))/10001)
    return m
audit=calcul(np.arange(len(base)),None)
out=[]
for e in ends:
    yy=np.full(len(base),np.nan)
    for j,(g,k,_,c,s,_) in enumerate(base):
        r=next((r for r in d[e,g,k] if r["lead"]==s and r["Z"]!="NE"),None)
        if r:yy[j]=min(8,abs(float(r["Z"])))
    ids=np.flatnonzero(np.isfinite(yy)); m={"endpoint":e,"common_input":len(ids)}
    try:
        if not len(ids):raise ValueError("No valid outcomes")
        m.update(calcul(ids,yy) or {})
        if "gap" in m:
            dgap=[calcul(ids[chrom[ids]!=c],yy) for c in np.unique(chrom[ids])]
            v=[q["gap"] for q in dgap if q and "gap" in q]
            m.update(status="EXPLORATORY_CHROMOSOME_SIGN",delete_chr_evaluable=len(v),delete_chr_min=min(v) if v else "NE",delete_chr_max=max(v) if v else "NE")
        else:m["status"]="NE_BALANCE_OR_ESS"
    except ValueError as err:m["status"]="NE";m["reason"]=str(err)
    out.append(m)
k=0
for i,m in enumerate(sorted([m for m in out if "P_wild" in m and m["endpoint"]!="Neale VTE"],key=lambda r:r["P_wild"])):
    k=max(k,min(1,(6-i)*m["P_wild"]));m["Holm_6"]=k
write("C5_OVERLAP_WEIGHTING.tsv",out);print(audit)
