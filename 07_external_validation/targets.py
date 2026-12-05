import os
import csv, json, hashlib, os
os.environ["OPENBLAS_NUM_THREADS"]="1"
from collections import defaultdict
from pathlib import Path
import numpy as np
D=Path("PHASE3P_R"); W=D/"work"
def read(p):
    with open(p,encoding="utf-8-sig",newline="") as f:return list(csv.DictReader(f,delimiter="\t"))
def emit(p,a):
    cols=list(dict.fromkeys(k for r in a for k in r))
    with p.open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=cols,delimiter="\t",lineterminator="\n");w.writeheader();w.writerows(a)
O=Path("PHASE3O"); L=Path("PHASE3L"); P=Path("PHASE3P")
F=["F1","F2","F3","F4","F5","F6","F7","F8","F10"]
G=np.load("PHASE3M/work/primary_beta_se_p.npz")
gs,xy,aa=(G[k] for k in ("ids","coords","alleles"))
ix={s:i for i,s in enumerate(gs)}
tt=[r["trait"] for r in read(O/"PHASE3O_DOWNLOAD_PLAN.tsv") if r["resource_id"]=="PAN_UKB"]
targets={}
def target(s,role):
    j=ix[s]; ch,bp=xy[j]; ea,oa=aa[j]
    z=targets.setdefault(s,dict(SNP=s,CHR=int(ch),BP=int(bp),A1=ea,A2=oa,roles=""))
    z["roles"]=";".join(sorted(set(z["roles"].split(";"))|{role})).strip(";")
    return z
b=read(L/"PHASE3L_410_LOCUS_DETAIL.tsv")
assert len(b)==493 and len({r["locus_id"] for r in b})==410
for r in b:
    target(r["locus_lead_SNP"],"LOCUS_LEAD")
    target(r["factor_lead_SNP"],"FACTOR_LEAD")
c=read("PHASE3O/work/frozen_candidate_panel.tsv")
assert len(c)==8
for r in c:target(r["genetic_lead"],"PRIORITY_CANDIDATE")
emit(W/"locus_targets.tsv",list(targets.values()))
print("locus targets",len(targets),flush=True)
old={r["SNP"] for r in read(P/"work/targets.tsv")} if (P/"work/targets.tsv").is_file() else set()
maxz=np.zeros(len(gs),np.float32)
for t in tt:
    z=np.memmap(L/"objects"/"input"/(t+".Z.bin"),mode="r",dtype="<f4",shape=(len(gs),))
    np.maximum(abs(z),maxz,out=maxz)
pos=defaultdict(list)
for x in targets.values():pos[x["CHR"]].append(x["BP"])
for x in pos.values():x.sort()
from bisect import bisect_left
pref=Path(os.environ.get("INTERVAL_1KG_HM3_QCED_NOM", "references/1kg_hm3_QCed_noM"))
n=len(pref.with_suffix(".fam").read_text().splitlines());assert n==489
by=defaultdict(list)
index={}
blocked=[]
for i,row in enumerate(pref.with_suffix(".bim").open()):
    ch,s,_,bp,a,o=row.split(); j=ix.get(s)
    if j is None:continue
    ch,bp=int(ch),int(bp)
    if {a,o}!=set(aa[j]) or tuple(xy[j])!=(ch,bp) or {a,o} in ({"A","T"},{"C","G"}):continue
    index[s]=(i,o)
    if s in old or s in targets or not np.isfinite(maxz[j]) or maxz[j]>2:continue
    if ch==6 and 25000000<=bp<=34000000:continue
    v=pos[ch]; k=bisect_left(v,bp-1000000)
    if k<len(v) and v[k]<=bp+1000000:continue
    by[ch].append((i,j,bp))
bed=np.memmap(pref.with_suffix(".bed"),mode="r",offset=3,dtype="u1",shape=(i+1,(n+3)//4))
decode=np.array([0.,np.nan,1.,2.]); bits=np.array([0,2,4,6],dtype="u1")
def dos(i):return decode[((bed[i,:,None]>>bits)&3).ravel()[:n]]
def ld(x,y):
    ok=np.isfinite(x)&np.isfinite(y);nn=int(ok.sum())
    if nn<100:return np.nan,nn
    xx=x[ok];yy=y[ok];xx=xx-xx.mean();yy=yy-yy.mean();v=float((xx@xx)*(yy@yy))
    return (float((xx@yy)/np.sqrt(v)) if v else np.nan),nn
counts=np.array([len(by[k]) for k in range(1,23)],float)
q=counts/counts.sum()*2000; quota=np.floor(q).astype(int)
quota[np.argsort(-(q-quota))[:2000-quota.sum()]]+=1
rng=np.random.default_rng(31720261203)
out=[];m=0.
for ch,cap in enumerate(quota,1):
    selected=[]
    for p0 in rng.permutation(len(by[ch])):
        i,j,bp=by[ch][p0]
        if any(abs(bp-a)<100000 for a,_,_ in selected):continue
        x=dos(i)
        if np.isfinite(x).sum()<450:continue
        af=np.nanmean(x)/2
        if min(af,1-af)<.05:continue
        vals=[ld(x,y)[0] for _,y,_ in selected]
        if any(not np.isfinite(l) or l*l>=.1 for l in vals):continue
        m=max(m,max((l*l for l in vals),default=0.))
        fold="TRAIN" if len(selected)%4!=3 else "HELDOUT"
        selected.append((bp,x,j))
        out.append(dict(SNP=gs[j],CHR=ch,BP=bp,A1=aa[j,0],A2=aa[j,1],fold=fold,
                        max_abs_INTERV_25_Z=float(maxz[j]),EUR_ref_MAF=float(min(af,1-af))))
        if len(selected)==cap:break
    assert len(selected)==cap,(ch,cap,len(selected))
assert len(out)==2000 and len({r["SNP"] for r in out})==2000
emit(W/"null_targets.tsv",out)
(W/"target_provenance.json").write_text(json.dumps(dict(clumps=410,axis_clump_rows=493,locus_targets=len(targets),controls=len(out),seed=31720261203,
    control_max_observed_within_chr_r2=m,heldout=sum(r["fold"]=="HELDOUT" for r in out),
    historical_phase3P_queries=len(old)),indent=2))
print("null-enriched targets",len(out),"max r2",m,flush=True)
