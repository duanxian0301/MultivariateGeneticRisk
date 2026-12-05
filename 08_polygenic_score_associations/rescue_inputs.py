import os
from pathlib import Path
from collections import defaultdict
import csv,gzip,math
import numpy as np
ROOT=Path(".."); PRE=ROOT/"C4_C5_GENETIC_DISCOVERY_UTILITY"
def read(p):
    op=gzip.open if str(p).endswith(".gz") else open
    with op(p,"rt",encoding="utf-8-sig",newline="") as f:yield from csv.DictReader(f,delimiter="\t")
def write(p,rows):
    rows=list(rows)
    if not rows:return
    with open(p,"w",newline="",encoding="utf8") as f:
        keys=list(dict.fromkeys(k for r in rows for k in r))
        w=csv.DictWriter(f,keys,delimiter="\t",lineterminator="\n",restval="NE")
        w.writeheader();w.writerows(rows)
pairs=list(dict.fromkeys((x["axis"],x["trait"]) for x in read(PRE/"02_C4_SCORE_COMPARISON.tsv") if x["trait"]!="NE"))
match=dict(zip(("F1","F2","F3","F4","F5","F6","F7","F8","F10"),("ML2","ML1","ML5","ML3","ML4","ML17","ML18","ML6","ML14")))
def prepare():
    keep={("A",a) for a,t in pairs}|{("B",match[a]) for a,t in pairs}|{("C",t) for a,t in pairs}
    hits=[r for r in read(ROOT/"DISEASE_GENETIC_INFORMATION_COMPARISON/AUDIT/frozen_discovery_hits.tsv") if (r["group"],r["score"]) in keep]
    loci=[r for r in read(ROOT/"PHASE4B/01_LOCUS_MASTER.tsv") if r["factor"] in {a for a,t in pairs}]
    wanted={r["SNP"] for r in hits}|{r["factor_lead_rsid"] for r in loci}
    ref=Path(os.environ.get("INTERVAL_1KG_HM3_QCED_NOM", "references/1kg_hm3_QCed_noM"))
    n=len(ref.with_suffix(".fam").read_text().splitlines()); width=(n+3)//4
    bed=np.memmap(ref.with_suffix(".bed"),dtype="u1",mode="r",offset=3)
    info={}; gen={}
    with ref.with_suffix(".bim").open() as f:
        for i,l in enumerate(f):
            c,s,_,p,a,b=l.split()
            if s not in wanted or a+b in ("AT","TA","CG","GC"):continue
            ds=np.array([2,np.nan,1,0])[((bed[i*width:(i+1)*width,None]>>np.array([0,2,4,6]))&3).ravel()[:n]]
            if np.isfinite(ds).mean()<.98:continue
            m=np.nanmean(ds);ds[np.isnan(ds)]=m;v=ds-m; sd=np.linalg.norm(v)/np.sqrt(n)
            if sd>0:gen[s]=v/(sd*np.sqrt(n));info[s]=(int(c),int(p),a,b,sd)
    def pack(s,a,b,p,beta):
        if s not in info:return
        c,bp,ea,oa,sd=info[s]
        if (a,b) not in ((ea,oa),(oa,ea)):
            tr=str.maketrans("ACGT","TGCA");a,b=a.translate(tr),b.translate(tr)
        if (a,b) not in ((ea,oa),(oa,ea)):return
        return dict(SNP=s,CHR=c,BP=bp,A1=ea,A2=oa,P=float(p),beta=float(beta)*(1 if a==ea else -1),EUR_SD=sd)
    grouped=defaultdict(list)
    for r in hits:
        z=pack(r["SNP"],r["A1"],r["A2"],r["P"],r["BETA"])
        if z and z["P"]<=5e-8:
            key={"A":"B_genetic","B":"A_published","C":"E_single"}[r["group"]]
            grouped[key,r["score"]].append(z)
    rows=[]
    for (g,s),rs in grouped.items():
        cl=defaultdict(list);used=set()
        for r in sorted(rs,key=lambda x:(x["P"],x["SNP"])):
            a=r["SNP"]; c=r["CHR"]
            if a in used:continue
            if any(abs(r["BP"]-b["BP"])<=1000000 and (gen[a]@gen[b["SNP"]])**2>=.10 for b in cl[c]):continue
            cl[c].append(r);used.add(a);rows.append(dict(group=g,score=s,**r))
    for r in loci:
        key="D_additional" if r["additional_matched_GWS"]=="1" else "C_shared"
        z=pack(r["factor_lead_rsid"],r["factor_lead_effect_allele"],r["factor_lead_other_allele"],r["factor_lead_P"],r["factor_lead_BETA"])
        if z:rows.append(dict(group=key,score=r["factor"],**z))
    roots={}; 
    for r in rows:roots[r["SNP"]]=info[r["SNP"]]
    ids=sorted(roots)
    np.savez_compressed("LOCAL_CACHE/eur_genotypes.npz",ids=ids,geno=np.stack([gen[s] for s in ids]))
    write("AUDIT/FROZEN_CANDIDATES.tsv",rows)
    write("AUDIT/FIXED_PAIRS.tsv",[dict(axis=a,trait=t,ML=match[a]) for a,t in pairs])
    print(len(rows),len(roots))
if __name__=="__main__":prepare()
