import csv, json, math
from pathlib import Path
from collections import Counter
import numpy as np
from numba import njit, prange, set_num_threads
from scipy.stats import spearmanr, norm
D=Path("PHASE3N"); W=D/"work"; M=Path("PHASE3M")
P=Path("PHASE3L")
TH=5e-8; BONF=TH/9
ACCEPT={"DIRECT","SWAP","STRAND_DIRECT","STRAND_SWAP"}
PRIMARY={f"F{i}" for i in (1,2,3,4,5,6,7,8,10)}
def rows(p):
    with open(p,encoding="utf-8-sig",newline="") as f: yield from csv.DictReader(f,delimiter="\t")
def emit(p,data):
    cols=list(dict.fromkeys(k for r in data for k in r))
    with open(p,"w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=cols,delimiter="\t",lineterminator="\n");w.writeheader();w.writerows(data)
maps=[r for r in rows(M/"PHASE3M_FACTOR_GWAS_COMPARISON.tsv") if r["row_type"]=="MAPPING_SUMMARY"]
G=np.load(M/"work/primary_beta_se_p.npz")
IDS=G["ids"]; COORD=G["coords"]; AL=G["alleles"]; INDEX={k:i for i,k in enumerate(IDS)}
COMP=dict(zip("ACGT","TGCA"))
def align(acc):
    p=M/"work"/(acc+".hm3.tsv")
    arr=np.full((len(IDS),4),np.nan)
    cnt=Counter(); flips=np.zeros(len(IDS),dtype=np.int8)
    order=np.zeros(len(IDS),dtype=np.int8)
    for r in rows(p):
        i=INDEX[r["SNP"]]; x,y=r["phen_EA"],r["phen_OA"]; u,v=AL[i]
        if tuple(COORD[i])!=(int(r["CHR"]),int(r["BP"])):raise ValueError("coordinate mismatch")
        a,b=COMP.get(x,"?"),COMP.get(y,"?")
        if r["phen_rsID"]!=r["SNP"]: c="RSID_CONFLICT"
        elif {u,v} in ({"A","T"},{"C","G"}):c="PALINDROMIC_EXCLUDED"
        elif (x,y)==(u,v):c="DIRECT"
        elif (x,y)==(v,u):c="SWAP"
        elif (a,b)==(u,v):c="STRAND_DIRECT"
        elif (a,b)==(v,u):c="STRAND_SWAP"
        else:c="ALLELE_CONFLICT"
        if c!=r["status"]:raise ValueError(("phase3M alignment discrepancy",r["SNP"],c,r["status"]))
        cnt[c]+=1
        if c not in ACCEPT: continue
        order[i]+=1
        if order[i]!=1: continue
        flipped=c in {"SWAP","STRAND_SWAP"}
        arr[i]=[float(r["BETA"]),float(r["SE"]),float(r["P"]),float(r["EAF"])]
        assert np.isfinite(arr[i,:3]).all() and arr[i,1]>0 and 0<=arr[i,2]<=1
        flips[i]=1+flipped
    arr[order!=1]=np.nan; flips[order!=1]=0
    # Independent numeric sign/SE/P check against the retained native GWS rows.
    count=0
    for r in rows(M/"work"/(acc+".gws.tsv")):
        i=INDEX.get(r["SNP"])
        if i is None or not flips[i] or tuple(COORD[i])!=(int(r["CHR"]),int(r["BP"])):continue
        ea,oa=r["EA"],r["OA"]; x,y=AL[i]
        if (ea,oa) not in ((x,y),(y,x)):
            a,b=COMP.get(ea,"?"),COMP.get(oa,"?")
            if (a,b) not in ((x,y),(y,x)):continue
            ea,oa=a,b
        sign=1 if ea==x else -1
        if not np.allclose(arr[i,:3],[sign*float(r["BETA"]),float(r["SE"]),float(r["P"])],rtol=3e-12,atol=1e-300):
            raise ValueError(("published GWS beta/SE/P conflict",r["SNP"],acc))
        count+=1
    return arr,flips,cnt,int((order>1).sum()),count

def blocks(idx):
    ch=COORD[idx,0]; co=COORD[idx,1]; pos=np.lexsort((IDS[idx],co,ch))
    cs=np.bincount(ch,minlength=23)[1:]; ideal=200*cs/cs.sum()
    size=np.floor(ideal).astype(int)
    for j in np.argsort(-(ideal-size),kind="stable")[:200-size.sum()]:size[j]+=1
    assert size.sum()==200 and np.all(size>0)
    block=np.full(len(idx),-1,np.int16); b=0; keys=[]
    for c,k in enumerate(size,1):
        for j in np.array_split(pos[ch[pos]==c],k):
            block[j]=b
            keys.append((b,c,int(co[j[0]]),int(co[j[-1]]),len(j)))
            b+=1
    assert (block>=0).all()
    return block,ch,keys
@njit(cache=True)
def subset_ranks(order,ends,labels,omit,n):
    out=np.empty(n,np.float64)
    carry=0
    for j in range(len(ends)-1):
        lo,hi=ends[j],ends[j+1]
        if hi==lo+1:
            k=order[lo]
            if labels[k]!=omit:
                carry+=1
                out[k]=carry
        else:
            z=0
            for h in range(lo,hi):
                if labels[order[h]]!=omit: z+=1
            if z:
                avg=carry+(z+1)*0.5
                for h in range(lo,hi):
                    k=order[h]
                    if labels[k]!=omit: out[k]=avg
                carry+=z
    return out,carry
@njit(parallel=True,cache=True)
def stats_delete(x,y,xo,xe,yo,ye,labels,omits):
    out=np.empty((len(omits),4),np.float64)
    n=len(x)
    for j in prange(len(omits)):
        m=omits[j]
        a,k=subset_ranks(xo,xe,labels,m,n)
        b,l=subset_ranks(yo,ye,labels,m,n)
        u,v,w=0.,0.,0.
        xx,yy,xy,sx,sy=0.,0.,0.,0.,0.
        hits,total=0,0
        center=(k+1)*0.5
        for i in range(n):
            if labels[i]==m:continue
            dx=a[i]-center;dy=b[i]-center
            u+=dx*dx;v+=dy*dy;w+=dx*dy
            xi=x[i];yi=y[i]
            xx+=xi*xi;yy+=yi*yi;xy+=xi*yi;sx+=xi;sy+=yi
            if xi!=0 and yi!=0:
                total+=1
                if (xi>0)==(yi>0):hits+=1
        out[j,0]=(xy-sx*sy/k)/math.sqrt((xx-sx*sx/k)*(yy-sy*sy/k))
        out[j,1]=w/math.sqrt(u*v)
        out[j,2]=hits/total if total>0 else np.nan
        out[j,3]=total
    return out
def prep(a):
    ix=np.argsort(a,kind="stable"); b=a[ix]
    return ix,np.r_[0,np.flatnonzero(b[1:]!=b[:-1])+1,len(b)]
def interval(full, vals, transform=False):
    vals=np.arctanh(np.clip(vals,-1+1e-12,1-1e-12)) if transform else vals
    base=np.arctanh(full) if transform else full
    se=math.sqrt((len(vals)-1)/len(vals)*np.sum((vals-vals.mean())**2))
    v=(base-1.959963984540054*se,base+1.959963984540054*se)
    if transform:v=tuple(np.tanh(v))
    return float(v[0]),float(v[1]),se
def quant(out,name,value):
    for q,x in zip(("p10","median","p90"),np.quantile(value,[.1,.5,.9])):out[name+"_"+q]=float(x)

def calculate(r):
    f=r["genetic_factor"]; ml=r["published_factor"]; a=r["accession"]
    scope="PRIMARY" if f in PRIMARY and ml!="ML16" else "SECONDARY"
    existing=W/(a+".summary.json")
    if existing.exists():return json.loads(existing.read_text())
    ar,flip,cnt,dup,gwscheck=align(a)
    np.savez(W/(a+".aligned.npz"),ar=ar,flip=flip)
    use=np.flatnonzero(flip)
    assert len(use)==int(r["aligned_common_n"])
    g=G[f][use]; h=ar[use]
    x,y=g[:,0],h[:,0]
    orient=-1 if ml in {"ML4","ML14"} else 1
    blk,ch,manifest=blocks(use)
    xo,xe=prep(x);yo,ye=prep(y)
    full=stats_delete(x,y,xo,xe,yo,ye,np.full(len(x),-100,np.int16),np.array([-101]))[0]
    assert abs(full[0]-float(r["beta_pearson_r"]))<2e-10
    assert abs(full[1]-spearmanr(x,y).statistic)<2e-10
    B=stats_delete(x,y,xo,xe,yo,ye,blk,np.arange(200))
    C=stats_delete(x,y,xo,xe,yo,ye,ch,np.arange(1,23))
    row=dict(group=scope,factor=f,phenotype=ml,accession=a,aligned_HM3_n=len(use),coord_allele_status_records=sum(cnt.values()),
        direct_n=int((flip==1).sum()),flip_n=int((flip==2).sum()),rsid_conflict_records=cnt["RSID_CONFLICT"],
        allele_conflict_records=cnt["ALLELE_CONFLICT"],palindromic_excluded_records=cnt["PALINDROMIC_EXCLUDED"],
        duplicates_excluded=dup,native_GWS_numeric_rechecks=gwscheck,orientation_multiplier=orient,
        jk_blocks=200,direction_nonzero_n=int(full[3]))
    def adjust(z,j):return z*orient if j<2 else z if orient==1 else 1-z
    for j,k in enumerate(("pearson","spearman","concordance")):
        a0=float(full[j]); ar0=adjust(a0,j)
        lo,hi,se=interval(a0,B[:,j],j<2)
        lo1,hi1,_=interval(ar0,adjust(B[:,j],j),j<2)
        row.update({k+"_raw":a0,k+"_raw_ci_low":lo,k+"_raw_ci_high":hi,k+"_oriented":ar0,
            k+"_oriented_ci_low":lo1,k+"_oriented_ci_high":hi1,k+"_jk_se_Fisher_z" if j<2 else k+"_jk_se":se,
            k+"_loco_oriented_min":float(adjust(C[:,j],j).min()),k+"_loco_oriented_max":float(adjust(C[:,j],j).max()),
            k+"_loco_max_abs_change":float(np.max(np.abs(C[:,j]-a0)))})
    both=(g[:,2]<TH)&(h[:,2]<TH)
    row["both_GWS_n_descriptive"]=int(both.sum())
    row["both_GWS_pearson_raw_descriptive"]=float(np.corrcoef(x[both],y[both])[0,1]) if both.sum()>=3 else ""
    row["both_GWS_spearman_raw_descriptive"]=float(spearmanr(x[both],y[both]).statistic) if both.sum()>=3 else ""
    both_nz=both&(x!=0)&(y!=0)
    row["both_GWS_concordance_raw_descriptive"]=float(np.mean((x[both_nz]>0)==(y[both_nz]>0))) if both_nz.any() else ""
    for name,mat in (("joint",g),("published",h)):
        quant(row,name+"_SE",mat[:,1])
        quant(row,name+"_detectable_80pct_GWS_same_scale",mat[:,1]*(norm.isf(TH/2)+norm.ppf(.8)))
    for i,z in enumerate(manifest):
        pass
    emit(W/(r["accession"]+".blocks.tsv"),[dict(block=i,CHR=c,start_BP=a,end_BP=b,n=n) for i,c,a,b,n in manifest])
    emit(W/(r["accession"]+".deletions.tsv"),[dict(unit=tag,omitted=j+offset,pearson_raw=v[0],spearman_raw=v[1],direction_raw=v[2],n_nonzero=v[3])
       for tag,offset,mat in (("GENOMIC_BLOCK",0,B),("CHROMOSOME",1,C)) for j,v in enumerate(mat)])
    existing.write_text(json.dumps(row,allow_nan=False),encoding="utf-8")
    print(f,ml,row["pearson_oriented"],row["spearman_oriented"],flush=True)
    return row
if __name__=="__main__":
    set_num_threads(4)
    desired=[r for r in maps if r["genetic_factor"] in PRIMARY]
    out=[calculate(r) for r in desired]
    main=[r for r in out if r["group"]=="PRIMARY"]
    assert len(main)==9 and len(out)==10
    for rank,r in enumerate(sorted(main,key=lambda x:-min(x["pearson_oriented_ci_low"],x["spearman_oriented_ci_low"])),1):
        r["stability_rank"]=rank
    emit(D/"PHASE3N_CORRESPONDENCE_ROBUSTNESS.tsv",out)
