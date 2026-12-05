import os
import csv,hashlib,json,time
from collections import defaultdict
from pathlib import Path
import numpy as np
ROOT=Path("PHASE3L")
PREFIX=Path(os.environ.get("INTERVAL_1KG_HM3_QCED_NOM", "references/1kg_hm3_QCed_noM"))
R2=.10
WINDOW=1_000_000
def sha(path):
 with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def emit(path,rows,cols):
 with path.open("w",encoding="utf-8",newline="") as f:
  w=csv.writer(f,delimiter="\t",lineterminator="\n")
  w.writerow(cols);w.writerows(rows)
def main():
 path=ROOT/"objects/significant.tsv"
 for _ in range(180):
  if path.exists() and path.stat().st_size>100:break
  time.sleep(2)
 # Wait for an atomic producer consistency check (factor counts written before rows).
 with (ROOT/"evidence/significance_by_factor.tsv").open() as fh:
  c=list(csv.DictReader(fh,delimiter="\t"))
 # The producer closes significant.tsv before emitting its"candidate hits" log.
 for _ in range(90):
  if "candidate hits" in (ROOT/"logs/assemble.log").read_text(encoding="utf-8-sig",errors="replace"):break
  time.sleep(1)
 with path.open(newline="") as f:hits=list(csv.DictReader(f,delimiter="\t"))
 if not hits:raise ValueError("No hits available to group")
 by=defaultdict(list)
 info={}
 for v in hits:
  s=v["SNP"]; by[s].append(v)
  info[s]=(int(v["CHR"]),int(v["BP"]),v["A1"],v["A2"])
 lead=lambda s:min(float(v["P"]) for v in by[s])
 order=sorted(by,key=lambda s:(lead(s),info[s],s))
 lookup={}
 full_bim=0
 with PREFIX.with_suffix(".bim").open() as f:
  for full_bim,line in enumerate(f,1):
   a=line.split(); snp=a[1]
   if snp not in by:continue
   chrom,bp,h1,h2=info[snp]
   al={a[4],a[5]}
   comp=str.maketrans("ACGT","TGCA")
   valid=int(a[0])==chrom and int(a[3])==bp and (al=={h1,h2} or {v.translate(comp) for v in al}=={h1,h2})
   if snp in lookup:raise ValueError(f"Duplicate LD SNP {snp}")
   if valid:lookup[snp]=full_bim-1
 n=len(PREFIX.with_suffix(".fam").read_text().splitlines())
 assert n==489
 bed=PREFIX.with_suffix(".bed")
 with bed.open("rb") as f:assert f.read(3)==b"\x6c\x1b\x01"
 nb=(n+3)//4
 assert bed.stat().st_size==3+nb*full_bim
 d=np.memmap(bed,dtype=np.uint8,mode="r",offset=3,shape=(full_bim,nb))
 codes=np.array([0,np.nan,1,2])
 st={}
 sd={}
 for s,i in lookup.items():
  dose=codes[((d[i,:,None] >> np.array([0,2,4,6],dtype=np.uint8))&3).reshape(-1)[:n]]
  if np.count_nonzero(np.isfinite(dose))>=100 and np.nanstd(dose)>0:
   st[s]=dose
 by_chr=defaultdict(list)
 for s in st:
  by_chr[info[s][0]].append(s)
 idx={}
 for ch,x in by_chr.items():
  x.sort(key=lambda s:info[s][1])
  idx[ch]=(x,np.array([info[s][1] for s in x]))
 groups={}
 g0={}
 member=[]
 for lead_id in order:
  if lead_id in g0:continue
  ch,bp,*_=info[lead_id]
  group=f"HM3_{ch:02d}_{len(groups)+1:04d}"
  g0[lead_id]=group
  members=[lead_id]
  rr={lead_id:1.0 if lead_id in st else np.nan}
  if lead_id in st:
   x,pos=idx[ch]
   a,b=np.searchsorted(pos,[bp-WINDOW,bp+WINDOW+1])
   ids=[s for s in x[a:b] if s not in g0]
   if ids:
    X=np.stack([st[s] for s in ids])
    Y=np.broadcast_to(st[lead_id],X.shape)
    good=np.isfinite(X)&np.isfinite(Y)
    nn=good.sum(axis=1)
    xx=np.where(good,X,0.); yy=np.where(good,Y,0.)
    vx=np.sum(xx*xx,axis=1)-np.sum(xx,axis=1)**2/np.maximum(nn,1)
    vy=np.sum(yy*yy,axis=1)-np.sum(yy,axis=1)**2/np.maximum(nn,1)
    cv=np.sum(xx*yy,axis=1)-np.sum(xx,axis=1)*np.sum(yy,axis=1)/np.maximum(nn,1)
    r2=(cv*cv)/np.where((vx>0)&(vy>0),vx*vy,np.inf)
    for i in np.flatnonzero((nn>=100)&(r2>=R2)):
     s=ids[i]
     rr[s]=r2[i]
     members.append(s);g0[s]=group
  groups[group]=(lead_id,members)
  for s in members:
   member.append([group,lead_id,s,ch,info[s][1],rr[s] if s in st else "",int(s in st)])
 assert len(g0)==len(info)
 rows=[]
 for group,(l,x) in groups.items():
  h=[w for s in x for w in by[s]]
  factors=sorted({z["factor"] for z in h},key=lambda s:int(s[1:]))
  for factor in factors:
   rr=[z for z in h if z["factor"]==factor]
   best=min(rr,key=lambda z:(float(z["P"]),z["SNP"]))
   ch,bp,a1,a2=info[l]
   rows.append([group,l,ch,bp,a1,a2,"LD_CLUMP_1MB_R2_0.10" if l in st else "LD_UNRESOLVED",
      min(info[s][1] for s in x),max(info[s][1] for s in x),len(x),len(factors),";".join(factors),
      factor,best["SNP"],best["A1"],best["A2"],best["beta"],best["SE"],best["P"],best["BH"],best["BY"],
      sum(int(z["GW"]) for z in rr),sum(int(z["FDR"]) for z in rr)])
 emit(ROOT/"PHASE3L_LOCUS_SUMMARY.tsv",rows,
   ["locus_id","locus_lead_SNP","CHR","lead_BP_GRCh37","lead_A1","lead_A2","LD_status","start_BP","end_BP","n_distinct_SNP",
    "n_primary_factors","primary_factors","factor","factor_lead_SNP","A1","A2","beta","SE","P","BH_q","BY_q","n_P_le_5e_8","n_BH_le_05"])
 out=ROOT/"evidence/ld_membership.tsv.gz"
 import gzip
 with gzip.open(out,"wt",encoding="ascii",newline="",compresslevel=5) as f:
  w=csv.writer(f,delimiter="\t",lineterminator="\n");w.writerow(["locus_id","lead_SNP","SNP","CHR","BP","r2_to_lead","with_EUR_dosage"]);w.writerows(member)
 stats=dict(n_EUR=n,records_in_reference=full_bim,union_hit_SNPs=len(info),union_with_LD=len(st),clusters_total=len(groups),
     resolved_clumps=sum(l in st for l,x in groups.values()),unresolved=sum(l not in st for l,x in groups.values()),
     multi_factor_clumps=len({row[0] for row in rows if row[6]=="LD_CLUMP_1MB_R2_0.10" and row[10]>1}),
     trait_factor_rows=len(rows),window_bp=WINDOW,r2_threshold=R2,ref_panel="PUMAS 1KG Phase III EUR QC",
     reference={str(PREFIX.with_suffix(a)):sha(PREFIX.with_suffix(a)) for a in (".fam",".bim",".bed")})
 (ROOT/"evidence/locus_QC.json").write_text(json.dumps(stats,indent=2)+"\n",encoding="utf-8")
 print(json.dumps({k:v for k,v in stats.items() if k!="reference"}))
if __name__=="__main__":main()
