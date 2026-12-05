import csv,gzip,hashlib,io,os
from pathlib import Path
import numpy as np
from scipy.special import log_ndtr
from scipy.special import digamma
ROOT=Path("PHASE3L")
OBJ=ROOT/"objects"
primary=np.array([0,1,2,3,4,5,6,7,9])
other=np.array([i for i in range(17) if i not in primary])
def sha(path):
 with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def read(path):
 with path.open(encoding="utf-8-sig",newline="") as f:return list(csv.DictReader(f,delimiter="\t"))
def write(path,data,header):
 with path.open("w",encoding="utf-8",newline="") as f:
  a=csv.writer(f,delimiter="\t",lineterminator="\n");a.writerow(header);a.writerows(data)
def pack_log_bh(p):
 flat=p.reshape(-1)
 s=np.argsort(flat,kind="stable")
 y=flat[s]+np.log(len(s))-np.log(np.arange(1,len(s)+1))
 vals=np.minimum(0,np.minimum.accumulate(y[::-1])[::-1])
 ret=np.empty_like(flat)
 ret[s]=vals
 return ret.reshape(p.shape)
def num(v):return format(float(v),".12g")
def main():
 manifest=read(ROOT/"evidence/batch_manifest.tsv")
 parts=[]
 for v in manifest:
  f=OBJ/"batches"/v["batch"]
  assert sha(f)==v["sha256"]
  with np.load(f) as x:parts.append(tuple(x[k].copy() for k in ("i","beta","se","p","logp","margin","spread")))
 ix,B,SE,P,LP,margin,spread=[np.concatenate(list(x),axis=0) for x in zip(*parts)]
 keys=read(OBJ/"ref.tsv")
 assert len(ix)==len(set(ix)) and np.all(np.diff(ix)>0) and len(keys)==len(ix)
 ref=[keys[i] for i in ix]
 assert np.isfinite(B).all() and np.isfinite(SE).all() and np.all(SE>0)
 assert np.max(abs(np.log(2)+log_ndtr(-abs(B/SE))-LP))<1e-12
 assert ((P>0)&(P<=1)).all() and (margin>0).all()
 for row in ref: assert row["A1"] in "ACGT" and row["A2"] in "ACGT" and row["A1"]!=row["A2"]
 Q=pack_log_bh(LP[:,primary])
 nh=Q.size
 harm=digamma(nh+1)+np.euler_gamma
 BY=np.minimum(Q+np.log(harm),0)
 counts=[];sig=[]
 for c,j in enumerate(primary):
  mask=(LP[:,j]<=np.log(5e-8)) | (Q[:,c]<=np.log(.05))
  n1=int(np.sum(LP[:,j]<=np.log(5e-8)))
  counts.append([f"F{j+1}",len(B),n1,int((Q[:,c]<=np.log(.05)).sum()),int((BY[:,c]<=np.log(.05)).sum()),
                 ref[LP[:,j].argmin()]["SNP"],P[:,j].min(),(B[:,j]/SE[:,j]).min(),(B[:,j]/SE[:,j]).max()])
  for i in np.flatnonzero(mask):
   a=ref[i]
   sig.append([a["SNP"],a["CHR"],a["BP"],a["A1"],a["A2"],f"F{j+1}",num(B[i,j]),num(SE[i,j]),num(P[i,j]),
      num(np.exp(Q[i,c])),num(np.exp(BY[i,c])),int(LP[i,j]<=np.log(5e-8)),int(Q[i,c]<=np.log(.05))])
 write(ROOT/"evidence/significance_by_factor.tsv",counts,
       ["factor","n_SNP","p_le_5e_8","BH_q_le_05","BY_q_le_05","top_SNP","min_P","min_Z","max_Z"])
 write(OBJ/"significant.tsv",sig,["SNP","CHR","BP","A1","A2","factor","beta","SE","P","BH","BY","GW","FDR"])
 print("GW/FDR candidate hits",len(sig),"global tests",nh,flush=True)
 del BY
 filedefs=[("PHASE3L_PRIMARY_GWAS.tsv.gz",primary,True),("PHASE3L_EXPLORATORY_GWAS.tsv.gz",other,False)]
 basefields=["SNP","CHR","BP","A1","A2"]
 output_qc=[]
 for name,idx,include_q in filedefs:
  dest=ROOT/name; tmp=dest.with_suffix(".gz.tmp")
  cols=basefields+["conditional_Phi_margin","EAF_spread"]
  for j in idx:cols += [f"F{j+1}_{a}" for a in (("BETA","SE","P","BH") if include_q else ("BETA","SE","P"))]
  parts=[]
  for c,j in enumerate(idx):
   parts.extend([B[:,j],SE[:,j],P[:,j]])
   if include_q:parts.append(np.exp(Q[:,c]))
  full=np.column_stack([margin,spread,*parts])
  with gzip.open(tmp,"wt",encoding="ascii",compresslevel=3,newline="") as f:
   f.write("\t".join(cols)+"\n")
   for i in range(0,len(ref),4096):
    j=min(i+4096,len(ref))
    h=[tuple(r[a] for a in basefields) for r in ref[i:j]]
    buf=io.StringIO()
    np.savetxt(buf,full[i:j],fmt="%.12g",delimiter="\t")
    f.writelines("\t".join(t)+"\t"+s for t,s in zip(h,buf.getvalue().splitlines(keepends=True),strict=True))
  os.replace(tmp,dest)
  # Read the gzip to EOF (CRC), and compare all metadata and numeric fields.
  max_numeric=0;max_log_p=0;n_rows=0
  with gzip.open(dest,"rt",encoding="ascii",newline="") as f:
   assert f.readline().rstrip("\n").split("\t")==cols
   for i in range(0,len(ref),4096):
    j=min(i+4096,len(ref));numeric=[]
    for k in range(i,j):
     line=f.readline()
     assert line
     s=line.rstrip("\n").split("\t",5)
     assert s[:5]==[ref[k][a] for a in basefields]
     numeric.append(s[5])
    A=np.fromstring("\t".join(numeric),dtype=float,sep="\t").reshape(j-i,-1)
    assert A.shape==full[i:j].shape
    max_numeric=max(max_numeric,float(np.max(abs(A-full[i:j]))))
    assert np.allclose(A,full[i:j],rtol=6e-12,atol=0)
    m=4 if include_q else 3
    err=np.abs(np.log(2)+log_ndtr(-np.abs(A[:,2::m]/A[:,3::m]))-np.log(A[:,4::m]))
    max_log_p=max(max_log_p,float(err.max()))
    n_rows+=j-i
   assert f.readline()==""
  assert max_log_p<1e-7
  output_qc.append([name,n_rows,len(cols),len(idx),dest.stat().st_size,sha(dest),max_numeric,max_log_p,"PASS"])
  print(name,n_rows,flush=True)
 write(ROOT/"evidence/output_verification.tsv",output_qc,
    ["file","n_SNP","n_fields","n_paths","bytes","sha256","max_abs_numeric_write_diff","max_logp_recompute_diff","verification"])
if __name__=="__main__":
 main()
