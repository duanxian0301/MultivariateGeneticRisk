import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import csv, hashlib, json, time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from scipy.special import ndtr, log_ndtr
ROOT=Path("PHASE3L")
OBJ=ROOT/"objects"
BATCH=OBJ/"batches"
WORKERS=8
SPAN=16384
SUB=512
state={}
def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()
def load_model():
    load=np.loadtxt(OBJ/"L.tsv")
    phi=np.loadtxt(OBJ/"Phi.tsv")
    diag=np.loadtxt(OBJ/"diagI.tsv")
    intercept=np.loadtxt(OBJ/"R.tsv")
    assert load.shape==(84,17) and np.linalg.matrix_rank(load)==17
    assert np.linalg.eigvalsh(phi).min()>0 and np.linalg.eigvalsh(intercept).min()>0
    return load,np.linalg.inv(phi),np.sqrt(diag),intercept
def dwls(beta,se,af,model):
    L,phi_inv,gc,R=model
    s=se*gc
    design=L[None,:,:]/s[:,:,None]
    Xt=design.transpose(0,2,1)
    info=Xt @ design
    # Original GenomicSEM SNP-moment factors v cancel from both solution and sandwich.
    W=np.linalg.solve(info,Xt)
    est=(W @ (beta/s)[:,:,None])[:,:,0]
    sd=np.sqrt(np.sum((W @ R)*W,axis=2))
    zz=np.abs(est/sd)
    p=2*ndtr(-zz)
    logp=np.log(2)+log_ndtr(-zz)
    v=2*af.mean(axis=1)*(1-af.mean(axis=1))
    margin=1-v*np.einsum("ni,ij,nj->n",est,phi_inv,est)
    assert np.isfinite(est).all() and np.isfinite(sd).all() and (sd>0).all()
    assert np.isfinite(logp).all() and ((p>=0)&(p<=1)).all()
    return est,sd,p,logp,margin,af.ptp(axis=1) if hasattr(af,"ptp") and np.__version__.startswith("1.") else np.ptp(af,axis=1)
def tab(path):
    with Path(path).open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))
def pilot(ids,model):
    d=tab("PHASE3I/objects/pilot_sumstats.tsv")
    e=tab("PHASE3K/evidence/SNP_528_ALL17.tsv")
    k={(r["SNP"],int(r["factor"])):r for r in e}
    values=[np.array([[float(r[f"{key}.{j}"]) for j in ids] for r in d]) for key in ("beta","se","af")]
    est,sd,p,_,_,_=dwls(*values,model)
    nb=np.array([[float(k[r["SNP"],j]["beta"]) for j in range(1,18)] for r in d])
    ns=np.array([[float(k[r["SNP"],j]["SE"]) for j in range(1,18)] for r in d])
    npv=np.array([[float(k[r["SNP"],j]["P"]) for j in range(1,18)] for r in d])
    ds=np.array([np.max(abs(est-nb)),np.max(abs(sd-ns)),np.max(abs(p-npv))])
    assert (ds<1e-9).all(),ds
    flipped=dwls(-values[0],values[1],1-values[2],model)
    assert np.max(abs(est+flipped[0]))<1e-10 and np.max(abs(sd-flipped[1]))<1e-10
    return [len(d),*ds.tolist(),np.max(abs(est+flipped[0]))]
def init(ids,n,key):
    state["input"]=[np.memmap(OBJ/"input"/f"{t}.bin",dtype="<f8",mode="r",shape=(n,3)) for t in ids]
    state["key"]=key
    state["model"]=load_model()
def batch_main(interval):
    start,stop=interval
    path=BATCH/f"{start:08d}_{stop:08d}.npz"
    done=path.with_suffix(".sha.json")
    if path.exists() and done.exists():
        r=json.loads(done.read_text())
        if r["input_fingerprint"]==state["key"] and sha(path)==r["sha256"]:
            return r|{"reused":True}
        raise RuntimeError(f"Checkpoint mismatch: {path}")
    vals=[]
    n_invalid=0
    for a in range(start,stop,SUB):
        b=min(a+SUB,stop)
        x=np.stack([m[a:b] for m in state["input"]],axis=1)
        keep=np.isfinite(x).all(axis=(1,2)) & (x[:,:,1]>0).all(axis=1)
        n_invalid+=len(keep)-int(keep.sum())
        if keep.any():
            y=x[keep]
            vals.append((np.arange(a,b)[keep],*dwls(y[:,:,0],y[:,:,1],y[:,:,2],state["model"])))
    if not vals: raise RuntimeError("Entire batch fails marginal-input QC")
    i,est,se,p,logp,mar,spread=[np.concatenate(xx) for xx in zip(*vals)]
    temp=path.with_suffix(".npz.tmp")
    with temp.open("wb") as f:np.savez(f,i=i,beta=est,se=se,p=p,logp=logp,margin=mar,spread=spread)
    os.replace(temp,path)
    r={"batch":path.name,"start":start,"stop_exclusive":stop,"rows":len(i),"n_invalid_input":n_invalid,
       "conditional_phi_nonpositive":int((mar<=0).sum()),"min_conditional_margin":float(mar.min()),
       "frequency_spread_gt_010":int((spread>.10).sum()),"sha256":sha(path),"input_fingerprint":state["key"]}
    tmp=done.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(r,sort_keys=True),encoding="utf-8")
    os.replace(tmp,done)
    return r|{"reused":False}
if __name__=="__main__":
    ids=[x["trait"] for x in tab(ROOT/"evidence/frozen_traits.tsv")]
    with (OBJ/"ref.tsv").open(encoding="utf-8") as f:n=sum(1 for _ in f)-1
    ts=time.time()
    for _ in range(240):
        if all((OBJ/"input"/f"{t}.qc.tsv").exists() for t in ids):break
        time.sleep(2)
    deps=[Path(__file__),OBJ/"ref.tsv",*(OBJ/a for a in ("L.tsv","Phi.tsv","diagI.tsv","R.tsv")),
          *(OBJ/"input"/f"{t}.bin" for t in ids)]
    assert all(p.is_file() for p in deps)
    hashes=[sha(p) for p in deps]
    fp=hashlib.sha256("".join(hashes).encode()).hexdigest()
    with (ROOT/"evidence/input_fingerprint.tsv").open("w",newline="") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n");w.writerow(["path","sha256"])
        w.writerows(zip(deps,hashes))
    q=pilot(ids,load_model())
    with (ROOT/"evidence/pilot_equivalence.tsv").open("w",newline="") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(["n_SNP","max_beta_error","max_SE_error","max_P_error","max_allele_flip_error"]);w.writerow(q)
    print("pilot validated",q,"input rows",n,flush=True)
    with ProcessPoolExecutor(max_workers=WORKERS,initializer=init,initargs=(ids,n,fp)) as x:
        files=list(x.map(batch_main,[(a,min(a+SPAN,n)) for a in range(0,n,SPAN)]))
    assert sum(r["rows"]+r["n_invalid_input"] for r in files)==n
    with (ROOT/"evidence/batch_manifest.tsv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=files[0].keys(),delimiter="\t",lineterminator="\n")
        w.writeheader();w.writerows(files)
    print("completed",len(files),"batches",sum(r["rows"] for r in files),"elapsed",time.time()-ts,flush=True)
