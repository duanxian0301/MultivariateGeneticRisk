import csv,json,hashlib,math,sys,time,threading
from concurrent.futures import ThreadPoolExecutor,as_completed
from pathlib import Path
import requests
from scipy.stats import norm
sys.path.insert(0,str(Path("PHASE3O/scripts").resolve()))
from pan_query import idx_read,chunks,blocks,manifests,https
D=Path("PHASE3P_R"); W=D/"work"; Q=W/"queries"; Q.mkdir(exist_ok=True)
C=Path("PHASE3P/work/cache"); OLD=Path("PHASE3P/work/queries")
G=threading.local()
def rows(path):
    with open(path,encoding="utf-8-sig",newline="") as f: return list(csv.DictReader(f,delimiter="\t"))
def save(path,rr):
    if not rr:return
    keys=list(dict.fromkeys(k for r in rr for k in r))
    temp=path.with_suffix(".partial")
    with temp.open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=keys,delimiter="\t",lineterminator="\n")
        w.writeheader(); w.writerows(rr)
    temp.replace(path)
def get(url,limit,span=None):
    if not hasattr(G,"session"):G.session=requests.Session()
    headers={"Accept-Encoding":"identity"}
    if span:headers["Range"]=f"bytes={span[0]}-{span[1]}"
    z=url+(f"?bytes={span[0]}-{span[1]}" if span else "")
    for a in range(5):
        try:
            with G.session.get(z,headers=headers,stream=True,timeout=(8,18)) as r:
                if r.status_code==429:
                    retry=r.headers.get("Retry-After","3")
                    time.sleep(min(int(retry) if retry.isdigit() else 3,20));continue
                r.raise_for_status()
                if span and (r.status_code!=206 or not r.headers.get("Content-Range","").startswith(f"bytes {span[0]}-{span[1]}/")):
                    raise ValueError("unhonoured Range")
                b=r.raw.read(limit+1)
                if len(b)>limit or (span and len(b)!=span[1]-span[0]+1):raise ValueError("range byte mismatch")
                return b,r.headers
        except Exception as e:last=str(e);time.sleep(.3*(a+1))
    raise RuntimeError(last if 'last' in locals() else "HTTP 429")
def init(t):
    name,m=t;url=https(m["aws_path"]);ind=https(m["aws_path_tabix"])
    h=C/(name+".header.bgzf"); f=C/(name+".tbi")
    total=int(m["size_in_bytes"])
    assert h.is_file() and f.is_file(), "Read-only Phase 3P cache missing"
    vb=f.read_bytes()
    md=hashlib.md5(vb).hexdigest()
    official=m["md5_hex_tabix"]
    assert md==official,(name,md,official)
    cols=next(x for _,x in blocks(h.read_bytes())).splitlines()[0].decode().lstrip("#").split("\t")
    for k in ["chr","pos","ref","alt","beta_EUR","se_EUR","neglog10_pval_EUR","af_EUR","low_confidence_EUR"]:
        assert k in cols,(name,k)
    return dict(trait=name,field=m["phenocode"],N=m["n_cases_EUR"],trait_qc=m["phenotype_qc_EUR"],url=url,index_URL=ind,
        index_bytes=len(vb),index_MD5=md,bytes=total,cols=cols,idx=idx_read(vb))

# Merge overlapping compressed ranges per trait and retain only exact target coordinates.
def build(meta, targets):
    spans=[]
    for row in targets:
        n=row["SNP"]; c=int(row["CHR"]); p=int(row["BP"])
        for a,b in chunks(meta["idx"],c,p):
            start=a>>16; stop=min(meta["bytes"]-1,(b>>16)+(65535 if b&65535 else -1))
            if start<=stop and stop-start<4_000_000:spans.append((start,stop,(c,p,n)))
    out=[]
    for start,stop,key in sorted(spans):
        if out and start<=out[-1][1] and max(stop,out[-1][1])-out[-1][0]+1<4_000_000:
            out[-1][1]=max(stop,out[-1][1]);out[-1][2].add(key)
        else:out.append([start,stop,{key}])
    return out
def region(job):
    trait,meta,a,b,keys=job
    wanted={(str(c).encode(),str(p).encode()): (c,p,s) for c,p,s in keys}
    out={}
    try:
        data,hh=get(meta["url"],b-a+1,(a,b))
        buf=b"".join(bb for _,bb in blocks(data))
        for record in buf.splitlines():
            c,sep,v=record.partition(b"\t")
            if not sep:continue
            bp,sep,v=v.partition(b"\t")
            k=wanted.get((c.removeprefix(b"chr"),bp))
            if k is not None:out.setdefault(k[2],set()).add(record)
        return trait,keys,out,len(data),""
    except Exception as e:return trait,keys,{},0,str(e)
def extract(meta,t,x,failed):
    ea,oa=t["A1"],t["A2"]; sn=t["SNP"]
    base=dict(SNP=sn,trait=meta["trait"],phenocode=meta["field"],CHR=t["CHR"],BP=t["BP"],build="GRCh37",
            target_A1=ea,target_A2=oa,N_EUR=meta["N"],N_scope="PHENOTYPE_MANIFEST_NOT_VARIANT_SPECIFIC",
            trait_QC_EUR=meta["trait_qc"],n_coordinate_rows=len(x),status="NO_ALLELE_MATCH" if x else "RANGE_FAILED" if failed else "NO_POINT_RECORD")
    valid=[]
    for record in x:
        bits=record.decode().split("\t")
        assert len(bits)==len(meta["cols"])
        z=dict(zip(meta["cols"],bits))
        ref,alt=z["ref"],z["alt"]
        if {ref,alt}!={ea,oa}:continue
        if z.get("rsid","") not in ("",".","NA") and sn not in z["rsid"].split(","):continue
        valid.append(z)
    if len(valid)!=1:
        if len(valid)>1:base["status"]="AMBIGUOUS_DUPLICATE"
        if failed:base["query_error"]=failed
        return base
    z=valid[0]
    ref,alt=z["ref"],z["alt"]
    base.update(REF=ref,ALT=alt,source_EA=alt,source_OA=ref,ref_alt_orientation="DIRECT_SAME_BUILD_FORWARD",
       beta_neglog10_P_source=z["neglog10_pval_EUR"],source_low_confidence=z["low_confidence_EUR"])
    try:
        b,se,lp,f=(float(z[k]) for k in ("beta_EUR","se_EUR","neglog10_pval_EUR","af_EUR"))
        assert all(math.isfinite(x) for x in (b,se,lp,f)) and se>0 and lp>=0 and 0<=f<=1
    except (ValueError,AssertionError):
        base["status"]="NONFINITE_OR_MISSING_EUR";return base
    zb=b/se
    model_lp=-(math.log(2)+norm.logsf(abs(zb)))/math.log(10)
    ok=abs(lp-model_lp)<=1/math.log(10)
    orient=1 if alt==ea else -1
    base.update(beta_ALT=b,SE_EUR=se,P_EUR=10**(-lp),beta_A1=b*orient,EAF_A1=f if orient==1 else 1-f,
       switch_alleles=int(orient==-1), P_check=int(ok),neglog10_P_diff=lp-model_lp,
       status="LOW_CONFIDENCE" if z["low_confidence_EUR"] in {"true","True","1"} else "OK" if z["low_confidence_EUR"]=="false" else "UNAVAILABLE_CONFIDENCE")
    return base
def main(scope):
    source=rows("PHASE3O/PHASE3O_DOWNLOAD_PLAN.tsv")
    names=[r["trait"] for r in source if r["resource_id"]=="PAN_UKB"]
    assert len(names)==len(set(names))==25
    mm=manifests()
    wanted=rows(W/(scope+"_targets.tsv"))
    u={r["SNP"]:r for r in wanted}
    if not u:return
    allmeta={}
    with ThreadPoolExecutor(10) as jobs:
        for meta in jobs.map(init,[(n,mm[n]) for n in names]):allmeta[meta["trait"]]=meta
    save(W/"query_manifest.tsv",[{k:v for k,v in m.items() if k not in {"idx","cols"}} for m in allmeta.values()])
    report=[]; todo=[]
    remain={}
    for trait,m in allmeta.items():
        f=Q/(scope+"_"+trait+".tsv")
        # Fully successful trait checkpoints are reused.
        if f.is_file():
            old=rows(f)
            assert set(r["SNP"] for r in old)==set(u)
            if not any(r["status"]=="RANGE_FAILED" for r in old):
                report.append(dict(trait=trait,n_ranges=0,selected_bytes=0,downloaded_bytes=0,reused=1))
                continue
            targets=[u[r["SNP"]] for r in old if r["status"]=="RANGE_FAILED"]
        else:
            cached=OLD/("primary_"+trait+".tsv")
            old=[r for r in rows(cached) if r["SNP"] in u and r["status"]=="OK"] if cached.is_file() else []
            already={r["SNP"] for r in old}
            for r in old:
                a=u[r["SNP"]]
                assert (r["CHR"],r["BP"],r["target_A1"],r["target_A2"])==(a["CHR"],a["BP"],a["A1"],a["A2"])
            targets=[r for k,r in u.items() if k not in already]
        rr=build(m,targets)
        vol=sum(b-a+1 for a,b,k in rr)
        if vol>500_000_000:raise RuntimeError(f"{trait} planned range bytes {vol} exceeds 500 MB")
        print(scope,trait,"ranges",len(rr),"targeted bytes",vol,flush=True)
        remain[trait]={"n":len(rr),"data":{},"failed":{},"net":0,"planned":vol,"ranges":len(rr),"old":
           {r["SNP"]:r for r in old} if old else {},"reused_old":len(old),"new":targets}
        for a,b,k in rr:todo.append((trait,m,a,b,k))
    def finish(t,rr):
        m=allmeta[t]
        for x in rr["new"]:
            s=x["SNP"]; rr["old"][s]=extract(m,x,rr["data"].get(s,set()),rr["failed"].get(s,""))
        save(Q/(scope+"_"+t+".tsv"),[rr["old"][s] for s in u])
        report.append(dict(trait=t,n_ranges=rr["ranges"],selected_bytes=rr["planned"],downloaded_bytes=rr["net"],reused=0,reused_previous_rows=rr["reused_old"]))
        print("DONE",scope,t,"failed SNP",sum(r["status"]=="RANGE_FAILED" for r in rr["old"].values()),flush=True)
    for t,x in remain.items():
        if x["n"]==0:finish(t,x)
    with ThreadPoolExecutor(40) as workers:
        for z in as_completed([workers.submit(region,j) for j in todo]):
            t,kk,record,vol,error=z.result()
            rr=remain[t]; rr["n"]-=1;rr["net"]+=vol
            for s,data in record.items():rr["data"].setdefault(s,set()).update(data)
            if error:
                for _,_,s in kk:rr["failed"][s]=error
            if rr["n"]==0:finish(t,rr)
    save(W/("transfer_"+scope+".tsv"),report)
if __name__=="__main__": main(sys.argv[1] if len(sys.argv)>1 else "locus")
