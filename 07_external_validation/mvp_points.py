import os
import csv,math,time,struct,threading,json,zlib
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from collections import defaultdict
import numpy as np
import requests
from scipy.stats import norm
from pyliftover import LiftOver
D=Path("PHASE3P_R"); W=D/"work"
F=["F1","F2","F3","F4","F5","F6","F7","F8","F10"]
def read(p):
    with open(p,encoding="utf-8-sig",newline="") as f:return list(csv.DictReader(f,delimiter="\t"))
def write(p,rr):
    keys=list(dict.fromkeys(k for r in rr for k in r))
    with p.open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=keys,delimiter="\t",lineterminator="\n");w.writeheader();w.writerows(rr)
GW=Path("PHASE3L")
cols="SNP_ID chrom pos ref alt ea taf num_samples beta sebeta pval r2 q_pval i2 direction".split()
class PointFile:
    def __init__(self,u,size):
        self.url=u;self.size=size;self.bytes=0;self.session=requests.Session();self.requests=0
    def get(self,a,b):
        a=max(0,a);b=min(self.size-1,b)
        if a>b or b-a+1>800000:raise ValueError((a,b,"range cap"))
        cr=f"bytes {a}-{b}/{self.size}"
        for k in range(5):
            try:
                u=self.url+f"?bytes={a}-{b}"+(f"&retry={k}" if k else "")
                with self.session.get(u,headers={"Range":f"bytes={a}-{b}","Accept-Encoding":"identity"},
                                      timeout=(10,17),stream=True) as r:
                    r.raise_for_status()
                    if r.status_code!=206 or r.headers.get("Content-Range")!=cr:raise ValueError("Range response")
                    buf=r.raw.read(b-a+2)
                if len(buf)!=b-a+1:raise ValueError("short/noncompliant range")
                self.bytes+=len(buf);self.requests+=1
                if self.bytes>25_000_000:raise ValueError("per test byte cap")
                return buf
            except Exception as e:err=str(e); time.sleep(2+k)
        raise RuntimeError(err)
    def decode(self,a,b):
        buf=self.get(a,b)
        pos=0;z=[]
        while pos+18<len(buf):
            i=buf.find(b"\x1f\x8b\x08\x04",pos)
            if i<0 or i+18>len(buf):break
            pos=i+4
            if buf[i+12:i+14]!=b"BC":continue
            es=struct.unpack_from("<H",buf,i+16)[0]+1
            if es<28:continue
            if i+es>len(buf):continue
            try:raw=zlib.decompress(buf[i:i+es],31)
            except zlib.error:continue
            z.append(raw);pos=i+es
        out=[]
        if not z:return out
        pieces=b"".join(z).splitlines()
        if a==0:
            assert pieces[0].decode().strip().split("\t")==cols
        for ln in pieces[1:-1]:
            p=ln.decode().split("\t")
            if len(p)!=15 or not(p[1].isdigit() and p[2].isdigit()):continue
            out.append(((int(p[1]),int(p[2])),p))
        k=[x[0] for x in out]
        if any(a>b for a,b in zip(k,k[1:])):raise ValueError("Coordinate order not terminal-sorted")
        return out
    def point(self,coord,snp):
        l,h=0,self.size-1
        for it in range(25):
            if h-l<=450000:
                a=l-65536;b=h+131072
                obs=self.decode(max(0,a),min(self.size-1,b))
                if not obs or not obs[0][0]<=coord<=obs[-1][0]:return "COORDINATE_OUTSIDE_COMPLETE_LOCAL_WINDOW",[]
                sub=[dict(zip(cols,x)) for k,x in obs if k==coord and x[0]==snp]
                return "EXACT" if sub else "RSID_ABSENT_AT_COORDINATE",sub
            m=(l+h)//2
            obs=self.decode(m,min(self.size-1,m+131071))
            if not obs:raise ValueError("No complete BGZF in probe")
            start=obs[0][0]; final=obs[-1][0]
            if start<=coord<=final:
                sub=[dict(zip(cols,x)) for k,x in obs if k==coord and x[0]==snp]
                if sub:return "EXACT",sub
                # A SNP at the same coordinate may lie across the compressed boundary.
                if start==coord or final==coord:
                    obs=self.decode(max(0,m-65536),min(self.size-1,m+196607))
                    sub=[dict(zip(cols,x)) for k,x in obs if k==coord and x[0]==snp]
                return "EXACT" if sub else "RSID_ABSENT_AT_COORDINATE",sub
            if coord<start:h=min(h,m+131071)
            else:l=max(l,m-65536)
        return "BINARY_SEEK_NOT_CONVERGED",[]
mvp={t["trait"]:t for t in read("PHASE3O/PHASE3O_DOWNLOAD_PLAN.tsv") if t["resource_id"]=="MVP_GIA_EUR"}
pan={t["trait"] for t in read("PHASE3O/PHASE3O_DOWNLOAD_PLAN.tsv") if t["resource_id"]=="PAN_UKB"}
common=pan&set(mvp); assert common
traits=[r["trait"] for r in read(GW/"evidence/frozen_traits.tsv")]
load=np.loadtxt(GW/"objects/L.tsv")/np.sqrt(np.diag(np.loadtxt("PHASE3O/work/S.tsv")))[:,None]
frozen=read(GW/"PHASE3L_410_LOCUS_DETAIL.tsv")
foc=[dict(scope="PRIORITY_8",factor=x["genetic_factor"],SNP=x["genetic_lead"],CHR=int(x["CHR"]),BP=int(x["BP"]),
          A1=x["genetic_A1"],A2=x["genetic_A2"],P=float(x["genetic_P"])) for x in read("PHASE3O/work/frozen_candidate_panel.tsv")]
# No external P determines choice of the secondary assay or axis sentinel.
for f in F:
    r=min((r for r in frozen if r["factor"]==f),key=lambda x:(float(x["factor_lead_P"]),x["locus_id"]))
    foc.append(dict(scope="TOP_INTERV_SENTINEL_BY_AXIS",factor=f,SNP=r["factor_lead_SNP"],CHR=int(r["CHR"]),
         BP=int(r["factor_lead_position"]),A1=r["factor_lead_effect_allele"],A2=r["factor_lead_other_allele"],P=float(r["factor_lead_P"])))
lo=LiftOver(os.environ.get("INTERVAL_HG19TOHG38_OVER_CHAIN_GZ", "references/hg19ToHg38.over.chain.gz"))
for r in foc:
    q=lo.convert_coordinate(f"chr{r['CHR']}",r["BP"]-1)
    z=[x for x in q if x[0]==f"chr{r['CHR']}" and x[2]=="+"]
    r["BP38"]=z[0][1]+1 if len(z)==1 else ""
# Use a held-out known rsID for build discrimination with authoritative release bytes.
p0=next(r for r in foc if r["SNP"]=="rs3769598")
src=mvp["RDW"]
proof=W/"mvp_verified_build.json"
if proof.is_file():
    build=json.loads(proof.read_text())["build"]
else:
    rd=PointFile(src["official_URL"],int(src["expected_bytes"]))
    build_check={}
    for ver,b in (("GRCh37",p0["BP"]),("GRCh38",p0["BP38"])):
        if b:
            status,rr=rd.point((p0["CHR"],b),p0["SNP"])
            build_check[ver]=dict(position=b,status=status,n_exact=len(rr))
    valid=[k for k,a in build_check.items() if a["n_exact"]==1]
    require=lambda x,msg: x or (_ for _ in ()).throw(RuntimeError(msg))
    require(len(valid)==1,("Cannot discriminate MVP build",build_check))
    build=valid[0]
    (W/"mvp_verified_build.json").write_text(json.dumps(dict(variant=p0["SNP"],build=build,checks=build_check,
        resource="MVP EUR GIA official dbGaP rather than PheWeb",lookup_bytes=rd.bytes),indent=2))
    print("MVP frozen build",build,build_check,flush=True)
def pair(x):
    r,m=x; nm=m["trait"]
    u=PointFile(m["official_URL"],int(m["expected_bytes"]))
    q=r["BP"] if build=="GRCh37" else r["BP38"]
    result=dict(**r,trait=nm,source_build=build,queried_BP=q,study=m["endpoint"],data_url=u.url,
                source_cohort="US Million Veteran Program GIA EUR",trait_definition="EHR longitudinal mean, IRNT",
                metadata_trait_N=m["EUR_N"],second_cohort="SEPARATE_RECRUITMENT_FROM_UKB_AND_INTERVAL")
    try:
        stat,rr=u.point((r["CHR"],q),r["SNP"]) if q else ("AMBIGUOUS_LIFTOVER",[])
        result["status"]=stat
        if len(rr)==1:
            a=rr[0]; ea,ref,alt=a["ea"],a["ref"],a["alt"]
            assert {ea,alt if ea==ref else ref}=={ref,alt}
            if {r["A1"],r["A2"]}!={ref,alt} or {ref,alt} in ({"A","T"},{"C","G"}):
                result["status"]="ALLELE_MISMATCH_OR_AMBIGUOUS"
            else:
                B,SE,P=[float(a[x]) for x in ("beta","sebeta","pval")]
                sign=1 if ea==r["A1"] else -1
                zcalc=B/SE
                lp0=math.log(2)+norm.logsf(abs(zcalc))
                chk=abs(lp0-math.log(max(P,1e-321)))<=1 if P>0 else lp0<-739
                result.update(status="EXACT_ALLELES",REF=ref,ALT=alt,EA=ea,OA=alt if ea==ref else ref,
                    beta_EA=B,beta_A1=B*sign,SE=SE,Z_A1=zcalc*sign,P_external=P,INFO_r2=a["r2"],
                    N_variant=a["num_samples"],P_Wald_log_agreement=int(chk))
        elif len(rr)>1: result["status"]="DUPLICATE_EXACT_RSID"
    except Exception as e:result.update(status="QUERY_FAILED",error=str(e))
    result.update(net_bytes=u.bytes,range_requests=u.requests)
    return result
jobs=[]
for x in foc:
    ax=int(x["factor"][1:])-1
    for nm in sorted(common,key=lambda k:(-abs(load[traits.index(k),ax]),k))[:3]:
        jobs.append((x,mvp[nm]))
dest=W/"mvp_bounded_point_records.tsv"
def key(r):return (r["scope"],r["factor"],r["SNP"],r["trait"])
prior={key(r):r for r in read(dest)} if dest.is_file() else {}
todo=[(x,m) for x,m in jobs if key(dict(x,trait=m["trait"])) not in prior or prior[key(dict(x,trait=m["trait"]))]["status"]=="QUERY_FAILED"]
with ThreadPoolExecutor(4) as q:
    newest=list(q.map(pair,todo))
prior.update({key(x):x for x in newest})
data=[prior[key(dict(x,trait=m["trait"]))] for x,m in jobs]
write(dest,data)
print("MVP total lookup rows",len(data),"exact",sum(r["status"]=="EXACT_ALLELES" for r in data),"retry queries",len(todo),"MB",sum(int(r["net_bytes"]) for r in data)/1e6,flush=True)
