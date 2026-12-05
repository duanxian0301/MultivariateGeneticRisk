from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import io,json,math,struct,sys,time,threading
import numpy as np
from rescue_inputs import read,write,PRE,pairs,match
sys.path.insert(0,str((PRE/"AUDIT").resolve()))
from official_ld_slice import base
import lz4.block
import requests
D=Path("LOCAL_CACHE")
META=json.loads((PRE/"LOCAL_CACHE/bm_full").read_text())
BS=META["blockSize"]; NB=math.ceil(META["nRows"]/BS)
STORE=dict(zip(META["maybeFiltered"],META["partFiles"]))
stock={r["SNP"]:r for r in read("AUDIT/OFFICIAL_INDEX.tsv")}
group=defaultdict(list)
for r in read("AUDIT/FROZEN_CANDIDATES.tsv"): group[r["group"],r["score"]].append(r)
local=threading.local()
def needed(mask):
    v=sorted((int(stock[s]["index"]),s) for s in mask)
    for i,(ni,s) in enumerate(v):
        a,x=divmod(ni,BS); vi=stock[s]
        for nj,t in v[i:]:
            vj=stock[t]
            if vi["CHR"]!=vj["CHR"] or int(vj["BP"])-int(vi["BP"])>10_000_000:break
            b,y=divmod(nj,BS)
            yield b*NB+a,x,y,s,t
def rows_at(block,req):
    # Hail row-major packed stream, upper triangle, sequential compressed blocks.
    # Large matrices are never stored. Cache only the requested cell values.
    path=D/"ld_entries"/f"{block}.json";path.parent.mkdir(exist_ok=True)
    saved=json.loads(path.read_text()) if path.exists() else {}
    outstanding=[(r,c) for r,c in req if f"{r},{c}" not in saved]
    if not outstanding:return saved,0
    url=base+"bm/parts/"+STORE[block]
    width=min(BS,META["nCols"]-(block//NB)*BS)
    nr=min(BS,META["nRows"]-(block%NB)*BS)
    targets=sorted((9+8*(r*width+c),r,c) for r,c in outstanding)
    if not hasattr(local,"s"):local.s=requests.Session()
    chunk=1024*1024*8; offset=0; decoded=0;tail=b"";prev=b""
    k=0; transferred=0
    while k<len(targets):
        last=None
        for q in range(4):
            try:
                stop=offset+chunk-1
                with local.s.get(url+f"?bytes={offset}-{stop}",headers={"Range":f"bytes={offset}-{stop}","Accept-Encoding":"identity"},timeout=(10,45),stream=True) as r:
                    r.raise_for_status()
                    if r.status_code!=206 or not r.headers.get("Content-Range","").startswith(f"bytes {offset}-"):raise ValueError("range")
                    incoming=r.content
                break
            except Exception as error:
                last=error;time.sleep(1+q)
        else:raise RuntimeError(f"block {block} offset {offset}: {last}")
        if not incoming:raise ValueError("empty range")
        transferred+=len(incoming);offset+=len(incoming)
        buf=tail+incoming;p=0
        while p+4<=len(buf):
            amount=struct.unpack_from("<I",buf,p)[0]
            if amount==0 or amount>200000:raise ValueError("bad compressed length")
            if p+4+amount>len(buf):break
            comp=buf[p+4:p+4+amount];p+=4+amount
            size=struct.unpack_from("<I",comp,0)[0]
            end=decoded+size
            if decoded==0 or prev or targets[k][0]<end:
                raw=lz4.block.decompress(comp)
                if decoded==0:
                    if struct.unpack_from("<iiB",raw,0)!=(nr,width,1):raise ValueError("Hail dimensions/layout differ")
                window=prev+raw; begin=decoded-len(prev)
                while k<len(targets) and targets[k][0]+8<=end:
                    pos,i,j=targets[k]
                    if pos<begin:raise ValueError("cell skipped")
                    saved[f"{i},{j}"]=struct.unpack_from("<d",window,pos-begin)[0]
                    k+=1
                prev=raw[-7:] if k<len(targets) and targets[k][0]<end else b""
            decoded=end
            if k==len(targets):break
        tail=buf[p:]
        if len(incoming)<chunk and k<len(targets):raise ValueError("end of compressed block")
    tmp=path.with_suffix(".tmp")
    tmp.write_text(json.dumps(saved),encoding="utf8");tmp.replace(path)
    return saved,transferred
def execute(req):
    block,cells=req
    try:
        vv,n=rows_at(block,cells)
        return dict(block=block,cells=len(cells),network_bytes=n,status="OK")
    except Exception as error:
        return dict(block=block,cells=len(cells),network_bytes="NE",status=str(error))
def plan():
    T=list(read("AUDIT/PAN_TARGET_OUTCOMES.tsv"))
    valid={(r["trait"],r["SNP"]) for r in T if r["status"]=="OK" and r["P_check"]=="1"
        and r["SNP"] in stock and (r["REF"],r["ALT"])==(stock[r["SNP"]]["REF"],stock[r["SNP"]]["ALT"])
        and abs(float(r["EAF_A1"])-(float(stock[r["SNP"]]["AF"]) if r["target_A1"]==r["ALT"] else 1-float(stock[r["SNP"]]["AF"])))<=.10}
    cov=[]; masks={}
    for a,t in pairs:
        for g,k in (("A_published",match[a]),("B_genetic",a),("C_shared",a),("D_additional",a),("E_single",t)):
            cand=group[g,k]
            def weight(r):
                i=stock.get(r["SNP"])
                return float(r["beta"])**2*(2*float(i["AF"])*(1-float(i["AF"])) if i else float(r["EUR_SD"])**2)
            total=sum(weight(r) for r in cand)
            sorted_r=sorted((r for r in cand if (t,r["SNP"]) in valid),key=lambda r:(-weight(r),r["SNP"]))
            for mask,frac in (("prefix80",.8),("prefix90",.9),("available",0)):
                picked=[];ss=0
                for r in sorted_r:
                    picked.append(r["SNP"]);ss+=weight(r)
                    if frac and ss>=frac*total:break
                coverage=ss/total if total>0 else 0
                cov.append(dict(axis=a,trait=t,score=g,definition=mask,n_full=len(cand),n_target=len(sorted_r),n_kept=len(picked),weight2_coverage=coverage,dropped_weight2=total-ss,kept_weight2=ss,full_weight2=total,mask_status="OK" if picked and coverage>=max(frac,.8) else "NE_WEIGHT_COVERAGE"))
                if picked and coverage>=max(frac,.8):masks[a,t,g,mask]=picked
    write("C4_COVERAGE.tsv",cov)
    write("AUDIT/C4_MASKS.tsv",[dict(axis=a,trait=t,score=g,definition=m,SNP=s) for (a,t,g,m),ss in masks.items() for s in ss])
    return masks
def compute(stage):
    masks=plan()
    req=defaultdict(set)
    for axis,trait in pairs:
        mark={s for (a,t,g,m),ss in masks.items() if (a,t,m)==(axis,trait,stage) for s in ss}
        for b,r,c,s,t in needed(mark):req[b].add((r,c))
    print(stage,len(req),sum(map(len,req.values())),flush=True)
    fail=[dict(block=b,cells=len(cells),network_bytes="NE",status="MISSING_OFFICIAL_TILE") for b,cells in req.items() if b not in STORE]
    jobs=sorted(((b,cells) for b,cells in req.items() if b in STORE),key=lambda a:max(r for r,c in a[1]))
    result=[]
    with ThreadPoolExecutor(22) as pool:
        from concurrent.futures import as_completed
        for f in as_completed([pool.submit(execute,x) for x in jobs]):
            result.append(f.result())
            if len(result)%20==0: print(stage,len(result),sum(x["status"]=="OK" for x in result),flush=True)
    write(f"AUDIT/LD_FETCH_{stage}.tsv",result+fail)
if __name__=="__main__":compute(sys.argv[1])
