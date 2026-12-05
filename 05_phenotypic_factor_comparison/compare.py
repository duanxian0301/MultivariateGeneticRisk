import os
os.environ["OPENBLAS_NUM_THREADS"]="3"
os.environ["OMP_NUM_THREADS"]="3"
import csv,hashlib,json,math,platform
from pathlib import Path
import numpy as np
import yaml
from scipy.stats import rankdata
D=Path("PHASE3R3");W=D/"work"
def read(p):
    with Path(p).open("r",encoding="utf-8-sig",newline="") as s:
        yield from csv.DictReader(s,delimiter="\t")
def emit(p,rows):
    rows=list(rows)
    assert rows
    with (D/p).open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for r in rows for k in r)),delimiter="\t",lineterminator="\n")
        w.writeheader();w.writerows(rows)
F=[1,2,3,4,5,6,7,8,10]
ACC=[f"GCST{90559242+i}" for i in range(1,26)]
M=np.array([2,1,5,3,4,17,18,6,14])-1
ON=-np.ones(9);ON[[0,1,2,3,5,6,7]]=1
mask=np.zeros((9,25),bool);mask[np.arange(9),M]=True
def fhash(path):
    H=hashlib.sha256()
    MD=hashlib.md5()
    with path.open("rb") as s:
        for b in iter(lambda:s.read(8<<20),b""):
            H.update(b);MD.update(b)
    return MD.hexdigest(),H.hexdigest()
def provenance(verify_old=True):
    result=[]
    sources={r['accession']:r for r in read('PHASE3R2/PUBLISHED_GWAS_AVAILABILITY.tsv')}
    for k,a in enumerate(ACC,1):
        old=Path(f"PHASE3M/inputs/{a}.tsv.gz").exists()
        location=Path("PHASE3M" if old else "PHASE3R3")
        i=location/"inputs"; w=location/"work"
        f=i/(a+".tsv.gz"); d=i/(a+".download.json"); y=i/(a+".meta.yaml")
        s=w/(a+".scan.tsv")
        row=dict(factor=f"ML{k}",accession=a,
          release_url=f"https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90559001-GCST90560000/{a}/{a}.tsv.gz",
          data_origin="REUSED_PHASE3M" if old else "PHASE3R3_OFFICIAL_DOWNLOAD")
        ready=all(p.is_file() for p in (f,d,y,s))
        if not ready:
            sp=i/(a+".source.json")
            local_fasp=[q for q in (i/"fasp_parts").glob(a+".tsv.gz*") if not q.name.endswith(".ckpt")]
            declared=json.loads(sp.read_text())["official_bytes"] if sp.exists() else sources[a]["required_download_bytes"]
            result.append(row|dict(state="INCOMPLETE",official_bytes=declared,estimated_bytes_if_unknown=sources[a]["estimated_bytes_if_HEAD_unavailable"],
                local_HTTP_range_bytes=sum(p.stat().st_size for p in (i/"range_parts").glob(a+".*")),
                local_FASP_receipt_bytes=max((p.stat().st_size for p in local_fasp),default=0),
                transfer_error=json.loads(d.read_text()).get("error","") if d.is_file() else ""))
            continue
        source=json.loads(d.read_text(encoding="utf-8"))
        if source["status"]!="VERIFIED_OFFICIAL_MD5":
            result.append(row|dict(state="INCOMPLETE_SOURCE_STATUS",source_status=source["status"]));continue
        meta=yaml.safe_load(y.read_text(encoding="utf-8"))
        assert meta["gwas_id"]==a and meta["genome_assembly"]=="GRCh37" and meta["samples"][0]["sample_size"]==18310
        assert "latent factor "+str(k)+" (" in " ".join(meta["trait_description"]).lower()
        assert source["bytes"]==f.stat().st_size and source["official_md5"]==meta["data_file_md5sum"]==source["local_md5"]
        check=W/(a+".recheck.json")
        if old and verify_old:
            if check.exists():
                cache=json.loads(check.read_text())
                assert cache["stat_ns"]==f.stat().st_mtime_ns and cache["sha256"]==source["sha256"]
            else:
                md,h=fhash(f)
                assert (md,h)==(source["official_md5"],source["sha256"])
                check.write_text(json.dumps(dict(stat_ns=f.stat().st_mtime_ns,sha256=h)))
        scanned=list(read(s))[0]
        row.update(state="VERIFIED_COMPLETE",version_date=meta.get("date_metadata_last_modified",""),
           build=meta["genome_assembly"],coord=meta["coordinate_system"],N=18310,
           source_sample="INTERVAL EUR complete cases",analysis=meta["analysis_software"],
           beta_scale="published latent phenotype scale per source EA; Pearson uses scale-free across-SNP similarity",
           official_md5=source["official_md5"],sha256=source["sha256"],bytes=source["bytes"],raw_path=str(f),
           metadata_path=str(y),transport=source.get("transport","PHASE3M_OFFICIAL_ARCHIVE"),official_md5_path=str(i/(a+".md5.txt")),raw_alleles="GWAS-SSF EA/OA",
           hm3_path=str(w/(a+".hm3.tsv")),hm3_ref="PHASE3L/objects/ref.tsv",
           total_rows=scanned["all_rows"],valid_autosomes=int(scanned["autosomes"])-int(scanned["bad_rows"]),
           invalid_autosome_rows=scanned["bad_rows"],HM3_coordinates=scanned["HM3_coordinate_records"],
           gzip_read_to_EOF="YES")
        result.append(row)
        print(a,"manifest verified",flush=True)
    emit("PUBLISHED_FACTOR_GWAS_MANIFEST.tsv",result)
    return result
def coords_blocks(c,p):
    j=np.lexsort((p,c));counts=np.bincount(c,minlength=23)[1:]
    expect=200*counts/counts.sum()
    n=expect.astype(int)
    n[np.argsort(-(expect-n),kind="stable")[:200-n.sum()]]+=1
    label=np.empty(len(c),int); chunks=[]
    for k,z in enumerate(n,1):
        for ix in np.array_split(j[c[j]==k],z):
            assert len(ix)>0
            label[ix]=len(chunks);chunks.append(ix)
    assert len(chunks)==200
    return label,chunks
def bounds(point,deleted,lo,hi):
    se=np.sqrt((len(deleted)-1)*np.mean((deleted-deleted.mean(0))**2,axis=0))
    return np.maximum(lo,point-1.96*se),np.minimum(hi,point+1.96*se),se
def covariance_matrix(a,b,groups):
    def calc(x,y):
        v=[]
        for ix in groups:
            u=x[ix];w=y[ix]
            v.append((len(ix),u.sum(0),w.sum(0),(u*u).sum(0),(w*w).sum(0),u.T@w))
        parts=[np.array(z) for z in zip(*v)]
        n,sx,sy,ssx,ssy,cp=[np.concatenate((p.sum(0,keepdims=True),p.sum(0)-p),axis=0) for p in parts]
        dx=ssx-sx*sx/n[:,None];dy=ssy-sy*sy/n[:,None]
        return (cp-sx[:,:,None]*sy[:,None,:]/n[:,None,None])/np.sqrt(dx[:,:,None]*dy[:,None,:])
    p=calc(a,b)
    s=calc(rankdata(a,axis=0),rankdata(b,axis=0))
    left,right=np.sign(a),np.sign(b)
    hits=np.array([left[ix].T@right[ix] for ix in groups])
    denom=np.array([abs(left[ix]).T@abs(right[ix]) for ix in groups])
    ag=np.concatenate((hits.sum(0,keepdims=True),hits.sum(0)-hits),axis=0)
    dn=np.concatenate((denom.sum(0,keepdims=True),denom.sum(0)-denom),axis=0)
    return p,s,.5+.5*ag/dn,dn[0]
def pair(x,y,label,need_intervals=True):
    n=np.bincount(label,minlength=200)
    def calc(u,v):
        xx,yy,xx2,yy2,cp=[np.bincount(label,weights=q,minlength=200) for q in (u,v,u*u,v*v,u*v)]
        dn,sx,sy,ssx,ssy,z=[np.r_[p.sum(),p.sum()-p] for p in (n,xx,yy,xx2,yy2,cp)]
        return (z-sx*sy/dn)/np.sqrt((ssx-sx*sx/dn)*(ssy-sy*sy/dn))
    a=calc(x,y);b=calc(rankdata(x),rankdata(y))
    ix=(x!=0)&(y!=0)
    hits=np.bincount(label,weights=(ix&(np.sign(x)==np.sign(y))).astype(float),minlength=200)
    denom=np.bincount(label,weights=ix.astype(float),minlength=200)
    u,v=[np.r_[p.sum(),p.sum()-p] for p in (hits,denom)]
    return a,b,u/v,v[0]
def stats(p,s,a,nn):
    out={}
    for key,v,span in (("Pearson",p,(-1,1)),("abs_Pearson",abs(p),(0,1)),("Spearman",s,(-1,1)),("same_direction",a,(0,1))):
        lo,hi,se=bounds(v[0],v[1:],*span)
        out.update({key:v[0],key+"_CI_lo":lo,key+"_CI_hi":hi})
    return out|dict(n_nonzero_pair=int(nn),Spearman_CI="BLOCK_DELETE_FIXED_GLOBAL_RANK_APPROX")
def convert_new(r,z,ids,position,alleles,idx):
    a=r["accession"]
    dst=W/(a+".aligned.npz")
    if dst.exists():
        with np.load(dst) as o:return o["b"],json.loads(o["QC"].item())
    values=np.full((len(ids),3),np.nan); record=np.zeros(len(ids),np.uint8)
    counts={}
    complement=str.maketrans("ACGT","TGCA")
    for t in read(r["hm3_path"]):
        i=idx[t["SNP"]]
        assert (int(t["CHR"]),int(t["BP"]))==tuple(position[i])
        x,y=t["phen_EA"],t["phen_OA"]
        u,v=alleles[i]
        if t["phen_rsID"]!=ids[i]: flag="RSID_CONFLICT"
        elif {u,v} in ({"A","T"},{"C","G"}):flag="PALINDROMIC_EXCLUDED"
        elif (x,y)==(u,v):flag="DIRECT"
        elif (x,y)==(v,u):flag="SWAP"
        elif (x.translate(complement),y.translate(complement))==(u,v):flag="STRAND_DIRECT"
        elif (x.translate(complement),y.translate(complement))==(v,u):flag="STRAND_SWAP"
        else:flag="ALLELE_CONFLICT"
        assert flag==t["status"]
        counts[flag]=counts.get(flag,0)+1
        if flag not in {"DIRECT","SWAP","STRAND_DIRECT","STRAND_SWAP"}: continue
        if record[i]<2:record[i]+=1
        values[i]=[float(t[k]) for k in ("BETA","SE","P")]
        assert np.isfinite(values[i]).all() and values[i,1]>0 and 0<=values[i,2]<=1
    values[record!=1]=np.nan
    counts["DUPLICATES_EXCLUDED"]=int(sum(record>1))
    counts["ALIGNED"]=int(sum(record==1))
    np.savez(dst,b=values[:,0],stats=values[:,1:],QC=json.dumps(counts))
    return values[:,0],counts
def similarity(x,y):
    return (np.corrcoef(x,y)[0,1],np.corrcoef(rankdata(x),rankdata(y))[0,1])
def run():
    rows=provenance()
    if not all(r["state"]=="VERIFIED_COMPLETE" for r in rows):
        raise RuntimeError("Official files or raw-to-HM3 validation incomplete; no complete-set results written")
    z=np.load("PHASE3M/work/primary_beta_se_p.npz")
    ids=z["ids"];pos=z["coords"];alleles=z["alleles"]
    idx={s:i for i,s in enumerate(ids)}
    assert len(idx)==1124348
    G=np.column_stack([z[f"F{i}"][:,0] for i in F])
    phen=[];metadata=[]
    for r in rows:
        a=r["accession"]
        old=Path(f"PHASE3N/work/{a}.aligned.npz")
        if old.is_file():
            with np.load(old) as cache:
                p=cache["ar"][:,0].copy();flags=cache["flip"]
                q=dict(ALIGNED=int(np.isfinite(p).sum()),SWAP_OR_STRAND_SWAP=int(sum(flags==2)),DIRECT_OR_STRAND_DIRECT=int(sum(flags==1)),cache="PHASE3N")
                assert np.array_equal(np.isfinite(p),flags>0)
        else:p,q=convert_new(r,z,ids,pos,alleles,idx)
        phen.append(p); metadata.append(r|q)
        print(a,"HM3 aligned",q["ALIGNED"],flush=True)
    emit("PUBLISHED_FACTOR_GWAS_MANIFEST.tsv",metadata)
    Y=np.column_stack(phen);del phen,idx
    A=np.isfinite(G);B=np.isfinite(Y)
    master=A.all(1)&B.all(1)
    assert master.sum()>1_000_000
    label,groups=coords_blocks(pos[master,0],pos[master,1])
    p0=pos[master]
    blocks=[dict(block=i+1,chr=p0[ix[0],0],start=p0[ix[0],1],end=p0[ix[-1],1],SNPs=len(ix)) for i,ix in enumerate(groups)]
    emit("COMMON_HM3_BLOCKS.tsv",blocks)
    np.savez(W/"common_mask.npz",master=master,block=label)
    P,S,H,N=covariance_matrix(G[master],Y[master],groups)
    prior={(r["factor"],r["phenotype"]):r for r in read("PHASE3R2/ORIGINAL_FACTOR_9X25_COMPARISON.tsv")}
    composition=[];effect=[];sensitivity=[]
    for i,f in enumerate(F):
        order=rankdata(-abs(P[0,i]),method="min").astype(int)
        for j in range(25):
            row=prior[f"F{f}",f"ML{j+1}"]
            identity=dict(factor=f"F{f}",phenotype=f"ML{j+1}",accession=ACC[j],frozen_match=int(mask[i,j]))
            comp={k:row[k] for k in ("S2_unsigned_cosine","S2_P84_mass","S2_L1_similarity","S2_rank","S2_best_to_second_margin")}
            composition.append(identity|comp)
            aa=P[:,i,j];bb=S[:,i,j];ag=H[:,i,j]
            t=stats(aa,bb,ag,N[i,j])
            sign=int(ON[i]) if mask[i,j] else 1
            effect.append(identity|t|dict(n_SNP=int(master.sum()),effect_rank=int(order[j]),orientation_multiplier=sign,
                Pearson_oriented=aa[0]*sign,Spearman_oriented=bb[0]*sign,same_direction_oriented=ag[0] if sign==1 else 1-ag[0]))
            pair_mask=A[:,i]&B[:,j]
            same=np.array_equal(master,pair_mask)
            if same: paired=t
            else:
                c0=pos[pair_mask];lbl,_=coords_blocks(c0[:,0],c0[:,1])
                p0,s0,h0,n0=pair(G[pair_mask,i],Y[pair_mask,j],lbl)
                paired=stats(p0,s0,h0,n0)
            previous=row["effect_status"]=="CACHED_ALIGNED"
            er={k:float(paired[k])-float(row[k0]) for k,k0 in
                (("Pearson","Pearson_raw"),("Spearman","Spearman_raw"),("same_direction","same_direction_raw"))} if previous else {}
            if previous:
                assert int(row["n_SNP"])==int(pair_mask.sum()) and max(abs(x) for x in er.values())<1e-10,(identity,er)
            sensitivity.append(identity|paired|dict(n_pairwise=int(pair_mask.sum()),n_common=int(master.sum()),Pearson_delta_pairwise_minus_common=paired["Pearson"]-aa[0],
                matches_3R2="YES" if previous else "NEW_CELL",old_max_abs_numeric_delta=max(map(abs,er.values())) if er else ""))
        print("SNP matrix row",f,flush=True)
    emit("COMPLETE_9X25_COMPOSITION_MATRIX.tsv",composition)
    emit("COMPLETE_9X25_EFFECT_MATRIX.tsv",effect)
    emit("PHASE3R3_SENSITIVITY.tsv",sensitivity)
    ranks=[]
    for i,f in enumerate(F):
        j=M[i]; p0=abs(P[0,i,:])
        others=np.arange(25)!=j
        k=np.argmax(np.where(others,p0,-1.0))
        v=abs(P[:,i,j])-abs(P[:,i,k]);lo,hi,se=bounds(v[0],v[1:],-1,1)
        ranks.append(dict(factor=f"F{f}",frozen=f"ML{j+1}",frozen_rank=int(sum(p0>p0[j])+1),strongest_nonmatch=f"ML{k+1}",
            frozen_abs_Pearson=p0[j],nonmatch_abs_Pearson=p0[k],margin=v[0],margin_CI_lo=lo,margin_CI_hi=hi,n_common=int(master.sum()),
            frozen_CI_lo=effect[i*25+j]["abs_Pearson_CI_lo"],frozen_CI_hi=effect[i*25+j]["abs_Pearson_CI_hi"],
            nonmatch_CI_lo=effect[i*25+k]["abs_Pearson_CI_lo"],nonmatch_CI_hi=effect[i*25+k]["abs_Pearson_CI_hi"],
            winner_selection="OBSERVED_NONMATCH_DESCRIPTIVE_CI"))
    emit("MATCHING_RANK_AND_MARGIN.tsv",ranks)
    C=np.array([float(r["S2_unsigned_cosine"]) for r in composition]).reshape(9,25)
    E=abs(P[0])
    sets=[("ALL",np.ones_like(mask)),("NONMATCH_ONLY",~mask)]
    sets += [(f"F{f}",np.indices(C.shape)[0]==i) for i,f in enumerate(F)]
    sets += [(f"LEAVE_OUT_F{f}",np.indices(C.shape)[0]!=i) for i,f in enumerate(F)]
    sets += [(f"LEAVE_OUT_ML{j+1}",np.indices(C.shape)[1]!=j) for j in range(25)]
    summary=[]
    for name,m in sets:
        p,s=similarity(C[m],E[m]);summary.append(dict(scope=name,n_cells=int(sum(m.ravel())),Pearson=p,Spearman=s,
              inference="DESCRIPTIVE_SHARED_ROWS_COLUMNS",ef="absolute SNP Pearson"))
    for name,m in (("FROZEN_MATCH",mask),("NONMATCH",~mask)):
        summary.append(dict(scope=name,n_cells=int(sum(m.ravel())),min_effect=np.min(E[m]),Q1=np.quantile(E[m],.25),
             median_effect=np.median(E[m]),Q3=np.quantile(E[m],.75),max_effect=np.max(E[m]),inference="DESCRIPTIVE_DISTRIBUTION"))
    emit("COMPOSITION_EFFECT_CORRESPONDENCE.tsv",summary)
    xl,xh=np.quantile(C[~mask],[.25,.75]);yl,yh=np.quantile(E[~mask],[.25,.75])
    cs=np.loadtxt("PHASE3R2/work/S2_P84.tsv")
    trait_names=[r["trait_name"] for r in read("PHASE3R/work/P84_traits.tsv")]
    L=np.loadtxt("PHASE3L/objects/L.tsv")/np.sqrt(np.diag(np.loadtxt("PHASE3R/work/S84.tsv")))[:,None]
    discord=[]
    for i,f in enumerate(F):
        g=L[:,f-1]**2
        for j in range(25):
            if mask[i,j]:continue
            category="HIGH_COMPOSITION_LOW_EFFECT" if C[i,j]>=xh and E[i,j]<=yl else "LOW_COMPOSITION_HIGH_EFFECT" if C[i,j]<=xl and E[i,j]>=yh else ""
            if not category:continue
            gp=np.argsort(-g)[:5];pp=np.argsort(-cs[:,j])[:5]
            discord.append(dict(factor=f"F{f}",phenotype=f"ML{j+1}",case=category,composition=C[i,j],abs_Pearson=E[i,j],
                composition_low=xl,composition_high=xh,effect_low=yl,effect_high=yh,
                genetic_top_5="; ".join(trait_names[k] for k in gp),phenotypic_top_5="; ".join(trait_names[k] for k in pp),
                shared_top_5="; ".join(trait_names[k] for k in gp if k in pp)))
    emit("DISCORDANT_FACTOR_PAIRS.tsv",discord or [dict(case="NONE_MEETS_FROZEN_QUARTILE_RULE")])
    outcome=dict(n_primary=int(master.sum()),n_dropped=int((~master).sum()),top1=sum(r["frozen_rank"]==1 for r in ranks),
        top3=sum(r["frozen_rank"]<=3 for r in ranks),n_reproduced=sum(r["matches_3R2"]=="YES" for r in sensitivity),
        pearson_all=summary[0]["Pearson"],spearman_all=summary[0]["Spearman"],pearson_nonmatch=summary[1]["Pearson"],
        spearman_nonmatch=summary[1]["Spearman"],discord_total=len(discord),min_margin=min(r["margin"] for r in ranks))
    (W/"result_summary.json").write_text(json.dumps(outcome),encoding="utf-8")
    print(outcome,flush=True)
if __name__=="__main__":
    import sys
    if "--manifest-only" in sys.argv:provenance(False)
    else:run()
