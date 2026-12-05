from base import *

def blk(c,b,k=200):
    ix=np.lexsort((b,c)); cnt=np.bincount(c,minlength=23)[1:]
    assert len(cnt)==22 and min(cnt)>0
    z=k*cnt/cnt.sum(); a=np.floor(z).astype(int)
    a[np.argsort(-(z-a),kind="stable")[:k-sum(a)]]+=1
    labels=np.empty(len(c),int); chunks=[]
    for chrom,m in enumerate(a,1):
        for ii in np.array_split(ix[c[ix]==chrom],m):
            labels[ii]=len(chunks);chunks.append(ii)
    return labels,chunks
def measures(a,b):
    return np.array([np.corrcoef(a,b)[0,1],np.corrcoef(rankdata(a),rankdata(b))[0,1],
                     np.mean(np.sign(a[(a!=0)&(b!=0)])==np.sign(b[(a!=0)&(b!=0)]))])
def aggregate(x,y,chunks):
    def collect(a,b):
        return [np.array([g for g in rs]) for rs in zip(*[(len(ii),a[ii].sum(0),b[ii].sum(0),
              np.square(a[ii]).sum(0),np.square(b[ii]).sum(0),a[ii].T@b[ii]) for ii in chunks])]
    def cor(parts,delete):
        z=[p.sum(0)-p if delete else p.sum(0,keepdims=True) for p in parts]
        n,sx,sy,ssx,ssy,c=z
        dx=ssx-sx*sx/n[:,None];dy=ssy-sy*sy/n[:,None]
        cov=c-sx[:,:,None]*sy[:,None,:]/n[:,None,None]
        return cov/np.sqrt(dx[:,:,None]*dy[:,None,:])
    xx=collect(x,y)
    yy=collect(rankdata(x,axis=0),rankdata(y,axis=0))
    a=np.sign(x);b=np.sign(y)
    agree=np.array([a[ii].T@b[ii] for ii in chunks])
    usable=np.array([abs(a[ii]).T@abs(b[ii]) for ii in chunks])
    n=usable.sum(0)
    result=np.stack([cor(xx,False)[0],cor(yy,False)[0],.5+.5*agree.sum(0)/n])
    deleted=np.stack([cor(xx,True),cor(yy,True),.5+.5*(agree.sum(0)-agree)/(n-usable)],axis=1)
    return result,deleted,n

def main():
    z=np.load(W/"score_weights.npz")
    a,b=z["PCAP"],z["PCAG"]
    assert not (W/"selection.json").read_text().split('"MINRES_selected": ')[1].startswith(tuple("0123456789"))
    X=np.hstack((a,b)); ids=load_traits("P84")
    oldL=arr("P84_P_nearPD_17_PCA")
    old=Path("PHASE3R/work")
    p=orient(np.loadtxt(old/"P84_P_nearPD_17_PCA.tsv"))
    g=np.loadtxt(old/"P84_G_nearPD_17_PCA.tsv")
    _,ii,j,sg=match(p,g)
    assert np.max(abs(unit(p)-a))<1e-13 and np.max(abs(unit(g[:,j]*sg)-b))<1e-13
    ref=read("PHASE3L/objects/ref.tsv");n=len(ref);assert n==1124348
    pilot=read("PHASE3I/objects/pilot_sumstats.tsv")
    key={r["SNP"]:i for i,r in enumerate(ref)}
    idx=np.array([key[r["SNP"]] for r in pilot])
    B=np.array([[float(r[f"beta.{j}"]) for j in ids] for r in pilot]);E=np.array([[float(r[f"se.{j}"]) for j in ids] for r in pilot])
    scores=B@X
    oldpilot=read("PHASE3R/PILOT_CALIBRATION.tsv")
    rg=np.loadtxt("PHASE3L/objects/R.tsv")
    gc=np.sqrt(np.loadtxt("PHASE3L/objects/diagI.tsv"))
    v=E[:,:,None]*gc[None,:,None]*X
    sd=np.sqrt(((v.transpose(0,2,1)@rg)*v.transpose(0,2,1)).sum(2))
    se2=np.sqrt(np.einsum("nif,ij,njf->nf",v,rg,v,optimize=True))
    error=abs(sd-se2).max(0)
    flip=abs(scores+(-B)@X).max(0)
    d=abs(scores/sd)
    identity=abs(np.exp(np.log(2)+norm.logsf(d))-2*norm.sf(d)).max(0)
    q=[]
    for j in range(34):
        q.append(dict(oldpilot[j],current_max_flip=float(flip[j]),current_SE_identity=float(error[j]),
            current_P_identity=float(identity[j]),phase3R_weights_equivalent=1,beta_technical_gate="PASS",
            nominal_calibration="REUSED_MODEL_AND_SELECTED_HOLDOUT_COMPATIBLE",GWS_tail_gate="NOT_VALIDATED",
            formal_GWS="NOT_RUN"))
    assert np.isfinite(scores).all() and np.isfinite(sd).all() and min(sd.ravel())>0 and max(error)<1e-10 and max(flip)<1e-10 and max(identity)<1e-10
    write("MATCHED_PILOT_QC.tsv",q)
    print("PCA pilot verified, starting 1124348 descriptive scores",flush=True)
    c=np.array([r["CHR"] for r in ref],int); pos=np.array([r["BP"] for r in ref],int)
    block_label,chunks=blk(c,pos)
    write("figures/LD_BLOCKS.tsv",[dict(block=j+1,chrom=c[ii[0]],start_BP=pos[ii[0]],end_BP=pos[ii[-1]],SNPs=len(ii))
        for j,ii in enumerate(chunks)])
    if not (W/"PCA_scores.npy").exists():
        Z=np.zeros((n,34))
        fingerprints={Path(r["path"]).name:r["sha256"] for r in read("PHASE3L/evidence/input_fingerprint.tsv")}
        signs=np.array([1 if (ref[i]["A1"],ref[i]["A2"])==(r["A1"],r["A2"]) else -1 for i,r in zip(idx,pilot)])
        for j,trait in enumerate(ids):
            f=Path(f"PHASE3L/objects/input/{trait}.bin")
            src=np.fromfile(f,dtype="<f8").reshape(n,3)
            assert hashlib.sha256(src).hexdigest()==fingerprints[f.name]
            np.testing.assert_allclose(src[idx,0],B[:,j]*signs,rtol=2e-9,atol=1e-12)
            np.testing.assert_allclose(src[idx,1],E[:,j],rtol=2e-9,atol=1e-12)
            assert np.isfinite(src[:,0]).all()
            for l in range(0,n,65536):Z[l:l+65536]+=src[l:l+65536,:1]*X[j]
            if j%20==0:print("HM3 traits",j+1,flush=True)
        np.testing.assert_allclose(Z[idx],scores*signs[:,None],rtol=2e-8,atol=1e-11)
        tmp=W/"PCA_scores.partial.npy";np.save(tmp,Z);os.replace(tmp,W/"PCA_scores.npy")
    else: Z=np.load(W/"PCA_scores.npy",mmap_mode="r")
    assert Z.shape==(1124348,34)
    pp,gg=Z[:,:17],Z[:,17:]
    vals,deletions,nonzero=aggregate(pp,gg,chunks)
    lo,hi,se=jk(vals,deletions,np.array([-1,-1,0])[:,None,None],1)
    result=[]; auxiliary=[]
    for i in range(17):
        for j in range(17):
            data=dict(scope="ALL_HM3",algorithm="PCA",axis_P=i+1,axis_G=j+1,hungarian=int(i==j),n=n,
                direction_nonzero_n=int(nonzero[i,j]),n_blocks=200,tail_gate="NOT_VALIDATED")
            for k,name in enumerate(("Pearson","Spearman","direction")):
                data[name]=vals[k,i,j];data[name+"_CI_lo"]=lo[k,i,j];data[name+"_CI_hi"]=hi[k,i,j]
            data["Spearman_CI_method"]="DELETE_BLOCK_WITH_FULL_RANKS_FIXED"
            result.append(data)
        u,v=pp[:,i],gg[:,i]
        m=np.maximum(abs(u)/np.sqrt(np.mean(u*u)),abs(v)/np.sqrt(np.mean(v*v)))
        for label,mask in [(f"MAX_ABS_RMS_{a}_{b}",(m>a)&(m<=b)) for a,b in ((-1,1),(1,2),(2,4),(4,np.inf))]+[(f"OMIT_CHR_{x}",c!=x) for x in range(1,23)]:
            pear,spear,direct=measures(u[mask],v[mask])
            auxiliary.append(dict(scope=label,algorithm="PCA",axis_P=i+1,axis_G=i+1,hungarian=1,n=int(sum(mask)),
                Pearson=pear,Spearman=spear,direction=direct,tail_gate="NOT_VALIDATED"))
    write("GENOME_WIDE_EFFECT_COMPARISON.tsv",result+auxiliary)
    write("figures/MATCHED_SCORE_CORRELATIONS.tsv",[x for x in result if x["hungarian"]])
    (W/"HM3_summary.json").write_text(json.dumps(dict(n=n,matched_median_Pearson=float(np.median(vals[0].diagonal())),
        matched_range_Pearson=[float(x) for x in [vals[0].diagonal().min(),vals[0].diagonal().max()]],
        matched_median_Spearman=float(np.median(vals[1].diagonal())),matched_median_direction=float(np.median(vals[2].diagonal())),
        offdiag_median_abs_Pearson=float(np.median(abs(vals[0][~np.eye(17,dtype=bool)]))))),encoding="utf-8")
    print((W/"HM3_summary.json").read_text(),flush=True)

if __name__=="__main__":main()
