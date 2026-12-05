import os
import gzip,json,math
from collections import defaultdict,Counter
from pathlib import Path
import numpy as np
from scipy.stats import norm
from correspondence import D,W,M,P,G,IDS,AL,COORD,INDEX,PRIMARY,TH,BONF,rows,emit,COMP
source=list(rows(M/"PHASE3M_FACTOR_GWAS_COMPARISON.tsv"))
primary_maps={r["accession"]:r for r in source if r["row_type"]=="MAPPING_SUMMARY"
    and r["genetic_factor"] in PRIMARY and r["mapping_status"]=="leading_descriptive"}
assert len(primary_maps)==9
pref=Path(os.environ.get("INTERVAL_1KG_HM3_QCED_NOM", "references/1kg_hm3_QCed_noM"))
nperson=len(pref.with_suffix(".fam").read_text().splitlines())
assert nperson==489
alleles={}
candidates=defaultdict(list)
for i,line in enumerate(pref.with_suffix(".bim").open()):
    chr,s,_,bp,a,o=line.split()
    chr=int(chr);bp=int(bp)
    assert s not in alleles
    alleles[s]=(i,chr,bp,a,o)
    if s in INDEX:candidates[chr].append((bp,s))
from bisect import bisect_left,bisect_right
for v in candidates.values():v.sort()
nt=(nperson+3)//4
bed=np.memmap(pref.with_suffix(".bed"),mode="r",dtype=np.uint8,offset=3,shape=(len(alleles),nt))
decode=np.array([0,np.nan,1,2]); shifts=np.array([0,2,4,6],dtype=np.uint8)
def vector(s):
    if s not in alleles:return None
    j,c,b,a,o=alleles[s]
    i=INDEX[s]
    if (c,b)!=tuple(COORD[i]):return None
    x,y=AL[i]
    if {a,o}=={x,y}:pass
    elif {COMP.get(a,"?"),COMP.get(o,"?")}=={x,y}:a,o=COMP[a],COMP[o]
    else:return None
    d=decode[((bed[j,:,None]>>shifts)&3).ravel()[:nperson]]
    return d if o==x else 2-d
def proxy(s,flip):
    c,b=COORD[INDEX[s]]
    a=vector(s)
    if a is None:return None
    store=[]
    z=candidates[c]
    for bp,r in z[bisect_left(z,(b-1000000,"")):bisect_right(z,(b+1000000,"zz"))]:
        if not flip[INDEX[r]]:continue
        v=vector(r)
        if v is None:continue
        good=np.isfinite(a)&np.isfinite(v)
        if good.sum()<100 or np.std(a[good])==0 or np.std(v[good])==0:continue
        ld=float(np.corrcoef(a[good],v[good])[0,1])
        if ld*ld>=.10:store.append((-ld*ld,abs(int(bp)-int(b)),r,ld))
    if not store:return None
    rr,dist,r,ld=min(store)
    return r,ld
def eval_item(r,y,flip,fx):
    s=r["genetic_lead_SNP"]; i=INDEX[s]; a=r["accession"]; l=r["genetic_locus_id"]; f=r["genetic_factor"]
    m=primary_maps[a]
    orient=-1 if f in {"F5","F10"} else 1
    g=fx[i]
    assert np.allclose(g,[float(r["genetic_lead_BETA"]),float(r["genetic_lead_SE"]),float(r["genetic_lead_P"])],atol=0,rtol=1e-12)
    kind="EXACT_LEAD" if flip[i] else "DATA_UNEVALUABLE"
    sn=s if flip[i] else ""
    ld=1 if flip[i] else ""
    if not sn:
        proxy_result=proxy(s,flip)
        if proxy_result:
            sn,ld=proxy_result
            kind="LD_PROXY_MAX_R2_NO_P_SELECTION"
    row=dict(accession=a,genetic_factor=f,phenotype=m["published_factor"],locus_id=l,genome_build="GRCh37",
      genetic_lead=s,CHR=int(COORD[i,0]),BP=int(COORD[i,1]),genetic_A1=AL[i,0],genetic_A2=AL[i,1],
      genetic_beta=g[0],genetic_SE=g[1],genetic_Z=g[0]/g[1],genetic_P=g[2],
      genetic_GWS=int(g[2]<TH),genetic_bonf9=int(g[2]<BONF),phenotype_orientation=orient,
      comparison_variant=sn,method=kind,LD_r=ld,LD_r2=ld**2 if sn else "")
    if not sn:
        row["category"]="DATA_UNEVALUABLE"
        return row
    j=INDEX[sn]; beta,se,p,eaf=y[j]
    phen_on_lead=beta*orient*np.sign(ld)
    increasing=np.sign(g[0])*phen_on_lead
    signed_z=increasing/se
    same=increasing>0
    raw_same=np.sign(g[0])*beta*np.sign(ld)>0
    tag=("PHENOTYPE_GWS_EXACT_OR_PROXY" if p<TH else "SAME_DIRECTION_SUBGWS_NOMINAL" if p<.05 and same else
         "OPPOSITE_DIRECTION_NOMINAL" if p<.05 and increasing<0 else "NO_NOMINAL_EVIDENCE")
    row.update(comparison_BP=int(COORD[j,1]),comparison_A1=AL[j,0],comparison_A2=AL[j,1],
       phenotype_beta_on_comparison_A1=beta,phenotype_SE=se,phenotype_Z_on_comparison_A1=beta/se,phenotype_P=p,
       phenotype_beta_aligned_to_genetic_lead=phen_on_lead,phenotype_Z_in_genetic_effect_direction=signed_z,
       same_direction_raw=int(raw_same),same_direction_oriented=int(same),nonzero_both=int(g[0]!=0 and beta!=0),
       phenotype_beta_95CI_low_same_scale=phen_on_lead-norm.ppf(.975)*se,
       phenotype_beta_95CI_high_same_scale=phen_on_lead+norm.ppf(.975)*se,category=tag,
       phenotype_abs_Z=abs(beta/se),nominal_p_lt_05=int(p<.05),nominal_p_lt_01=int(p<.01),nominal_p_lt_001=int(p<.001),
       phenotype_p_lt_GWS=int(p<TH),
       prioritized_incremental_followup=int(g[2]<BONF and p>=.05 and kind=="EXACT_LEAD"))
    return row
def get_group(a,tag,y,flip,fx):
    frozen=[r for r in source if r["status"]==tag and r["accession"]==a]
    distinct={}
    for r in frozen:
        l=r["genetic_locus_id"]
        if l in distinct:
            assert r["genetic_lead_SNP"]==distinct[l]["genetic_lead_SNP"]
        distinct[l]=r
    return [eval_item(r,y,flip,fx) for _,r in sorted(distinct.items())]
candidate=[]; shared=[]
for a,r in primary_maps.items():
    p=np.load(W/(a+".aligned.npz"))
    y=p["ar"]; fl=p["flip"]; x=G[r["genetic_factor"]]
    c=get_group(a,"GENETIC_ONLY_CANDIDATE_COMMON_LD_SCOPE",y,fl,x)
    s=get_group(a,"LD_OVERLAP",y,fl,x)
    assert len(c)==int(r["genetic_only_candidate_LD_clump_n"])
    assert len(s)==int(r["matched_genetic_LD_clump_n"])
    candidate+=c;shared+=s
assert len(candidate)==312 and len({x["locus_id"] for x in candidate})==282
emit(D/"PHASE3N_GENETIC_ONLY_AUDIT.tsv",candidate)
emit(W/"shared_anchor_audit.tsv",shared)
summ=[]
for tag,r in (("GENETIC_ONLY",candidate),("PHASE3M_LD_OVERLAP",shared)):
    for f in ["ALL"]+sorted(PRIMARY,key=lambda x:int(x[1:])):
        rr=[x for x in r if f=="ALL" or x["genetic_factor"]==f]
        a=[x for x in rr if x["method"]!="DATA_UNEVALUABLE"]
        directions=[x for x in a if x["nonzero_both"]]
        categories=Counter(x["category"] for x in rr)
        q=np.quantile([x["phenotype_abs_Z"] for x in a],[.1,.25,.5,.75,.9])
        z=np.quantile([x["phenotype_Z_in_genetic_effect_direction"] for x in a],[.25,.5,.75])
        o=dict(group=tag,axis=f,n=len(rr),unique_loci=len({x["locus_id"] for x in rr}),n_evaluable=len(a),
               n_exact=sum(x["method"]=="EXACT_LEAD" for x in a),n_with_nonzero_directions=len(directions),
               n_direction_oriented=sum(x["same_direction_oriented"] for x in directions),
               n_direction_raw=sum(x["same_direction_raw"] for x in directions),
               n_same_direction_subGWS_nominal=categories["SAME_DIRECTION_SUBGWS_NOMINAL"],
               n_opposite_direction_nominal=categories["OPPOSITE_DIRECTION_NOMINAL"],
               n_no_nominal=categories["NO_NOMINAL_EVIDENCE"],n_unevaluable=categories["DATA_UNEVALUABLE"],
               n_priority=sum(x["prioritized_incremental_followup"] for x in a),
               n_priority_unique_loci=len({x["locus_id"] for x in a if x["prioritized_incremental_followup"]}),
               n_genetic_bonf9=sum(x["genetic_bonf9"] for x in a),
               signed_Z_Q1=z[0],signed_Z_median=z[1],signed_Z_Q3=z[2])
        for k,v in zip(("P10","Q1","median","Q3","P90"),q):o["abs_Z_"+k]=v
        for k in ("nominal_p_lt_05","nominal_p_lt_01","nominal_p_lt_001","phenotype_p_lt_GWS"):
            o[k+"_n"]=sum(x[k] for x in a);o[k+"_fraction"]=o[k+"_n"]/len(a)
        o["direction_oriented_fraction"]=o["n_direction_oriented"]/len(directions)
        summ.append(o)
emit(W/"signal_distribution.tsv",summ)
print("cluster distributions",json.dumps([x for x in summ if x["axis"]=="ALL"]),flush=True)
