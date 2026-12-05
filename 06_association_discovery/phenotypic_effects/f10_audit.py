import csv,json,math
from pathlib import Path
from scipy.stats import norm
import numpy as np
from correspondence import D,W,M,P,G,COORD,AL,INDEX,TH,BONF,rows,emit
wanted={"rs3769598":"HM3_02_0522","rs6656071":"HM3_01_0651"}
loci={r["locus_id"]:r for r in rows(P/"PHASE3L_LOCUS_SUMMARY.tsv")
      if r["factor"]=="F10" and r["locus_lead_SNP"] in wanted}
assert len(loci)==2
aa=[r for r in rows(M/"PHASE3M_FOUR_INCREMENTAL_AUDIT.tsv") if r["locus_lead"] in wanted]
ann={}
for r in rows(M/"PHASE3M_GENE_ANNOTATION.tsv"):
    if r["rsID"] in wanted and r["role"]=="factor_lead" and r["factor"]=="F10":ann[r["rsID"]]=r
assert len(ann)==2
ev=[r for r in rows(M/"work/annotation_evidence.tsv") if r["SNP"] in wanted]
vep={}
for p in (M/"inputs").glob("vep_batch_*.json"):
    for x in json.loads(p.read_text())["rows"]:
        id=x.get("input",x["id"]); v=ann.get(id)
        if v and x.get("assembly_name")=="GRCh37" and str(x["start"])==v["BP"] and str(x["seq_region_name"])==v["CHR"]:
            if {v["A1"],v["A2"]}<=set(x["allele_string"].split("/")):
                vep[id]=x
assert len(vep)==2
import gzip,re
gtf=M/"inputs/gencode.v19.annotation.gtf.gz"
raw_genes={s:[] for s in wanted}
with gzip.open(gtf,"rt",encoding="utf8") as o:
    for line in o:
        if not line.startswith(("chr1\t","chr2\t")): continue
        z=line.split("\t",8)
        if z[2]!="gene":continue
        for s in wanted:
            v=ann[s];c="chr"+v["CHR"];bp=int(v["BP"])
            if z[0]!=c:continue
            lo,hi=int(z[3]),int(z[4]); dist=max(lo-bp,bp-hi,0)
            raw_genes[s].append((dist,re.search(r'gene_name "([^"]+)"',z[8])[1]))
for s in wanted:
    dist=min(x[0] for x in raw_genes[s])
    near={x[1] for x in raw_genes[s] if x[0]==dist}
    assert near==set(ann[s]["nearest_gene"].split(";")) and dist==int(ann[s]["nearest_distance_bp"])
proxy=list(rows(M/"work/four_ld_proxies.tsv"))
native=json.loads((W/"ml14_native_windows.json").read_text())
ar=np.load(W/"GCST90559256.aligned.npz")["ar"]
out=[]; summary=[]
for s,k in wanted.items():
    i=INDEX[s]; b,se,p=G["F10"][i]; z=b/se
    f=loci[k]; n=next(x for x in aa if x["locus_id"]==k and x["row_type"]=="REGION_SUMMARY")
    t=[x for x in aa if x["locus_id"]==k and x["row_type"]=="TRAIT"]
    assert len(t)==84 and len({x["trait"] for x in t})==84 and all(x["lead_reproduces_phase3l"]=="1" for x in t)
    assert np.allclose([b,se,p],[float(f[x]) for x in ("beta","SE","P")],rtol=1e-10,atol=0)
    assert math.isclose(2*norm.sf(abs(z)),p,rel_tol=5e-8)
    phen=ar[i]; ar_p=float(phen[2]); a=ann[s]
    local=native["windows"][k]; rr=local["lead_rows"]
    assert len(rr)==1
    direct=rr[0]
    h1,h2=AL[i]
    expected=float(direct["beta"])*(1 if direct["effect_allele"]==h1 else -1)
    assert {direct["other_allele"],direct["effect_allele"]}=={h1,h2}
    assert np.allclose(phen[:3],[expected,float(direct["standard_error"]),float(direct["p_value"])],rtol=3e-10,atol=0)
    px=[r for r in proxy if r["region"]==k]
    query=[(r,ar[INDEX[r["SNP"]]]) for r in px if r["SNP"] in INDEX]
    valid=[(r,v) for r,v in query if np.isfinite(v[2])]
    rbest,hbest=min(valid,key=lambda x:x[1][2])
    qual=[e for e in ev if e["SNP"]==s]
    eqtl=[e for e in qual if e["source"].startswith("eQTLGen")]
    cat=[e for e in qual if e["source"].startswith("LOCAL_GWAS")]
    base=dict(locus_id=k,lead=s,CHR=int(COORD[i,0]),BP=int(COORD[i,1]),build="GRCh37",frozen_factor="F10",phenotype="ML14")
    result=dict(row_type="SUMMARY",**base,A1=h1,A2=h2,F10_BETA=b,F10_SE=se,F10_Z=z,F10_P=p,F10_nominal_GWS=int(p<TH),
       Bonf9_threshold=BONF,F10_pass_Bonf9=int(p<BONF),F10_BH_q=f["BH_q"],F10_pass_BH_05=int(float(f["BH_q"])<=.05),
       F10_BY_q=f["BY_q"],F10_pass_BY_05=int(float(f["BY_q"])<=.05),
       raw_traits_checked=len(t),raw_lead_matches=sum(int(x["lead_reproduces_phase3l"]) for x in t),
       trait_lead_best_P=n["lead_top_P"],trait_lead_best=n["lead_top_trait"],
       trait_LD_best_P=n["LD_top_P"],trait_LD_top=n["LD_top_trait"],
       trait_window_best_P=n["window_top_P"],trait_window_best_trait=n["window_top_trait"],
       trait_window_GWS_n=n["window_n_traits_GWS"],trait_LD_GWS_n=n["LD_n_traits_GWS"],
       ML14_beta_published=direct["beta"],ML14_published_EA=direct["effect_allele"],ML14_published_OA=direct["other_allele"],
       ML14_BETA_on_A1=phen[0],ML14_BETA_oriented_on_A1=-phen[0],ML14_SE=phen[1],ML14_Z_oriented=-phen[0]/phen[1],ML14_P=ar_p,
       ML14_window_full_rows=local["total"],ML14_window_valid_rows=local["valid"],ML14_window_full_GWS=local["gws"],
       ML14_window_top_SNP=local["best"]["rs_id"],ML14_window_top_P=local["best"]["p_value"],
       ML14_proxy_reference_n=len(px),ML14_aligned_proxy_n=len(valid),ML14_proxy_GWS=sum(v[2]<TH for r,v in valid),
       ML14_proxy_top_SNP=rbest["SNP"],ML14_proxy_top_P=hbest[2],ML14_proxy_top_r2=rbest["r2"],
       nearest_gene=a["nearest_gene"],nearest_gene_distance_bp=a["nearest_distance_bp"],VEP=a["VEP_most_severe_consequence"],
       VEP_genes=a["VEP_consequence_genes"],VEP_alleles=vep[s]["allele_string"],eQTLGen_genes=a["eQTL_candidate_genes"],
       eQTLGen_exact_records=len(eqtl),GWAS_Catalog_exact_blood_records=len(cat),
       external_validation_priority="PRIORITIZE_EXTERNAL_BLOOD_GWAS" if p<BONF else "SECONDARY_IF_ALREADY_AVAILABLE",
       colocalization_priority="CONDITIONAL_ON_EXTERNAL_AND_COMPLETE_SIGNED_REGIONAL_INPUTS" if p<BONF else "DEFER_AS_PRIMARY")
    summary.append(result);out.append(result)
    for x in t:
        out.append(dict(row_type="OBSERVED_TRAIT",**base,**{"trait_"+j:x[j] for j in x if j not in {"row_type","locus_id","locus_lead"}}))
    for r,v in query:
        out.append(dict(row_type="ML14_HM3_PROXY",**base,proxy_SNP=r["SNP"],proxy_BP=r["BP"],proxy_BIM_A1=r["BIM_A1"],
             proxy_BIM_A2=r["BIM_A2"],proxy_LD_r2=r["r2"],proxy_LD_r_count_BIM_A2=r["r_A2_vs_lead_A1"],proxy_paired_N=r["paired_N"],
             proxy_ML14_beta_on_phase3L_A1=v[0] if np.isfinite(v[0]) else "",proxy_ML14_SE=v[1] if np.isfinite(v[1]) else "",
             proxy_ML14_P=v[2] if np.isfinite(v[2]) else ""))
    for e in qual:
        out.append(dict(row_type="ANNOTATION_EVIDENCE",**base,**{"annotation_"+j:v for j,v in e.items()}))
emit(D/"PHASE3N_F10_CANDIDATE_AUDIT.tsv",out)
(W/"f10_summary.json").write_text(json.dumps(summary,indent=2,default=lambda value:value.item()),encoding="utf-8")
print([(x["lead"],x["F10_P"],x["F10_BH_q"],x["F10_BY_q"],x["ML14_P"],x["ML14_proxy_top_P"],x["ML14_window_full_GWS"]) for x in summary])
