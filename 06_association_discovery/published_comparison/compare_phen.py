import os
import csv,gzip,hashlib,json,math,re
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
D=Path("PHASE3M"); W=D/"work"; B=D/"inputs"; P=Path("PHASE3L")
PRIMARY={"F1","F2","F3","F4","F5","F6","F7","F8","F10"}
ACCEPT={"DIRECT","SWAP","STRAND_DIRECT","STRAND_SWAP"}
TH=5e-8
def reader(p):
    op=gzip.open if str(p).endswith(".gz") else open
    with op(p,"rt",encoding="utf-8-sig",newline="") as f:
        yield from csv.DictReader(f,delimiter="\t")
def emit(fn, rows):
    names=list(dict.fromkeys(k for r in rows for k in r))
    with (D/fn).open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=names,delimiter="\t",lineterminator="\n")
        w.writeheader();w.writerows(rows)
pref=Path(os.environ.get("INTERVAL_1KG_HM3_QCED_NOM", "references/1kg_hm3_QCed_noM"))
NSAMPLES=len(pref.with_suffix(".fam").read_text().splitlines())
assert NSAMPLES==489
width=(NSAMPLES+3)//4
pmap={}
with pref.with_suffix(".bim").open() as f:
    for i,l in enumerate(f):
        c,s,_,b,a,o=l.split()
        if s in pmap: raise ValueError("duplicate reference rsID")
        pmap[s]=(i,int(c),int(b),a,o)
bed=np.memmap(pref.with_suffix(".bed"),mode="r",dtype=np.uint8,offset=3,shape=(len(pmap),width))
code=np.array([0,np.nan,1,2]); sh=np.array([0,2,4,6],dtype=np.uint8)
dose={}
comp=str.maketrans("ACGT","TGCA")
def vector(s,c,b,a,o):
    item=pmap.get(s)
    if item is None:return None
    j,ch,pos,al,ot=item
    if (ch,pos)!=(int(c),int(b)) or {a,o} not in ({al,ot},{al.translate(comp),ot.translate(comp)}):
        return None
    if s not in dose:
        v=code[((bed[j,:,None]>>sh)&3).reshape(-1)[:NSAMPLES]]
        good=np.isfinite(v)
        dose[s]=v if good.sum()>=100 and np.std(v[good])>0 else None
    return dose[s]
def link(a,b):
    if a["CHR"]!=b["CHR"] or abs(a["BP"]-b["BP"])>1000000:return None
    v=a["dose"]; w=b["dose"]
    if v is None or w is None:return None
    ok=np.isfinite(v)&np.isfinite(w)
    if ok.sum()<100:return None
    x=v[ok];y=w[ok]
    x=x-x.mean();y=y-y.mean()
    den=(x@x)*(y@y)
    if not den:return None
    rr=float((x@y)**2/den)
    return rr if rr>=.10 else None
def hits_row(r,direction,f):
    return dict(SNP=r["SNP"],CHR=int(r["CHR"]),BP=int(r["BP"]),P=float(r["P"]),BETA=float(r["BETA"]),
        SE=float(r["SE"]),A1=r["A1"],A2=r["A2"],dose=vector(r["SNP"],r["CHR"],r["BP"],r["A1"],r["A2"]))
def clump(hits):
    live={}
    for r in sorted(hits,key=lambda p:(p["P"],p["CHR"],p["BP"],p["SNP"])):
        if any(link(r,v) is not None for v in live.values()):continue
        live[r["SNP"]]=r
    return live
maps=list(reader(P/"PHASE3L_11_PHENOTYPIC_FACTOR_COMPARISON.tsv"))
pre={r["accession"]:r for r in json.loads((B/"phenotype_preflight.json").read_text())}
hit_ids=defaultdict(dict)
membership={r["SNP"]:r["locus_id"] for r in reader(P/"evidence/ld_membership.tsv.gz")}
for r in reader(P/"evidence/significant_primary_hits.tsv.gz"):
    if float(r["P"])<TH:
        hit_ids[r["factor"]][r["SNP"]]=membership[r["SNP"]]
loci_meta={r["locus_id"]:r for r in reader(P/"PHASE3L_LOCUS_SUMMARY.tsv")}
gen_path=P/"PHASE3L_PRIMARY_GWAS.tsv.gz"
cache=W/"primary_beta_se_p.npz"
factors=sorted(PRIMARY,key=lambda f:int(f[1:]))
if not cache.is_file():
    n=1124348
    fp={f:np.empty((n,3),dtype=np.float64) for f in factors}
    ids=[]
    cc=np.empty((n,2),dtype=np.int32)
    alleles=[]
    for i,r in enumerate(reader(gen_path)):
        ids.append(r["SNP"]);cc[i]=[int(r["CHR"]),int(r["BP"])];alleles.append((r["A1"],r["A2"]))
        for f,x in fp.items():
            x[i]=[float(r[f+"_BETA"]),float(r[f+"_SE"]),float(r[f+"_P"])]
    assert len(ids)==n
    np.savez(cache,ids=np.array(ids),alleles=np.array(alleles),coords=cc,**fp)
G=np.load(cache); idx={s:i for i,s in enumerate(G["ids"])}
C=G["coords"]; AL=G["alleles"]
assert len(idx)==1124348
STAT={f:G[f] for f in factors}
def phen_matched(path):
    stat={}; reason=Counter(); bad=set(); coords=set(); named=set()
    for r in reader(path):
        s=r["SNP"]; code=r["status"]; reason[code]+=1; coords.add(s)
        if code!="RSID_CONFLICT":named.add(s)
        if code not in ACCEPT:continue
        if s in stat:
            bad.add(s);continue
        stat[s]=(float(r["BETA"]),float(r["SE"]),float(r["P"]),code)
    for s in bad:stat.pop(s,None)
    return stat,reason,coords,named,bad
def stats(x,y):
    if len(x)<3:return "", "", 0
    good=(x!=0)&(y!=0)
    c=float(np.corrcoef(x,y)[0,1]) if x.std()>0 and y.std()>0 else ""
    sign=float(np.mean((x[good]>0)==(y[good]>0))) if np.any(good) else ""
    return c,sign,int(good.sum())
access=[]; output=[]
for row in maps:
    acc=row["accession"]; f=row["mapped_genetic_factor"]
    p=pre[acc]
    dl=B/(acc+".download.json"); sv=W/(acc+".scan.tsv")
    d=json.loads(dl.read_text()) if dl.exists() else {}
    record={k:p.get(k,"") for k in ("accession","published_factor","mapped_genetic_factor","published_N","summary_url",
            "head_status","head_content_length","prefix_status","prefix_content_range","prefix_first_bytes","suffix_status","suffix_content_range",
            "index_status","range_total_bytes","published_integrity_files","head_last_modified","head_etag")}
    record.update(access_confirmed=p["access_confirmed"],download_status=d.get("status","PENDING"),
       official_md5=d.get("official_md5",""),local_md5=d.get("local_md5",""),sha256=d.get("sha256",""),local_bytes=d.get("bytes",""),detail=d.get("error",""))
    meta=B/(acc+".meta.yaml")
    if meta.is_file():
        m=meta.read_text()
        record["metadata_genome_build"]=re.search(r"genome_assembly:\s*(\S+)",m)[1]
        record["metadata_coordinate_system"]=re.search(r"coordinate_system:\s*(\S+)",m)[1]
        record["metadata_N"]=re.search(r"sample_size:\s*(\d+)",m)[1]
        record["summary_format"]=re.search(r"file_type:\s*(.+)",m)[1]
    sc=list(reader(sv))[0] if sv.is_file() else {}
    record.update(sc)
    record["stream_to_EOF_verified"]=int(bool(sc))
    access.append(record)
    base=dict(row_type="MAPPING_SUMMARY",accession=acc,published_factor=row["published_factor"],
        genetic_factor=f,evidence_class=row["factor_evidence"],mapping_status=row["mapping_status"],
        S2_unsigned_cosine=row["S2_unsigned_cosine"],phenotype_mass_covered=row["phenotype_mass_covered"],
        sample_relation="INTERVAL_SHARED_PROVENANCE_NOT_INDEPENDENT",phenotype_N=row["published_N"],
        genetic_snp_scope="PHASE3L_HM3_N1124348",comparison_build="GRCh37",
        phenotype_full_GWS_rows=sc.get("GWS_rows",""))
    if f not in PRIMARY:
        output.append(dict(**base,status="DESCRIPTIVE_MAPPING_ONLY_F12_EXCLUDED"));continue
    if not sc or d.get("status")!="VERIFIED_OFFICIAL_MD5":
        output.append(dict(**base,status="NO_FULLY_VERIFIED_FILE"));continue
    mm,match_counts,coord,named,bad=phen_matched(W/(acc+".hm3.tsv"))
    snps=list(mm)
    loc=np.array([idx[s] for s in snps],dtype=np.intp)
    bse=np.array([mm[s][:3] for s in snps])
    ga=STAT[f][loc,:]
    both=(ga[:,2]<TH)&(bse[:,2]<TH)
    corr,sign,nz=stats(ga[:,0],bse[:,0])
    bc,bs,bn=stats(ga[both,0],bse[both,0])
    pg=[];gg=defaultdict(list); exact=0
    for j,s in enumerate(snps):
        pval=bse[j,2]; gval=ga[j,2]
        if pval>=TH and gval>=TH:continue
        x=loc[j]; c,b=map(int,C[x]); a,o=map(str,AL[x])
        common={"SNP":s,"CHR":c,"BP":b,"A1":a,"A2":o}
        if pval<TH:
            pg.append(hits_row(dict(**common,P=pval,BETA=bse[j,0],SE=bse[j,1]),"P",f))
        if gval<TH:
            gg[hit_ids[f][s]].append(hits_row(dict(**common,P=gval,BETA=ga[j,0],SE=ga[j,1]),"G",f))
        exact+=bool(pval<TH and gval<TH)
    gen={k:min(v,key=lambda z:(z["P"],z["SNP"])) for k,v in gg.items()}
    g_ok={l:g for l,g in gen.items() if loci_meta[l]["LD_status"]!="LD_UNRESOLVED" and g["dose"] is not None}
    pg_ld=[x for x in pg if x["dose"] is not None]
    pg_clump=clump(pg_ld)
    cross={}
    for l,r in g_ok.items():
        for s,v in pg_clump.items():
            r2=link(r,v)
            if r2 is not None: cross[l,s]=r2
    glink={x[0] for x in cross};plink={x[1] for x in cross}
    output.append(dict(**base,status="COMPARED_COMMON_ALIGNED_HM3",
       common_coordinate_n=len(coord),same_rsid_coordinate_n=len(named),aligned_common_n=len(mm),
       aligned_direct_n=sum(x[3] in {"DIRECT","STRAND_DIRECT"} for x in mm.values()),
       aligned_effect_flip_n=sum(x[3] in {"SWAP","STRAND_SWAP"} for x in mm.values()),
       palindromic_excluded_records=match_counts["PALINDROMIC_EXCLUDED"],allele_conflict_records=match_counts["ALLELE_CONFLICT"],
       rsid_conflict_records=match_counts["RSID_CONFLICT"],duplicate_alignment_excluded_n=len(bad),
       beta_pearson_r=corr,sign_concordance=sign,sign_concordance_n=nz,
       both_GWS_exact_SNP_n=exact,both_GWS_beta_r=bc,both_GWS_sign_concordance=bs,
       both_GWS_sign_concordance_n=bn,phenotype_GWS_aligned_HM3_SNP_n=len(pg),
       phenotype_GWS_LD_unresolved_SNP_n=len(pg)-len(pg_ld),phenotype_GWS_independent_clump_n=len(pg_clump),
       genetic_GWS_aligned_HM3_sentinel_regions_n=len(gen),genetic_GWS_regions_LD_evaluable_n=len(g_ok),
       genetic_GWS_regions_LD_unresolved_n=len(gen)-len(g_ok),matched_genetic_LD_clump_n=len(glink),
       matched_phenotypic_LD_clump_n=len(plink),linked_LD_clump_pair_n=len(cross),
       genetic_only_candidate_LD_clump_n=len(g_ok)-len(glink),phenotypic_only_candidate_LD_clump_n=len(pg_clump)-len(plink)))
    small=dict(accession=acc,published_factor=row["published_factor"],genetic_factor=f,evidence_class=row["factor_evidence"])
    rkeys=["SNP","CHR","BP","A1","A2","BETA","SE","P"]
    def region(tag,g={},ph={},l="",r2=""):
        return dict(row_type="REGION",**small,status=tag,genetic_locus_id=l,LD_r2=r2,
             **{"genetic_lead_"+k:g.get(k,"") for k in rkeys},
             **{"phenotype_lead_"+k:ph.get(k,"") for k in rkeys})
    for (l,s),r2 in cross.items():output.append(region("LD_OVERLAP",g_ok[l],pg_clump[s],l,r2))
    for l in set(g_ok)-glink:output.append(region("GENETIC_ONLY_CANDIDATE_COMMON_LD_SCOPE",g=g_ok[l],l=l))
    for s in set(pg_clump)-plink:output.append(region("PHENOTYPIC_ONLY_CANDIDATE_COMMON_LD_SCOPE",ph=pg_clump[s]))
emit("PHASE3M_PHENOTYPIC_GWAS_ACCESS_AUDIT.tsv",access)
emit("PHASE3M_FACTOR_GWAS_COMPARISON.tsv",output)
print(json.dumps([r for r in output if r["row_type"]=="MAPPING_SUMMARY"],ensure_ascii=True),flush=True)
