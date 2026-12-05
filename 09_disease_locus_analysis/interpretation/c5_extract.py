import csv,gzip
from pathlib import Path
from collections import defaultdict
def read(p):
    op=gzip.open if str(p).endswith((".gz",".bgz")) else open
    with op(p,"rt",encoding="utf-8-sig",newline="") as f:yield from csv.DictReader(f,delimiter="\t")
def write(p,rr):
    rr=list(rr)
    if not rr:return
    fields=list(dict.fromkeys(k for r in rr for k in r))
    with open(p,"w",newline="",encoding="utf8") as f:
        w=csv.DictWriter(f,fields,delimiter="\t",lineterminator="\n",restval="NE")
        w.writeheader();w.writerows(rr)
root=Path(".."); res=root/"C4_C5_RESCUE_RELAXED_GATE"; pre=root/"C4_C5_GENETIC_DISCOVERY_UTILITY"
def compute():
    lead={(r["endpoint"],r["clump"]):r for r in read(res/"C5_CORRECTED_LOCUS_HIGHLIGHTS.tsv")}
    master={(r["factor"],r["locus_id"],r["factor_lead_rsid"]):r for r in read(root/"PHASE4B/01_LOCUS_MASTER.tsv")}
    rows=[r for r in read(res/"C5_ASSOCIATION_EVIDENCE.tsv") if r["passes_exact_family"]=="1"]
    assert len(lead)==19 and len({k[1] for k in lead})==17 and sum(r["all25_any_GWS_in_frozen_LD"]=="0" for r in lead.values())==15 and len({(r["endpoint"],r["clump"]) for r in rows})==19
    need=defaultdict(set); fig={}
    for r in rows:
        m=master[r["axis"],r["clump"],r["lead"]]
        alleles=set((m["factor_lead_effect_allele"],m["factor_lead_other_allele"]))
        if r["endpoint"]=="Neale VTE":need[int(r["GRCh37_position"])]=alleles
    neale=root/"BIOLOGICAL_CLINICAL_EXTENSION_REFINED_PILOT/LOCAL_CACHE/I9_VTE.neale.assembled.bgz"
    with gzip.open(neale,"rt") as f:
        names=f.readline().strip().split("\t")
        for line in f:
            v,*_=line.split("\t",1)
            ss=v.split(":")
            if len(ss)!=4 or not ss[0].isdigit():continue
            c,p,a,b=ss
            if int(c)>9 or int(c)==9 and int(p)>max(need):break
            if c=="9" and int(p) in need and {a,b}==need[int(p)]:fig[int(p)]=dict(zip(names,line.strip().split("\t")))
    source={}
    for e in {r["endpoint"] for r in rows if r["endpoint"]!="Neale VTE"}:
        for raw in read(pre/"LOCAL_CACHE"/(e+".points.tsv")):
            for rs in raw["rsids"].replace(",",";").split(";"):
                source.setdefault((e,rs),[]).append(raw)
    main=[]
    representatives=set()
    for r in rows:
        e=r["endpoint"];sn=r["lead"]
        m=master[r["axis"],r["clump"],sn]
        q=lead[e,r["clump"]];ea=m["factor_lead_effect_allele"];oa=m["factor_lead_other_allele"]
        if e=="Neale VTE":
            t=fig[int(r["GRCh37_position"])]
            assert t["low_confidence_variant"]=="false"
            s=float(t["se"]);beta=float(t["beta"])*(1 if t["minor_allele"]==ea else -1)
            assert t["minor_allele"] in (ea,oa)
            scope="Linear probability coefficient; observed Neale VTE scale"
            source_name="Neale R2 I9_VTE raw BGZF"; loc=t["variant"]; cited_p=t["pval"]
            build="GRCh37"; n=t["n_complete_samples"]
        else:
            aset={ea,oa};pool=[x for x in source[e,sn] if {x["ref"],x["alt"]}==aset or {x["ref"].translate(str.maketrans("ACGT","TGCA")),x["alt"].translate(str.maketrans("ACGT","TGCA"))}==aset]
            assert len(pool)==1,(e,sn,len(pool))
            t=pool[0];a=t["alt"]
            if {t["ref"],a}!=aset:a=a.translate(str.maketrans("ACGT","TGCA"))
            s=float(t["sebeta"]);beta=float(t["beta"])*(1 if a==ea else -1)
            scope="FinnGen log odds ratio";source_name="FinnGen R13 official indexed lead";cited_p=t["pval"]
            loc=f'{t["chrom"]}:{t["pos"]}:{t["ref"]}:{t["alt"]}'; build="GRCh38";n="NE"
        delta=abs(beta/s-float(r["Z"]))
        assert delta<.025,(e,sn,delta)
        key=(e,r["clump"])
        representative=sn==q["lead"] and key not in representatives
        if representative:representatives.add(key)
        main.append(dict(endpoint=e,clump=r["clump"],factor=r["axis"],lead=sn,representative_by_prior_rule=int(representative),CHR=r["CHR"],BP37=r["GRCh37_position"],
            clump_start37=m["clump_member_start"],clump_end37=m["clump_member_end"],A1=ea,A2=oa,disease_beta_A1=beta,disease_SE=s,disease_Z_archived=r["Z"],
            Z_rounding_delta=delta,disease_source_P=cited_p,frozen_P=r["P"],Bonferroni_493x6=r["P_Bonf_493x6"],disease_source=source_name,disease_effect_scale=scope,
            disease_source_coord=loc,disease_source_build=build,disease_variant_N=n,
            matched_published_factor_P=m["matched_phenotype_lead_P"],matched_published_factor_has_GWS_LD_clump=int(m["additional_matched_GWS"]=="0"),
            all25_have_GWS_LD_overlap=r["all25_any_GWS_in_frozen_LD"],all25_best_LD_P=m["all25_best_LD_P"] or "NE",all25_best_LD_SNP=m["all25_best_LD_SNP"] or "NE",
            all99_have_GWS_LD_overlap=r["all99_any_GWS_in_frozen_LD"],all99_best_LD_P=m["all99_best_LD_P"] or "NE",all99_best_LD_SNP=m["all99_best_LD_SNP"] or "NE",
            distinct_clump_all25_covered_in_representative=q["all25_any_GWS_in_frozen_LD"],
            nearest_gene=r["nearest_gene"],VEP=r["VEP"],blood_trait_previous_exact_or_high_LD=r["prior_blood_trait_exact_or_high_LD_records"],
            disease_evidence_level="EXACT_LEAD",ld_proxy_claim="None used for this disease effect",separate_region_evidence=r["region_evidence_type"],
            region_minimum_P=r.get("region_B38_min_P","NE"),region_best_snp=r.get("region_B38_best_rsid","NE"),colocalization="NE; no shared causal variant inferred"))
    write("AUDIT/C5_EXACT_EFFECT_QC.tsv",main)
    print(len(main),len(lead),len({k[1] for k in lead}))
if __name__=="__main__":compute()
