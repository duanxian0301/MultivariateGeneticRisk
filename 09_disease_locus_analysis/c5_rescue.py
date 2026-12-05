from collections import defaultdict
from rescue_inputs import read,write,PRE,ROOT
r=list(read(PRE/"07_C5_LOCUS_EVIDENCE.tsv")); master={(x["factor"],x["locus_id"]):x for x in read(ROOT/"PHASE4B/01_LOCUS_MASTER.tsv")}
shared={x["locus_id"] for x in master.values() if x["additional_matched_GWS"]=="0"}
author=defaultdict(list)
for x in master.values():author[x["locus_id"]].append(x)
literature={
"rs962993":("Known exact allergy association in the GATA3 region", "https://pmc.ncbi.nlm.nih.gov/articles/PMC3753407/"),
"rs1438673":("Known exact allergy association in the WDR36-CAMK4 region", "https://pmc.ncbi.nlm.nih.gov/articles/PMC3753407/"),
"rs2736100":("Known exact TERT MPN variant", "https://www.nature.com/articles/ncomms7691"),
"rs558240":("Established ABO region for VTE; exact association reported here as Neale sensitivity", "https://pubmed.ncbi.nlm.nih.gov/23650146/"),
"rs2155219":("Published exact asthma variant; 11q13.5 allergic and bowel disease region", "https://pmc.ncbi.nlm.nih.gov/articles/PMC11080610/"),
"rs653178":("ATXN2/SH2B3 immune region; clump also represented by other axes", "https://pmc.ncbi.nlm.nih.gov/articles/PMC3044685/")
}
by_clump=defaultdict(list);out=[]
for q in r:
    if q["group"]!="additional":continue
    m=master[q["axis"],q["clump"]];allrows=author[q["clump"]]
    s,l=literature.get(q["lead"],("No dedicated exact disease-literature confirmation in this audit","NA"))
    q.update(prior_disease_context=s,prior_disease_source=l,overlaps_any_other_shared_axis=int(q["clump"] in shared),
       matching_published_factor_GWS_in_frozen_LD=int(m["additional_matched_GWS"]=="0"),
       all25_any_GWS_in_frozen_LD=int(m["additional_all25_GWS"]=="0"),
       all99_any_GWS_in_frozen_LD=int(m["additional_all99_GWS"]=="0"),
       all25_best_LD_P=m["all25_best_LD_P"],all25_best_LD_SNP=m["all25_best_LD_SNP"],
       all99_best_LD_P=m["all99_best_LD_P"],all99_best_LD_SNP=m["all99_best_LD_SNP"],
       disease_evidence_type="Exact lead allele match" if q["P"]!="NE" else "No exact lead summary statistic",
       region_evidence_type="Physical interval only" if q.get("region_B38_min_P","NE")!="NE" else "Frozen LD members only" if q["linked_member_P"]!="NE" else "Not evaluated",
       causal_signal="NE: no conditional colocalization",passes_exact_family=int(q["P_Bonf_493x6"]!="NE" and float(q["P_Bonf_493x6"])<0.05))
    by_clump[q["endpoint"],q["clump"]].append(q);out.append(q)
assert len(out)==312*7 and len({x["clump"] for x in out})==282
write("C5_ASSOCIATION_EVIDENCE.tsv",out)
reduced=[]
for (e,k),qs in by_clump.items():
    ev=[q for q in qs if q["P"]!="NE"]
    q=min(ev,key=lambda r:float(r["P"])) if ev else qs[0]
    row={key:q[key] for key in ("endpoint","clump","CHR","lead","P","P_Bonf_493x6","region_evidence_type","overlaps_any_other_shared_axis","all25_any_GWS_in_frozen_LD","all99_any_GWS_in_frozen_LD","all25_best_LD_P","all99_best_LD_P","nearest_gene","prior_disease_context","prior_disease_source")}
    reduced.append(dict(row,n_factor_records=len(qs),n_exact_records=len(ev),n_passing_records=sum(x["passes_exact_family"] for x in qs),factor_records=";".join(x["axis"] for x in qs),lead_selection="Minimum observed disease P for reporting; association-level frozen Bonferroni guards scan"))
write("C5_DISTINCT_CLUMPS.tsv",reduced)
sig=[x for x in reduced if x["n_passing_records"]]
write("C5_CORRECTED_LOCUS_HIGHLIGHTS.tsv",sorted(sig,key=lambda x:float(x["P"])))
for e in sorted({x["endpoint"] for x in sig}):
    u=[x for x in sig if x["endpoint"]==e]; print(e,len(u),sum(x["overlaps_any_other_shared_axis"]==0 for x in u),sum(x["all25_any_GWS_in_frozen_LD"]==0 for x in u),sum(x["all99_any_GWS_in_frozen_LD"]==0 for x in u))
old=list(read(PRE/"06_C5_MATCHED_ENRICHMENT.tsv"))
for x in old:x["rescue_decision"]="Original balance limit retained; class enrichment not evaluated"
write("C5_ENRICHMENT_AUDIT.tsv",old)
