import csv,json,math
from collections import Counter,defaultdict
from pathlib import Path
D=Path("PHASE3M");W=D/"work";Q=Path("PHASE3L")
def read(p):
    with p.open(encoding="utf-8-sig",newline="") as f: return list(csv.DictReader(f,delimiter="\t"))
def hit(s):
    if not s:return {}
    k=["SNP","BP","REF","ALT","BETA","SE","P","R2","INFO","EAF","source_key"]
    return dict(zip(k,s.split("|"),strict=True))
def key(h):
    return (float(h["P"]),h["SNP"]) if h else (math.inf,"")
def result_name(x):
    return "" if not x else x
t=[r["trait"] for r in read(W/"raw_inputs.tsv")]
reg=read(W/"four_windows.tsv")
prox={ (r["region"],r["SNP"]):r for r in read(W/"four_ld_proxies.tsv")}
old={ (r["locus_id"],r["trait"]):r for r in read(Q/"PHASE3L_84_TRAIT_COMPARISON.tsv") if r["row_type"]=="REGION_TRAIT"}
gwas={r["locus_id"]:r for r in read(Q/"PHASE3L_410_LOCUS_DETAIL.tsv")}
by=defaultdict(list)
for trait in t:
    path=W/"raw_scans"/(trait+".tsv")
    if not path.is_file(): continue
    rs=read(path); assert len(rs)==4 and all(r["trait"]==trait for r in rs)
    for r in rs:by[r["locus_id"]].append(r)
nt_valid=len({r["trait"] for v in by.values() for r in v})
comp=str.maketrans("ACGT","TGCA")
def sign(a,o,a1,a2):
    if (a,o)==(a1,a2):return 1,"DIRECT"
    if (a,o)==(a2,a1):return -1,"SWAP"
    if {a1,a2} in ({"A","T"},{"C","G"}):return 0,"PALINDROMIC_STRAND_UNRESOLVED"
    if (a.translate(comp),o.translate(comp))==(a1,a2):return 1,"STRAND"
    if (a.translate(comp),o.translate(comp))==(a2,a1):return -1,"STRAND_SWAP"
    return 0,"CONFLICT"
out=[]
summaries=[]
for m in reg:
    k=m["region"]; gen=gwas[k]
    candidates=by[k]; v=[]
    base=dict(locus_id=k,genome_build="GRCh37",CHR=m["CHR"],locus_lead=m["SNP"],lead_BP=m["BP"],lead_A1=m["A1"],lead_A2=m["A2"],
        factor=m["factor"],factor_at_lead_beta=gen["at_locus_lead_BETA"],factor_at_lead_SE=gen["at_locus_lead_SE"],factor_at_lead_P=gen["at_locus_lead_P"],
        expanded_start=m["start"],expanded_end=m["end"],proxy_reference_n=489,window_radius_bp=1000000,proxy_r2_min=.10,
        reference_SNPs_including_lead=sum(j==k for j,s in prox),expected_traits=84)
    for r in candidates:
        trait=r["trait"]; prior=old[k,trait]
        rawhits=[hit(x) for x in r["lead_hits"].split(";") if x]
        # The raw single-trait effect is on ALT. Prefer the exact previously used source-variant key.
        raw=list(h for h in rawhits if h["source_key"]==prior["lead_source_variant"])
        if len(raw)!=1:
            raw=[h for h in rawhits if sign(h["ALT"],h["REF"],m["A1"],m["A2"])[0]!=0]
        a=raw[0] if len(raw)==1 else {}
        wa=hit(r["best_window"]); la=hit(r["best_LD"])
        pxy=prox.get((k,la.get("SNP")))
        ldsgn=None; ldst="NO_MATCHED_PROXY"
        if pxy:
            if {pxy["BIM_A1"],pxy["BIM_A2"]} in ({"A","T"},{"C","G"}) and la["SNP"]!=m["SNP"]:
                ldst="PALINDROMIC_PROXY_DIRECTION_EXCLUDED"
            else:
                s,ldst=sign(la["ALT"],la["REF"],pxy["BIM_A2"],pxy["BIM_A1"])
                if s:ldsgn=float(la["BETA"])*s*(1 if float(pxy["r_A2_vs_lead_A1"])>0 else -1)
        leadsgn,ast=sign(a["ALT"],a["REF"],m["A1"],m["A2"]) if a else (0,"MISSING_OR_AMBIGUOUS_LEAD")
        oldok=bool(a and leadsgn and math.isclose(float(prior["lead_beta_on_phase3l_A1"]),float(a["BETA"])*leadsgn,rel_tol=2e-5,abs_tol=1e-9)
                  and math.isclose(float(prior["lead_P"]),float(a["P"]),rel_tol=2e-5,abs_tol=1e-300))
        y=dict(row_type="TRAIT",**base,trait=trait,source=r["source"],raw_file_rows=r["file_rows"],
            raw_chrom_unreadable_rows=r["unparsed_CHR_rows"],window_rows=r["window_rows"],window_invalid_rows=r["window_invalid"],
            window_P_lt_5e_8_rows=r["window_gws"],LD_proxy_rows=r["proxy_rows"],LD_proxy_P_lt_5e_8_rows=r["proxy_gws"],
            proxy_allele_conflicts=r["proxy_allele_conflicts"],raw_lead_records=len(rawhits),lead_strand=ast,
            lead_beta_on_factor_A1=float(a["BETA"])*leadsgn if leadsgn else "",lead_reproduces_phase3l=int(oldok),
            best_LD_r2=pxy["r2"] if pxy else "",best_LD_allele_alignment=ldst,
            best_LD_beta_phase_aligned=ldsgn if ldsgn is not None else "",
            best_LD_direction_vs_factor=(("SAME" if ldsgn*float(gen["at_locus_lead_BETA"])>0 else "OPPOSITE")
               if ldsgn and float(gen["at_locus_lead_BETA"]) else ""))
        for prefix,h in (("lead_",a),("best_window_",wa),("best_LD_",la)):
            y.update({prefix+i:value for i,value in h.items()})
        v.append((y,a,wa,la))
    count=len(v)
    aligned=sum(1 for x in v if x[0]["lead_reproduces_phase3l"])
    summary=dict(row_type="REGION_SUMMARY",**base,raw_files_scanned=count,raw_leads_reproducing_phase3l=aligned)
    sig={}
    for i,label in ((1,"lead"),(2,"window"),(3,"LD")):
        sig[label]=sum(key(z[i])[0]<5e-8 for z in v)
        best=min(v,key=lambda z:key(z[i]),default=None)
        summary[label+"_n_traits_GWS"]=sig[label]
        if best:
            summary[label+"_top_trait"]=best[0]["trait"]
            summary[label+"_top_SNP"]=best[i].get("SNP","")
            summary[label+"_top_P"]=best[i].get("P","")
            if label=="LD":summary["top_LD_r2"]=best[0]["best_LD_r2"]
    summary["assessment"]=("INCOMPLETE_RAW_INPUT" if count!=84 or aligned!=84 else
             "SINGLE_TRAIT_GWS_AT_LEAD_OR_LD_PROXY" if sig["lead"] or sig["LD"] else
             "WINDOW_HAS_GWS_BUT_TYPED_PROXY_SET_DOES_NOT" if sig["window"] else "CANDIDATE_RETAINED_WITHIN_TESTED_WINDOW")
    summaries.append(summary)
    out +=[summary]+[z[0] for z in v]
names=list(dict.fromkeys(k for r in out for k in r))
with (D/"PHASE3M_FOUR_INCREMENTAL_AUDIT.tsv").open("w",encoding="utf-8",newline="") as f:
    w=csv.DictWriter(f,fieldnames=names,delimiter="\t",lineterminator="\n");w.writeheader();w.writerows(out)
(W/"four_summary.json").write_text(json.dumps(summaries,indent=2),encoding="utf-8")
print("raw complete",nt_valid,json.dumps([{k:x[k] for k in ("locus_id","raw_files_scanned","raw_leads_reproducing_phase3l","window_n_traits_GWS","LD_n_traits_GWS","assessment")} for x in summaries]),flush=True)
