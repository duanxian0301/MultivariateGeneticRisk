source(file.path(Sys.getenv("INTERVAL_CODE_ROOT", unset="."), "03_latent_factor_modeling", "common.R"))
out<-function(x)file.path("PHASE3G",x)
dump<-function(x,n)fwrite(x,out(n),sep="\t",na="NA")
for(i in 1:120){
 c<-tryCatch(readRDS(out("objects/catalog.rds")),error=function(e)NULL)
 if(!is.null(c))break
 Sys.sleep(2)
}
stopifnot(!is.null(c))
m<-readRDS("PHASE3F/objects/inputs.rds")
pm<-fread(out("PHASE3G_PHENOTYPIC_GENETIC_COMPARISON.tsv"))
r<-list()
for(i in seq_len(nrow(c$axes))){
 a<-c$axes[i]
 L<-c$loadings[[a$row_key]]
 meta<-m$dat[[a$panel]]$meta
 t<-meta[match(names(L),trait_id),trait_name]
 D<-m$S2[t,,drop=FALSE]
 v<-L^2
 sim<-drop(crossprod(v,D))/sqrt(sum(v^2)*colSums(D^2))
 j<-which.max(sim)
 r[[i]]<-data.table(catalog_id=a$catalog_id,axis_id=a$axis_id,S2_best_unsigned_profile=colnames(D)[j],
        S2_unsigned_cosine=sim[j],S2_interpretation=m$S3[match(colnames(D)[j],m$S3[[1]]),get(names(m$S3)[3])],
        overlap_definition="Square genetic pattern then compare to S2 relative contributions; no sign or loading scale inferred.")
}
r<-rbindlist(r)
dump(r,"evidence/S2_unsigned_profile_matches.tsv")
p<-merge(pm,r[,.(axis_id,S2_best_unsigned_profile,S2_unsigned_cosine)],by="axis_id",sort=FALSE,all.x=TRUE)
p<-merge(p,c$axes[,.(axis_id,jk_p05,Tucker_odd_even,derived_energy,white_pct_energy)],by="axis_id",sort=FALSE,all.x=TRUE)
p<-merge(p,c$catalog[,.(catalog_id,scope,phenotypic_status)],by="catalog_id",sort=FALSE,all.x=TRUE)
p[,unmatched_interpretation:=fcase(phen_clear==TRUE,"clear_matched_same_indicators_both_dimensions",
   phenotypic_status=="possible_divergent_structure_requires_validation","divergence_candidate_no_biological_claim",
   reason=="rotation_or_split_merge"|(!is.na(S4_same_vs_independent_Tucker)&S4_same_vs_independent_Tucker<.85),
      "rotation_or_dimension_ambiguity",
   jk_p05<.85|Tucker_odd_even<.88,"sampling_precision_near_stability_boundary",
   scope=="single_solution_stable_occurrence" | white_pct_energy>=.45 | derived_energy>=.45,
      "indicator_coverage_or_representation_sensitive",
   default="unresolved_despite_same_panel_coverage")]
dump(p,"PHASE3G_PHENOTYPIC_GENETIC_COMPARISON.tsv")
t<-fread(out("PHASE3G_LOCAL_MODEL_CANDIDATES.tsv"))
s<-fread(out("PHASE3G_FACTOR_STABILITY.tsv"))
k<-fread(out("PHASE3G_PANEL_SUMMARY.tsv"))
q<-fread(out("evidence/parity_reproduction.tsv"))
stopifnot(nrow(k)==32,sum(k$primary_recommendation)==1,
          all(k$stable_n+k$unstable_n==k$k),all(q$max_abs_diff<1e-10),
          sum(s$stable)==nrow(c$axes),all(!is.na(s[stable==TRUE,catalog_id])),
          uniqueN(s[stable==TRUE,catalog_id])==nrow(c$catalog),
          nrow(t)==nrow(c$catalog), all(p$axis_id%in%s[stable==TRUE,axis_id]))
cat("Exact subsets and 32 panel counts verified; each stable axis maps to one catalog ID.\n")
print(k[recommended_within_panel==TRUE,.(panel,k,n,stable_n,unstable_n,n_classes,score)])
print(c$catalog[,.(catalog_n=.N,clear_phenotype=sum(clear_S4)),by=.(scope,broad_class)])
print(t[, .N, by=status])
