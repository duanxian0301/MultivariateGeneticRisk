source(file.path(Sys.getenv("INTERVAL_CODE_ROOT", unset="."), "03_latent_factor_modeling", "common.R"))
out<-function(x)file.path("PHASE3G",x)
dump<-function(x,n)fwrite(x,out(n),sep="\t",na="NA")
read_wait<-function(path){
 for(i in seq_len(240)){
  r<-tryCatch(readRDS(path),error=function(e)NULL)
  if(!is.null(r))return(r)
  Sys.sleep(2)
 }
 stop("Missing ",path)
}
m<-readRDS("PHASE3F/objects/inputs.rds")
pnames<-names(m$dat)
a<-setNames(lapply(pnames,function(p)read_wait(out(paste0("objects/stability_",p,".rds")))),pnames)
sf<-setNames(lapply(pnames,function(p)readRDS(file.path("PHASE3F/objects",paste0("scan_",p,".rds")))),pnames)
oldn<-fread("PHASE3F/evidence/dimension_votes.tsv")
st<-rbindlist(lapply(a,function(x)x$stability),fill=TRUE)
ps<-rbindlist(lapply(a,function(x)x$summary),fill=TRUE)
stopifnot(nrow(ps)==32L)
ps<-merge(ps,oldn[,.(panel,paLDSC,Optimal_Coordinates,S4_Horn_MINRES)],by="panel",sort=FALSE)
source<-readRDS(out("objects/parity_panels.rds"))
diagQC<-rbindlist(lapply(pnames,function(p){
 o<-source$odd[[p]];e<-source$even[[p]]
 f<-lower.tri(o$R)
 data.table(panel=p,min_raw_odd_eig=min(eig(o$R)),min_raw_even_eig=min(eig(e$R)),
    relative_odd_repair=norm(o$R_EFA-o$R,"F")/norm(o$R,"F"),relative_even_repair=norm(e$R_EFA-e$R,"F")/norm(e$R,"F"),
    rg_parity_pearson=cor(o$R[f],e$R[f]),odd_median_rgSE=median(o$rgSE[f]),even_median_rgSE=median(e$rgSE[f]),
    odd_min_SNP=min(o$N[f]),odd_max_SNP=max(o$N[f]),even_min_SNP=min(e$N[f]),even_max_SNP=max(e$N[f]))
}))
dump(diagQC,"evidence/parity_matrix_QC.tsv")
ps<-merge(ps,diagQC,by="panel",sort=FALSE)
ps[,recommended_within_panel:=FALSE]
for(p in pnames){
 q<-which(ps$panel==p&ps$analysis_role=="requested")
 o<-q[order(-ps$score[q],-ps$stable_fraction[q],ps$k[q])]
 ps[o[1],recommended_within_panel:=TRUE]
}
best<-ps[recommended_within_panel==TRUE][order(-score,-stable_fraction,k)][1]
ps[,primary_recommendation:=panel==best$panel & k==best$k]
setorder(ps,panel,k);dump(ps,"PHASE3G_PANEL_SUMMARY.tsv")
st[,axis_id:=sprintf("%s_k%02d_f%02d",panel,k,factor)]
setorder(st,panel,k,factor)
z<-copy(st[stable==TRUE])
z[,row_key:=seq_len(.N)]
N<-nrow(z)
stopifnot(N>0)
L<-lapply(seq_len(N),function(i) {
 q<-z[i]
 a[[q$panel]]$loadings[[as.character(q$k)]]$weighted$promax[,q$factor]
})
names(L)<-z$axis_id
core<-function(x)head(names(sort(abs(x),decreasing=TRUE))[sort(abs(x),decreasing=TRUE)>=.30],8)
C<-lapply(L,core)
cluster<-seq_len(N)
edges<-list(); link<-matrix(FALSE,N,N); diag(link)<-TRUE
similarity<-diag(N)
for(i in seq_len(N-1L))for(j in (i+1L):N){
 A<-L[[i]];B<-L[[j]]
 common<-intersect(names(A),names(B))
 stopifnot(length(common)>0)
 a0<-A[common];b0<-B[common]
 tt<-sum(a0*b0)/sqrt(sum(a0^2)*sum(b0^2))
 similarity[i,j]<-similarity[j,i]<-tt
 co<-length(common)/min(length(A),length(B))
 ae<-sum(a0^2)/sum(A^2); be<-sum(b0^2)/sum(B^2)
 joint<-intersect(C[[i]],C[[j]])
 co1<-if(length(C[[i]]))length(joint)/length(C[[i]]) else 0
 co2<-if(length(C[[j]]))length(joint)/length(C[[j]]) else 0
 same<-sum(sign(A[joint])==sign(B[joint])*sign(tt))
 same_model<-z$panel[i]==z$panel[j]&&z$k[i]==z$k[j]
 pass<-!same_model&&co>=.75&&ae>=.75&&be>=.75&&abs(tt)>=.85&&co1>=.50&&co2>=.50&&same>=3L
 link[i,j]<-link[j,i]<-pass
 if(abs(tt)>=.55 || pass){
   edges[[length(edges)+1L]]<-data.table(i,j,axis_A=names(L)[i],axis_B=names(L)[j],panel_A=z$panel[i],panel_B=z$panel[j],
       k_A=z$k[i],k_B=z$k[j],common_traits=length(common),fraction_smaller_common=co,loading_energy_A=ae,
       loading_energy_B=be,Tucker_signed=tt,n_shared_core=length(joint),shared_core_prop_A=co1,shared_core_prop_B=co2,
       aligned_same_sign_core=same,shared_core=paste(joint,collapse=","),same_solution=same_model,pair_duplicate_eligible=pass)
 }
}
e<-rbindlist(edges)
# Complete-link groups: every merged member pair must satisfy the same-axis rule.
if(nrow(e)){
 setorder(e,-pair_duplicate_eligible,-aligned_same_sign_core,-n_shared_core)
 e[,abs_Tucker:=abs(Tucker_signed)]
 setorder(e,-pair_duplicate_eligible,-abs_Tucker,-aligned_same_sign_core,i,j)
 for(r in which(e$pair_duplicate_eligible)){
   i<-e$i[r];j<-e$j[r];if(cluster[i]==cluster[j])next
   aa<-which(cluster==cluster[i]);bb<-which(cluster==cluster[j])
   if(all(link[aa,bb,drop=FALSE]))cluster[bb]<-cluster[i]
 }
}
cnt<-data.table(j=seq_len(N),cluster=cluster)
# Catalog ordered by breadth, then individual supported loading stability.
ci<-cnt[,.(n_members=.N,n_panels=uniqueN(z$panel[j]),best_parity=max(z$Tucker_odd_even[j])),by=cluster]
setorder(ci,-n_panels,-n_members,-best_parity,cluster)
ci[,catalog_id:=sprintf("G%02d",seq_len(.N))]
z[,catalog_id:=ci$catalog_id[match(cluster,ci$cluster)]]
# Identify ambiguous branches when a credible edge connects distinct complete-link groups.
e[,':='(catalog_A=z$catalog_id[i],catalog_B=z$catalog_id[j])]
e[,matching_status:=fcase(catalog_A==catalog_B,"same_catalog_axis",
 pair_duplicate_eligible,"potential_split_merge_complete_link_guard",
 abs_Tucker>=.85,"strong_Tucker_coverage_or_core_insufficient",
 default="descriptive_overlap")]
dump(e,"PHASE3G_CROSS_PANEL_MATCHING.tsv")
ph<-list(); per<-list()
for(i in seq_len(N)){
 q<-z[i]
 p<-q$panel; kk<-q$k; ax<-q$factor
 j<-as.character(kk); g<-a[[p]]$loadings[[j]]$weighted$promax
 nS<-oldn[panel==p,S4_Horn_MINRES]
 zS<-list(same_dimension=sf[[p]]$fits$S4[[j]]$promax,
          independent_S4=sf[[p]]$fits$S4[[as.character(nS)]]$promax)
 both<-list()
 for(mode in names(zS)){
  b<-zS[[mode]]
  if(is.null(b))next
  y<-align(g,b)
  sy<-abs(y$raw)>=.65
  jj<-y$map[ax]
  possible<-which(sy[ax,])
  v<-sort(unique(c(jj,possible)))
  v<-v[is.finite(v)]
  scores<-y$raw[cbind(rep(ax,length(v)),v)]
  if(length(v))ph[[length(ph)+1L]]<-data.table(catalog_id=q$catalog_id,axis_id=q$axis_id,panel=p,k=kk,
       genetic_axis=ax,comparison=mode,phen_k=ncol(b),S4_axis=v,Tucker_signed=scores,
       primary_assignment=v%in%jj,genetic_links=sum(sy[ax,]),phen_links=colSums(sy)[v],
       status=ifelse(abs(scores)<.65,"weak_match",ifelse(sum(sy[ax,])>1|colSums(sy)[v]>1,"split_or_merge_candidate","single_strong_link")))
  if(is.finite(jj)) both[[mode]]<-list(t=y$raw[ax,jj],gen=sum(sy[ax,]),s4=sum(sy[,jj]),vec=b[,jj],factor=jj)
 }
 A<-both$same_dimension;B<-both$independent_S4
 scl<-function(x,y)abs(sum(x*y)/sqrt(sum(x^2)*sum(y^2)))
 agree<-if(is.null(A)||is.null(B))NA_real_ else scl(A$vec,B$vec)
 ma<-if(is.null(A))NA_real_ else abs(A$t)
 mb<-if(is.null(B))NA_real_ else abs(B$t)
 clear<-isTRUE(ma>=.85 && mb>=.85 && agree>=.85 && A$gen==1 && A$s4==1 && B$gen==1 && B$s4==1)
 reason<-if(clear)"clear_both" else if(is.null(A)||is.null(B))"phenotypic_assignment_unavailable" else
   if(A$gen>1 || A$s4>1 || B$gen>1 || B$s4>1)"rotation_or_split_merge" else
   if(max(ma,mb)<.65)"weak_in_both_with_same_trait_coverage" else "dimension_rotation_or_precision_uncertainty"
 per[[i]]<-data.table(axis_id=q$axis_id,catalog_id=q$catalog_id,phen_clear=clear,reason=reason,
       same_k_Tucker=ma,independent_k_Tucker=mb,S4_same_vs_independent_Tucker=agree)
}
pm<-rbindlist(per)
pheno<-rbindlist(ph,fill=TRUE)
pheno<-merge(pheno,pm,by=c("catalog_id","axis_id"),all.x=TRUE,sort=FALSE)
dump(pheno,"PHASE3G_PHENOTYPIC_GENETIC_COMPARISON.tsv")
dump(pm,"evidence/S4_axis_assignment_summary.tsv")
z<-merge(z,pm,by=c("catalog_id","axis_id"),sort=FALSE)
# z can be reordered by the join, restore sorted original indices for graph lookup.
setorder(z,row_key)
Ctab<-list();prep<-list();cr<-list()
broad<-function(x)fcase(grepl("Platelet",x,ignore.case=TRUE),"platelet",
 grepl("Reticulocyte|^Immature red cell",x,ignore.case=TRUE),"reticulocyte",
 grepl("red cell",x,ignore.case=TRUE),"red_cell",default="white_cell")
for(id in ci$catalog_id){
 members<-z[catalog_id==id]
 u<-members[order(-Tucker_odd_even,-jk_p05,-Tucker_PSD,-n_strong,panel,k)][1]
 v<-u$row_key
 scope<-if(uniqueN(members$panel)>=2)"cross_panel_recurrent" else
        if(uniqueN(members$k)>=2)"single_panel_recurrent" else "single_solution_stable_occurrence"
 ax<-L[[v]]
 stnames<-m$dat[[u$panel]]$meta
 cls<-setNames(stnames$S1_class,stnames$trait_id)
 trait_names<-setNames(stnames$trait_name,stnames$trait_id)
 nz<-which(abs(ax)>=.30)
 top<-head(names(sort(abs(ax[nz]),decreasing=TRUE)),8)
 ss<-head(names(sort(abs(ax[nz]),decreasing=TRUE)),12)
 cs<-intersect(top,m$compose)
 same<-members$row_key
 min_link<-if(length(same)>1)min(abs(similarity[same,same][lower.tri(similarity[same,same])])) else NA_real_
 maxun<-e[(catalog_A==id|catalog_B==id)&catalog_A!=catalog_B & pair_duplicate_eligible==TRUE,.N]
 anyclear<-any(members$phen_clear)
 code<-if(anyclear)"clear_S4_in_at_least_one_matching_panel" else
   if(scope=="cross_panel_recurrent"&&all(members$reason=="weak_in_both_with_same_trait_coverage")&&u$derived_energy<.25&&u$white_pct_energy<.25)
         "possible_divergent_structure_requires_validation" else "uncertain_no_clear_S4_counterpart"
 Ctab[[length(Ctab)+1L]]<-data.table(catalog_id=id,scope,n_occurrences=nrow(members),n_panels=uniqueN(members$panel),
    panels=paste(sort(unique(members$panel)),collapse=";"),representative=u$axis_id,broad_class=u$broad_class,
    representative_parity=u$Tucker_odd_even,JK_fraction=u$jk_fraction,minimum_within_catalog_Tucker=min_link,
    ambiguous_complete_link_edges=maxun,n_measured_ge030=u$n_measured_ge030,n_ge030=u$n_strong,
    derived_energy=u$derived_energy,white_pct_energy=u$white_pct_energy,clear_S4=anyclear,phenotypic_status=code,
    top_traits=paste(trait_names[top],collapse="; "),member_axes=paste(members$axis_id,collapse=";"))
 # Candidate indicators can be unambiguously rebuilt without carrying over high-k weights.
 direct<-ss[cls[ss]=="Measured"]
 set<-if(length(direct)>=4)head(direct,6) else head(ss,6)
 nset<-length(set); direct_n<-sum(cls[set]=="Measured")
 h<-if(nset>=2)m$dat[[u$panel]]$weighted[set,set,drop=FALSE] else matrix(1,1,1)
 pairs<-if(nset>=2)sum(abs(h[lower.tri(h)])>=.99) else 0L
 hs<-if(nset>=2)min(eig(h)) else NA_real_
 meaningful<-nset>=4 && direct_n>=3 && scope!="single_solution_stable_occurrence" && pairs<=1 && hs>1e-4 &&
       u$white_pct_energy<.45 && length(intersect(set,m$compose))<=2
 status<-if(meaningful)"REBUILD_LOCAL_MEASUREMENT_MODEL" else if(nset<4)"INSUFFICIENT_INDICATORS" else
    if(u$white_pct_energy>=.45 || length(intersect(set,m$compose))>2)"SHARED_DENOMINATOR_REQUIRES_REDESIGN" else
    if(pairs>1 || (is.finite(hs)&&hs<=1e-4))"REDUNDANT_INDICATORS_REQUIRES_REDESIGN" else
    if(direct_n<3)"DERIVED_INDICATORS_REQUIRES_REDESIGN" else "NEEDS_REPEATED_AXIS_SUPPORT"
 prep[[length(prep)+1L]]<-data.table(catalog_id=id,status,representative=u$axis_id,broad_class=u$broad_class,scope,
     n_candidate=nset,n_direct=direct_n,one_factor_nominal_df=nset*(nset+1)/2-2*nset,
     minimum_input_eigen=hs,n_abs_RG_ge_099=pairs,white_pct_energy=u$white_pct_energy,derived_energy=u$derived_energy,
     candidate_trait_ids=paste(set,collapse=";"),candidate_traits=paste(trait_names[set],collapse="; "),
     provenance_guard="Refit local loadings and proper solutions; preserve prior failure gates. Do not reuse exploratory loadings for GWAS.")
 for(j in same){
   ss0<-sign(similarity[v,j])
   cr[[length(cr)+1L]]<-data.table(axis_id=names(L)[j],catalog_id=id,orient_to_representative=ss0)
 }
}
catalog<-rbindlist(Ctab); ca<-rbindlist(prep); asg<-rbindlist(cr)
dump(catalog,"PHASE3G_STABLE_FACTOR_CATALOG.tsv")
dump(ca,"PHASE3G_LOCAL_MODEL_CANDIDATES.tsv")
st<-merge(st,asg,by="axis_id",all.x=TRUE,sort=FALSE)
setorder(st,panel,k,factor);dump(st,"PHASE3G_FACTOR_STABILITY.tsv")
saveRDS(list(best=best,summary=ps,catalog=catalog,axes=z,membership=asg,proposals=ca,loadings=L),out("objects/catalog.rds"))
tot<-catalog[,.(n_catalog=.N,n_cross_panel=sum(scope=="cross_panel_recurrent"),n_recurrent=sum(scope!="single_solution_stable_occurrence"),
   n_clear_phenotype=sum(clear_S4),local_ready=sum(ca$status=="REBUILD_LOCAL_MEASUREMENT_MODEL"))]
dump(tot,"evidence/catalog_totals.tsv")
print(best[,.(panel,k,n,stable_n,unstable_n,n_classes,score)])
print(tot)
