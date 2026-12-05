source(file.path(Sys.getenv("INTERVAL_CODE_ROOT", unset="."), "03_latent_factor_modeling", "common.R"))
out<-function(x)file.path("PHASE3G",x)
dump<-function(x,n)fwrite(x,out(n),sep="\t",na="NA")
m<-readRDS("PHASE3F/objects/inputs.rds")
z<-readRDS(out("objects/catalog.rds"))
r<-lapply(seq_len(nrow(z$axes)),function(i){
 a<-z$axes[i]
 L<-z$loadings[[a$row_key]]
 rep_id<-z$catalog[catalog_id==a$catalog_id,representative]
 q<-z$loadings[[rep_id]]
 anchor<-names(q)[which.max(abs(q))]
 align_sign<-z$membership[axis_id==a$axis_id,orient_to_representative]*sign(q[anchor])
 ti<-m$dat[[a$panel]]$meta[match(names(L),trait_id),trait_name]
 stopifnot(length(align_sign)==1,is.finite(align_sign),all(!is.na(ti)))
 data.table(catalog_id=a$catalog_id,axis_id=a$axis_id,panel=a$panel,k=a$k,axis_factor=a$factor,
    anchor,anchor_sign_factor=align_sign,trait_id=names(L),trait_name=ti,
    original_pattern=as.vector(L),aligned_pattern=as.vector(L)*align_sign)
})
dump(rbindlist(r),"evidence/aligned_stable_loadings.tsv")
x<-fread(out("PHASE3G_CROSS_PANEL_MATCHING.tsv"))[matching_status=="potential_split_merge_complete_link_guard"]
x[,pair:=paste(pmin(catalog_A,catalog_B),pmax(catalog_A,catalog_B),sep="_vs_")]
cross<-x[,.(positive_edges=.N,max_Tucker=max(abs_Tucker)),by=pair]
dump(cross,"evidence/catalog_ambiguity_pairs.tsv")
ph<-z$axes[phen_clear==TRUE,.(n_clear_panels=uniqueN(panel)),by=catalog_id]
dump(ph,"evidence/S4_clear_panel_support.tsv")
cat("Catalog pairs with qualifying pairwise links blocked by complete-link:",
    paste(cross$pair,collapse=","),"\n")
cat("Catalog axes with clear S4 counterparts in >=2 panels:",sum(ph$n_clear_panels>=2),"\n")
