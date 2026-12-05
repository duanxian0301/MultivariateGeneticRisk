source(file.path(Sys.getenv("INTERVAL_CODE_ROOT", unset="."), "03_latent_factor_modeling", "common.R"))
out<-function(x)file.path("PHASE3G",x)
dump<-function(x,n)fwrite(x,out(n),sep="\t",na="NA")
p<-commandArgs(trailingOnly=TRUE)[1]
m<-readRDS("PHASE3F/objects/inputs.rds")
for(i in 1:120){
 px<-tryCatch(readRDS(out("objects/parity_panels.rds")),error=function(e)NULL)
 if(!is.null(px))break
 Sys.sleep(2)
}
stopifnot(!is.null(px))
limit<-list(P84=c(4,16:19),P63=c(4,14:17),P58M=c(4,11:17),
           P58C=c(4,10:16),P98=c(4,17:21))
rq<-list(P84=c(17,18),P63=c(15,16),P58M=c(12,14,16),P58C=c(11,14,15),P98=c(18,20))
rs<-readRDS(file.path("PHASE3F/objects",paste0("scan_",p,".rds")))
reuse<-readRDS(file.path("PHASE3F/objects",paste0("jk_",p,".rds")))
z<-m$dat[[p]]
L<-list(); sums<-list(); sr<-list(); blk<-list()
n<-nrow(z$S);ids<-rownames(z$S)
ix<-which(lower.tri(z$S,diag=TRUE),arr.ind=TRUE)
broad<-function(x)fcase(grepl("Platelet",x,ignore.case=TRUE),"platelet",
      grepl("Reticulocyte|^Immature red cell",x,ignore.case=TRUE),"reticulocyte",
      grepl("red cell",x,ignore.case=TRUE),"red_cell",default="white_cell")
gclass<-broad(z$meta$S1_category)
gb<-c("red_cell","reticulocyte","platelet","white_cell")
for(k in limit[[p]]){
 key<-as.character(k)
 f<-lapply(rs$fits[c("weighted","nearPD")],function(e)e[[key]])
 ref<-f$weighted$promax
 if(is.null(ref)){
   sr[[key]]<-data.table(panel=p,k,factor=1:k,stable=FALSE,failed="full EFA failed")
   next
 }
 if(p%in%c("P63","P58C")){
   f$odd<-rs$fits$odd[[key]]
   f$even<-rs$fits$even[[key]]
 }else{
   for(side in c("odd","even"))f[[side]]<-efa(px[[side]][[p]]$R_EFA,k)
 }
 L[[key]]<-f
 rows<-data.table(panel=p,k,factor=1:k)
 rows[,requested:=k%in%rq[[p]]]
 role<-if(k==4)"low_dimension_baseline" else if(k%in%rq[[p]])"requested" else "adjacent"
 rows[,analysis_role:=role]
 safely<-function(g)if(is.null(g))list(abs=rep(NA_real_,k),map=rep(NA_integer_,k),sign=rep(NA_real_,k)) else align(ref,g)
 near<-safely(f$nearPD$promax)
 vr<-safely(f$weighted$varimax)
 odd<-safely(f$odd$promax)
 even<-safely(f$even$promax)
 cc<-rep(NA_real_,k)
 if(!is.null(f$odd$promax) && !is.null(f$even$promax)){
   a<-f$odd$promax[,odd$map,drop=FALSE]; d<-f$even$promax[,even$map,drop=FALSE]
   cc<-abs(colSums(a*d)/sqrt(colSums(a^2)*colSums(d^2)))
 }
 rows[,':='(Tucker_PSD=near$abs,Tucker_rotation=vr$abs,Tucker_odd_to_full=odd$abs,Tucker_even_to_full=even$abs,
             Tucker_odd_even=cc,odd_factor=odd$map,even_factor=even$map,odd_sign=odd$sign,even_sign=even$sign,
             weighted_converged=isTRUE(f$weighted$ok),nearPD_converged=isTRUE(f$nearPD$ok),
             odd_converged=isTRUE(f$odd$ok),even_converged=isTRUE(f$even$ok))]
 for(d in c(-1L,1L)){
  zz<-rs$fits$weighted[[as.character(k+d)]]$promax
  rows[,(if(d<0)"Tucker_previous_k" else "Tucker_next_k"):=safely(zz)$abs]
 }
 jks<-reuse[k==as.integer(key)]
 new<-nrow(jks)==0
 if(new){
   vals<-lapply(seq(1L,197L,by=4L),function(b){
      R<-project_delete(sym(z$delete[b,],ix,n),ids)
      rr<-if(is.null(R))list(ok=FALSE) else efa(R,k)
      a<-safely(rr$promax)
      data.table(panel=p,k,factor=1:k,block=b-1L,Tucker=a$abs,converged=rr$ok)
   })
   bs<-rbindlist(vals)
   blk[[key]]<-bs
   jks<-bs[,.(jk_n=sum(is.finite(Tucker)),jk_median=if(all(is.na(Tucker))) NA_real_ else median(Tucker,na.rm=TRUE),
        jk_p05=if(all(is.na(Tucker)))NA_real_ else as.numeric(quantile(Tucker,.05,na.rm=TRUE)),
        jk_fraction=mean(is.finite(Tucker)&Tucker>=.85&converged)),by=.(panel,k,factor)]
 }
 rows<-merge(rows,jks,by=c("panel","k","factor"),sort=FALSE,all.x=TRUE)
 rows[,jk_source:=if(new)"computed_Phase3G_fixed_50" else "reused_Phase3F_fixed_50"]
 rows[,stable:=weighted_converged & nearPD_converged & odd_converged & even_converged &
         is.finite(Tucker_odd_even) & Tucker_PSD>=.85 & Tucker_rotation>=.85 & Tucker_odd_even>=.85 & jk_fraction>=.90]
 rows[is.na(stable),stable:=FALSE]
 rows[,failed:=vapply(seq_len(.N),function(i)paste(c(
    if(!isTRUE(weighted_converged[i]&nearPD_converged[i]&odd_converged[i]&even_converged[i]))"EFA convergence",
    if(!isTRUE(Tucker_PSD[i]>=.85))"PSD",
    if(!isTRUE(Tucker_rotation[i]>=.85))"rotation",
    if(!isTRUE(Tucker_odd_even[i]>=.85))"parity",
    if(!isTRUE(jk_fraction[i]>=.90))"common_delete"),collapse="; "),character(1))]
 for(j in seq_len(k)){
  w<-ref[,j];v<-head(order(abs(w),decreasing=TRUE),8)
  d<-vapply(gb,function(g)sum(w[gclass==g]^2)/sum(w^2),numeric(1))
  strong<-abs(w)>=.30
  rows[j,':='(broad_class=names(d)[which.max(d)],class_energy=max(d),
    white_pct_energy=sum(w[ids%in%m$compose]^2)/sum(w^2),
    derived_energy=sum(w[z$meta$S1_class=="Derived"]^2)/sum(w^2),
    n_measured_ge030=sum(strong&z$meta$S1_class=="Measured"),n_strong=sum(strong),
    top_traits=paste(sprintf("%s(%+.3f)",z$meta$trait_name[v],w[v]),collapse="; "))]
 }
 group<-unique(rows[stable==TRUE,broad_class])
 R<-rows[stable==TRUE,Tucker_odd_even]
 mq<-if(!length(R))0 else median(R)
 stable_n<-sum(rows$stable)
 score<-.40*length(group)/4+.20*n/98+.20*stable_n/k+.20*mq
 gna<-vapply(f,function(x)if(is.null(x$u))NA_integer_ else sum(x$u< -0.02),integer(1))
 sum1<-data.table(panel=p,k,n,analysis_role=rows$analysis_role[1],stable_n,unstable_n=k-stable_n,stable_fraction=stable_n/k,
       n_classes=length(group),classes=paste(sort(group),collapse=";"),median_parity_stable=mq,
       parity_median_all=median(rows$Tucker_odd_even,na.rm=TRUE),median_PSD=median(rows$Tucker_PSD,na.rm=TRUE),
       median_JK_P05=median(rows$jk_p05,na.rm=TRUE),score,
       material_heywood_full_weighted=gna["weighted"],material_heywood_full_nearPD=gna["nearPD"],
       material_heywood_odd=gna["odd"],material_heywood_even=gna["even"],
       full_RMS=sqrt(mean((z$weighted-f$weighted$K)[lower.tri(z$weighted)]^2)))
 for(cname in gb)set(sum1,j=paste0("stable_",cname),value=sum(rows$stable&rows$broad_class==cname))
 sums[[key]]<-sum1
 sr[[key]]<-rows
 cat(p,k,stable_n,"of",k,"\n");flush.console()
}
saveRDS(list(loadings=L,stability=rbindlist(sr,fill=TRUE),summary=rbindlist(sums,fill=TRUE)),out(paste0("objects/stability_",p,".rds")),compress=FALSE)
if(length(blk))dump(rbindlist(blk),paste0("evidence/new_delete_",p,".tsv"))
