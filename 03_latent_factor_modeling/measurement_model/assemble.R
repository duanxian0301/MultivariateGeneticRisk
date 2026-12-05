source(file.path(Sys.getenv("INTERVAL_CODE_ROOT", unset="."), "03_latent_factor_modeling", "common.R"))
out<-function(x)file.path("PHASE3J",x)
dump<-function(x,n)fwrite(x,out(n),sep="\t",na="NA")
a<-readRDS("PHASE3I/objects/models_P84_17.rds")
m<-readRDS("PHASE3F/objects/inputs.rds")
ref<-readRDS("PHASE3G/objects/stability_P84.rds")$loadings[["17"]]$weighted$promax
old<-fread("PHASE3I/PHASE3I_GLOBAL_MODEL_QC.tsv")[panel=="P84"&k==17]
stable<-fread("PHASE3G/PHASE3G_FACTOR_STABILITY.tsv")[panel=="P84"&k==17&stable==TRUE]
n<-nrow(ref); ids<-rownames(ref); k<-17L
stopifnot(n==84,nrow(stable)==10L)
get<-function(g){
 for(i in 1:240){
    z<-tryCatch(suppressWarnings(readRDS(out(paste0("objects/model_",g,".rds")))),error=function(e)NULL)
    if(length(z)==4) return(z)
    Sys.sleep(2)
 }
 stop("Missing fits ",g)
}
all<-list(Archived=a,A=get("A"),B=get("B"),C=get("C"))
for(d in names(a)){
 mm<-a[[d]]$metrics
 all$Archived[[d]]$opt_conv<-mm$converged
 all$Archived[[d]]$rotation<-mm$rotation_converged
 all$Archived[[d]]$CFI<-mm$CFI_trace_adjusted
 all$Archived[[d]]$RMS<-mm$RMS
 all$Archived[[d]]$maxres<-old[dataset==d,max_abs_all_residual]
 all$Archived[[d]]$eig_theta<-mm$min_resid_eigen
 all$Archived[[d]]$eig_phi<-mm$min_latent_eigen
 all$Archived[[d]]$rank<-mm$loading_rank
 all$Archived[[d]]$nfree<-mm$n_loading_free
}

M<-list(); L<-list(); P<-list(); H<-list(); RR<-list(); TT<-list()
coscol<-function(A,B){abs(colSums(A*B)/sqrt(colSums(A^2)*colSums(B^2)))}
paths<-rbind(c("IGpct","IGn"),c("RETn","RETpct"))
idxp<-cbind(match(paths[,1],ids),match(paths[,2],ids))
for(g in names(all)){
 ff<-all[[g]]
 keep<-data.table(model=g,axis_id=stable$axis_id,factor=stable$factor)
 for(d in names(ff)){
   f<-ff[[d]]
   good<-!is.null(f$L)
   t<-if(good)coscol(ref,f$L) else rep(NA_real_,k)
   keep[,(paste0("Tucker_ref_",d)):=t[stable$factor]]
 }
 oe<-if(is.null(ff$odd$L) ||is.null(ff$even$L))rep(NA_real_,k)else coscol(ff$odd$L,ff$even$L)
 keep[,Tucker_odd_even:=oe[stable$factor]]
 A<-as.matrix(keep[,grep("^Tucker",names(keep)),with=FALSE])
 keep[,stable_retained:=rowSums(is.finite(A)&A>=.85)==ncol(A)]
 TT[[g]]<-keep
 bad<-unique(unlist(lapply(ff,function(f)if(is.null(f$theta))integer()else which(diag(f$theta)< -1e-8))))
 near<-unique(unlist(lapply(ff,function(f)if(is.null(f$theta))integer()else which(diag(f$theta)>= -1e-8&diag(f$theta)<1e-6))))
 bad<-sort(unique(c(bad,near)))
 stat<-list()
 for(d in names(ff)){
  z<-ff[[d]]
  if(is.null(z$L)){
    stat[[d]]<-data.table(model=g,dataset=d,converged=FALSE,local_gate=FALSE,error=z$error)
    next
  }
  theta<-diag(z$theta); er<-z$resid

  q<-head(order(abs(er[lower.tri(er)]),decreasing=TRUE),10)
  vi<-which(lower.tri(er),arr.ind=TRUE)[q,,drop=FALSE]
  RR[[length(RR)+1L]]<-data.table(model=g,dataset=d,trait_1=ids[vi[,1]],trait_2=ids[vi[,2]],residual=er[vi])
  P[[length(P)+1L]]<-data.table(model=g,dataset=d,i=rep(1:k,k),j=rep(1:k,each=k),Phi=as.vector(z$phi))
  L[[length(L)+1L]]<-data.table(model=g,dataset=d,trait_id=rep(ids,k),factor=rep(1:k,each=n),pattern=as.vector(z$L),
                               structure=as.vector(z$L%*%z$phi),residual_fraction=rep(theta,k))
  if(length(bad)){
    se<-z$tse[bad]; ci_lower<-theta[bad]-qnorm(.975)*se;ci_upper<-theta[bad]+qnorm(.975)*se
    diag<-fcase(theta[bad]< -.02 | (!is.na(ci_upper)&ci_upper<0),"MATERIAL",
        theta[bad]< -1e-8,"NEGATIVE_NEAR_BOUNDARY",
        theta[bad]<1e-6,"BOUNDARY",default="NONNEGATIVE")
    H[[length(H)+1L]]<-data.table(model=g,dataset=d,trait_id=ids[bad],residual_fraction=theta[bad],
       SE=se,CI95_low=ci_lower,CI95_high=ci_upper,status=diag,
       inference=if(g=="Archived")"Phase 3I sandwich; genetic scaling held fixed"
       else if(g=="B")"delta sandwich for standardized residual fraction"
       else "no ordinary Wald interval for constrained fit")
  }
  active_count<-if(g%in%c("A","C"))sum(theta<1e-6)else 0L
  e1<-z$theta[idxp]; det<-theta[idxp[,1]]*theta[idxp[,2]]-e1^2
  ok<-isTRUE(z$opt_conv)&&isTRUE(z$rotation)&&z$rank==z$nfree&&z$eig_theta>= -1e-8&&z$eig_phi>1e-8&&
       z$CFI>=.90&&z$RMS<=.10&&z$maxres<=.25
  why<-c(if(!isTRUE(z$opt_conv))"optim",if(!isTRUE(z$rotation))"rotation",
         if(z$rank!=z$nfree)"identification",if(z$eig_theta< -1e-8)"residual_not_PSD",
         if(z$eig_phi<=1e-8)"latent_not_PD", if(z$CFI<.90)"CFI", if(z$RMS>.10)"RMS",
         if(z$maxres>.25)"key_local_residual")
  stat[[d]]<-data.table(model=g,dataset=d,converged=z$opt_conv,rotation_converged=z$rotation,
       loading_Jacobian_rank=z$rank,n_loading_free=z$nfree,n_active_uniqueness_constraints=active_count,
       local_tangent_loading_dim=z$nfree-active_count,CFI_trace_adjusted=z$CFI,RMS=z$RMS,max_abs_residual=z$maxres,
       min_residual_eigen=z$eig_theta,min_latent_eigen=z$eig_phi,n_negative_variances=sum(theta< -1e-8),
       n_material_negative=sum(theta< -.02),IG_residual=er[idxp][1],RET_residual=er[idxp][2],
       IG_resid_cov=e1[1],RET_resid_cov=e1[2],IG_resid_block_det=det[1],RET_resid_block_det=det[2],
       local_gate=ok,gate_reasons=paste(why,collapse=";"),error="",
       stationarity=if(is.null(z$stationarity_diagnostic))NA_real_ else z$stationarity_diagnostic)
 }
 st<-rbindlist(stat,fill=TRUE)
 st[,historical_axes_retained:=sum(keep$stable_retained)]
 st[,whole_model_eligible:=all(local_gate)&all(keep$stable_retained)]
 M[[g]]<-st
}
st<-rbindlist(M,fill=TRUE)
tab<-rbindlist(H); sb<-rbindlist(TT)
dump(st,"PHASE3J_MODEL_COMPARISON.tsv")
md<-m$meta[,.(trait_id,trait_name)]
dump(merge(tab,md,by="trait_id",sort=FALSE),"PHASE3J_HEYWOOD_DIAGNOSTICS.tsv")
dump(rbindlist(L),"PHASE3J_FACTOR_LOADINGS.tsv")
dump(rbindlist(P),"evidence/latent_covariances.tsv")
dump(rbindlist(RR),"evidence/largest_local_residuals.tsv")
dump(sb,"evidence/axis_stability.tsv")
gate<-st[,.(whole_model_eligible=all(whole_model_eligible),n_conditions_pass=sum(local_gate),
             axes_reestimated=first(historical_axes_retained)),by=model]
if(!any(gate[model!="Archived",whole_model_eligible])){
 gate[,SNP_status:="NOT_RUN_GLOBAL_MODEL_GATE_FAILED"]
 gate[,decision:="GO_GLOBAL_PROJECTION"]
}else gate[,SNP_status:=ifelse(whole_model_eligible,"ELIGIBLE_AWAITING_TECHNICAL_TEST","NOT_ELIGIBLE")]
dump(gate,"PHASE3J_SNP_TECHNICAL_QC.tsv")
stopifnot(nrow(st)==16L,nrow(sb)==40L)
print(st[,.(model,dataset,converged,CFI_trace_adjusted,RMS,max_abs_residual,min_residual_eigen,
 n_negative_variances,n_material_negative,IG_resid_block_det,RET_resid_block_det,local_gate)])
print(gate)
