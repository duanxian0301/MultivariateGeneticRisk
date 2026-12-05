source(file.path(Sys.getenv("INTERVAL_CODE_ROOT", unset="."), "03_latent_factor_modeling", "common.R"))
out<-function(x)file.path("PHASE3K",x)
dump<-function(x,n)fwrite(x,out(n),sep="\t",na="NA")
z<-readRDS("PHASE3F/objects/inputs.rds")$dat$P84
a<-readRDS("PHASE3J/objects/model_C.rds")
b<-readRDS("PHASE3I/objects/projection_details.rds")
f<-fread("PHASE3G/PHASE3G_FACTOR_STABILITY.tsv")[panel=="P84"&k==17&stable==TRUE]
ss<-fread("PHASE3I/objects/pilot_sumstats.tsv")
id<-rownames(z$S);d<-sqrt(diag(z$S));L<-a$full_weighted$L*d
Phi<-a$full_weighted$phi;Theta<-a$full_weighted$theta*outer(d,d)
Sc<-L%*%Phi%*%t(L)+Theta
n<-nrow(L);k<-ncol(L);stable<-f$factor
stopifnot(n==84,k==17,qr(L)$rank==17,nrow(ss)==528,uniqueN(ss$CHR)==22,
  identical(rownames(L),id),max(abs(Sc-a$full_weighted$implied*outer(d,d)))<1e-9)
R1<-b$cov_errors$R1;R5<-b$cov_errors$R5
I0<-z$I;diagI<-pmax(diag(I0),1)
I<-list(PSD01=R1,PSD05=R5)
I<-lapply(I,function(r){diag(r)<-diagI;r})
B<-as.matrix(ss[,paste0("beta.",id),with=FALSE]);SE<-as.matrix(ss[,paste0("se.",id),with=FALSE])
FQ<-as.matrix(ss[,paste0("af.",id),with=FALSE])
HSQ<-2*rowMeans(FQ)*(1-rowMeans(FQ))
ns<-asNamespace("GenomicSEM")
vbuilder<-get(".get_V_SNP",ns)
sbuilder<-get(".get_S_Full",ns)
Wqr<-function(C,load){
 sw<-sqrt(diag(C))
 q<-qr(load/sw)
 qr.coef(q,diag(1/sw))
}
Wdirect<-function(C,load){
 med<-load/diag(C)
 solve(crossprod(load,med),t(med))
}
as_num<-as.data.frame(B);ses<-as.data.frame(SE)
coords<-which(is.finite(I0),arr.ind=TRUE)
prep<-list(load=L,Phi=Phi,Theta=Theta,id=id,stable=stable,Sc=Sc,I=I,diagI=diagI)
saveRDS(prep,out("objects/frozen_SNP_model.rds"))
coeff<-list(); qq<-list(); covs<-vector("list",nrow(ss))
for(i in seq_len(nrow(ss))){
  dv<-SE[i,]*sqrt(diagI)*HSQ[i]
  C<-outer(dv,dv)*R1;C5<-outer(dv,dv)*R5
  if(i%%24L==1L){
     stopifnot(max(abs(C-vbuilder(ses,I$PSD01,HSQ,"standard",coords,n,i)))<1e-15,
         max(abs(C5-vbuilder(ses,I$PSD05,HSQ,"standard",coords,n,i)))<1e-15)
  }
  S<-sbuilder(n,Sc,HSQ,as_num,FALSE,i)
  X<-HSQ[i]*L
  W<-Wqr(C,X);W5<-Wqr(C5,X)
  test_cov<-outer(SE[i,]*sqrt(diagI),SE[i,]*sqrt(diagI))*R1
  exact<-Wdirect(test_cov,L)
  ch<-drop(W%*%S[-1,1])
  cg<-drop(W5%*%S[-1,1])
  se0<-sqrt(diag(W%*%C%*%t(W)))
  se5<-sqrt(diag(W5%*%C5%*%t(W5)))
  ref_beta<-drop(exact%*%B[i,])
  ref_se<-sqrt(diag(exact%*%test_cov%*%t(exact)))
  p<-2*pnorm(-abs(ch/se0))
  alt<-Wqr(C,-X)
  stopifnot(max(abs(drop(W%*%(-S[-1,1]))+ch))<1e-10,max(abs(diag(W%*%C%*%t(W))-diag(alt%*%C%*%t(alt))))<1e-12)
  D<-C/HSQ[i]^2; D5<-C5/HSQ[i]^2
  P0<-solve(D,L);P5<-solve(D5,L)
  U<-diag(n)-L%*%solve(crossprod(L,P0),t(P0));U5<-diag(n)-L%*%solve(crossprod(L,P5),t(P5))
  res<-U%*%B[i,];res5<-U5%*%B[i,]
  qq[[i]]<-data.table(SNP=ss$SNP[i],global_df=n-k,Q_GLS_1=drop(crossprod(res,solve(D,res))),
     Q_GLS_5=drop(crossprod(res5,solve(D5,res5))))
  coeff[[i]]<-data.table(SNP=ss$SNP[i],CHR=ss$CHR[i],BP=ss$BP[i],A1=ss$A1[i],A2=ss$A2[i],
    factor=1:k,stable_axis=1:k%in%stable,beta=ch,SE=se0,P=p,beta_PSD05=cg,SE_PSD05=se5,
    QR_vs_independent_beta=ch-ref_beta,QR_vs_independent_SE=se0-ref_se,
    conditional_latent_min_eig=min(eig(Phi-HSQ[i]*tcrossprod(ch))))
  covs[[i]]<-W%*%C%*%t(W)
}
pv<-rbindlist(coeff); gt<-rbindlist(qq)
dump(pv,"evidence/SNP_528_ALL17.tsv")
dump(gt,"evidence/SNP_528_global_Q_diagnostic.tsv")
saveRDS(covs,out("objects/pilot_effect_sampling_covariances.rds"),compress=FALSE)
for(j in 1:120){
 ld<-if(file.exists(out("objects/loading_draws.rds")))tryCatch(readRDS(out("objects/loading_draws.rds")),error=function(e)NULL)else NULL
 if(length(ld)==16)break
 Sys.sleep(2)
}
stopifnot(length(ld)==16L)
Lset<-list(frozen=L,full_nearPD=a$full_nearPD$L*d,odd=a$odd$L*d,even=a$even$L*d)
for(i in seq_along(ld))if(ld[[i]]$rotate)Lset[[sprintf("tangent_%02d",i)]]<-ld[[i]]$L*d
profiles<-order(rowMeans(SE))[c(53,264,475)]
sim<-list();qsim<-list();set.seed(810528)
j0<-seq_len(k)%%k+1L
Cfun<-function(se,R){s<-se*sqrt(diagI);outer(s,s)*R}
for(ip in profiles){
 cov<-list(PSD01=Cfun(SE[ip,],R1),PSD05=Cfun(SE[ip,],R5))
 for(truth in names(cov)){
  C0<-cov[[truth]]
  Z<-t(chol(C0))%*%matrix(rnorm(n*10000L),n,10000L)
  for(assumed in names(cov)){
   C<-cov[[assumed]]; W<-Wqr(C,L)
   outSE<-sqrt(diag(W%*%C%*%t(W)))
   T<-W%*%Z/outSE
   null<-rowMeans(abs(T)>qnorm(.975))
   for(v in names(Lset)){
     ctr<-W%*%Lset[[v]]
     shift<-ctr[cbind(1:k,j0)]*(4*outSE[j0])/outSE
     shared<-T+shift
     sim[[length(sim)+1L]]<-data.table(profile=ip,truth,assumed,loading_variant=v,factor=1:k,nsim=10000,
        complete_null_reject=null,nuisance_null_reject=rowMeans(abs(shared)>qnorm(.975)),nuisance_Z_shift=shift)
   }
   il<-solve(C,L); U<-diag(n)-L%*%solve(crossprod(L,il),t(il))
   E<-U%*%Z; EC<-colSums(E*(solve(C)%*%E))
   qsim[[length(qsim)+1L]]<-data.table(profile=ip,truth,assumed,metric="global_GLS_heterogeneity",df=n-k,nsim=10000,
      reject=mean(EC>qchisq(.95,n-k)))
  }
 }
}
S<-rbindlist(sim); Q<-rbindlist(qsim)
dump(S,"evidence/effect_simulations.tsv")
dump(Q,"evidence/Q_simulations.tsv")
m<-S[,.(min_null=min(complete_null_reject),max_null=max(complete_null_reject),
    min_nuisance_null=min(nuisance_null_reject),max_nuisance_null=max(nuisance_null_reject),
    max_nuisance_Z_shift=max(abs(nuisance_Z_shift))),by=factor]
e<-pv[,.(max_beta_diff=max(abs(QR_vs_independent_beta)),max_SE_diff=max(abs(QR_vs_independent_SE)),
   max_relative_SE_change=max(abs(SE/SE_PSD05-1)),min_eig=min(conditional_latent_min_eig),
   valid_all=all(is.finite(beta)&is.finite(P)&P>=0&P<=1&SE>0)),by=.(factor,stable_axis)]
# Loading perturbation sensitivity on the real 528: effect shift normalized by the primary SE.
altm<-list()
for(v in setdiff(names(Lset),"frozen")){
 m2<-t(vapply(seq_len(nrow(ss)),function(i){
   C<-Cfun(SE[i,],R1)
   drop(Wqr(C,Lset[[v]])%*%B[i,])
 },numeric(k)))
 R<-matrix(pv$beta,nrow=nrow(ss),ncol=k,byrow=TRUE)
 m2<-abs(m2-R)/matrix(pv$SE,nrow=nrow(ss),ncol=k,byrow=TRUE)
 altm[[v]]<-data.table(variant=v,factor=1:k,median_abs_beta_shift_SE=apply(m2,2,median),max_abs_beta_shift_SE=apply(m2,2,max))
}
loadq<-rbindlist(altm)
dump(loadq,"evidence/observed_loading_sensitivity.tsv")
e<-merge(e,m,by="factor")
e[,effect_pass:=valid_all&max_beta_diff<1e-8&max_SE_diff<1e-8&max_relative_SE_change<=.20&min_eig>0&
     min_null>=.035&max_null<=.065&min_nuisance_null>=.035&max_nuisance_null<=.065]
qok<-all(between(Q$reject,.035,.065))
e[,Q_pass:=FALSE]  # Global diagnostic never gives 17 per-factor Q statistics.
e[,decision:=ifelse(effect_pass,"PASS_FACTOR_EFFECT","FAIL_FACTOR_EFFECT")]
dump(e,"evidence/axis_calibration.tsv")
old<-fread("PHASE3I/PHASE3I_PILOT_GWAS.tsv")[method%in%c("conditional_DWLS","fixed_linear_score")]
cmp<-merge(old[,.(SNP,factor,method,previous_beta=beta)],pv[,.(SNP,factor,beta)],by=c("SNP","factor"))
dump(cmp[,.(beta_correlation=cor(beta,previous_beta),beta_slope=sum(beta*previous_beta)/sum(previous_beta^2)),
 by=.(factor,method)],"evidence/Phase3I_effect_comparison.tsv")
cat("17 axis effects; stable pass",e[stable_axis==TRUE,sum(effect_pass)],"/10; Q global calibrated",qok,"\n")
print(e[stable_axis==TRUE,.(factor,min_null,max_null,min_nuisance_null,max_nuisance_null,max_relative_SE_change,effect_pass)])
print(Q)
