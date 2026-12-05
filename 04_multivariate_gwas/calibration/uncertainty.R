source(file.path(Sys.getenv("INTERVAL_CODE_ROOT", unset="."), "03_latent_factor_modeling", "common.R"))
out<-function(x)file.path("PHASE3K",x)
dump<-function(x,n)fwrite(x,out(n),sep="\t",na="NA")
src<-readLines("PHASE3E/scripts/models.R")
eval(parse(text=src[grep("^calc_V<-",src):(grep("^all<-",src)[1]-1)]))
z<-readRDS("PHASE3F/objects/inputs.rds")$dat$P84
p<-readRDS("PHASE3G/objects/parity_panels.rds")
fit<-readRDS("PHASE3J/objects/model_C.rds")
e<-readRDS("PHASE3G/objects/stability_P84.rds")$loadings[["17"]]$weighted
tt<-target(e)
ss<-fread("PHASE3G/PHASE3G_FACTOR_STABILITY.tsv")[panel=="P84"&k==17&stable==TRUE]
stable<-ss$factor
ids<-rownames(z$S); n<-84L;k<-17L
stopifnot(length(stable)==10L,identical(ids,rownames(fit$full_weighted$L)))
idx<-which(lower.tri(z$S,diag=TRUE),arr.ind=TRUE)
off<-idx[,1]!=idx[,2];dg<-which(!off)
drop<-outer(ids%in%c("IGpct","IGn"),ids%in%c("IGpct","IGn"),"&")|
 outer(ids%in%c("RETn","RETpct"),ids%in%c("RETn","RETpct"),"&")
use<-which(off & !drop[idx]); cols<-which(tt$cap,arr.ind=TRUE)
anchor<-match(tt$anchors,ids)
orient<-function(A,ref){
 rr<-suppressWarnings(GPArotation::pstQ(A,W=tt$zeros,Target=matrix(0,n,k),normalize=FALSE,eps=1e-6,maxit=2000,randomStarts=0))
 mm<-align(ref,as.matrix(rr$loadings))
 X<-as.matrix(rr$loadings)[,mm$map,drop=FALSE]*rep(mm$sign,each=n)
 dimnames(X)<-dimnames(ref)
 list(L=X,rotate=isTRUE(rr$convergence))
}
spec<-list(full_weighted=list(S=z$S,C=z$C,R=z$weighted))
for(d in c("odd","even")){
  u<-p[[d]]$P84
  spec[[d]]<-list(S=u$S,R=u$R_EFA,C=sqrt(.99)*scale(u$delete_S,center=TRUE,scale=FALSE))
}
res<-list(); co<-list();draws<-list()
set.seed(317528)
for(d in names(spec)){
  dat<-spec[[d]]; ff<-fit[[d]]
  A<-ff$L%*%t(chol(ff$phi))
  A<-A%*%qr.Q(qr(t(A[anchor,])))
  stopifnot(max(abs(A[!tt$cap]))<1e-7)
  A[!tt$cap]<-0
  cc<-dat$C
  sd<-sqrt(diag(dat$S));i<-idx[,1];j<-idx[,2]
  D<-sweep(cc,2,sd[i]*sd[j],"/")
  E<-D-sweep(D[,dg[i],drop=FALSE],2,dat$R[idx]/2,"*")-
        sweep(D[,dg[j],drop=FALSE],2,dat$R[idx]/2,"*")
  W<-1/sqrt(colSums(D[,use,drop=FALSE]^2))
  J<-matrix(0,length(use),nrow(cols))
  for(q in seq_len(nrow(cols))){
    u<-cols[q,1];v<-cols[q,2]
    q0<-which(i[use]==u|j[use]==u)
    J[q0,q]<-W[q0]*A[ifelse(i[use][q0]==u,j[use][q0],i[use][q0]),v]
  }
  qrJ<-qr(J,LAPACK=TRUE)
  P<-qr.Q(qrJ);T<-qr.R(qrJ)
  stopifnot(min(abs(diag(T)))>max(abs(diag(T)))*1e-7)
  ds0<-backsolve(T,crossprod(P,t(sweep(E[,use,drop=FALSE],2,W,"*"))))
  ds0<-ds0[order(qrJ$pivot),,drop=FALSE]
  qactive<-which(diag(ff$theta)<1e-6)
  ds<-ds0
  if(length(qactive)){
    G<-matrix(0,length(qactive),nrow(cols))
    for(a in seq_along(qactive)){
       q<-which(cols[,1]==qactive[a]);G[a,q]<-2*A[cols[q,,drop=FALSE]]
    }
    Y<-backsolve(T,forwardsolve(t(T),t(G[,qrJ$pivot,drop=FALSE])))
    Y<-Y[order(qrJ$pivot),,drop=FALSE]
    ds<-ds0-Y%*%solve(G%*%Y,G%*%ds0)
  }
  if(d!="full_weighted"){
   ix<-which(lower.tri(ff$resid),arr.ind=TRUE)
   v<-ix[which.max(abs(ff$resid[ix])),]
   u<-v[1];v<-v[2]
   q<-which(i==u&j==v)
   y<-as.numeric(cols[,1]==u)*A[v,cols[,2]]+as.numeric(cols[,1]==v)*A[u,cols[,2]]
   se0<-sqrt(sum(E[,q]^2))
   se1<-sqrt(sum((E[,q]-drop(crossprod(y,ds)))^2))
   se2<-sqrt(sum((E[,q]-drop(crossprod(y,ds0)))^2))
   er<-ff$resid[u,v]
   c1<-(ff$L[u,]*(ff$phi%*%ff$L[v,])+ff$L[v,]*(ff$phi%*%ff$L[u,]))/2
   res[[d]]<-data.table(side=d,trait_1=ids[u],trait_2=ids[v],residual=er,rg_only_SE=se0,
      tangent_SE=se1,unrestricted_tangent_SE=se2,CI95_low=er-1.96*se1,CI95_high=er+1.96*se1,
      active_inequalities=length(qactive),
      fraction_absolute_model_covariance_from_stable=sum(abs(c1[stable]))/sum(abs(c1)))
   co[[d]]<-data.table(side=d,factor=1:k,is_stable=1:k%in%stable,
      symmetric_common_contribution=drop(c1),loading_1=ff$L[u,],loading_2=ff$L[v,])
  }else{
   # One-SE Gaussian perturbations from the joint delete-block tangent.
   for(b in 1:16){
    a<-A;a[tt$cap]<-a[tt$cap]+drop(ds%*%rnorm(ncol(ds)))
    rr<-orient(a,ff$L)
    draws[[b]]<-rr
   }
  }
}
dump(rbindlist(res),"evidence/PARITY_RESIDUAL_UNCERTAINTY.tsv")
dump(rbindlist(co),"evidence/PARITY_RESIDUAL_AXIS_CONTRIBUTION.tsv")
saveRDS(draws,out("objects/loading_draws.rds"))
cat("Rotated draws converged",sum(vapply(draws,function(x)x$rotate,logical(1))),"of",length(draws),"\n")
print(rbindlist(res))
