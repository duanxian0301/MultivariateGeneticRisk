source(file.path(Sys.getenv("INTERVAL_CODE_ROOT", unset="."), "03_latent_factor_modeling", "common.R"))
out<-function(x)file.path("PHASE3J",x)
dump<-function(x,n)fwrite(x,out(n),sep="\t",na="NA")
src<-readLines("PHASE3E/scripts/models.R")
eval(parse(text=src[grep("^calc_V<-",src):(grep("^all<-",src)[1]-1)]))
g<-commandArgs(trailingOnly=TRUE)[1]
stopifnot(g %in% c("A","B","C"))
z<-readRDS("PHASE3F/objects/inputs.rds")$dat$P84
p<-readRDS("PHASE3G/objects/parity_panels.rds")
archive<-readRDS("PHASE3I/objects/models_P84_17.rds")
ref<-readRDS("PHASE3G/objects/stability_P84.rds")$loadings[["17"]]$weighted
t<-target(ref)
ids<-rownames(z$S); n<-length(ids); k<-17L
paths<-rbind(c("IGpct","IGn"),c("RETn","RETpct"))
base<-list(full_weighted=list(S=z$S,C=z$C,R=z$weighted),full_nearPD=list(S=z$S,C=z$C,R=z$nearPD))
for(i in c("odd","even")){
 d<-p[[i]]$P84
 base[[i]]<-list(S=d$S,C=sqrt(.99)*scale(d$delete_S,center=TRUE,scale=FALSE),R=d$R_EFA)
}
frozen<-fread("PHASE3G/PHASE3G_FACTOR_STABILITY.tsv")[panel=="P84" & k==17 & stable==TRUE]
ix<-which(lower.tri(z$S,diag=TRUE),arr.ind=TRUE)
off<-ix[,1]!=ix[,2]
pairs<-which(lower.tri(z$S),arr.ind=TRUE)
stopifnot(all(paths %in% ids),nrow(frozen)==10L)
s1<-fread("_S1_traits.tsv")
if(g=="A"){
 rr<-s1[standard_name%in%c("IG%","RET#"),.(standard_name,method)]
 dump(rr,"evidence/S1_formula_sources.tsv")
}
solve_row<-function(H,h,bounded){
 x<-solve(H,h)
 if(!bounded || sum(x*x)<=1)return(x)
 e<-eigen(H,symmetric=TRUE)
 q<-drop(crossprod(e$vectors,h))
 fn<-function(mu)sum((q/(e$values+mu))^2)-1
 lam<-uniroot(fn,c(0,max(1,sqrt(sum(h^2)))),tol=1e-12)$root
 # Solve the constrained block slightly inside the ball at numerical boundary.
 drop(e$vectors%*%(q/(e$values+lam+1e-12)))
}
fit<-function(dat,old,bounded,freeres){
 R<-dat$R
 C<-sweep(dat$C,2,sqrt(diag(dat$S)[ix[,1]]*diag(dat$S)[ix[,2]]),"/")
 w<-1/colSums(C^2)
 W<-sym(w,ix,n)
 diag(W)<-0
 idx<-cbind(match(paths[,1],ids),match(paths[,2],ids))
 zero<-matrix(FALSE,n,n);if(freeres){zero[idx]<-TRUE;zero[idx[,2:1]]<-TRUE}
 W[zero]<-0
 d<-median(w[off])
 V<-W/d
 start<-t$start*0;start[t$cap]<-old$optim$par
 fn<-function(v,mult=NULL,rho=0){
  A<-t$start*0;A[t$cap]<-v
  Q<-tcrossprod(A)-R
  U<-V*Q
  D<-2*U%*%A
  val<-sum(U*Q)/2
  if(rho>0){
    h<-rowSums(A^2)-1
    q<-pmax(0,mult+rho*h)
    D<-D+2*A*q
    val<-val+sum(q^2-mult^2)/(2*rho)
  }
  list(value=val,grad=D[t$cap],A=A)
 }
 par<-start[t$cap]
 ctl<-list(maxit=1400,factr=1e4,pgtol=5e-9,lmm=16)
 fit0<-function(par,mu=NULL,rho=0)optim(par,function(v)fn(v,mu,rho)$value,function(v)fn(v,mu,rho)$grad,
                                        method="L-BFGS-B",control=ctl)
 if(!bounded){
  f<-fit0(par);A<-fn(f$par)$A
  opt_conv<-f$convergence==0
  iter<-unname(f$counts[1]); kkt<-max(abs(fn(f$par)$grad))
 }else{
  # Augmented-Lagrangian followed by exact trust-region row updates.
  # The latter enforce the closed nonnegative-uniqueness constraints directly.
  mu<-rep(0,n)
  nfev<-0L
  for(rho in c(10,100,1000,10000,100000)){
   f<-fit0(par,mu,rho)
   par<-f$par; A<-fn(par)$A
   mu<-pmax(0,mu+rho*(rowSums(A^2)-1))
   nfev<-nfev+unname(f$counts[1])
  }
  avail<-lapply(1:n,function(i)which(t$cap[i,]))
  kkt<-Inf
  for(it in seq_len(160)){
   step<-0
   for(i in seq_len(n)){
    ok<-avail[[i]];a<-A[,ok,drop=FALSE]
    X<-a*sqrt(V[i,]);H<-crossprod(X)
    y<-drop(crossprod(a,V[i,]*R[i,]))
    q<-solve_row(H,y,TRUE)
    step<-max(step,abs(q-A[i,ok]))
    A[i,ok]<-q
   }
   if(step<2e-8)break
  }
  kkt<-step
  iter<-nfev+it
  opt_conv<-step<5e-6
  if(any(1-rowSums(A^2)< -1e-10))stop("Nonnegative constraints numerically infeasible")
 }
 K<-tcrossprod(A)
 T<-diag(1-diag(K),n)
 T[zero]<-R[zero]-K[zero]
 E<-R-K-T
 Qfit<-sum((E[ix][off])^2*w[off])
 Qnull<-sum(R[ix][off]^2*w[off])
 notes<-character()
 rr<-withCallingHandlers(GPArotation::pstQ(A,W=t$zeros,Target=matrix(0,n,k),
                normalize=FALSE,eps=1e-6,maxit=2000,randomStarts=0),
                 warning=function(w){notes<<-c(notes,conditionMessage(w));invokeRestart("muffleWarning")})
 L<-as.matrix(rr$loadings);ph<-rr$Phi
 stopifnot(max(abs(L%*%ph%*%t(L)-K))<1e-7)
 ma<-matchL(t$ref,L)
 L<-L[,ma$j,drop=FALSE]*rep(ma$sgn,each=n)
 ph<-ph[ma$j,ma$j]*outer(ma$sgn,ma$sgn)
 rownames(L)<-ids
 active<-which(W[ix]>0); ii<-ix[active,1];jj<-ix[active,2]
 cols<-which(t$cap,arr.ind=TRUE)
 B<-matrix(0,length(active),nrow(cols))
 WJ<-sqrt(w[active])
 for(c in seq_len(nrow(cols))){
  u<-cols[c,1];qx<-which(ii==u|jj==u)
  other<-ifelse(ii[qx]==u,jj[qx],ii[qx])
  B[qx,c]<-WJ[qx]*A[other,cols[c,2]]
 }
 qrB<-qr(B,LAPACK=TRUE);piv<-abs(diag(qr.R(qrB)))
 rank<-sum(piv>max(piv)*1e-7)
 cfi<-NA_real_;tse<-rep(NA_real_,n)
 if(rank==ncol(B)){
  basis<-qr.Q(qrB)
  CW<-sweep(C[,active,drop=FALSE],2,WJ,"*")
  tr<-sum(CW^2)-sum((CW%*%basis)^2)
  ncf<-max(Qfit-tr,0)
  cfi<-1-ncf/max(ncf,Qnull-sum(off),.Machine$double.eps)
  if(!bounded){
   J<-t(backsolve(qr.R(qrB),crossprod(basis,t(CW))))[,order(qrB$pivot),drop=FALSE]
   dg<-C[,which(!off),drop=FALSE]
   for(i in seq_len(n)){
    v<-which(cols[,1]==i)
    dg[,i]<-dg[,i]*(1-T[i,i])-drop(J[,v,drop=FALSE]%*%(2*A[i,cols[v,2]]))
   }
   tse<-sqrt(colSums(dg^2))
  }
 }
 list(L=L,phi=ph,resid=E,theta=T,tse=tse,implied=K+T,opt_conv=opt_conv,rotation=isTRUE(rr$convergence),
    CFI=cfi,RMS=sqrt(mean(E[lower.tri(E)]^2)),maxres=max(abs(E[lower.tri(E)])),
    eig_theta=min(eig(T)),eig_phi=min(eig(ph)),rank=rank,nfree=ncol(B),fit_Q=Qfit,iterations=iter,
    stationarity_diagnostic=kkt,warning=paste(unique(notes),collapse=" | "))
}
models<-list()
for(d in names(base)){
 cat(g,d,"\n");flush.console()
 models[[d]]<-tryCatch(fit(base[[d]],archive[[d]],g!="B",g!="A"),error=function(e)list(error=conditionMessage(e)))
 saveRDS(models,out(paste0("objects/model_",g,".rds")))
 cat(if(is.null(models[[d]]$L))models[[d]]$error else
       paste(models[[d]]$opt_conv,models[[d]]$eig_theta,models[[d]]$maxres,models[[d]]$stationarity_diagnostic),"\n")
 flush.console()
}
