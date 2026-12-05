library(data.table)
setDTthreads(2)
out<-function(x)file.path("PHASE3F",x)
dump<-function(x,n)fwrite(x,out(n),sep="\t",na="NA")
eig<-function(a)eigen(a,symmetric=TRUE,only.values=TRUE)$values
prefix<-function(x)if(all(x))length(x) else which(!x)[1]-1L
sym<-function(x,i,n){z<-matrix(0,n,n);z[i]<-x;z[i[,2:1]]<-x;z}
align<-function(a,b){
 z<-crossprod(a,b)/outer(sqrt(colSums(a^2)),sqrt(colSums(b^2)))
 z[!is.finite(z)]<-0
 k<-ncol(a);j<-ncol(b)
 q<-matrix(0,max(k,j),max(k,j));q[seq_len(k),seq_len(j)]<-abs(z)
 s<-as.integer(clue::solve_LSAP(q,maximum=TRUE))[seq_len(k)]
 active<-which(s<=j);d<-rep(NA_real_,k);d[active]<-z[cbind(active,s[active])]
 s[s>j]<-NA_integer_
 list(abs=abs(d),map=s,sign=sign(d),raw=z)
}
efa<-function(R,k){
 notes<-character()
 tryCatch({
  f<-withCallingHandlers(psych::fa(R,nfactors=k,rotate="none",fm="minres",SMC=FALSE,smooth=FALSE,
       max.iter=500,warnings=TRUE),
       warning=function(w){notes<<-c(notes,conditionMessage(w));invokeRestart("muffleWarning")},
       message=function(w)invokeRestart("muffleMessage"))
  L<-matrix(as.numeric(f$loadings),nrow(R),k,dimnames=list(rownames(R),NULL))
  v<-varimax(L); a<-promax(L,m=4)
  phi<-solve(crossprod(a$rotmat))
  B<-as.matrix(a$loadings)
  stopifnot(max(abs(B%*%phi%*%t(B)-tcrossprod(L)))<1e-6)
  list(promax=B,varimax=as.matrix(v$loadings),phi=phi,base=L,K=tcrossprod(L),u=as.numeric(f$uniquenesses),
       ok=if(is.null(f$converged)) !any(grepl("iteration|converg",notes,ignore.case=TRUE)) else isTRUE(f$converged),
       note=paste(unique(notes),collapse=" | "))
 },error=function(e)list(ok=FALSE,note=conditionMessage(e)))
}
stat_efa<-function(f,R){
 if(is.null(f$K))return(data.table(converged=FALSE,warning=f$note))
 e<-(R-f$K)[lower.tri(R)]; h<-diag(f$K)
 data.table(converged=f$ok,RMS=sqrt(mean(e^2)),max_abs_residual=max(abs(e)),common_explained=sum(h)/nrow(R),
    min_communality=min(h),median_communality=median(h),max_communality=max(h),
    min_uniqueness=min(f$u),negative_unique=sum(f$u<0),material_negative=sum(f$u< -0.02),
    warning=f$note)
}
project_delete<-function(s,ids){
 if(any(diag(s)<=0))return(NULL)
 R<-cov2cor(s); ev<-eigen(R,symmetric=TRUE)
 h<-tcrossprod(sweep(ev$vectors,2,sqrt(pmax(ev$values,1e-7)),"*"))
 z<-cov2cor(h);dimnames(z)<-list(ids,ids);z
}
