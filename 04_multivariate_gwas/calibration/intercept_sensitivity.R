source(file.path(Sys.getenv("INTERVAL_CODE_ROOT", unset="."), "03_latent_factor_modeling", "common.R"))
out<-function(x)file.path("PHASE3K",x)
dump<-function(x,n)fwrite(x,out(n),sep="\t",na="NA")
m<-readRDS(out("objects/frozen_SNP_model.rds"))
x<-readRDS("PHASE3A/objects/INTERVAL_LDSC_84_SVI.rds")
ss<-fread("PHASE3I/objects/pilot_sumstats.tsv")
L<-m$load
id<-m$id
stopifnot(identical(id,rownames(x$S)))
D<-sqrt(199/200)*scale(x$delete_I,center=TRUE,scale=FALSE)
index<-which(lower.tri(x$S,diag=TRUE),arr.ind=TRUE)
R<-m$I$PSD01
diag(R)<-1
covm<-function(s,dd,R){z<-s*sqrt(pmax(dd,1));outer(z,z)*R}
set.seed(317529)
q<-list()
for(i in seq_len(16L)){
 I<-x$I+sym(drop(crossprod(D,rnorm(nrow(D)))),index,nrow(x$S))
 stopifnot(all(diag(I)>0))
 rr<-.99*as.matrix(Matrix::nearPD(cov2cor(I),corr=TRUE,posd.tol=1e-6)$mat)+.01*diag(nrow(x$S))
 for(s in c(53,264,475)){
  se<-as.numeric(ss[s,paste0("se.",id),with=FALSE])
  C<-covm(se,m$diagI,R); Ct<-covm(se,diag(I),rr)
  M<-L/diag(C);W<-solve(crossprod(L,M),t(M))
  a<-sqrt(diag(W%*%C%*%t(W)))
  b<-sqrt(diag(W%*%Ct%*%t(W)))
  q[[length(q)+1L]]<-data.table(draw=i,profile=s,factor=1:ncol(L),true_SE_ratio=b/a,
           exact_nominal_alpha05=2*pnorm(-qnorm(.975)*a/b))
 }
}
dump(rbindlist(q),"evidence/intercept_sampling_sensitivity.tsv")
