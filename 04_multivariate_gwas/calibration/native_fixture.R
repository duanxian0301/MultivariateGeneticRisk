source(file.path(Sys.getenv("INTERVAL_CODE_ROOT", unset="."), "03_latent_factor_modeling", "common.R"))
out<-function(x)file.path("PHASE3K",x)
dump<-function(x,n)fwrite(x,out(n),sep="\t",na="NA")
library(GenomicSEM)
library(lavaan)
library(Matrix)
o<-readRDS(out("objects/frozen_SNP_model.rds"))
ss<-fread("PHASE3I/objects/pilot_sumstats.tsv")
# A well-conditioned small fixture with two simultaneous latent SNP paths.
# It tests the published native algebra without substituting it for the P84 fits.
j<-c(1,3,5,7,9,11)
col<-c(1,2)
L<-o$load[j,col,drop=FALSE];n<-length(j)
ids<-paste0("Y",seq_len(n))
row.names(L)<-ids
P<-o$Phi[col,col,drop=FALSE]
T<-diag(rep(.1,n))
S<-L%*%P%*%t(L)+T
dimnames(S)<-list(ids,ids)
V<-diag(.0005,n*(n+1)/2)
I<-o$I$PSD01[j,j,drop=FALSE]
ix<-c(2,131,248,424)
f<-ss[ix,.(SNP,CHR,BP,MAF=pmin(get(paste0("af.",o$id[j[1]])),1-get(paste0("af.",o$id[j[1]]))),A1,A2)]
for(i in seq_len(n)){
 f[[paste0("beta.",ids[i])]]<-ss[ix,get(paste0("beta.",o$id[j[i]]))]
 f[[paste0("se.",ids[i])]]<-ss[ix,get(paste0("se.",o$id[j[i]]))]
}
syn<-paste(c(vapply(1:2,function(q)paste0("F",q," =~ ",paste(sprintf("%.15f*%s",L[,q],ids),collapse=" + ")),character(1)),
 sprintf("%s ~~ %.15f*%s",ids,diag(T),ids),
 "F1 ~~ F1","F2 ~~ F2","F1 ~~ F2","F1 ~ SNP","F2 ~ SNP"),collapse="\n")
writeLines(syn,out("evidence/native_fixture_model.lav"))
ns<-asNamespace("GenomicSEM");sh<-new.env(parent=ns)
sh$sem<-function(...,estimator="ML",se="none",test="standard")lavaan::sem(...,estimator=estimator,se=se,test=test)
runner<-GenomicSEM::userGWAS;environment(runner)<-sh
fn<-get(".userGWAS_main",ns);environment(fn)<-sh
assign(".userGWAS_main",fn,envir=sh)
p<-rbindlist(runner(covstruc=list(V=V,S=S,I=I),SNPs=as.data.frame(f),estimation="DWLS",
 model=syn,parallel=FALSE,std.lv=FALSE,Q_SNP=FALSE,smooth_check=TRUE,GC="standard",fix_measurement=FALSE),fill=TRUE)
p<-p[lhs%in%c("F1","F2") & op=="~" & rhs=="SNP"]
stopifnot(nrow(p)==8)
t<-rbindlist(lapply(seq_len(nrow(f)),function(i){
 b<-as.numeric(f[i,paste0("beta.",ids),with=FALSE]);s<-as.numeric(f[i,paste0("se.",ids),with=FALSE])
 R<-I;diag(R)<-1
 C<-outer(s*sqrt(pmax(diag(I),1)),s*sqrt(pmax(diag(I),1)))*R
 E<-L/diag(C)
 W<-solve(crossprod(L,E),t(E))
 data.table(SNP=f$SNP[i],lhs=c("F1","F2"),reference_beta=drop(W%*%b),reference_SE=sqrt(diag(W%*%C%*%t(W))))
}))
m<-merge(p[,.(SNP,lhs,est,SE,error,Z_smooth)],t,by=c("SNP","lhs"))
m[,':='(beta_error=abs(est-reference_beta),relative_SE_error=abs(SE/reference_SE-1))]
dump(m,"evidence/native_userGWAS_equivalence.tsv")
cat("Native fixture max beta absolute error",max(m$beta_error),"max SE relative error",max(m$relative_SE_error),"\n")
