source(file.path(Sys.getenv("INTERVAL_CODE_ROOT", unset="."), "03_latent_factor_modeling", "common.R"))
out<-function(x) file.path("PHASE3R2",x)
dir.create(out("work"),showWarnings=FALSE,recursive=TRUE)
dump<-function(x,n) fwrite(x,out(n),sep="\t",na="NA")
writeM<-function(x,n,rows=FALSE) write.table(x,out(paste0("work/",n,".tsv")),sep="\t",col.names=FALSE,row.names=rows,quote=FALSE)
set.seed(317202612)
s4path<-"AUDIT_PHASE2C/evidence/Zhou2025_TableS4.xlsx"
stopifnot(unname(tools::md5sum(s4path))=="5ec98c2cf53c1e9b4b0fda67a1161c95")
raw<-as.matrix(readxl::read_excel(s4path,range="B3:CW102",col_names=FALSE,col_types="text"))
stopifnot(identical(unname(raw[-1,1]),unname(raw[1,-1])))
P99<-matrix(as.numeric(raw[-1,-1]),99,dimnames=list(raw[-1,1],raw[1,-1]))
x<-readRDS("PHASE3A/objects/INTERVAL_LDSC_84_SVI.rds")
old<-readRDS("PHASE3F/objects/inputs.rds")$dat
parity<-readRDS("PHASE3G/objects/parity_panels.rds")
ft<-fread("PHASE3L/evidence/frozen_traits.tsv")
qc<-fread("PHASE3L/evidence/trait_alignment_QC.tsv")
ids<-ft$trait
stopifnot(identical(ids,rownames(x$S)), length(ids)==84L, setequal(ids,qc$trait),
   all(qc$eligible==1124348L&qc$invalid_or_missing==0&qc$sign_error==0))

pair<-which(lower.tri(x$S,diag=TRUE),arr.ind=TRUE)
stopifnot(nrow(x$V)==nrow(pair),nrow(x$delete_S)==200L)
D<-sqrt(199/200)*scale(x$delete_S,center=TRUE,scale=FALSE)
stopifnot(max(abs(crossprod(D)-x$V))<1e-12)
DI<-sqrt(199/200)*scale(x$delete_I,center=TRUE,scale=FALSE)
fitS<-function(a){
 stopifnot(max(abs(t(a)-a))<1e-10)
 m<-Matrix::nearPD(a,corr=TRUE,posd.tol=1e-6,eig.tol=1e-8,conv.tol=1e-8,maxit=600)
 stopifnot(m$converged)
 as.matrix(m$mat)
}
ridge<-function(a) {
 e<-eigen(a,symmetric=TRUE)
 cov2cor(tcrossprod(sweep(e$vectors,2,sqrt(pmax(e$values,1e-6)),"*")))
}
rotatePCA<-function(a,k) {
 e<-eigen(a,symmetric=TRUE)
 L<-sweep(e$vectors[,seq_len(k)],2,sqrt(e$values[seq_len(k)]),"*")
 z<-promax(L,m=4)
 phi<-solve(crossprod(z$rotmat))
 B<-as.matrix(z$loadings)
 stopifnot(max(abs(B%*%phi%*%t(B)-tcrossprod(L)))<1e-6)
 list(promax=B,phi=phi,K=tcrossprod(L),u=1-diag(tcrossprod(L)),ok=TRUE,note="")
}
manifest<-list(); mqc<-list(); fqc<-list()
panels<-list(P84=ids,P63=rownames(old$P63$S))
for(p in names(panels)){
 i<-panels[[p]]
 m<-old[[p]]$meta[match(i,old[[p]]$meta$trait_id)]
 pr<-P99[m$trait_name,m$trait_name];dimnames(pr)<-list(i,i)
 stopifnot(max(abs(pr-old[[p]]$S4raw[i,i]))<1e-15)
 g<-list(P=pr,G=cov2cor(x$S[i,i]),odd=parity$odd[[p]]$R[i,i],even=parity$even[[p]]$R[i,i])
 dump(m[,.(trait_id,trait_name,unit,channel,S1_class,N,S4_matrix_order)],paste0("work/",p,"_traits.tsv"))
 for(src in names(g)){
  a<-g[[src]]
  stopifnot(all(is.finite(a)), all(abs(diag(a)-1)<1e-10))
  writeM(a,paste(p,src,"raw",sep="_"))
  for(psd in c("nearPD","clip")){
   rr<-if(psd=="nearPD")fitS(a) else ridge(a)
   key<-paste(p,src,psd,sep="_")
   delta<-rr-a
   mqc[[key]]<-data.table(panel=p,source=src,PSD=psd,traits=nrow(a),raw_min_eig=min(eig(a)),
     repaired_min_eig=min(eig(rr)),n_negative_raw=sum(eig(a)< -1e-10),
     frobenius=sqrt(sum(delta^2)),relative_Frobenius=sqrt(sum(delta^2)/sum(a^2)),
     max_element_change=max(abs(delta)),sample_scope=if(src=="P")"18310 complete cases" else "trait-specific INTERVAL; odd/even is not a new cohort")
   writeM(rr,key)
   ks<-2:25
   for(k in ks) for(alg in c("MINRES","PCA")){
    tag<-paste(key,k,alg,sep="_")
    set.seed(317202612)
    f<-if(alg=="MINRES")efa(rr,k) else rotatePCA(rr,k)
    admissible<-isTRUE(f$ok)&&!is.null(f$promax)&&all(is.finite(f$u))&&min(f$u)>= -1e-6
    if(!is.null(f$promax)){
      writeM(f$promax,tag)
      writeM(f$phi,paste0(tag,"_phi"))
    }
    fqc[[tag]]<-data.table(panel=p,source=src,PSD=psd,k,algorithm=alg,tag,
      converged=isTRUE(f$ok),admissible,min_unique=if(is.null(f$u))NA_real_ else min(f$u),
      explained_variance=if(is.null(f$K))NA_real_ else mean(diag(f$K)),n_Heywood=if(is.null(f$u))NA_integer_ else sum(f$u< -1e-6),
      RMS=if(is.null(f$K))NA_real_ else sqrt(mean((rr-f$K)[lower.tri(rr)]^2)),note=f$note)
   }
  }
 }
}
writeM(x$S,"S84");writeM(x$I,"I84");writeM(DI,"delete_I_center")
base<-cov2cor(x$I)
writeM(base,"I_normalized_raw")
writeM(fitS(base),"I_normalized_PSD")
dump(ft,"work/order.tsv")
dump(rbindlist(mqc),"work/matrix_qc.tsv")
dump(rbindlist(fqc),"work/fit_qc.tsv")
dump(data.table(metric=c("S4_MD5","S4_N","P84_V_dimension","P84_V_rank_from_delete","jackknife_blocks",
  "HM3_SNPs","HM3_invalid","alignment_sign_errors","raw_I_min_eigen","normalized_I_min_eigen"),
  value=c(unname(tools::md5sum(s4path)),18310,nrow(x$V),qr(D)$rank,nrow(D),1124348,sum(qc$invalid_or_missing),sum(qc$sign_error),min(eig(x$I)),min(eig(base)))),
  "work/input_checks.tsv")
capture.output(sessionInfo(),file=out("work/sessionInfo.txt"))

for(side in c("odd","even"))writeM(parity[[side]]$P84$S[ids,ids],paste0("S84_",side))
writeM(x$delete_S,"delete_S84")
s2<-old # S2 comes from the already-verified official workbook through the Phase 3F cache
obj<-readRDS("PHASE3F/objects/inputs.rds")
writeM(obj$S2[old$P84$meta[match(ids,trait_id),trait_name],paste0("ML",1:25)],"S2_P84")
