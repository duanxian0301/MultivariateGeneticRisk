library(data.table)
setDTthreads(3)
out<-function(x)file.path("PHASE3G",x)
m<-readRDS("PHASE3F/objects/inputs.rds")
ids<-rownames(m$dat$P98$S)
stopifnot(length(ids)==98)
prior<-readRDS("PHASE3C/objects/odd_even_SVI.rds")
old_rep<-readRDS("PHASE3C/objects/efa_stability.rds")$matrices
Rcpp::sourceCpp(file.path(Sys.getenv("INTERVAL_CODE_ROOT", unset="."), "02_genetic_covariance", "joint_ldsc.cpp"),cacheDir="PHASE3A/objects/cppcache")
a<-readRDS("PHASE3A/objects/aligned_inputs.rds")
sel<-match(ids,a$panel$trait_id)
stopifnot(!anyNA(sel),identical(ids,a$panel$trait_id[sel]))
lddir<-Sys.getenv("INTERVAL_EUR_W_LD_CHR", unset="references/eur_w_ld_chr")
M<-vapply(1:22,function(i)sum(scan(file.path(lddir,paste0(i,".l2.M_5_50")),quiet=TRUE)),numeric(1))
stopifnot(sum(M)==a$m_total)
ix<-which(lower.tri(m$dat$P98$S,diag=TRUE),arr.ind=TRUE)
sym<-function(v){
 S<-m$dat$P98$S*0;S[ix]<-v;S[ix[,2:1]]<-v;S
}
jk<-function(d)sqrt((nrow(d)-1)/nrow(d))*scale(d,center=TRUE,scale=FALSE)
fits<-list(); fpanel<-list(); checks<-list(); chrom<-list()
test<-function(x,y)max(abs(x-y),na.rm=TRUE)
for(side in c("odd","even")){
 chr<-if(side=="odd")seq(1,21,2) else seq(2,22,2)
 keep<-a$ref$CHR%in%chr
 ld<-a$ref[keep]
 ld[,block:=as.integer((seq_len(.N)-1)*100L/.N)]
 ref<-ld[,.(first_chr=CHR[1],first_bp=BP[1],last_chr=tail(CHR,1),last_bp=tail(BP,1),reference_SNPs=.N),by=block]
 previous<-fread(file.path("PHASE3C/evidence",paste0(side,"_blocks.tsv")))
 stopifnot(identical(ref,previous),sum(M[chr])==prior[[side]]$M)
 cat(side,"chr",length(chr),"M",sum(M[chr]),"reference",nrow(ld),"\n");flush.console()
 f<-run_covariance(a$z[keep,sel,drop=FALSE],a$n[sel],ld$L2,ld$L2,ld$block,ix[,2:1]-1L,
      sum(M[chr]),100L,80,threads=14L)
 stopifnot(all(is.finite(f$point)),all(is.finite(f$deleted)),all(is.finite(f$deleted_intercept)))
 S<-sym(f$point[,1]); R<-cov2cor(S)
 H<-jk(f$deleted); dg<-which(ix[,1]==ix[,2]); i<-ix[,1];j<-ix[,2]
 gse<-sqrt(colSums((sweep(H,2,sqrt(diag(S)[i]*diag(S)[j]),"/")-
      sweep(H[,dg[i],drop=FALSE],2,R[ix]/(2*diag(S)[i]),"*")-
      sweep(H[,dg[j],drop=FALSE],2,R[ix]/(2*diag(S)[j]),"*"))^2))
 gse[i==j]<-NA_real_
 full<-list(S=S,V=crossprod(H),I=sym(f$point[,2]),N=sym(f$point[,3]),R=R,rgSE=sym(gse),
     covSE=sym(sqrt(colSums(H^2))),delete_S=f$deleted,delete_I=f$deleted_intercept,index=ix,
     M=sum(M[chr]),chromosomes=chr,n_blocks=100L,chisq_max=80,intercept="free")
 m63<-rownames(prior[[side]]$S); j63<-which(ids%in%m63);q63<-which(i%in%j63 & j%in%j63)
 stopifnot(identical(ids[j63],m63))
 old<-prior[[side]]
 ds<-c(S=test(full$S[m63,m63],old$S),V=test(full$V[q63,q63],old$V),I=test(full$I[m63,m63],old$I),
    N=test(full$N[m63,m63],old$N),rg=test(full$R[m63,m63],old$R),se_rg=test(full$rgSE[m63,m63],old$rgSE),
    delete_S=test(full$delete_S[,q63],old$delete_S),delete_I=test(full$delete_I[,q63],old$delete_I))
 stopifnot(all(ds<1e-10))
 checks[[side]]<-data.table(side,comparison="P98_principal_vs_original_P63",metric=names(ds),max_abs_diff=unname(ds))
 fits[[side]]<-full
 fpanel[[side]]<-list()
 for(p in names(m$dat)){
   id<-rownames(m$dat[[p]]$S)
   if(p%in%c("P63","P58M","P58C")){
      b<-old
      n0<-rownames(b$S)
      Q<-old_rep[[side]][id,id,drop=FALSE]
      source<-"Phase3C P63 principal"
   }else{
      b<-full;n0<-ids
      A<-b$R[id,id,drop=FALSE]
      d<-Matrix::nearPD(A,corr=TRUE,eig.tol=1e-8,conv.tol=1e-8,posd.tol=1e-7,maxit=300)
      stopifnot(d$converged)
      Q<-as.matrix(d$mat)
      source<-"Phase3G P98 principal"
   }
   z<-match(id,n0);stopifnot(!anyNA(z),!is.unsorted(z))
   x<-b$index
   keep2<-which(x[,1]%in%z & x[,2]%in%z)
   fpanel[[side]][[p]]<-list(S=b$S[id,id],V=b$V[keep2,keep2],I=b$I[id,id],N=b$N[id,id],
       R=b$R[id,id],R_EFA=Q,rgSE=b$rgSE[id,id],covSE=b$covSE[id,id],delete_S=b$delete_S[,keep2,drop=FALSE],
       delete_I=b$delete_I[,keep2,drop=FALSE],index=which(lower.tri(Q,diag=TRUE),arr.ind=TRUE),M=b$M,source=source)
   if(p=="P58M"){
      s98<-match(id,ids);bp<-which(i%in%s98 & j%in%s98)
      sub<-fpanel[[side]][[p]]
      zz<-c(S=test(sub$S,full$S[id,id]),I=test(sub$I,full$I[id,id]),V=test(sub$V,full$V[bp,bp]),
         delete_S=test(sub$delete_S,full$delete_S[,bp]),N=test(sub$N,full$N[id,id]))
      stopifnot(all(zz<1e-10))
      checks[[paste(side,p)]]<-data.table(side,comparison="P58M_P63_principal_vs_P98_principal",metric=names(zz),max_abs_diff=unname(zz))
   }
 }
 fwrite(ref,out(paste0("evidence/",side,"_blocks.tsv")),sep="\t")
 chrom[[side]]<-ld[,.(reference_SNPs=.N),by=CHR][,.(side,CHR,reference_SNPs,M_5_50=M[CHR])]
}
fwrite(rbindlist(checks),out("evidence/parity_reproduction.tsv"),sep="\t")
fwrite(rbindlist(chrom),out("evidence/chromosome_scale.tsv"),sep="\t")
saveRDS(fits,out("objects/P98_odd_even_SVI.rds"),compress=FALSE)
saveRDS(fpanel,out("objects/parity_panels.rds"),compress=FALSE)
print(rbindlist(checks))
