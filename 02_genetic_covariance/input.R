library(data.table)
setDTthreads(3L)
work <- "PHASE3A"
refdir <- Sys.getenv("INTERVAL_EUR_W_LD_CHR", unset="references/eur_w_ld_chr")
freeze <- function(suffix) fread(file.path("AUDIT_PHASE2C",paste0("PHASE2C_TRAITS_",suffix,".tsv")))
panel <- freeze("estimable98")
primary <- freeze("precision84")
stopifnot(nrow(panel)==98L,nrow(primary)==84L, !anyDuplicated(panel$trait_id),
          identical(panel[trait_id %chin% primary$trait_id,trait_id],primary$trait_id),
          "NE_SSC" %in% panel$trait_id, !"NE_SSC" %in% primary$trait_id)
dir.create(file.path(work,"objects"),showWarnings=FALSE)
dir.create(file.path(work,"logs"),showWarnings=FALSE)
dir.create(file.path(work,"evidence"),showWarnings=FALSE)

m_total <- sum(vapply(1:22,function(ch) sum(scan(file.path(refdir,paste0(ch,".l2.M_5_50")),quiet=TRUE)),numeric(1)))
ld <- rbindlist(lapply(1:22,function(ch) fread(file.path(refdir,paste0(ch,".l2.ldscore.gz")),
                                     select=c("CHR","SNP","BP","L2"))))
hm <- fread(file.path(refdir,"w_hm3.snplist"))
stopifnot(!anyDuplicated(ld$SNP),!anyDuplicated(hm$SNP))
ref <- merge(ld,hm,by="SNP",sort=FALSE)
setorder(ref,CHR,BP,SNP)
ref[,block:=as.integer((seq_len(.N)-1)*200L/.N)]
flip <- function(x) chartr("ACGT","TGCA",x)
z <- matrix(NA_real_,nrow(ref),nrow(panel),dimnames=list(NULL,panel$trait_id))
qc <- vector("list",nrow(panel))
for (i in seq_len(nrow(panel))) {
  id <- panel$trait_id[i]
  u <- fread(file.path("phase2b_99_dual_output/hm3_munged",paste0(id,".sumstats.gz")),
             select=c("SNP","A1","A2","Z","N"),na.strings=c("","NA"))
  n_total <- nrow(u)
  u <- u[is.finite(Z) & is.finite(N)]
  stopifnot(!anyDuplicated(u$SNP),length(unique(u$N))==1L,u$N[1]==panel$N[i])
  idx <- match(ref$SNP,u$SNP)
  ea <- u$A1[idx]; oa <- u$A2[idx]
  direct <- ea==ref$A1 & oa==ref$A2
  inverted <- ea==ref$A2 & oa==ref$A1
  direct_c <- flip(ea)==ref$A1 & flip(oa)==ref$A2
  inverted_c <- flip(ea)==ref$A2 & flip(oa)==ref$A1
  polarity <- fcase(direct|direct_c,1,inverted|inverted_c,-1,default=NA_real_)
  z[,i] <- u$Z[idx]*polarity
  invalid <- sum(!is.na(idx) & is.na(polarity))
  stopifnot(invalid==0L)
  qc[[i]] <- data.table(trait_id=id,raw_munged_rows=n_total,nonnull_munged=nrow(u),
                        finite_aligned=sum(is.finite(z[,i])),excluded_cap_80=sum(z[,i]^2>80,na.rm=TRUE),
                        flipped=sum(polarity==-1,na.rm=TRUE),complement_only=sum(!(direct|inverted)&(direct_c|inverted_c),na.rm=TRUE),
                        invalid,N=panel$N[i])
  cat(i,id,qc[[i]]$finite_aligned,format(Sys.time()),"\n");flush.console()
}
fwrite(rbindlist(qc),file.path(work,"evidence/input_alignment.tsv"),sep="\t")
bq <- ref[,.(first_chr=CHR[1],first_bp=BP[1],last_chr=CHR[.N],last_bp=BP[.N],n_snps=.N),by=block]
fwrite(bq,file.path(work,"evidence/common_genomic_blocks.tsv"),sep="\t")
saveRDS(list(z=z,ref=ref,n=as.numeric(panel$N),panel=panel,primary=primary,m_total=m_total),
        file.path(work,"objects/aligned_inputs.rds"),compress=FALSE)
