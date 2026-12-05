library(data.table)
setDTthreads(3L)
work <- "PHASE3A"
refdir <- Sys.getenv("INTERVAL_EUR_W_LD_CHR", unset="references/eur_w_ld_chr")
obj <- file.path(work,"objects")
logdir <- file.path(work,"logs")
evidence <- file.path(work,"evidence")
Rcpp::sourceCpp(file.path(work,"scripts/joint_ldsc.cpp"),cacheDir=file.path(obj,"cppcache"))
a <- readRDS(file.path(obj,"aligned_inputs.rds"))
nt <- nrow(a$panel)
ids <- a$panel$trait_id
make_pairs <- function(n) {
  ij <- which(lower.tri(matrix(0,n,n),diag=TRUE),arr.ind=TRUE)
  cbind(ij[,2],ij[,1])-1L
}
pairs <- make_pairs(nt)
block_count <- 200L
cap <- 80

cov_delete <- function(d) {
  good <- which(colSums(!is.finite(d))==0L)
  v <- matrix(NA_real_,ncol(d),ncol(d))
  if (length(good)) {
    u <- d[,good,drop=FALSE]
    u <- sweep(u,2L,colMeans(u),"-")
    v[good,good] <- crossprod(u)*(nrow(d)-1)/nrow(d)
  }
  v
}
sym <- function(values,n,names) {
  m <- matrix(NA_real_,n,n,dimnames=list(names,names));m[lower.tri(m,diag=TRUE)] <- values
  m[upper.tri(m)] <- t(m)[upper.tri(m)]
  m
}

# Validation against the installed official package on the same eligible SNPs.
# This makes the official pair-relative blocks coincide with the fixed blocks.
refcase <- c("HGB","PLT","NE_SSC","MO_FSC")
k <- match(refcase,ids)
zv <- a$z[,k,drop=FALSE]
valid <- which(rowSums(is.finite(zv)&zv^2<=cap)==length(k))
selected <- valid[seq(1,length(valid),length.out=min(length(valid),150000L))]
stopifnot(!anyDuplicated(selected),all(!is.na(k)))
base <- a$ref[selected]
validation_dir <- file.path(obj,"validation_inputs")
dir.create(validation_dir,showWarnings=FALSE)
vfiles <- file.path(validation_dir,paste0(refcase,".sumstats.gz"))
for (i in seq_along(k)) {
  fwrite(base[,.(SNP,A1,A2,Z=zv[selected,i],N=a$n[k[i]])],vfiles[i],sep="\t")
}
small <- 20L
starts <- floor(seq(1,nrow(base),length.out=small+1L))[seq_len(small)]
vb <- findInterval(seq_len(nrow(base)),starts)-1L
check <- run_covariance(zv[selected,,drop=FALSE],a$n[k],base$L2,base$L2,vb,
                        make_pairs(length(k)),a$m_total,small,cap,threads=4L)
official <- GenomicSEM::ldsc(vfiles,rep(NA_real_,length(k)),rep(NA_real_,length(k)),
    refdir,refdir,trait.names=refcase,n.blocks=small,chisq.max=cap,
    ldsc.log=file.path(logdir,"official_validation"))
validation <- data.table(check=c("S_full","I_full","V_joint"),
    max_abs_difference=c(max(abs(official$S-sym(check$point[,1L],length(k),refcase))),
                         max(abs(official$I-sym(check$point[,2L],length(k),refcase))),
                         max(abs(official$V-cov_delete(check$deleted)))),
    n_traits=length(k),n_common_snps=nrow(base),n_blocks=small,
    GenomicSEM=as.character(packageVersion("GenomicSEM")))
fwrite(validation,file.path(evidence,"official_equivalence.tsv"),sep="\t")
stopifnot(all(validation$max_abs_difference<1e-8))

# Independent base-R direct WLS deletions on different trait masks, with the
# same reference block boundaries and the full-regression weights held fixed.
subsel <- seq(1,nrow(a$ref),length.out=10000L)
bl <- findInterval(seq_along(subsel),seq(1,length(subsel),length.out=12)[1:11])-1L
x <- a$ref$L2[subsel]
subz <- zv[subsel,,drop=FALSE]
test <- run_covariance(subz,a$n[k],x,x,bl,make_pairs(length(k)),a$m_total,11L,cap,threads=2L)
comb <- make_pairs(length(k))+1L
max_err <- 0
for (p in seq_len(nrow(comb))) {
  i <- comb[p,1];j <- comb[p,2]
  s <- which(is.finite(subz[,i])&is.finite(subz[,j])&subz[,i]^2<=cap&subz[,j]^2<=cap)
  l <- x[s];n1 <- a$n[k[i]];n2 <- a$n[k[j]]
  weights <- function(z,n) {
    agg <- min(1,max(0,a$m_total*(mean(z^2)-1)/mean(l*n)))
    sqrt(1/(2*(1+agg*n/a$m_total*pmax(l,1))^2*pmax(l,1)))
  }
  w <- weights(subz[s,i],n1)+weights(subz[s,j],n2)
  for (b in 0:10) {
    keep <- bl[s]!=b
    wls <- lm.wfit(cbind(l,1)[keep,,drop=FALSE],(subz[s,i]*subz[s,j])[keep],w[keep]^2)$coefficients
    max_err <- max(max_err,abs(wls[1L]*a$m_total/sqrt(n1*n2)-test$deleted[b+1L,p]),
                   abs(wls[2L]-test$deleted_intercept[b+1L,p]))
  }
}
fwrite(data.table(max_abs_difference=max_err,n_pairs=nrow(comb),n_blocks=11L),
       file.path(evidence,"unequal_mask_delete_validation.tsv"),sep="\t")
stopifnot(max_err<1e-8)
cat("Validation passed",format(Sys.time()),"\n");flush.console()

target <- match("NE_SSC",ids)-1L
mask <- a$ref$CHR==8L & abs(a$ref$BP-6821617L)<=1e6
from_engine <- function(p, target=-1L, tcap=80, exclude=NULL) {
  run_covariance(a$z,a$n,a$ref$L2,a$ref$L2,a$ref$block,p,a$m_total,block_count,
                 cap,target,tcap,exclude,threads=14L)
}
fullfile <- file.path(obj,"pair_fits_98.rds")
if(file.exists(fullfile)) full <- readRDS(fullfile) else {
  cat("Starting all aligned 98 trait fits",format(Sys.time()),"\n");flush.console()
  full <- from_engine(pairs)
  saveRDS(full,fullfile,compress=FALSE)
}
sub <- which(pairs[,1L]==target|pairs[,2L]==target)
sensitivity <- list(NE_cap30=from_engine(pairs[sub,,drop=FALSE],target,30),
                    NE_leave_chr8_lead_1Mb=from_engine(pairs[sub,,drop=FALSE],target,80,mask))
saveRDS(list(parent_indices=sub,fit=sensitivity),file.path(obj,"NE_SSC_sensitivity.rds"),compress=FALSE)
cat("Completed 98-trait and NE-only fits",format(Sys.time()),"\n");flush.console()

v <- cov_delete(full$deleted)
labels <- paste(ids[pairs[,1]+1L],ids[pairs[,2]+1L],sep="|")
dimnames(v) <- list(labels,labels)
colnames(full$deleted) <- colnames(full$deleted_intercept) <- labels
cov_obj <- list(S=sym(full$point[,1],nt,ids),V=v,I=sym(full$point[,2],nt,ids),
    N=sym(full$point[,3],nt,ids), trait_table=a$panel,pair_index=pairs+1L,
    delete_S=full$deleted,delete_I=full$deleted_intercept,n_blocks=block_count,
    cap=cap,M=a$m_total,n_eligible_reference=nrow(a$ref),ancestry="EUR",
    estimator="GenomicSEM 0.0.5 WLS; fixed shared reference-position delete blocks")
saveRDS(cov_obj,file.path(obj,"INTERVAL_LDSC_98_SVI.rds"),compress=FALSE)
keep <- which(ids %chin% a$primary$trait_id); kp <- which((pairs[,1]+1L)%in%keep & (pairs[,2]+1L)%in%keep)
small_obj <- cov_obj
for(n in c("S","I","N"))small_obj[[n]] <- cov_obj[[n]][keep,keep,drop=FALSE]
small_obj$V <- v[kp,kp,drop=FALSE]
small_obj$trait_table <- a$primary
small_obj$pair_index <- make_pairs(length(keep))+1L
small_obj$delete_S <- full$deleted[,kp,drop=FALSE]
small_obj$delete_I <- full$deleted_intercept[,kp,drop=FALSE]
saveRDS(small_obj,file.path(obj,"INTERVAL_LDSC_84_SVI.rds"),compress=FALSE)
fwrite(data.table(n_traits=nt,main_traits=length(keep),n_pairs=nrow(pairs),reference_snps=nrow(a$ref),
                  block_count=block_count,genome_build="GRCh37",refdir,wld=refdir,M=a$m_total,max_chi2=cap,
                  intercept="free",scale="observed",threads=14L,sensitivity_cap=30,sensitivity_chr=8,
                  sensitivity_lead_position=6821617,sensitivity_radius=1000000,
                  GenomicSEM=as.character(packageVersion("GenomicSEM")),R=R.version.string),
       file.path(evidence,"runtime_parameters.tsv"),sep="\t")
