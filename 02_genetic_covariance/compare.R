library(data.table)
setDTthreads(3L)
work <- "PHASE3A"
obj <- file.path(work,"objects")
evidence <- file.path(work,"evidence")
x98 <- readRDS(file.path(obj,"INTERVAL_LDSC_98_SVI.rds"))
x84 <- readRDS(file.path(obj,"INTERVAL_LDSC_84_SVI.rds"))
fits <- readRDS(file.path(obj,"pair_fits_98.rds"))
sens <- readRDS(file.path(obj,"NE_SSC_sensitivity.rds"))
stopifnot(identical(x98$trait_table[trait_id %chin% x84$trait_table$trait_id,trait_id],x84$trait_table$trait_id))

jk_se <- function(x) {
  if (!all(is.finite(x))) return(NA_real_)
  sqrt((length(x)-1)*var(x)*(length(x)-1)/length(x))
}
rg_matrix <- function(s) {
  sd <- ifelse(diag(s)>0,sqrt(pmax(diag(s),0)),NA_real_)
  s/outer(sd,sd)
}
stats_pairs <- function(point,di,dint,x,label,sel=seq_len(nrow(point))) {
  pair <- x$pair_index
  i <- pair[,1];j <- pair[,2]
  d <- which(i==j)
  h_i <- point[d[i],1];h_j <- point[d[j],1]
  r <- point[,1]/sqrt(ifelse(h_i>0 & h_j>0,h_i*h_j,NA_real_))
  se_s <- vapply(sel,function(p) jk_se(di[,p]),numeric(1))
  se_i <- vapply(sel,function(p) jk_se(dint[,p]),numeric(1))
  se_r <- vapply(sel,function(p) {
    if (i[p]==j[p]||!is.finite(r[p])) return(NA_real_)
    jk_se(di[,p]/sqrt(h_i[p]*h_j[p])-r[p]*di[,d[i[p]]]/(2*h_i[p])-r[p]*di[,d[j[p]]]/(2*h_j[p]))
  },numeric(1))
  ids <- x$trait_table$trait_id
  names <- x$trait_table$trait_name
  s <- data.table(scenario=label,trait_1=ids[i[sel]],trait_2=ids[j[sel]],phenotype_1=names[i[sel]],phenotype_2=names[j[sel]],
       matrix_row=j[sel],matrix_col=i[sel],is_diagonal=i[sel]==j[sel],
       in_primary84=ids[i[sel]] %chin% x84$trait_table$trait_id & ids[j[sel]] %chin% x84$trait_table$trait_id,
       genetic_covariance=point[sel,1],covariance_SE=se_s,covariance_P=2*pnorm(-abs(point[sel,1]/se_s)),
       rg=r[sel],rg_SE=se_r,rg_P=2*pnorm(-abs(r[sel]/se_r)),
       rg_CI_low=r[sel]-1.96*se_r,rg_CI_high=r[sel]+1.96*se_r,
       intercept=point[sel,2],intercept_SE=se_i,n_effective_SNPs=as.integer(point[sel,3]),
       flag_abs_rg_gt_1=i[sel]!=j[sel] & abs(r[sel])>1,
       flag_abs_rg_ge_095=i[sel]!=j[sel] & abs(r[sel])>=.95,
       flag_intercept=i[sel]==j[sel] & (point[sel,2]<.8|point[sel,2]>1.2) |
                       i[sel]!=j[sel] & abs(point[sel,2])>=.90)
  s[,status:=fcase(!is.finite(genetic_covariance)|!is.finite(covariance_SE),"FAILED_REGRESSION",
                  !is.finite(rg),"RG_UNDEFINED_NONPOSITIVE_H2",default="COMPUTED")]
  s
}
main <- stats_pairs(fits$point,fits$deleted,fits$deleted_intercept,x98,"main_cap80")
stopifnot(isTRUE(all.equal(unname(main$covariance_SE^2),unname(diag(x98$V)),tolerance=1e-12)))
all <- list(main)
for (name in names(sens$fit)) {
  v <- sens$fit[[name]]
  p <- fits$point;d <- fits$deleted;ic <- fits$deleted_intercept
  p[sens$parent_indices,] <- v$point;d[,sens$parent_indices] <- v$deleted;ic[,sens$parent_indices] <- v$deleted_intercept
  all[[name]] <- stats_pairs(p,d,ic,x98,name,sens$parent_indices)
}
pairwise <- rbindlist(all,use.names=TRUE)
fwrite(pairwise,file.path(work,"PHASE3A_PAIRWISE_RG.tsv"),sep="\t",na="NA")
fwrite(pairwise[status!="COMPUTED"],file.path(evidence,"failed_combinations.tsv"),sep="\t",na="NA")

official <- file.path("AUDIT_PHASE2C/evidence/Zhou2025_TableS4.xlsx")
stopifnot(unname(tools::md5sum(official))=="5ec98c2cf53c1e9b4b0fda67a1161c95")
sheet <- suppressMessages(as.matrix(readxl::read_excel(official,range="B3:CW102",col_names=FALSE,col_types="text")))
stopifnot(identical(unname(sheet[-1L,1L]),unname(sheet[1L,-1L])),!anyDuplicated(sheet[-1L,1L]))
rowids <- unname(sheet[-1L,1L])
phen <- matrix(as.numeric(sheet[-1L,-1L]),99L,99L,dimnames=list(rowids,rowids))
stopifnot(all(is.finite(phen)),isSymmetric(phen),all(diag(phen)==1))

describe_spectrum <- function(values,panel,matrix,total=length(values),reason="direct eigendecomposition") {
  tol <- max(abs(values))*total*.Machine$double.eps*10
  retained <- abs(values)>tol
  rows <- list(data.table(panel,matrix,metric=c("dimension","numerical_rank","count_zero","count_negative","min_eigenvalue",
      "max_eigenvalue","condition_number","condition_number_nonzero","rank_tolerance"),
      value=c(total,sum(retained),total-sum(retained),sum(values< -tol),
              if (length(values)<total) min(0,min(values)) else min(values),max(values),
              if (sum(retained)<total) Inf else max(abs(values))/min(abs(values[retained])),
              max(abs(values))/min(abs(values[retained])),tol),note=reason),
      data.table(panel,matrix,metric="ordered_eigenvalue",order=seq_along(values),value=values,note=reason))
  rbindlist(rows,use.names=TRUE,fill=TRUE)
}
rows_qc <- list(describe_spectrum(eigen(phen,symmetric=TRUE,only.values=TRUE)$values,"official99","S4"))
compare <- list()
eigen_genetic <- function(m) eigen(m,symmetric=TRUE)
metric <- function(id,value,description="") data.table(metric=id,estimate=value,detail=description)

for (panel in c("84","98")) {
  x <- if(panel=="84") x84 else x98
  ids <- x$trait_table$trait_id
  names <- x$trait_table$trait_name
  p <- phen[names,names,drop=FALSE]
  stopifnot(identical(rownames(p),names),identical(rownames(x$S),ids))
  g <- rg_matrix(x$S); mask <- lower.tri(p)
  raw <- main[trait_1 %chin% ids & trait_2 %chin% ids]
  edges <- raw[is_diagonal==FALSE]
  mp <- list(
    describe_spectrum(eigen(p,symmetric=TRUE,only.values=TRUE)$values,panel,"S4"),
    data.table(panel,matrix="QC",metric=c("n_pairs","failed_pairs","rg_abs_gt_1","rg_CI_entirely_outside_physical_range",
       "high_redundancy_abs_rg_ge_095","S4_abs_r_ge_095","S4_abs_r_equal_1","off_diagonal_abs_intercept_ge_09",
       "min_effective_pair_SNPs","max_effective_pair_SNPs","median_rg_SE","minimum_r_g","maximum_r_g",
       "min_diagonal_intercept","max_diagonal_intercept","max_abs_offdiag_intercept","jackknife_rank_ceiling"),
       value=c(nrow(edges),sum(edges$status!="COMPUTED"),sum(edges$flag_abs_rg_gt_1,na.rm=TRUE),
       sum(edges$rg_CI_low>1|edges$rg_CI_high< -1,na.rm=TRUE),sum(edges$flag_abs_rg_ge_095,na.rm=TRUE),
       sum(abs(p[mask])>=.95),sum(abs(p[mask])==1),sum(edges$flag_intercept,na.rm=TRUE),
       min(edges$n_effective_SNPs),max(edges$n_effective_SNPs),median(edges$rg_SE,na.rm=TRUE),
       min(edges$rg,na.rm=TRUE),max(edges$rg,na.rm=TRUE),min(raw[is_diagonal==TRUE,intercept]),
       max(raw[is_diagonal==TRUE,intercept]),max(abs(edges$intercept)),x$n_blocks-1L),note="raw; no projection or smoothing"))
  if(all(is.finite(x$S))) mp[[length(mp)+1L]] <- describe_spectrum(eigen(x$S,symmetric=TRUE,only.values=TRUE)$values,panel,"S")
  if(all(is.finite(g))) mp[[length(mp)+1L]] <- describe_spectrum(eigen(g,symmetric=TRUE,only.values=TRUE)$values,panel,"Rg")
  if(all(is.finite(x$delete_S))) {
    d <- sweep(x$delete_S,2L,colMeans(x$delete_S),"-")
    gram <- tcrossprod(d)*(nrow(d)-1)/nrow(d)
    v_ev <- eigen(gram,symmetric=TRUE,only.values=TRUE)$values
    mp[[length(mp)+1L]] <- describe_spectrum(v_ev,panel,"V",ncol(d),
       "nonzero spectrum from block Gram; remaining eigenvalues are mathematical zeros")
    mp[[length(mp)+1L]] <- data.table(panel,matrix="V",metric="max_abs_symmetry_error",value=max(abs(x$V-t(x$V))))
  }
  rows_qc <- c(rows_qc,mp)
  cats <- x$trait_table$cell_type
  same <- outer(cats,cats,`==`)[mask]
  off <- p[mask]
  phe_e <- eigen_genetic(p)
  fit_data <- function(g, spectral=TRUE) {
    q <- g[mask]
    val <- c(pearson=cor(off,q,use="complete.obs"),spearman=cor(off,q,use="complete.obs",method="spearman"),
       mean_abs_difference=mean(abs(q-off),na.rm=TRUE),rmse=sqrt(mean((q-off)^2,na.rm=TRUE)),
       within_mean_rg=mean(q[same],na.rm=TRUE),between_mean_rg=mean(q[!same],na.rm=TRUE),
       within_mean_abs_rg=mean(abs(q[same]),na.rm=TRUE),between_mean_abs_rg=mean(abs(q[!same]),na.rm=TRUE),
       within_minus_between_abs_rg=mean(abs(q[same]),na.rm=TRUE)-mean(abs(q[!same]),na.rm=TRUE),
       within_pearson=cor(off[same],q[same],use="complete.obs"),between_pearson=cor(off[!same],q[!same],use="complete.obs"))
    if(spectral) {
      add <- rep(NA_real_,9L)
      names(add) <- c(paste0("top",c(3,5,10),"_subspace_overlap"),paste0("top",c(3,5,10),"_max_angle_deg"),
                      paste0("top",c(3,5,10),"_genetic_spectral_fraction"))
      if(all(is.finite(g))) {
        ee <- eigen_genetic(g)
        for (l in 1:3) {
          k <- c(3,5,10)[l]
          cs <- pmin(1,svd(crossprod(phe_e$vectors[,seq_len(k),drop=FALSE],ee$vectors[,seq_len(k),drop=FALSE]),nu=0,nv=0)$d)
          add[c(l,l+3L,l+6L)] <- c(mean(cs^2),max(acos(cs))*180/pi,sum(ee$values[seq_len(k)])/nrow(g))
        }
      }
      val <- c(val,add)
    }
    val
  }
  v <- fit_data(g)
  deletes <- t(vapply(seq_len(x$n_blocks),function(b){
    d <- x$S;d[lower.tri(d,diag=TRUE)] <- x$delete_S[b,];d[upper.tri(d)] <- t(d)[upper.tri(d)]
    fit_data(rg_matrix(d))
  },numeric(length(v))))
  tab <- data.table(panel,section="global",metric=names(v),estimate=unname(v),
                    genetic_only_jk_SE=apply(deletes,2L,jk_se),n_pairs=sum(is.finite(g[mask])),
                    detail="S4 treated as fixed; genetic block uncertainty only; raw unprojected matrices")
  ext <- data.table(panel,section="phenotype_summary",metric=c("within_mean_Rp","between_mean_Rp","within_mean_abs_Rp","between_mean_abs_Rp",
      paste0("top",c(3,5,10),"_phenotypic_spectral_fraction")),
      estimate=c(mean(off[same]),mean(off[!same]),mean(abs(off[same])),mean(abs(off[!same])),
      vapply(c(3,5,10),function(k) sum(phe_e$values[seq_len(k)])/nrow(p),numeric(1))),
      n_pairs=c(sum(same),sum(!same),sum(same),sum(!same),rep(length(off),3)))
  ij <- which(mask,arr.ind=TRUE)
  e <- data.table(group1=pmin(cats[ij[,1]],cats[ij[,2]]),group2=pmax(cats[ij[,1]],cats[ij[,2]]),Rp=off,rg=g[mask])
  groups <- e[,.(n_pairs=.N,estimate=mean(rg,na.rm=TRUE),phenotypic_estimate=mean(Rp),
                  mean_abs_rg=mean(abs(rg),na.rm=TRUE),mean_abs_Rp=mean(abs(Rp))),by=.(group1,group2)]
  groups[,`:=`(panel=panel,section="cell_group_pair",metric="edge_mean")]
  typ <- copy(edges)
  typ[,Rp:=p[cbind(match(phenotype_1,names),match(phenotype_2,names))]]
  typ[,`:=`(delta=rg-Rp,abs_delta=abs(rg-Rp))]
  typ <- typ[is.finite(abs_delta)&is.finite(rg_SE)]
  typ <- unique(rbind(head(typ[order(-abs_delta)],6L),
                      head(typ[abs(rg)<=1&rg_SE<=.12][order(-abs_delta)],6L)),by=c("trait_1","trait_2"))
  highlighted <- typ[,.(panel=panel,section="illustrative_edges",metric="rg_minus_Rp",trait_1,trait_2,
                       estimate=delta,phenotypic_estimate=Rp,genetic_estimate=rg,
                       genetic_only_jk_SE=rg_SE,genetic_only_CI_low=delta-1.96*rg_SE,
                       genetic_only_CI_high=delta+1.96*rg_SE,
                       detail="Selected descriptively by large observed discordance; no biological hypothesis or combined P value")]
  compare <- c(compare,list(tab,ext,groups,highlighted))
}
fwrite(rbindlist(rows_qc,fill=TRUE,use.names=TRUE),file.path(work,"PHASE3A_MATRIX_QC.tsv"),sep="\t",na="NA")
fwrite(rbindlist(compare,fill=TRUE,use.names=TRUE),file.path(work,"PHASE3A_PHENOTYPIC_GENETIC_COMPARISON.tsv"),sep="\t",na="NA")
