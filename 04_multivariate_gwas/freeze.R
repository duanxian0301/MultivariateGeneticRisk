library(data.table)
setDTthreads(2)
p<-"PHASE3L"
# Confirm frozen serving inputs and primary mask without reading large reports inline.
z<-readRDS("PHASE3K/objects/frozen_SNP_model.rds")
f<-fread("PHASE3K/PHASE3K_FACTOR_GWAS_QC.tsv")
ix<-as.integer(c(1:8,10))
stopifnot(identical(which(f$stable_axis & f$effect_pass),ix),nrow(z$load)==84,ncol(z$load)==17L,qr(z$load)$rank==17)
stopifnot(unname(tools::md5sum("PHASE3K/PHASE3K_REPORT.md"))!="" )
a<-readRDS("PHASE3A/objects/aligned_inputs.rds")
j<-match(z$id,colnames(a$z))
stopifnot(!anyNA(j))
Z<-a$z[,j,drop=FALSE]
ok<-which(rowSums(is.finite(Z))==length(j))
ref<-a$ref[ok,.(SNP,CHR,BP,A1,A2)]
stopifnot(!anyDuplicated(ref$SNP),all(ref$CHR%in%1:22))
fwrite(ref,file.path(p,"objects/ref.tsv"),sep="\t")
fwrite(data.table(trait=z$id,index=seq_along(z$id)),file.path(p,"evidence/frozen_traits.tsv"),sep="\t")
fwrite(as.data.table(z$load),file.path(p,"objects/L.tsv"),sep="\t",col.names=FALSE)
fwrite(as.data.table(z$Phi),file.path(p,"objects/Phi.tsv"),sep="\t",col.names=FALSE)
fwrite(data.table(diagI=z$diagI),file.path(p,"objects/diagI.tsv"),sep="\t",col.names=FALSE)
r<-z$I$PSD01;diag(r)<-1
fwrite(as.data.table(r),file.path(p,"objects/R.tsv"),sep="\t",col.names=FALSE)
for(i in seq_along(j))writeBin(Z[ok,i],file.path(p,"objects/input",paste0(z$id[i],".Z.bin")),size=4,endian="little")
cat(nrow(ref),"HM3 variants with 84 finite aligned Z; all 22 autosomes\n")
