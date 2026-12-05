library(data.table)
setDTthreads(2)
a<-commandArgs(trailingOnly=TRUE); group<-as.integer(a[1]); ng<-as.integer(a[2])
p<-"PHASE3L"
traits<-fread(file.path(p,"evidence/frozen_traits.tsv"))$trait
ref<-fread(file.path(p,"objects/ref.tsv"))
n<-nrow(ref)
fp<-function(i)file.path(p,"objects/input",i)
for(i in seq(group,length(traits),by=ng)){
 t<-traits[i]; dest<-fp(paste0(t,".bin")); res<-fp(paste0(t,".qc.tsv"))
 if(file.exists(dest) && file.info(dest)$size==n*24 && file.exists(res))next
 s<-fread(file.path("phase2b_99_dual_output/hm3_slim",paste0(t,".slim.tsv")),
          select=c("SNP","A1","A2","BETA","SE","FRQ"))
 stopifnot(!anyDuplicated(s$SNP))
 k<-match(ref$SNP,s$SNP)
 a<-s$A1[k]; b<-s$A2[k]; f<-chartr("ACGT","TGCA",a);g<-chartr("ACGT","TGCA",b)
 same<-(a==ref$A1 & b==ref$A2)|(f==ref$A1 & g==ref$A2)
 flip<-(a==ref$A2 & b==ref$A1)|(f==ref$A2 & g==ref$A1)
 sign<-ifelse(same,1,ifelse(flip,-1,NA_real_))
 B<-s$BETA[k]*sign; SE<-s$SE[k]; freq<-ifelse(sign==1,s$FRQ[k],1-s$FRQ[k])
 zz<-readBin(fp(paste0(t,".Z.bin")),"numeric",n=n,size=4,endian="little")
 zd<-abs(B/SE-zz)
 fail<-!is.finite(B)|!is.finite(SE)|SE<=0|!is.finite(freq)|freq<=0|freq>=1
 if(any(fail)){B[fail]<-SE[fail]<-freq[fail]<-NA_real_}
 nsign<-sum(B/SE*zz < -1e-4,na.rm=TRUE)
 stopifnot(nsign==0)
 tmp<-paste0(dest,".tmp")
 writeBin(as.numeric(rbind(B,SE,freq)),tmp,size=8,endian="little")
 stopifnot(file.info(tmp)$size==n*24)
 if(file.exists(dest))stop("Existing checkpoint needs inspection: ",dest)
 stopifnot(file.rename(tmp,dest))
 fwrite(data.table(trait=t,input_rows=nrow(s),eligible=n,invalid_or_missing=sum(fail),alignment_flips=sum(sign==-1,na.rm=TRUE),
       max_abs_Z_diff=max(zd,na.rm=TRUE),n_abs_Z_diff_gt_006=sum(zd>.06,na.rm=TRUE),sign_error=nsign),res,sep="\t")
 cat(t,"valid",sum(!fail),"of",n,"\n");flush.console()
}
