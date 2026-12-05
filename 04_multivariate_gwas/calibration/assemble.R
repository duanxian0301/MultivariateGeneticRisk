source(file.path(Sys.getenv("INTERVAL_CODE_ROOT", unset="."), "03_latent_factor_modeling", "common.R"))
out<-function(x)file.path("PHASE3K",x)
dump<-function(x,n)fwrite(x,out(n),sep="\t",na="NA")
get<-function(n)fread(out(paste0("evidence/",n,".tsv")))
e<-get("axis_calibration")
b<-get("intercept_sampling_sensitivity")
z<-get("native_userGWAS_equivalence")
p<-get("SNP_528_ALL17")
f<-get("effect_simulations")
q<-get("Q_simulations")
stopifnot(nrow(p)==528L*17L,nrow(z)==8L,all(z$error==0),all(z$Z_smooth==0),
      max(z$beta_error)<1e-6,max(z$relative_SE_error)<.001,uniqueN(p$CHR)==22,
      all(p[,uniqueN(SNP),by=CHR]$V1==24))
o<-readRDS(out("objects/frozen_SNP_model.rds"))
m<-b[,.(min_I_null=min(exact_nominal_alpha05),max_I_null=max(exact_nominal_alpha05),
     max_relative_I_SE_change=max(abs(true_SE_ratio-1))),by=factor]
cols<-merge(e,m,by="factor")
cols[,effect_pass:=effect_pass&min_I_null>=.035&max_I_null<=.065&max_relative_I_SE_change<=.20]
cols[,decision:=ifelse(effect_pass,"PASS_FACTOR_EFFECT","FAIL_FACTOR_EFFECT")]
cols[,Q_SNP_setting:=FALSE]
cols[,Q_inference_allowed:=FALSE]
cols[,full_launch_pass:=all(effect_pass[stable_axis==TRUE])]
dump(cols,"PHASE3K_FACTOR_GWAS_QC.tsv")
dump(rbindlist(list(copy(cols)[,analysis:="axis_gate"],f[,analysis:="SNP_effect_simulation"],
 b[,analysis:="jackknife_intercept_sensitivity"],q[,analysis:="global_Q_stress_only"]),fill=TRUE),"PHASE3K_CALIBRATION.tsv")
M<-p[,.(n_SNP=uniqueN(SNP),n_joint_paths=.N),by=CHR]
M[,':='(scope="pilot_chromosome",input="Phase3I existing HM3",state="COMPLETE",reason="24 technical SNPs; all 17 joint paths")]
allpass<-all(cols[stable_axis==TRUE,effect_pass])
stopifnot(!allpass,cols[stable_axis==TRUE,sum(effect_pass)]==9L)
N<-data.table(scope=c("whole_HM3","whole_FULL_COMMON_QC"),input=c("HM3 common complete input","FULL_COMMON_QC common valid input"),
 state="NOT_STARTED_EFFECT_GATE_FAILED",reason="9/10 priority axes passed; fixed 17-path joint release gated on all 10 priority axes")
M<-rbindlist(list(M,N),fill=TRUE)
M[,N_field:="No effective sample size calculated or imputed"]
dump(M,"PHASE3K_FACTOR_GWAS_MANIFEST.tsv")
fx<-paste0("F",1:17)
l<-vapply(seq_along(fx),function(i)paste(fx[i],"=~",paste(sprintf("%.16g*%s",o$load[,i],o$id),collapse=" + ")),character(1))
R<-which(lower.tri(o$Theta,diag=TRUE)&(abs(o$Theta)>0|row(o$Theta)==col(o$Theta)),arr.ind=TRUE)
rs<-sprintf("%s ~~ %.16g*%s",o$id[R[,1]],o$Theta[R],o$id[R[,2]])
R<-which(lower.tri(o$Phi,diag=TRUE),arr.ind=TRUE)
ps<-sprintf("%s ~~ %.16g*%s",fx[R[,1]],o$Phi[R],fx[R[,2]])
writeLines(c("# Frozen unconditional C measurement model, observed-genetic covariance scale.",
 "# Do not add SNP regressions to these unconditional Phi statements without accounting for variance(G) gamma gamma'.",
 l,rs,ps,"# SNP portion: for each factor F1..F17 estimate F ~ SNP jointly.",
 "# See userGWAS_fixed.R for the fixed-total-covariance moment implementation."),
 out("evidence/frozen_C_measurement_model.lav"))
cat("Native fixture verified. 528 SNP x 17; 9/10 priority calibrated, Q not released. No whole-panel files created.\n")
