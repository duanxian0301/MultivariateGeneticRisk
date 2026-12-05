o<-readRDS("PHASE3F/objects/inputs.rds")
write.table(o$S2[,paste0("ML",1:25)],"PHASE3R2/work/S2_99.tsv",sep="\t",row.names=FALSE,col.names=FALSE,quote=FALSE)
