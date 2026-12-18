RES<-"/mnt/project-files/analysis/results"
res<-readRDS("/tmp/g4/meth_res.rds")
cls<-read.csv(file.path(RES,"gene_classification.csv"),stringsAsFactors=FALSE)
for(nm in c("P","E")){
  d<-res[[nm]]; d$lfc<-cls$lfc_iPSC[match(d$gene,cls$gene)]
  d<-d[!is.na(d$lfc),]
  cat("\n===",ifelse(nm=="P","PROMOTER","ENHANCER"),"n=",nrow(d),"\n")
  cat(sprintf("rho(dBeta iPSCvMSC, array lfc_iPSC) = %+.3f  p=%.2g\n",
      cor(d$d_iPSCvMSC,d$lfc,method="spearman"),
      cor.test(d$d_iPSCvMSC,d$lfc,method="spearman",exact=FALSE)$p.value))
  cat(sprintf("rho(dBeta ESCvMSC , array lfc_iPSC) = %+.3f\n",cor(d$d_ESCvMSC,d$lfc,method="spearman")))
  cat(sprintf("rho(dBeta iPSC vs dBeta ESC)        = %+.3f  (consistency)\n",cor(d$d_iPSCvMSC,d$d_ESCvMSC,method="spearman")))
  q<-cut(d$lfc,breaks=quantile(d$lfc,0:5/5),include.lowest=TRUE,labels=paste0("Q",1:5))
  print(round(tapply(d$d_iPSCvMSC,q,mean),4))
}
