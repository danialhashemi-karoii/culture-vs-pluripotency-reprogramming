suppressPackageStartupMessages({library(ggplot2)})
FIG<-"/mnt/project-files/analysis/figures"; RES<-"/mnt/project-files/analysis/results"
sz<-c(1460,1070,225,428,1460,1070,225,428)
tp<-c("D0","D2","D4","D6","D8","D10","D12","D14","iPSC")
L<-lapply(tp,function(d){
  x<-read.table(file.path("out",paste0(d,".c8.tsv")))
  names(x)<-c("cell","total","ndet","ru","rd","cu","cd","Kru","Krd","Kcu","Kcd")
  for(i in 1:8) x[[3+i]]<-x[[3+i]]/sz[i]
  x$tp<-d; x})
D<-do.call(rbind,L); D$tp<-factor(D$tp,levels=tp)
# control-subtracted module scores (AddModuleScore style)
D$RU<-D$ru-D$Kru; D$RD<-D$rd-D$Krd; D$CU<-D$cu-D$Kcu; D$CD<-D$cd-D$Kcd
z<-function(v) as.numeric(scale(v))
D$reprog<-z(D$RU)-z(D$RD); D$culture<-z(D$CU)-z(D$CD)
cat("depth confound check (spearman score vs ndet):\n")
print(round(c(RU=cor(D$RU,D$ndet,method="spearman"), ru_raw=cor(D$ru,D$ndet,method="spearman"),
              CU=cor(D$CU,D$ndet,method="spearman")),3))
cat("\nmean control-subtracted scores by timepoint:\n")
M<-t(sapply(split(D,D$tp),function(x) c(reprog=mean(x$reprog),culture=mean(x$culture),
      RU=mean(x$RU),RD=mean(x$RD),CU=mean(x$CU),CD=mean(x$CD))))
print(round(M,3))
cat("\nwithin-timepoint spearman reprog vs culture:\n")
print(round(sapply(split(D,D$tp),function(x) cor(x$reprog,x$culture,method="spearman")),3))
cat("\nsd of reprog score (heterogeneity):\n")
print(round(sapply(split(D,D$tp),function(x) sd(x$reprog)),3))
thr<-quantile(D$reprog[D$tp=="D0"],0.99)
cat("\nfraction above D0 99th pct:\n")
print(round(sapply(split(D,D$tp),function(x) mean(x$reprog>thr)),3))
# half-max day for each programme (scaled 0-1 between D0 and iPSC)
sc01<-function(v) (v-v[1])/(v[length(v)]-v[1])
cat("\nscaled 0-1 trajectories:\n")
print(round(data.frame(tp=tp,reprog=sc01(M[,"reprog"]),culture=sc01(M[,"culture"]))[,-1],3))
saveRDS(D,"D8.rds"); write.csv(data.frame(tp=rownames(M),M),file.path(RES,"singlecell_GSE242423_scores.csv"),row.names=FALSE)
