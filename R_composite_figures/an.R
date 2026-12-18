suppressPackageStartupMessages({library(ggplot2)})
FIG<-"/mnt/project-files/analysis/figures"; RES<-"/mnt/project-files/analysis/results"
sz<-c(1460,1070,225,428)
tp<-c("D0","D2","D4","D6","D8","D10","D12","D14","iPSC")
L<-lapply(tp,function(d){
  x<-read.table(file.path("out",paste0(d,".tsv")))
  names(x)<-c("cell","total","ndet","ru","rd","cu","cd")
  for(i in 1:4) x[[3+i]]<-x[[3+i]]/sz[i]
  x$tp<-d; x})
D<-do.call(rbind,L); D$tp<-factor(D$tp,levels=tp)
z<-function(v) as.numeric(scale(v))
D$zru<-z(D$ru); D$zrd<-z(D$rd); D$zcu<-z(D$cu); D$zcd<-z(D$cd)
D$reprog<-D$zru-D$zrd; D$culture<-D$zcu-D$zcd
cat("cells per timepoint:\n"); print(table(D$tp))
cat("\nmean scores:\n")
print(round(t(sapply(split(D,D$tp),function(x) c(reprog=mean(x$reprog),culture=mean(x$culture),
   ru=mean(x$zru),cu=mean(x$zcu)))),3))
# threshold = 95th pct of D0 reprog score
thr<-quantile(D$reprog[D$tp=="D0"],0.95)
frac<-sapply(split(D,D$tp),function(x) mean(x$reprog>thr))
cat("\nfraction of cells above D0 95th pct of reprogramming score:\n"); print(round(frac,3))
cat("\nwithin-timepoint correlation reprog vs culture:\n")
print(round(sapply(split(D,D$tp),function(x) cor(x$reprog,x$culture,method="spearman")),3))
cat("\nbimodality: sd of reprog score within timepoint:\n")
print(round(sapply(split(D,D$tp),function(x) sd(x$reprog)),3))
write.csv(aggregate(cbind(reprog,culture,zru,zrd,zcu,zcd)~tp,D,mean),
  file.path(RES,"singlecell_GSE242423_means.csv"),row.names=FALSE)
saveRDS(D,"D.rds")
