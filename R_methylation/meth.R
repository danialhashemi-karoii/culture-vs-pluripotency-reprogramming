RES<-"/mnt/project-files/analysis/results"
cls<-read.csv(file.path(RES,"gene_classification.csv"),stringsAsFactors=FALSE); names(cls)[1]<-"gene"
mp<-read.csv("/tmp/g4/ann/cg_map.csv",stringsAsFactors=FALSE)
b<-read.delim(gzfile("/tmp/g4/dl/GSE139085_raw_methylation.txt.gz"),check.names=FALSE,row.names=1)
b<-as.matrix(b); cat("probes",nrow(b),"samples",ncol(b),"\n")
b<-b[complete.cases(b),]
grp<-sub("_meth_[0-9]+$","",colnames(b)); print(table(grp))
# promoter and enhancer sets
prom<-mp[mp$region %in% c("TSS200","TSS1500","1stExon","5'UTR"),]
enh<-mp[mp$enhancer=="1",]
agg<-function(tab){
  tab<-tab[tab$cg %in% rownames(b),]
  s<-rowsum(b[tab$cg,,drop=FALSE],tab$gene)
  n<-as.vector(table(tab$gene)[rownames(s)])
  s/n
}
P<-agg(prom); E<-agg(enh)
cat("promoter genes",nrow(P)," enhancer genes",nrow(E),"\n")
comp<-function(M,a,bb){ rowMeans(M[,grp==a,drop=FALSE])-rowMeans(M[,grp==bb,drop=FALSE]) }
res<-list()
for(nm in c("P","E")){ M<-get(nm)
  d<-data.frame(gene=rownames(M),
    d_iPSCvMSC=comp(M,"iPS_OSK","BM_MSC"),
    d_ESCvMSC =comp(M,"hESC","BM_MSC"),
    mean_MSC  =rowMeans(M[,grp=="BM_MSC",drop=FALSE]),
    mean_iPSC =rowMeans(M[,grp=="iPS_OSK",drop=FALSE]),stringsAsFactors=FALSE)
  d$class<-cls$class[match(d$gene,cls$gene)]
  d<-d[!is.na(d$class),]
  res[[nm]]<-d
  cat("\n=====",ifelse(nm=="P","PROMOTER","ENHANCER"),"  genes with class:",nrow(d),"\n")
  cat(sprintf("global beta: MSC %.3f  iPSC %.3f\n",mean(d$mean_MSC),mean(d$mean_iPSC)))
  for(k in sort(unique(d$class))){
    s<-d[d$class==k,]; o<-d[d$class=="not DE",]
    p<-wilcox.test(s$d_iPSCvMSC,o$d_iPSCvMSC)$p.value
    cat(sprintf("%-30s n=%5d  median dBeta=%+.4f  mean=%+.4f  p=%.2g\n",k,nrow(s),median(s$d_iPSCvMSC),mean(s$d_iPSCvMSC),p))
  }
}
saveRDS(res,"/tmp/g4/meth_res.rds")
write.csv(res$P,file.path(RES,"methylation_GSE139085_promoter.csv"),row.names=FALSE)
write.csv(res$E,file.path(RES,"methylation_GSE139085_enhancer.csv"),row.names=FALSE)
