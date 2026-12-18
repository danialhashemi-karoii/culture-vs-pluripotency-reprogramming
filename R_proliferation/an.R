suppressPackageStartupMessages(library(limma))
RES<-"/mnt/project-files/analysis/results"
cls<-read.csv(file.path(RES,"gene_classification.csv"),stringsAsFactors=FALSE)
# platform annotation
a<-read.delim("/tmp/g5/dl/gpl_map.tsv",stringsAsFactors=FALSE); names(a)<-c("ID","GENE_SYMBOL")
a<-a[,c("ID","GENE_SYMBOL")]; a<-a[!is.na(a$GENE_SYMBOL)&a$GENE_SYMBOL!="",]
x<-read.delim(gzfile("/tmp/g5/dl/sm.gz"),skip=63,comment.char="!",row.names=1,check.names=FALSE)
x<-as.matrix(x); cat("probes",nrow(x),"samples",ncol(x),"\n")
sym<-a$GENE_SYMBOL[match(rownames(x),a$ID)]
k<-!is.na(sym); x<-x[k,]; sym<-sym[k]
m<-rowsum(x,sym); m<-m/as.vector(table(sym)[rownames(m)])
cat("genes",nrow(m),"\n")
grp<-rep(c("Prolif","G0","R1","R3","R24"),each=3)
f<-factor(grp,levels=c("G0","Prolif","R1","R3","R24"))
d<-model.matrix(~0+f); colnames(d)<-levels(f)
fit<-lmFit(m,d)
ct<-makeContrasts(ProlifvG0=Prolif-G0,R24vG0=R24-G0,levels=d)
fit2<-eBayes(contrasts.fit(fit,ct),trend=TRUE,robust=TRUE)
for(cn in colnames(ct)){
  tt<-topTable(fit2,coef=cn,number=Inf,sort.by="none")
  tt$gene<-rownames(tt); tt$class<-cls$class[match(tt$gene,cls$gene)]
  tt<-tt[!is.na(tt$class),]
  de<-tt$adj.P.Val<0.05 & abs(tt$logFC)>1
  bg<-mean(de)
  cat("\n=====",cn," genes",nrow(tt)," DE",sum(de)," background",sprintf("%.1f%%",100*bg),"\n")
  for(kk in sort(unique(tt$class))){
    s<-tt[tt$class==kk,]; sde<-s$adj.P.Val<0.05 & abs(s$logFC)>1
    p<-phyper(sum(sde)-1,sum(de),nrow(tt)-sum(de),nrow(s),lower.tail=FALSE)
    cat(sprintf("%-30s n=%5d DE=%5.1f%%  fold=%4.2f  meanLFC=%+.3f  down=%4.1f%%  p=%.2g\n",
      kk,nrow(s),100*mean(sde),mean(sde)/bg,mean(s$logFC),100*mean(s$logFC[sde]<0),p))
  }
  write.csv(tt,file.path(RES,paste0("proliferation_GSE60608_",cn,".csv")),row.names=FALSE)
}
