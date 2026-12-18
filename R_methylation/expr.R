RES<-"/mnt/project-files/analysis/results"
cls<-read.csv(file.path(RES,"gene_classification.csv"),stringsAsFactors=FALSE)
a<-read.delim(gzfile("/tmp/g4/ann/GPL10558.annot.gz"),skip=28,quote="",stringsAsFactors=FALSE,comment.char="")
a<-a[,c("ID","Gene.symbol")]; a<-a[a$Gene.symbol!="",]
x<-read.delim(gzfile("/tmp/g4/dl/GSE139085_raw_expression.txt.gz"),check.names=FALSE,row.names=1)
x<-x[,grep("AVG_Signal",colnames(x))]; colnames(x)<-sub("\\.AVG_Signal","",colnames(x))
x<-as.matrix(x); x[x<1]<-1; x<-log2(x)
x<-normalizeQuantiles<-{suppressPackageStartupMessages(library(limma)); limma::normalizeBetweenArrays(x,method="quantile")}
sym<-a$Gene.symbol[match(rownames(x),a$ID)]
keep<-!is.na(sym); x<-x[keep,]; sym<-sym[keep]
m<-rowsum(x,sym)/as.vector(table(sym)[rownames(rowsum(x,sym))])
cat("genes",nrow(m),"samples",ncol(m),"\n")
grp<-sub("_expr_[0-9]+$","",colnames(m)); print(table(grp))
z<-t(scale(t(m))); z<-z[complete.cases(z),]
cl<-split(cls$gene,cls$class)
sc<-sapply(names(cl),function(k){g<-intersect(cl[[k]],rownames(z)); if(length(g)<20) return(rep(NA,ncol(z))); colMeans(z[g,,drop=FALSE])})
print(sapply(names(cl),function(k) length(intersect(cl[[k]],rownames(z)))))
d<-data.frame(sample=colnames(z),group=grp,sc,check.names=FALSE)
write.csv(d,file.path(RES,"validation_GSE139085_expression.csv"),row.names=FALSE)
gl<-c("BM_MSC","MnSC","hADF","iPS_OSK","iPS-AOX5","hESC")
for(k in colnames(sc)){ v<-tapply(d[[k]],factor(d$group,levels=gl),mean)
  cat(sprintf("%-30s %s\n",k,paste(sprintf("%6.2f",v),collapse=" "))) }
cat(sprintf("%-30s %s\n","groups",paste(sprintf("%6s",gl),collapse=" ")))
cat("\n-- iPSC(OSK) vs BM_MSC, t-test --\n")
for(k in colnames(sc)){ a1<-d[[k]][d$group=="BM_MSC"]; b1<-d[[k]][d$group=="iPS_OSK"]
  cat(sprintf("%-30s delta=%+.2f p=%.2g\n",k,mean(b1)-mean(a1),t.test(b1,a1)$p.value)) }
