suppressPackageStartupMessages({library(limma);library(edgeR)})
RES<-"/mnt/project-files/analysis/results"
G0<-read.csv(file.path(RES,"gene_classification.csv"),stringsAsFactors=FALSE)
core<-read.csv(file.path(RES,"proliferation_independent_core.csv"),stringsAsFactors=FALSE)
x<-read.csv(gzfile("/tmp/g5/dl/GSE117444_counts_rnaseq.csv.gz"),check.names=FALSE,stringsAsFactors=FALSE)
x<-x[,c("gene","P_rep1","P_rep2","P_rep3","7dCI_rep1","7dCI_rep2","7dCI_rep3")]
x<-x[!duplicated(x$gene)&!is.na(x$gene)&x$gene!="",]
M<-round(as.matrix(x[,-1])); rownames(M)<-x$gene; M[is.na(M)]<-0
M<-M[rowSums(cpm(M)>1)>=3,]; cat("genes",nrow(M),"\n")
g<-factor(c(rep("Prolif",3),rep("CI",3)),levels=c("CI","Prolif"))
d<-calcNormFactors(DGEList(M)); des<-model.matrix(~g)
v<-voom(d,des,plot=FALSE); f<-eBayes(lmFit(v,des),trend=TRUE,robust=TRUE)
t<-topTable(f,coef=2,n=Inf); t$gene<-rownames(t)
de<-t$gene[t$adj.P.Val<0.05 & abs(t$logFC)>1]; base<-length(de)/nrow(t)
cat(sprintf("proliferating vs 7-day contact-inhibited: %d DE of %d (%.1f%%)\n",length(de),nrow(t),100*base))
sets<-list("reprog up (full)"=G0$gene[G0$class=="reprogramming-specific up"],
           "reprog up (core)"=core$gene[core$class=="core up"],
           "reprog down (full)"=G0$gene[G0$class=="reprogramming-specific down"],
           "culture-shared up"=G0$gene[G0$class=="culture-shared up"],
           "culture-shared down"=G0$gene[G0$class=="culture-shared down"],
           "culture-specific up"=G0$gene[G0$class=="culture-specific up"])
for(nm in names(sets)){ gg<-intersect(sets[[nm]],t$gene); k<-length(intersect(gg,de))
  p<-phyper(k-1,length(de),nrow(t)-length(de),length(gg),lower.tail=FALSE)
  cat(sprintf("   %-22s n=%4d %5.1f%% enrich=%.2f p=%.1e\n",nm,length(gg),100*k/length(gg),(k/length(gg))/base,p)) }
