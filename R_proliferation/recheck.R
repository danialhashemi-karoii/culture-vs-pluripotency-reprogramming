suppressPackageStartupMessages({library(limma);library(edgeR)})
RES<-"/mnt/project-files/analysis/results"
G0<-read.csv(file.path(RES,"gene_classification.csv"),stringsAsFactors=FALSE)
core<-read.csv(file.path(RES,"proliferation_independent_core.csv"),stringsAsFactors=FALSE)
x<-read.delim(gzfile("/tmp/c2/dl/GSE291956_count_matrix.tsv.gz"),row.names=1,check.names=FALSE)
cn<-colnames(x); don<-factor(sub(".*Donor ([0-9]).*","\\1",cn))
trt<-factor(sub(".*, (DMEM|INFy_C|INFy_24h), .*","\\1",cn),levels=c("DMEM","INFy_24h","INFy_C"))
pas<-as.integer(sub(".*Passage ([0-9]+)","\\1",cn))
X<-as.matrix(x); X<-X[rowSums(cpm(X)>1)>=12,]
d<-DGEList(X); d<-calcNormFactors(d)
pf<-relevel(factor(ifelse(pas<=2,"early",ifelse(pas>=6,"late","mid"))),"early")
des<-model.matrix(~0+trt+pf+don); colnames(des)<-make.names(colnames(des))
v<-voom(d,des,plot=FALSE); f<-lmFit(v,des)
cm<-makeContrasts(ifng="trtINFy_C-trtDMEM",passage="pflate",levels=des)
f2<-eBayes(contrasts.fit(f,cm),trend=TRUE,robust=TRUE)
sets<-list("reprog up (full)"=G0$gene[G0$class=="reprogramming-specific up"],
           "reprog up (core)"=core$gene[core$class=="core up"],
           "reprog down (full)"=G0$gene[G0$class=="reprogramming-specific down"],
           "reprog down (core)"=core$gene[core$class=="core down"],
           "culture-shared down"=G0$gene[G0$class=="culture-shared down"])
for(cc in c("passage","ifng")){
  t<-topTable(f2,coef=cc,n=Inf); t$gene<-rownames(t)
  de<-t$gene[t$adj.P.Val<0.05 & abs(t$logFC)>1]; base<-length(de)/nrow(t)
  cat(sprintf("\n== %s : %d DE of %d (background %.1f%%)\n",cc,length(de),nrow(t),100*base))
  for(nm in names(sets)){ g<-intersect(sets[[nm]],t$gene); k<-length(intersect(g,de))
    p<-phyper(k-1,length(de),nrow(t)-length(de),length(g),lower.tail=FALSE)
    lf<-t$logFC[match(intersect(g,de),t$gene)]
    cat(sprintf("   %-22s n=%4d  %5.1f%%  enrich=%.2f  down=%4.1f%%  p=%.1e\n",
      nm,length(g),100*k/length(g),(k/length(g))/base,100*mean(lf<0),p)) }
}
