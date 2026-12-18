suppressPackageStartupMessages({library(limma);library(edgeR)})
RES<-"/mnt/project-files/analysis/results"
G0<-read.csv(file.path(RES,"gene_classification.csv"),stringsAsFactors=FALSE)
cls<-c("reprogramming-specific up","reprogramming-specific down","culture-shared up",
       "culture-shared down","culture-specific up","culture-specific down","not DE")
enrich<-function(t,cohort,label){
  G<-G0[G0$gene %in% t$gene,]
  de<-t$gene[t$adj.P.Val<0.05 & abs(t$logFC)>1]; base<-length(de)/nrow(t)
  cat(sprintf("\n[%s | %s] %d DE of %d (background %.1f%%)\n",cohort,label,length(de),nrow(t),100*base))
  do.call(rbind,lapply(cls,function(cl){ g<-G$gene[G$class==cl]; k<-length(intersect(g,de))
    p<-phyper(k-1,length(de),nrow(t)-length(de),length(g),lower.tail=FALSE)
    cat(sprintf("   %-28s %5.1f%%  enrich=%.2f  p=%.1e\n",cl,100*k/length(g),(k/length(g))/base,p))
    data.frame(cohort=cohort,label=label,class=cl,k=k,n=length(g),frac=k/length(g),
               enrich=(k/length(g))/base,base=base,p=p)}))
}
OUT<-list()
## ---- GSE291956: AD-MSC, IFNg and serial passage
x<-read.delim(gzfile("dl/GSE291956_count_matrix.tsv.gz"),row.names=1,check.names=FALSE)
cn<-colnames(x); don<-factor(sub(".*Donor ([0-9]).*","\\1",cn))
trt<-factor(sub(".*, (DMEM|INFy_C|INFy_24h), .*","\\1",cn),levels=c("DMEM","INFy_24h","INFy_C"))
pas<-as.integer(sub(".*Passage ([0-9]+)","\\1",cn))
cat("GSE291956:",nrow(x),"genes;",ncol(x),"samples; table:\n"); print(table(trt,pas))
X<-as.matrix(x); keep<-rowSums(cpm(X)>1)>=12; X<-X[keep,]
d<-DGEList(X); d<-calcNormFactors(d); pf<-factor(ifelse(pas<=2,"early",ifelse(pas>=6,"late","mid")))
pf<-relevel(pf,"early"); des<-model.matrix(~0+trt+pf+don); colnames(des)<-make.names(colnames(des))
cat(paste(colnames(des),collapse=" | "),"\n")
v<-voom(d,des,plot=FALSE); f<-lmFit(v,des)
cm<-makeContrasts(ifng="trtINFy_C-trtDMEM", passage="pflate", levels=des)
f2<-eBayes(contrasts.fit(f,cm),trend=TRUE,robust=TRUE)
for(k in c(ifng="chronic IFN-gamma",passage="passage 6-7 vs 0-2")){
  cc<-names(which(c(ifng="chronic IFN-gamma",passage="passage 6-7 vs 0-2")==k))
  t<-topTable(f2,coef=cc,n=Inf); t$gene<-rownames(t)
  OUT[[paste0("291956_",cc)]]<-enrich(t,"GSE291956 (adipose MSC)",k) }
saveRDS(OUT,"out1.rds")

## direction check for the passage contrast
t<-topTable(f2,coef="passage",n=Inf); t$gene<-rownames(t)
m<-merge(G0,t[,c("gene","logFC","adj.P.Val")],by="gene")
cat("\nmean logFC (late vs early passage) by class:\n")
print(round(tapply(m$logFC,m$class,mean),3))
cat("\nof the reprogramming-specific up genes that are DE with passage, %% going DOWN: ",
  round(100*mean(m$logFC[m$class=="reprogramming-specific up" & m$adj.P.Val<0.05 & abs(m$logFC)>1]<0),1),"%\n",sep="")

## ---- GSE341711: skin MSC, 5% HPL vs 2% HPL + autoserum, 6 donors
y<-read.delim(gzfile("dl/GSE341711_all.TPM_anno.xls.gz"),check.names=FALSE)
cc<-grep("_count_count$",colnames(y),value=TRUE)
Y<-as.matrix(y[,cc]); sy<-y$GeneSymbol; ok<-!is.na(sy)&sy!=""&sy!="-"
Y<-rowsum(Y[ok,],sy[ok]); cat('GSE341711 genes with symbols:',nrow(Y),'\n')
sn<-sub("_count_count$","",cc)
sel<-grepl("^SMSC",sn)
Y<-Y[,sel]; sn<-sn[sel]
cond<-ifelse(grepl("auto",sn),"auto","hpl"); dn<-factor(sub(".*-","",sn))
cat("\nGSE341711 SMSC samples:\n"); print(table(cond,dn))
keep<-rowSums(cpm(Y)>1)>=6; Y<-Y[keep,]
d2<-DGEList(Y); d2<-calcNormFactors(d2)
des2<-model.matrix(~0+factor(cond)+dn); colnames(des2)<-make.names(colnames(des2))
v2<-voom(d2,des2,plot=FALSE); f3<-eBayes(contrasts.fit(lmFit(v2,des2),
  makeContrasts(auto="factor.cond.auto-factor.cond.hpl",levels=des2)),trend=TRUE,robust=TRUE)
t2<-topTable(f3,coef="auto",n=Inf); t2$gene<-rownames(t2)
OUT[["341711_auto"]]<-enrich(t2,"GSE341711 (skin MSC)","autoserum vs platelet lysate")
saveRDS(OUT,"out1.rds")
