RES<-"/mnt/project-files/analysis/results"
cls<-read.csv(file.path(RES,"gene_classification.csv"),stringsAsFactors=FALSE)
pr<-read.csv(file.path(RES,"proliferation_GSE60608_ProlifvG0.csv"),stringsAsFactors=FALSE)
r24<-read.csv(file.path(RES,"proliferation_GSE60608_R24vG0.csv"),stringsAsFactors=FALSE)
prde<-pr$gene[pr$adj.P.Val<0.05 & abs(pr$logFC)>1]
r2de<-r24$gene[r24$adj.P.Val<0.05 & abs(r24$logFC)>1]
pro<-union(prde,r2de)
cat("proliferation-responsive genes:",length(pro),"\n")
cls$pro<-cls$gene %in% pro
cls$core<-cls$class %in% c("reprogramming-specific up","reprogramming-specific down") & !cls$pro
tb<-table(cls$class,cls$pro); print(tb)
core_up<-cls$gene[cls$class=="reprogramming-specific up" & !cls$pro]
core_dn<-cls$gene[cls$class=="reprogramming-specific down" & !cls$pro]
cat("core up",length(core_up)," core down",length(core_dn),"\n")
write.csv(data.frame(gene=c(core_up,core_dn),
  class=rep(c("core up","core down"),c(length(core_up),length(core_dn)))),
  file.path(RES,"proliferation_independent_core.csv"),row.names=FALSE)
# ---- re-test core in GSE310818 trajectory
d<-read.csv(file.path(RES,"validation_GSE310818_scores.csv"),check.names=FALSE,stringsAsFactors=FALSE)
x<-read.csv(gzfile("/tmp/g3/dl/GSE310818_HC_BJ_Patient_iPSC_genes_counts_TPM.csv.gz"),check.names=FALSE,stringsAsFactors=FALSE)
names(x)[1]<-"gene"; x$gene<-sub("^\xef\xbb\xbf","",x$gene)
sm<-setdiff(names(x),c("gene","Length","Avg")); m<-as.matrix(x[,sm]); rownames(m)<-x$gene
m<-m[!duplicated(rownames(m)),,drop=FALSE]; m<-log2(m+1)
m<-m[rowMeans(m>0.5)>=0.3,]; z<-t(scale(t(m))); z<-z[complete.cases(z),]
sc<-function(g){g<-intersect(g,rownames(z)); colMeans(z[g,,drop=FALSE])}
st<-sub("^(BJ|P)_","",sub("_[0-9]+$","",colnames(z))); st<-factor(st,levels=c("FB","D6","D16","D24","iPSC"))
cat("\n-- GSE310818, core vs full --\n")
for(nm in c("full up","core up")){
  g<-if(nm=="full up") cls$gene[cls$class=="reprogramming-specific up"] else core_up
  v<-sc(g); cat(sprintf("%-10s n=%4d  %s   rho=%+.3f\n",nm,length(intersect(g,rownames(z))),
    paste(sprintf("%6.2f",tapply(v,st,mean)),collapse=" "),cor(v,as.integer(st),method="spearman")))
}
# ---- re-test core in GSE194298 culture swap
cv<-read.csv(file.path(RES,"culture_validation_GSE194298.csv"),stringsAsFactors=FALSE)
print(head(names(cv)))
