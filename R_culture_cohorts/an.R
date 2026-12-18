RES<-"/mnt/project-files/analysis/results"
cls<-read.csv(file.path(RES,"gene_classification.csv"),stringsAsFactors=FALSE)
names(cls)[1]<-"gene"
x<-read.csv(gzfile("/tmp/g3/dl/GSE310818_HC_BJ_Patient_iPSC_genes_counts_TPM.csv.gz"),check.names=FALSE,stringsAsFactors=FALSE)
names(x)[1]<-"gene"
x$gene<-sub("^\xef\xbb\xbf","",x$gene)
sm<-setdiff(names(x),c("gene","Length","Avg"))
m<-as.matrix(x[,sm]); rownames(m)<-x$gene
m<-m[!duplicated(rownames(m)),,drop=FALSE]
m<-log2(m+1)
keep<-rowMeans(m>0.5)>=0.3; m<-m[keep,]
cat("genes",nrow(m),"samples",ncol(m),"\n")
z<-t(scale(t(m)))
z<-z[complete.cases(z),]
cl<-split(cls$gene,cls$class)
sc<-sapply(names(cl),function(k){ g<-intersect(cl[[k]],rownames(z)); if(length(g)<20) return(rep(NA,ncol(z))); colMeans(z[g,,drop=FALSE])})
ov<-sapply(names(cl),function(k) length(intersect(cl[[k]],rownames(z))))
print(ov)
d<-data.frame(sample=colnames(z),sc,check.names=FALSE)
d$donor<-ifelse(grepl("^BJ_",d$sample),"BJ","Patient")
d$stage<-sub("^(BJ|P)_","",sub("_[0-9]+$","",d$sample))
d$stage<-factor(d$stage,levels=c("FB","D6","D16","D24","iPSC"))
write.csv(d,file.path(RES,"validation_GSE310818_scores.csv"),row.names=FALSE)
for(k in c("reprogramming-specific up","culture-shared up","culture-specific up")){
  if(!k %in% names(d)) next
  cat("\n==",k,"\n"); print(round(tapply(d[[k]],list(d$stage,d$donor),mean),3))
}
