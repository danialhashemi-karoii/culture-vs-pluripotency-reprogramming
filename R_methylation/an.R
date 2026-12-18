suppressPackageStartupMessages({library(ggplot2)})
RES<-"/mnt/project-files/analysis/results"; FIG<-"/mnt/project-files/analysis/figures"
f<-list.files(".",pattern="^out_.*tsv$")
nm<-sub("^out_GSM[0-9]+_","",sub("\\.tsv$","",f))
L<-lapply(f,function(x) read.table(x,col.names=c("gene","beta","n")))
g<-Reduce(intersect,lapply(L,function(x) x$gene))
M<-sapply(L,function(x) x$beta[match(g,x$gene)]); rownames(M)<-g; colnames(M)<-nm
cat("genes with promoter coverage in all samples:",nrow(M),"\n"); print(round(colMeans(M),1))
som<-c("BJ_FIBROBL","HFF_FIBROBL","IMR90_FIBROBL","HPD00")
plu<-c("HPD08","H9_NK2")
d<-rowMeans(M[,plu,drop=FALSE])-rowMeans(M[,som,drop=FALSE])
G<-read.csv(file.path(RES,"gene_classification.csv"),stringsAsFactors=FALSE)
G<-G[G$gene %in% rownames(M),]
cls<-c("reprogramming-specific up","reprogramming-specific down","culture-shared up",
       "culture-shared down","culture-specific up","culture-specific down","not DE")
cat("\npromoter methylation change (pluripotent - somatic), percentage points:\n")
R<-do.call(rbind,lapply(cls,function(cl){ i<-G$gene[G$class==cl]
  v<-d[i]; v<-v[!is.na(v)]
  b<-d[G$gene[G$class=="not DE"]]; b<-b[!is.na(b)]
  p<-if(cl=="not DE") NA else wilcox.test(v,b)$p.value
  cat(sprintf("  %-28s n=%5d  mean=%+6.2f  median=%+6.2f  p(vs not DE)=%s\n",cl,length(v),mean(v),median(v),
    if(is.na(p)) "-" else sprintf("%.2e",p)))
  data.frame(class=cl,n=length(v),mean=mean(v),median=median(v),p=p)}))
write.csv(R,file.path(RES,"methylation_GSE110377_by_class.csv"),row.names=FALSE)
D<-data.frame(gene=names(d),delta=as.numeric(d))
D$class<-G$class[match(D$gene,G$gene)]; D<-D[!is.na(D$class),]
D$class<-factor(D$class,levels=rev(cls))
PALC<-c("reprogramming-specific up"="#0072B2","reprogramming-specific down"="#56B4E9",
 "culture-shared up"="#D55E00","culture-shared down"="#E69F00",
 "culture-specific up"="#CC79A7","culture-specific down"="#F0A3C8","not DE"="grey75")
p<-ggplot(D,aes(delta,class,fill=class))+geom_boxplot(outlier.size=.15,linewidth=.25,width=.65)+
  geom_vline(xintercept=0,linewidth=.3,colour="grey30")+
  scale_fill_manual(values=PALC,guide="none")+coord_cartesian(xlim=c(-60,60))+
  theme_bw(base_size=8)+theme(panel.grid.minor=element_blank(),
    panel.grid.major=element_line(linewidth=.22,colour="grey93"),
    panel.border=element_rect(linewidth=.4,colour="grey25"),
    axis.text=element_text(size=6.5),plot.title=element_text(size=8,face="bold"))+
  labs(x="change in promoter methylation, pluripotent - somatic (percentage points)",y=NULL,
   title="Promoter DNA methylation (GSE110377 RRBS)")
ggsave(file.path(FIG,"Figure8.png"),p,width=150,height=70,units="mm",dpi=600)
ggsave(file.path(FIG,"Figure8.pdf"),p,width=150,height=70,units="mm")
# does methylation change track expression change?
m<-merge(D,G[,c("gene","lfc_iPSC","class")],by=c("gene","class"))
cat(sprintf("\ncorrelation of promoter methylation change with hiPSC-vs-MSC log2FC: rho=%.3f (n=%d)\n",
  cor(m$delta,m$lfc_iPSC,method="spearman"),nrow(m)))
for(cl in cls[1:4]) { z<-m[m$class==cl,]; cat(sprintf("  %-28s rho=%+.3f\n",cl,cor(z$delta,z$lfc_iPSC,method="spearman"))) }
