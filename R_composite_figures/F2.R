suppressPackageStartupMessages({library(ggplot2);library(ggrepel);library(patchwork)})
FIG<-"/mnt/project-files/analysis/figures"; RES<-"/mnt/project-files/analysis/results"
th<-theme_bw(base_size=8)+theme(panel.grid.minor=element_blank(),
  panel.grid.major=element_line(linewidth=.22,colour="grey93"),
  panel.border=element_rect(linewidth=.4,colour="grey25"),
  legend.key.size=unit(3,"mm"),plot.title=element_text(size=8,face="bold"),
  axis.text=element_text(size=6.5),strip.background=element_rect(fill="grey93",colour=NA),
  strip.text=element_text(size=6.5))
theme_set(th)
G<-read.csv(file.path(RES,"gene_classification.csv"),stringsAsFactors=FALSE)
PALC<-c("reprogramming-specific up"="#0072B2","reprogramming-specific down"="#56B4E9",
 "culture-shared up"="#D55E00","culture-shared down"="#E69F00",
 "culture-specific up"="#CC79A7","culture-specific down"="#F0A3C8","not DE"="grey85")
## a scatter
G$cl<-factor(G$class,levels=names(PALC))
lab<-c("HMGA2","IGF2BP1","IGF2BP3","NNAT","POU5F1","NANOG","LIN28A","DNMT3B",
       "ESRP1","CDH1","EPCAM","ZEB1","SNAI2","POSTN","DCN","LUM","NT5E","CD68")
S<-G[G$gene %in% lab,]
r<-cor(G$lfc_iPSC,G$lfc_MEM)
pa<-ggplot(G[order(G$cl=="not DE",decreasing=TRUE),],aes(lfc_MEM,lfc_iPSC,colour=cl))+
  geom_hline(yintercept=0,linewidth=.2,colour="grey70")+geom_vline(xintercept=0,linewidth=.2,colour="grey70")+
  geom_abline(slope=1,intercept=0,linetype=2,linewidth=.25,colour="grey45")+
  geom_point(size=.3,alpha=.5)+
  geom_point(data=S,size=1.2,colour="black")+
  geom_text_repel(data=S,aes(label=gene),size=1.9,fontface="italic",colour="black",
    segment.size=.18,max.overlaps=Inf,seed=5)+
  scale_colour_manual(values=PALC,name=NULL,breaks=names(PALC)[1:6])+
  guides(colour=guide_legend(override.aes=list(size=1.6,alpha=1),nrow=3))+
  theme(legend.position="bottom",legend.text=element_text(size=6),legend.spacing.y=unit(0,"mm"))+
  labs(x=expression("MEM vs MSC  "*log[2]*"FC  (culture only)"),
       y=expression("hiPSC vs MSC  "*log[2]*"FC"),
       title=sprintf("Decomposition of the apparent signature (r = %.2f)",r))
## b class counts
cn<-as.data.frame(table(G$class)); names(cn)<-c("class","n"); cn<-cn[cn$class!="not DE",]
cn$class<-factor(cn$class,levels=rev(names(PALC)[1:6]))
pb<-ggplot(cn,aes(n,class,fill=class))+geom_col(width=.72)+
  geom_text(aes(label=format(n,big.mark=",")),hjust=-.15,size=2.2)+
  scale_fill_manual(values=PALC,guide="none")+xlim(0,1800)+
  labs(x="genes",y=NULL,title="Gene classes")
## c GO
GO<-read.csv(file.path(RES,"GO_enrichment_by_class.csv"),stringsAsFactors=FALSE)
GO<-GO[GO$set %in% c("Reprogramming-specific up","Reprogramming-specific down","Culture-shared down"),]
top<-do.call(rbind,lapply(split(GO,GO$set),function(x){x<-x[order(x$padj),];head(x,6)}))
top$set<-factor(top$set,levels=c("Reprogramming-specific up","Reprogramming-specific down","Culture-shared down"),
  labels=c("reprog-specific UP","reprog-specific DOWN","culture-shared DOWN"))
top<-top[order(top$set,top$padj),]
top$lab<-paste0(substr(top$term,1,34),strrep(" ",seq_len(nrow(top))))
top$lab<-factor(top$lab,levels=rev(top$lab))
pc<-ggplot(top,aes(fold,lab,fill=-log10(padj)))+geom_col(width=.72)+
  facet_wrap(~set,ncol=3,scales="free_y")+
  scale_fill_gradientn(colours=c("#C6DBEF","#4292C6","#08306B"),name=expression(-log[10]~italic(P)[adj]))+
  theme(legend.key.width=unit(6,"mm"),legend.key.height=unit(2.5,"mm"),
    legend.title=element_text(size=6),axis.text.y=element_text(size=5.6),
    legend.position="bottom")+
  labs(x="fold enrichment",y=NULL,title="Gene Ontology biological process")
F2<-((pa|pb)+plot_layout(widths=c(1.35,1)))/pc+plot_layout(heights=c(1.15,1))
F2<-F2+plot_annotation(tag_levels="a")&
  theme(plot.tag=element_text(face="bold",size=10))
ggsave(file.path(FIG,"Figure2.png"),F2,width=180,height=180,units="mm",dpi=600)
ggsave(file.path(FIG,"Figure2.pdf"),F2,width=180,height=180,units="mm")
cat("F2 ok\n")
