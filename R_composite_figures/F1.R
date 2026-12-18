suppressPackageStartupMessages({library(Biobase);library(ggplot2);library(ggrepel);library(patchwork)})
FIG<-"/mnt/project-files/analysis/figures"; RES<-"/mnt/project-files/analysis/results"
source("/tmp/run/design.R")
e<-readRDS("/tmp/run/results/expr_symbol.rds")
d<-design; rownames(d)<-d$sample; d<-d[colnames(e),]
d$group<-factor(d$group,levels=c("MSC","MEM","hPL","hiPSC"))
PAL<-c(MSC="#0072B2",MEM="#009E73",hPL="#E69F00",hiPSC="#D55E00")
th<-theme_bw(base_size=8)+theme(panel.grid.minor=element_blank(),
  panel.grid.major=element_line(linewidth=.22,colour="grey93"),
  panel.border=element_rect(linewidth=.4,colour="grey25"),
  legend.key.size=unit(3,"mm"),legend.title=element_blank(),
  plot.tag=element_text(face="bold",size=10),
  plot.title=element_text(size=8,face="bold"),axis.text=element_text(size=6.5))
theme_set(th)
## a PCA
v<-apply(e,1,var); sel<-head(order(v,decreasing=TRUE),2000)
pc<-prcomp(t(e[sel,])); pv<-round(100*pc$sdev^2/sum(pc$sdev^2),1)
pd<-data.frame(pc$x[,1:2],d)
pa<-ggplot(pd,aes(PC1,PC2,colour=group))+geom_point(size=2.2)+
  geom_text_repel(aes(label=sample),size=1.8,segment.size=.2,show.legend=FALSE,max.overlaps=20)+
  scale_colour_manual(values=PAL)+labs(x=paste0("PC1 (",pv[1],"%)"),y=paste0("PC2 (",pv[2],"%)"),
  title="Principal component analysis")
## b correlation heatmap as ggplot
cm<-cor(e[sel,],method="spearman")
hc<-hclust(as.dist(1-cm)); o<-hc$order
L<-expand.grid(x=colnames(cm)[o],y=colnames(cm)[o])
L$r<-as.vector(cm[o,o])
L$x<-factor(L$x,levels=colnames(cm)[o]); L$y<-factor(L$y,levels=rev(colnames(cm)[o]))
pb<-ggplot(L,aes(x,y,fill=r))+geom_tile()+
  scale_fill_gradientn(colours=c("#F7FBFF","#9ECAE1","#2171B5","#08306B"),name="rho")+
  theme(axis.text.x=element_text(angle=90,hjust=1,vjust=.5,size=5.5),
    axis.text.y=element_text(size=5.5),panel.grid=element_blank(),
    legend.key.width=unit(2.5,"mm"),legend.key.height=unit(3.5,"mm"),
    legend.title=element_text(size=6.5))+labs(x=NULL,y=NULL,title="Sample correlation")
## c pluripotency score
plu<-intersect(c("POU5F1","NANOG","SOX2","LIN28A","DNMT3B","ZFP42","L1TD1","TDGF1","SALL4"),rownames(e))
z<-t(scale(t(e[plu,]))); ps<-data.frame(score=colMeans(z),d)
pc3<-ggplot(ps,aes(group,score,colour=group))+
  geom_hline(yintercept=0,linewidth=.25,colour="grey70")+
  stat_summary(fun=mean,geom="crossbar",width=.55,linewidth=.3,colour="grey35")+
  geom_point(size=1.9,position=position_jitter(width=.12,seed=1))+
  scale_colour_manual(values=PAL,guide="none")+
  labs(x=NULL,y="pluripotency score (mean z)",title="Pluripotency score")
## d markers
mk<-c("POU5F1","NANOG","LIN28A","DNMT3B","IGF2BP1","IGF2BP3","NNAT","HMGA2")
M<-do.call(rbind,lapply(mk,function(g) data.frame(gene=g,expr=as.numeric(e[g,]),d)))
M$gene<-factor(M$gene,levels=mk)
pd4<-ggplot(M,aes(group,expr,colour=group))+geom_point(size=1.1,position=position_jitter(width=.14,seed=2))+
  stat_summary(fun=mean,geom="crossbar",width=.6,linewidth=.25,colour="grey35")+
  facet_wrap(~gene,nrow=2,scales="free_y")+scale_colour_manual(values=PAL,guide="none")+
  theme(strip.background=element_rect(fill="grey93",colour=NA),strip.text=element_text(size=6.5,face="italic"),
    axis.text.x=element_text(angle=45,hjust=1,size=6))+
  labs(x=NULL,y=expression(log[2]~RMA~expression),title="Marker genes")
F1<-((pa|pb)/(pc3|pd4))+plot_layout(heights=c(1,1.05))+
  plot_annotation(tag_levels="a")&theme(plot.tag=element_text(face="bold",size=10))
ggsave(file.path(FIG,"Figure1.png"),F1,width=180,height=165,units="mm",dpi=600)
ggsave(file.path(FIG,"Figure1.pdf"),F1,width=180,height=165,units="mm")
cat("F1 ok\n")
