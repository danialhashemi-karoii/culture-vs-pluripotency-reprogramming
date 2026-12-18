suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
FIG<-"/mnt/project-files/analysis/figures"; RES<-"/mnt/project-files/analysis/results"
th<-theme_bw(base_size=8)+theme(panel.grid.minor=element_blank(),
  panel.grid.major=element_line(linewidth=.22,colour="grey93"),
  panel.border=element_rect(linewidth=.4,colour="grey25"),
  legend.key.size=unit(3,"mm"),plot.title=element_text(size=8,face="bold"),
  axis.text=element_text(size=6.5),strip.background=element_rect(fill="grey93",colour=NA),
  strip.text=element_text(size=6.5))
theme_set(th)
PAL2<-c("culture change"="#D55E00","pluripotency"="#0072B2")
## a PROGENy
P<-as.matrix(read.csv(file.path(RES,"progeny_pathway_activity.csv"),row.names=1,check.names=FALSE))
g<-factor(c(rep("MSC",4),rep("MEM",4),rep("hPL",2),rep("hiPSC",4)),levels=c("MSC","MEM","hPL","hiPSC"))
M<-t(apply(P,2,function(v) tapply(v,g,mean)))
dc<-M[,"MEM"]-M[,"MSC"]; dr<-M[,"hiPSC"]-M[,"MEM"]; dt<-M[,"hiPSC"]-M[,"MSC"]
L<-data.frame(pathway=factor(rep(rownames(M),2),levels=rownames(M)[order(dt)]),
  val=c(dc,dr),step=rep(c("culture change","pluripotency"),each=nrow(M)))
pa<-ggplot(L,aes(val,pathway,fill=step))+geom_col(position="dodge",width=.75)+
  geom_vline(xintercept=0,linewidth=.3)+scale_fill_manual(values=PAL2,name=NULL)+
  theme(legend.position="top")+
  labs(x="change in PROGENy activity (z)",y=NULL,title="Signalling pathway activity")
## b TF
A<-read.csv(file.path(RES,"tf_activity_dorothea.csv"))
sig<-unique(A$tf[A$padj<0.1 & A$contrast %in% c("iPSC_vs_MEM","MEM_vs_MSC")])
B<-A[A$tf %in% sig & A$contrast!="iPSC_vs_MSC",]
B$step<-ifelse(B$contrast=="MEM_vs_MSC","culture change","pluripotency")
ord<-tapply(B$score[B$step=="pluripotency"],B$tf[B$step=="pluripotency"],function(v)v[1])
B$tf<-factor(B$tf,levels=names(sort(ord)))
pb<-ggplot(B,aes(score,tf,fill=step))+geom_col(position="dodge",width=.72)+
  geom_vline(xintercept=0,linewidth=.3)+scale_fill_manual(values=PAL2,guide="none")+
  labs(x="TF activity (ULM t)",y=NULL,title="Transcription factor activity")
## c Reactome
R<-read.csv(file.path(RES,"reactome_by_class.csv"))
R<-R[R$set %in% c("reprogramming-specific up","reprogramming-specific down","culture-shared down"),]
top<-do.call(rbind,lapply(split(R,R$set),function(x){x<-x[order(x$padj),];head(x,7)}))
top$set<-factor(top$set,levels=c("reprogramming-specific up","reprogramming-specific down","culture-shared down"),
  labels=c("reprog-specific UP","reprog-specific DOWN","culture-shared DOWN"))
top<-top[order(top$set,top$padj),]
top$lab<-paste0(substr(top$name,1,28),strrep(" ",seq_len(nrow(top))))
top$lab<-factor(top$lab,levels=rev(top$lab))
pc<-ggplot(top,aes(-log10(padj),lab,size=k,colour=fold))+geom_point()+
  facet_wrap(~set,ncol=3,scales="free_y")+
  scale_x_continuous(n.breaks=4)+
  scale_colour_gradientn(colours=c("#9ECAE1","#2171B5","#08306B"),name="fold")+
  scale_size_continuous(range=c(1.2,4),name="genes")+
  theme(axis.text.y=element_text(size=5.6),legend.position="right",
    legend.title=element_text(size=6.5),legend.text=element_text(size=6))+
  labs(x=expression(-log[10]~italic(P)[adj]),y=NULL,title="Reactome pathways")
F3<-((pa|pb)+plot_layout(widths=c(1,1)))/pc+plot_layout(heights=c(1,1))+
  plot_annotation(tag_levels="a")&theme(plot.tag=element_text(face="bold",size=10))
ggsave(file.path(FIG,"Figure3.png"),F3,width=180,height=150,units="mm",dpi=600)
ggsave(file.path(FIG,"Figure3.pdf"),F3,width=180,height=150,units="mm")
cat("F3 ok\n")
