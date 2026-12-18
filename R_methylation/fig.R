suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
RES<-"/mnt/project-files/analysis/results"; FIG<-"/mnt/project-files/analysis/figures"
th<-theme_bw(base_size=8)+theme(panel.grid.minor=element_blank(),legend.position="bottom",
  legend.key.height=unit(3,"mm"),plot.title=element_text(face="bold",size=9))
K<-c("reprogramming-specific up","culture-shared up","culture-specific up")
lab<-c("Reprogramming-specific up","Culture-shared up","Culture-specific up")
pal<-c("#2E6E8E","#C8651B","#6A8A3A")
d<-read.csv(file.path(RES,"validation_GSE139085_expression.csv"),check.names=FALSE,stringsAsFactors=FALSE)
gl<-c("BM_MSC","MnSC","hADF","iPS_OSK","iPS-AOX5","hESC")
gn<-c("BM-MSC","MnSC","Fibroblast","iPSC (OSK)","iPSC (AOX5)","hESC")
d$group<-factor(gn[match(d$group,gl)],levels=gn)
L<-do.call(rbind,lapply(seq_along(K),function(i) data.frame(group=d$group,score=d[[K[i]]],cls=lab[i])))
L$cls<-factor(L$cls,levels=lab)
pa<-ggplot(L,aes(group,score,fill=cls))+geom_hline(yintercept=0,linewidth=.25,colour="grey70")+
  geom_boxplot(outlier.size=.3,linewidth=.3,position=position_dodge(.8))+
  scale_fill_manual(values=pal,name=NULL)+th+theme(axis.text.x=element_text(angle=30,hjust=1))+
  labs(title="a  GSE139085 expression: signature transfers to BM-MSC and to hESC",x=NULL,y="Class score (z)")
P<-read.csv(file.path(RES,"methylation_GSE139085_promoter.csv"),stringsAsFactors=FALSE)
E<-read.csv(file.path(RES,"methylation_GSE139085_enhancer.csv"),stringsAsFactors=FALSE)
mk<-function(x,ti){
  x<-x[x$class!="not DE" | TRUE,]
  o<-c("reprogramming-specific up","culture-specific up","culture-shared up","not DE",
       "culture-shared down","culture-specific down","reprogramming-specific down")
  x<-x[x$class %in% o,]; x$class<-factor(x$class,levels=rev(o))
  ref<-mean(x$d_iPSCvMSC[x$class=="not DE"])
  ggplot(x,aes(class,d_iPSCvMSC,fill=class))+
    geom_hline(yintercept=ref,linetype=2,linewidth=.3,colour="grey40")+
    geom_hline(yintercept=0,linewidth=.25,colour="grey70")+
    geom_boxplot(outlier.shape=NA,linewidth=.3,width=.65)+coord_flip(ylim=c(-0.3,0.45))+
    scale_fill_manual(values=rev(c("#2E6E8E","#6A8A3A","#C8651B","grey75","#D8A657","#8A6A3A","#7E4A6E")),guide="none")+
    th+labs(title=ti,x=NULL,y=expression(Delta*beta*"  (iPSC - BM-MSC)"))
}
pb<-mk(P,"b  Promoter methylation")
pc<-mk(E,"c  Enhancer methylation")
p<-(pa/(pb|pc))+plot_layout(heights=c(1,1.05))
ggsave(file.path(FIG,"Figure8.png"),p,width=180,height=140,units="mm",dpi=600)
ggsave(file.path(FIG,"Figure8.pdf"),p,width=180,height=140,units="mm")
cat("ok\n")
