suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
FIG<-"/mnt/project-files/analysis/figures"
setwd("/tmp/sc")
E<-readRDS("emb.rds")$emb; D<-readRDS("D8.rds")
D$key<-paste(D$tp,D$cell); E$key<-paste(E$tp,E$cell)
i<-match(E$key,D$key); E$reprog<-D$reprog[i]; E$culture<-D$culture[i]
E<-E[!is.na(E$reprog),]; E$x<-scale(E$x); E$y<-scale(E$y)
tp<-levels(D$tp)
PALT<-colorRampPalette(c("#35274A","#0B775E","#E1BD6D","#D55E00"))(9)
tv<-theme_void(base_size=8)+theme(legend.position="right",
  legend.key.height=unit(3.5,"mm"),legend.key.width=unit(2.2,"mm"),
  legend.title=element_text(size=6.5),legend.text=element_text(size=6),
  plot.title=element_text(face="bold",size=8))
th<-theme_bw(base_size=8)+theme(panel.grid.minor=element_blank(),
  panel.grid.major=element_line(linewidth=.22,colour="grey93"),
  panel.border=element_rect(linewidth=.4,colour="grey25"),
  legend.key.size=unit(3,"mm"),legend.title=element_blank(),
  plot.title=element_text(size=8,face="bold"),axis.text=element_text(size=6.5),
  axis.text.x=element_text(angle=45,hjust=1,size=6))
sq<-function(v) scales::squish(v,range=quantile(v,c(.02,.98)))
pa<-ggplot(E,aes(x,y,colour=tp))+geom_point(size=.3,alpha=.8)+
  scale_colour_manual(values=PALT,name="day")+tv+
  guides(colour=guide_legend(override.aes=list(size=1.8),keyheight=unit(2.8,"mm")))+
  labs(title="Reprogramming trajectory (9,000 cells)")
pb<-ggplot(E,aes(x,y,colour=sq(reprog)))+geom_point(size=.3)+
  scale_colour_gradientn(colours=c("#F7F7F7","#92C5DE","#2166AC","#053061"),name="score")+
  tv+labs(title="Reprogramming-specific programme")
pc<-ggplot(E,aes(x,y,colour=sq(culture)))+geom_point(size=.3)+
  scale_colour_gradientn(colours=c("#F7F7F7","#F4A582","#D6604D","#67001F"),name="score")+
  tv+labs(title="Culture-shared programme")
M<-aggregate(cbind(reprog,culture)~tp,D,mean); sc01<-function(v)(v-v[1])/(v[9]-v[1])
A<-data.frame(tp=rep(factor(M$tp,levels=tp),2),y=c(sc01(M$reprog),sc01(M$culture)),
  prog=rep(c("reprogramming","culture"),each=9))
pd<-ggplot(A,aes(tp,y,colour=prog,group=prog))+geom_line(linewidth=.55)+geom_point(size=1.5)+
  scale_colour_manual(values=c("reprogramming"="#0072B2","culture"="#D55E00"))+
  th+theme(legend.position="top",legend.text=element_text(size=6))+
  labs(x=NULL,y="activation (scaled 0-1)",title="Culture programme leads")
pe<-ggplot(D,aes(tp,reprog))+geom_violin(fill="#0072B2",colour=NA,alpha=.8,scale="width")+
  stat_summary(fun=median,geom="point",size=.7,colour="white")+th+
  labs(x=NULL,y="reprogramming-specific score",title="Heterogeneity peaks at day 12")
co<-data.frame(tp=factor(tp,levels=tp),r=sapply(split(D,D$tp),function(x) cor(x$reprog,x$culture,method="spearman")))
pf<-ggplot(co,aes(tp,r))+geom_col(fill="grey35",width=.7)+ylim(0,1)+th+
  labs(x=NULL,y=expression(Spearman~rho),title="Decoupling only in iPSC")
F4<-((pa|pb|pc)/(pd|pe|pf))+plot_layout(heights=c(1.15,1))+
  plot_annotation(tag_levels="a")&theme(plot.tag=element_text(face="bold",size=10))
ggsave(file.path(FIG,"Figure4.png"),F4,width=180,height=120,units="mm",dpi=600)
ggsave(file.path(FIG,"Figure4.pdf"),F4,width=180,height=120,units="mm")
cat("F4 ok\n")
