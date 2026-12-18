suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
FIG<-"/mnt/project-files/analysis/figures"
E<-readRDS("emb.rds")$emb
D<-readRDS("D8.rds")
D$key<-paste(D$tp,D$cell); E$key<-paste(E$tp,E$cell)
i<-match(E$key,D$key); cat("matched:",sum(!is.na(i)),"/",nrow(E),"\n")
E$reprog<-D$reprog[i]; E$culture<-D$culture[i]; E$ndet<-D$ndet[i]
E<-E[!is.na(E$reprog),]
# normalise layout
E$x<-scale(E$x); E$y<-scale(E$y)
th<-theme_void(base_size=8)+theme(legend.position="right",
  legend.key.height=unit(4,"mm"),legend.key.width=unit(2.5,"mm"),
  legend.title=element_text(size=7),legend.text=element_text(size=6),
  plot.title=element_text(face="bold",size=8,hjust=0))
PALT<-colorRampPalette(c("#35274A","#0B775E","#E1BD6D","#D55E00"))(9)
p1<-ggplot(E,aes(x,y,colour=tp))+geom_point(size=.35,alpha=.8)+
  scale_colour_manual(values=PALT,name="day")+th+
  guides(colour=guide_legend(override.aes=list(size=2)))+
  labs(title="a  Reprogramming time course")
sq<-function(v) scales::squish(v, range=quantile(v,c(.02,.98)))
p2<-ggplot(E,aes(x,y,colour=sq(reprog)))+geom_point(size=.35)+
  scale_colour_gradientn(colours=c("#F7F7F7","#92C5DE","#2166AC","#053061"),name="score")+
  th+labs(title="b  Reprogramming-specific programme")
p3<-ggplot(E,aes(x,y,colour=sq(culture)))+geom_point(size=.35)+
  scale_colour_gradientn(colours=c("#F7F7F7","#F4A582","#D6604D","#67001F"),name="score")+
  th+labs(title="c  Culture-shared programme")
p4<-ggplot(E,aes(x,y,colour=sq(reprog-culture)))+geom_point(size=.35)+
  scale_colour_gradient2(low="#D55E00",mid="grey92",high="#0072B2",name="difference")+
  th+labs(title="d  Reprogramming minus culture")
P<-(p1|p2)/(p3|p4)
ggsave(file.path(FIG,"R12_sc_embedding.png"),P,width=180,height=130,units="mm",dpi=600)
ggsave(file.path(FIG,"R12_sc_embedding.pdf"),P,width=180,height=130,units="mm")
cat("ok\n")
