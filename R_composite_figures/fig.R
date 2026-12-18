suppressPackageStartupMessages({library(ggplot2)})
FIG<-"/mnt/project-files/analysis/figures"
D<-readRDS("D8.rds"); tp<-levels(D$tp)
PAL<-c("reprogramming-specific"="#0072B2","culture-shared"="#D55E00")
th<-theme_bw(base_size=8)+theme(panel.grid.minor=element_blank(),
  legend.position="top",legend.title=element_blank(),legend.key.size=unit(3,"mm"),
  strip.background=element_rect(fill="grey92",colour=NA),plot.title=element_text(face="bold",size=8))
M<-aggregate(cbind(reprog,culture)~tp,D,mean)
se<-aggregate(cbind(reprog,culture)~tp,D,function(v) sd(v)/sqrt(length(v)))
sc01<-function(v) (v-v[1])/(v[9]-v[1])
A<-data.frame(tp=rep(factor(M$tp,levels=tp),2),
   y=c(sc01(M$reprog),sc01(M$culture)),
   prog=rep(c("reprogramming-specific","culture-shared"),each=9))
pA<-ggplot(A,aes(tp,y,colour=prog,group=prog))+geom_line(linewidth=.6)+geom_point(size=1.6)+
  scale_colour_manual(values=PAL)+th+labs(x=NULL,y="programme activation (scaled 0-1)",
  title="a  Culture-shared programme activates ahead of the pluripotency programme")
pB<-ggplot(D,aes(tp,reprog))+geom_violin(fill="#0072B2",colour=NA,alpha=.75,scale="width")+
  stat_summary(fun=median,geom="point",size=.8,colour="white")+th+
  labs(x=NULL,y="reprogramming-specific score",title="b  Heterogeneity peaks at day 12")
co<-data.frame(tp=factor(tp,levels=tp),
   r=sapply(split(D,D$tp),function(x) cor(x$reprog,x$culture,method="spearman")))
pC<-ggplot(co,aes(tp,r))+geom_col(fill="grey35",width=.7)+ylim(0,1)+th+
  labs(x=NULL,y=expression(Spearman~rho),title="c  The two programmes decouple only in established iPSC")
S<-D[D$tp %in% c("D0","D12","iPSC"),]; S$tp<-droplevels(S$tp)
pD<-ggplot(S,aes(culture,reprog))+geom_point(size=.2,alpha=.12,colour="#333333")+
  facet_wrap(~tp,nrow=1)+th+labs(x="culture-shared score",y="reprogramming-specific score",
  title="d  Bifurcation at day 12")
g<-function(p,f,w,h) {ggsave(file.path(FIG,paste0(f,".png")),p,width=w,height=h,units="mm",dpi=600)
  ggsave(file.path(FIG,paste0(f,".pdf")),p,width=w,height=h,units="mm")}
g(pA,"R8a_sc_trajectory",180,70); g(pB,"R8b_sc_violin",180,65)
g(pC,"R8c_sc_decoupling",180,60); g(pD,"R8d_sc_bifurcation",180,70)
cat("ok\n")
