suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
RES<-"/mnt/project-files/analysis/results"; FIG<-"/mnt/project-files/analysis/figures"
d<-read.csv(file.path(RES,"validation_GSE310818_scores.csv"),check.names=FALSE,stringsAsFactors=FALSE)
d$stage<-factor(d$stage,levels=c("FB","D6","D16","D24","iPSC"))
K<-c("reprogramming-specific up","culture-shared up","culture-specific up")
lab<-c("Reprogramming-\nspecific up","Culture-\nshared up","Culture-\nspecific up")
L<-do.call(rbind,lapply(seq_along(K),function(i) data.frame(stage=d$stage,donor=d$donor,score=d[[K[i]]],cls=lab[i])))
L$cls<-factor(L$cls,levels=lab)
pal<-c("#2E6E8E","#C8651B","#6A8A3A")
ag<-aggregate(score~stage+donor+cls,L,function(v) c(m=mean(v),se=sd(v)/sqrt(length(v))))
ag<-data.frame(ag[,1:3],m=ag$score[,1],se=ag$score[,2])
th<-theme_bw(base_size=8)+theme(panel.grid.minor=element_blank(),legend.position="bottom",
  legend.key.height=unit(3,"mm"),strip.background=element_rect(fill="grey94",colour=NA),
  plot.title=element_text(face="bold",size=9))
pa<-ggplot(ag,aes(stage,m,colour=cls,group=cls))+
  geom_hline(yintercept=0,linewidth=.25,colour="grey70")+
  geom_errorbar(aes(ymin=m-se,ymax=m+se),width=.15,linewidth=.4)+
  geom_line(linewidth=.6)+geom_point(size=1.6)+
  facet_wrap(~donor)+scale_colour_manual(values=pal,name=NULL)+th+
  labs(title="a  GSE310818: two donors, 3 replicates per stage",x=NULL,y="Class score (z)")
ld<-do.call(rbind,lapply(c("BJ","Patient"),function(dn){
  s<-d[d$donor==dn,]
  r<-tapply(s[["reprogramming-specific up"]],s$stage,mean); c2<-tapply(s[["culture-shared up"]],s$stage,mean)
  data.frame(donor=dn,stage=factor(levels(d$stage),levels=levels(d$stage)),
             lead=((c2-c2[1])/(c2[5]-c2[1]))-((r-r[1])/(r[5]-r[1])))}))
pb<-ggplot(ld,aes(stage,lead,colour=donor,group=donor))+
  geom_hline(yintercept=0,linewidth=.25,colour="grey70")+
  geom_line(linewidth=.6)+geom_point(size=1.6)+
  scale_colour_manual(values=c("#444444","#B03030"),name=NULL)+th+
  labs(title="b  Culture-shared programme leads",x=NULL,y="Lead (fraction of course)")
old<-read.csv(file.path(RES,"validation_GSE242158_scores.csv"),check.names=FALSE,stringsAsFactors=FALSE)
gl<-c("Somatic","Day1","Day6","EarlyPassage","Pluripotent")
old$group<-factor(old$group,levels=gl)
K2<-c("Reprogramming-specific up","Culture-shared up")
O<-do.call(rbind,lapply(seq_along(K2),function(i)
  data.frame(group=old$group,score=old[[K2[i]]],cls=lab[i],stringsAsFactors=FALSE)))
O<-O[!is.na(O$group),]; O$cls<-factor(O$cls,levels=lab)
pc<-ggplot(O,aes(group,score,fill=cls))+
  geom_hline(yintercept=0,linewidth=.25,colour="grey70")+
  geom_boxplot(outlier.size=.3,linewidth=.3,position=position_dodge(.8))+
  scale_fill_manual(values=pal,name=NULL,drop=FALSE)+th+guides(fill="none")+
  theme(axis.text.x=element_text(angle=30,hjust=1))+
  labs(title="c  GSE242158 (47 samples)",x=NULL,y="Class score (z)")
p<-(pa/(pb|pc))+plot_layout(heights=c(1,1),guides="collect")&theme(legend.position="bottom")
ggsave(file.path(FIG,"Figure6.png"),p,width=180,height=145,units="mm",dpi=600)
ggsave(file.path(FIG,"Figure6.pdf"),p,width=180,height=145,units="mm")
cat("ok\n")
