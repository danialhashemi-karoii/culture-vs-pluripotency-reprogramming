suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
FIG<-"/mnt/project-files/analysis/figures"
th<-theme_bw(base_size=8)+theme(panel.grid.minor=element_blank(),legend.position="bottom",
  legend.key.height=unit(3,"mm"),plot.title=element_text(face="bold",size=9))
# panel a: GSE60608 class enrichment (prolif vs G0)
a<-data.frame(class=c("reprogramming-specific up","reprogramming-specific down","culture-shared up",
  "culture-shared down","culture-specific up","culture-specific down"),
  enrich=c(1.31,1.46,1.89,2.65,1.86,2.24),p=c(1.9e-05,1.2e-07,1.1e-05,6.2e-26,1.1e-04,1.4e-05))
a$star<-ifelse(a$p<1e-10,"***",ifelse(a$p<1e-4,"**",ifelse(a$p<.05,"*","")))
a$class<-factor(a$class,levels=rev(a$class))
pa<-ggplot(a,aes(class,enrich,fill=grepl("^reprogramming",class)))+
  geom_hline(yintercept=1,linetype=2,linewidth=.3,colour="grey40")+
  geom_col(width=.65)+geom_text(aes(label=star),hjust=-.25,size=2.6)+coord_flip()+
  scale_fill_manual(values=c("grey70","#2E6E8E"),guide="none")+
  scale_y_continuous(expand=expansion(mult=c(0,.14)))+th+
  labs(title="a  GSE60608: proliferating vs quiescent hMSC",x=NULL,y="Enrichment over background (11.8%)")
# panel b: full vs core across proliferation contrasts
b<-data.frame(
 cohort=rep(c("Fibroblast prolif.\nvs contact-inhibited","AD-MSC passage 6-7\nvs 0-2"),each=2),
 set=rep(c("Full class","Proliferation-independent core"),2),
 enrich=c(1.77,1.09,2.08,1.57),
 p=c(1.9e-28,0.14,3.3e-42,5.4e-10))
b$star<-ifelse(b$p>=.05,"n.s.",ifelse(b$p<1e-10,"***",ifelse(b$p<1e-4,"**","*")))
b$cohort<-factor(b$cohort,levels=unique(b$cohort))
b$set<-factor(b$set,levels=c("Full class","Proliferation-independent core"))
pb<-ggplot(b,aes(cohort,enrich,fill=set))+
  geom_hline(yintercept=1,linetype=2,linewidth=.3,colour="grey40")+
  geom_col(position=position_dodge(.72),width=.66)+
  geom_text(aes(label=star),position=position_dodge(.72),vjust=-.35,size=2.4)+
  scale_fill_manual(values=c("#9FB8C8","#2E6E8E"),name=NULL)+
  scale_y_continuous(expand=expansion(mult=c(0,.16)))+th+
  labs(title="b  Core in independent cohorts",x=NULL,
       y="Enrichment of the\nreprogramming-specific up class")
# panel c: trajectory full vs core
cdat<-data.frame(stage=factor(rep(c("FB","D6","D16","D24","iPSC"),2),levels=c("FB","D6","D16","D24","iPSC")),
  set=rep(c("Full class","Proliferation-independent core"),each=5),
  score=c(-1.09,-0.12,-0.19,0.30,1.09,-1.06,-0.20,-0.18,0.33,1.10))
pc<-ggplot(cdat,aes(stage,score,colour=set,group=set))+
  geom_hline(yintercept=0,linewidth=.25,colour="grey70")+
  geom_line(linewidth=.6)+geom_point(size=1.6)+
  scale_colour_manual(values=c("#9FB8C8","#2E6E8E"),name=NULL)+th+
  labs(title="c  Trajectory is unchanged (GSE310818)",x=NULL,y="Class score (z)")
p<-pa/(pb|pc)+plot_layout(heights=c(.8,1))
ggsave(file.path(FIG,"Figure9.png"),p,width=180,height=125,units="mm",dpi=600)
ggsave(file.path(FIG,"Figure9.pdf"),p,width=180,height=125,units="mm")
cat("ok\n")
