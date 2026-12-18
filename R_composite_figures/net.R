suppressPackageStartupMessages({library(igraph);library(ggplot2);library(ggrepel)})
FIG<-"/mnt/project-files/analysis/figures"; RES<-"/mnt/project-files/analysis/results"
tp<-c("D0","D2","D4","D6","D8","D10","D12","D14","iPSC")
M<-do.call(cbind,lapply(tp,function(d) as.matrix(read.table(file.path("out",paste0(d,".net"))))))
gi<-read.table("out/net_genes.tsv",col.names=c("gene","dir"))
rownames(M)<-gi$gene; cat("matrix",dim(M),"\n")
keep<-rowMeans(M>0)>0.02; M<-M[keep,]; gi<-gi[keep,]
cat("genes kept:",nrow(M),"\n")
C<-cor(t(M))
diag(C)<-0
thr<-0.25
A<-C; A[abs(A)<thr]<-0
g<-graph_from_adjacency_matrix(A,mode="undirected",weighted=TRUE)
g<-delete_vertices(g, degree(g)==0)
cat("network:",vcount(g),"nodes",ecount(g),"edges\n")
deg<-degree(g); kme<-strength(g,weights=abs(E(g)$weight))
hub<-sort(kme,decreasing=TRUE)
cat("\nTop 15 hub genes by weighted degree:\n")
for(i in 1:15) cat(sprintf("  %-10s degree=%3d  strength=%.1f  dir=%s\n",names(hub)[i],deg[names(hub)[i]],hub[i],gi$dir[match(names(hub)[i],gi$gene)]))
cl<-cluster_louvain(g, weights=abs(E(g)$weight))
cat("\nmodules:",length(sizes(cl)),"  sizes:",paste(sizes(cl),collapse=", "),"\n")
for(m in seq_along(sizes(cl))) if(sizes(cl)[m]>=8){
  mem<-names(membership(cl))[membership(cl)==m]
  d<-table(gi$dir[match(mem,gi$gene)])
  cat(sprintf("  module %d (n=%d, %s): %s\n",m,length(mem),paste(names(d),d,collapse="/"),
      paste(head(names(sort(kme[mem],decreasing=TRUE)),8),collapse=", ")))
}
set.seed(3); lay<-layout_with_fr(g, weights=abs(E(g)$weight))
V(g)$dir<-gi$dir[match(names(V(g)),gi$gene)]
nd<-data.frame(gene=names(V(g)),x=lay[,1],y=lay[,2],deg=deg,str=kme,dir=V(g)$dir,
               mod=as.integer(membership(cl)))
el<-as_edgelist(g); ed<-data.frame(x=nd$x[match(el[,1],nd$gene)],y=nd$y[match(el[,1],nd$gene)],
  xend=nd$x[match(el[,2],nd$gene)],yend=nd$y[match(el[,2],nd$gene)],w=E(g)$weight)
lb<-nd[nd$gene %in% names(hub)[1:22],]
p<-ggplot()+
  geom_segment(data=ed,aes(x,y,xend=xend,yend=yend,alpha=abs(w)),colour="grey55",linewidth=.18)+
  geom_point(data=nd,aes(x,y,size=str,fill=dir),shape=21,colour="white",stroke=.25)+
  geom_text_repel(data=lb,aes(x,y,label=gene),size=2.2,fontface="italic",
     max.overlaps=40,min.segment.length=0,segment.size=.18,segment.colour="grey40",
     box.padding=.25,point.padding=.15,seed=11)+
  scale_fill_manual(values=c(up="#0072B2",down="#D55E00"),name="direction")+
  scale_size_continuous(range=c(1,6),name="connectivity")+
  scale_alpha_continuous(range=c(.1,.5),guide="none")+
  theme_void(base_size=8)+theme(plot.background=element_rect(fill="white",colour=NA),
    panel.background=element_rect(fill="white",colour=NA),legend.position="right",legend.title=element_text(size=7),
    legend.text=element_text(size=6),legend.key.size=unit(3.5,"mm"),
    plot.title=element_text(face="bold",size=8))+
  labs(title="Single-cell co-expression network of the pluripotency-specific core")
ggsave(file.path(FIG,"R13_network.png"),p,width=180,height=130,units="mm",dpi=600)
ggsave(file.path(FIG,"R13_network.pdf"),p,width=180,height=130,units="mm")
write.csv(nd[order(-nd$str),],file.path(RES,"singlecell_network_nodes.csv"),row.names=FALSE)
