RES<-"/mnt/project-files/analysis/results"
d<-read.csv(file.path(RES,"validation_GSE310818_scores.csv"),check.names=FALSE,stringsAsFactors=FALSE)
d$stage<-factor(d$stage,levels=c("FB","D6","D16","D24","iPSC"))
K<-c("reprogramming-specific up","reprogramming-specific down","culture-shared up","culture-shared down","culture-specific up","culture-specific down")
cat("--- mean +- sd per stage (both donors, n=6) ---\n")
for(k in K){ s<-tapply(d[[k]],d$stage,function(v) sprintf("%.2f(%.2f)",mean(v),sd(v))); cat(sprintf("%-30s %s\n",k,paste(s,collapse="  "))) }
cat("\n--- iPSC vs FB, paired by donor, t-test ---\n")
for(k in K){
  a<-d[[k]][d$stage=="FB"]; b<-d[[k]][d$stage=="iPSC"]
  t<-t.test(b,a); cat(sprintf("%-30s delta=%+.2f  p=%.2g\n",k,mean(b)-mean(a),t$p.value))
}
cat("\n--- correlation of each class score with stage index (1..5) ---\n")
idx<-as.integer(d$stage)
for(k in K) cat(sprintf("%-30s rho=%+.3f  p=%.2g\n",k,cor(d[[k]],idx,method="spearman"),cor.test(d[[k]],idx,method="spearman",exact=FALSE)$p.value))
cat("\n--- rescaled 0=FB 1=iPSC, per donor: culture-shared lead over reprog ---\n")
for(dn in c("BJ","Patient")){
  s<-d[d$donor==dn,]
  r<-tapply(s[["reprogramming-specific up"]],s$stage,mean); c2<-tapply(s[["culture-shared up"]],s$stage,mean)
  rr<-(r-r[1])/(r[5]-r[1]); cc<-(c2-c2[1])/(c2[5]-c2[1])
  cat(dn,"\n reprog ",paste(sprintf("%.3f",rr),collapse=" "),"\n culture",paste(sprintf("%.3f",cc),collapse=" "),"\n lead   ",paste(sprintf("%+.3f",cc-rr),collapse=" "),"\n")
}
