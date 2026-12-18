RES<-"/mnt/project-files/analysis/results"
res<-readRDS("/tmp/g4/meth_res.rds")
deg<-read.csv(file.path(RES,"deg_all_contrasts.csv"),stringsAsFactors=FALSE)
names(deg)[1]<-"gene"; print(head(names(deg),10))
lc<-grep("logFC",names(deg),value=TRUE); print(lc)
