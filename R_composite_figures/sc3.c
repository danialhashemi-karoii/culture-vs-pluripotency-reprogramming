#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
/* mode 5: per-gene sum & sumsq of log1p(1e4*c/tot) over cells passing filter
   mode 4: dense matrix for selected genes (classfile==1) x selected cells (cellfile)
   usage: sc3 classfile mode totalsfile [cellfile] < mtx */
int main(int argc,char**argv){
  FILE*cf=fopen(argv[1],"r"); int mode=atoi(argv[2]);
  int cap=1<<20,ng=0; signed char*cls=malloc(cap); char line[64];
  while(fgets(line,sizeof line,cf)){ if(ng==cap){cap*=2;cls=realloc(cls,cap);} cls[ng++]=(signed char)atoi(line);} fclose(cf);
  char buf[1<<16]; long nr=0,nc=0,nnz=0;
  while(fgets(buf,sizeof buf,stdin)){ if(buf[0]=='%')continue; sscanf(buf,"%ld %ld %ld",&nr,&nc,&nnz); break;}
  if(nr!=ng){fprintf(stderr,"mismatch\n");return 1;}
  double*tot=calloc(nc+1,sizeof(double)); int*ndet=calloc(nc+1,sizeof(int));
  FILE*tf=fopen(argv[3],"rb");
  fread(tot,sizeof(double),nc+1,tf); fread(ndet,sizeof(int),nc+1,tf); fclose(tf);
  char*pass=calloc(nc+1,1); long npass=0;
  for(long j=1;j<=nc;j++) if(tot[j]>=1000&&ndet[j]>=500){pass[j]=1;npass++;}
  /* gene index map for mode 4 */
  int*gidx=NULL; int ngs=0; long*cidx=NULL; long ncs=0; double*M=NULL;
  if(mode==4){
    gidx=malloc(sizeof(int)*ng); for(int i=0;i<ng;i++) gidx[i]= cls[i]==1 ? ngs++ : -1;
    FILE*xf=fopen(argv[4],"r"); long v; cidx=malloc(sizeof(long)*(nc+1));
    for(long j=0;j<=nc;j++) cidx[j]=-1;
    while(fscanf(xf,"%ld",&v)==1){ cidx[v]=ncs++; } fclose(xf);
    M=calloc((size_t)ngs*ncs,sizeof(double));
  }
  double*S=NULL,*SS=NULL; if(mode==5){S=calloc(ng,sizeof(double));SS=calloc(ng,sizeof(double));}
  long r,c; double v; long n=0;
  while(fgets(buf,sizeof buf,stdin)){
    char*p=buf; r=strtol(p,&p,10); c=strtol(p,&p,10); v=strtod(p,&p);
    if(pass[c]){
      double x=log1p(1e4*v/tot[c]);
      if(mode==5){ S[r-1]+=x; SS[r-1]+=x*x; }
      else if(cidx[c]>=0 && gidx[r-1]>=0) M[(size_t)gidx[r-1]*ncs+cidx[c]]=x;
    }
    if(++n==nnz) break;
  }
  if(mode==5){ fprintf(stderr,"npass=%ld\n",npass);
    for(int i=0;i<ng;i++) printf("%.6f\t%.6f\n",S[i],SS[i]);
  } else {
    for(int i=0;i<ngs;i++){ for(long j=0;j<ncs;j++) printf(j?"\t%.4f":"%.4f",M[(size_t)i*ncs+j]); putchar('\n'); }
  }
  return 0;
}
