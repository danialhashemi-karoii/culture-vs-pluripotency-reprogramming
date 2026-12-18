#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
/* usage: sc2 classfile ncls mode totalsfile < mtx
   mode 1: compute per-cell total UMI + ndet, write binary (double total, int ndet) arrays
   mode 2: read totals, compute per-cell sum of log1p(1e4*c/total) per class, print TSV */
int main(int argc,char**argv){
  if(argc<5){fprintf(stderr,"args\n");return 1;}
  FILE*cf=fopen(argv[1],"r"); if(!cf){perror("class");return 1;}
  int ncls=atoi(argv[2]); int mode=atoi(argv[3]);
  int cap=1<<20,ng=0; signed char*cls=malloc(cap);
  char line[64];
  while(fgets(line,sizeof line,cf)){ if(ng==cap){cap*=2;cls=realloc(cls,cap);} cls[ng++]=(signed char)atoi(line);}
  fclose(cf);
  /* read mtx header */
  char buf[1<<16]; long nr=0,nc=0,nnz=0;
  while(fgets(buf,sizeof buf,stdin)){ if(buf[0]=='%')continue; sscanf(buf,"%ld %ld %ld",&nr,&nc,&nnz); break;}
  if(nr!=ng){fprintf(stderr,"gene count mismatch mtx=%ld class=%d\n",nr,ng);return 1;}
  double*tot=calloc(nc+1,sizeof(double)); int*ndet=calloc(nc+1,sizeof(int));
  double*S=NULL; double*G=NULL; if(mode==3) G=calloc(ng,sizeof(double));
  if(mode==2){
    FILE*tf=fopen(argv[4],"rb"); if(!tf){perror("tot");return 1;}
    if(fread(tot,sizeof(double),nc+1,tf)!=(size_t)(nc+1)){fprintf(stderr,"tot read\n");return 1;}
    if(fread(ndet,sizeof(int),nc+1,tf)!=(size_t)(nc+1)){fprintf(stderr,"ndet read\n");return 1;}
    fclose(tf);
    S=calloc((size_t)(nc+1)*ncls,sizeof(double));
  }
  long r,c; double v; long n=0;
  while(fgets(buf,sizeof buf,stdin)){
    char*p=buf; r=strtol(p,&p,10); c=strtol(p,&p,10); v=strtod(p,&p);
    if(mode==1){ tot[c]+=v; ndet[c]++; }
    else if(mode==3){ G[r-1]+=v; }
    else { int k=cls[r-1]; if(k>0 && tot[c]>0) S[(size_t)(c-1)*ncls+(k-1)]+=log1p(1e4*v/tot[c]); }
    if(++n==nnz) break;
  }
  if(mode==3){
    for(int i=0;i<ng;i++) printf("%.0f\n",G[i]);
    return 0;
  }
  if(mode==1){
    FILE*tf=fopen(argv[4],"wb");
    fwrite(tot,sizeof(double),nc+1,tf); fwrite(ndet,sizeof(int),nc+1,tf); fclose(tf);
    fprintf(stderr,"cells=%ld nnz=%ld\n",nc,n);
  } else {
    for(long j=1;j<=nc;j++){
      if(tot[j]<1000 || ndet[j]<500) continue;
      printf("%ld\t%.0f\t%d",j,tot[j],ndet[j]);
      for(int k=0;k<ncls;k++) printf("\t%.5f",S[(size_t)(j-1)*ncls+k]);
      putchar('\n');
    }
  }
  return 0;
}
