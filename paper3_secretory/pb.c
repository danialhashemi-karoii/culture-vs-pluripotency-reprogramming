#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
int main(void){char b[1<<12];long nr=0,nc=0,nz=0;while(fgets(b,sizeof b,stdin)){if(b[0]=='%')continue;sscanf(b,"%ld %ld %ld",&nr,&nc,&nz);break;}
int*R=malloc(nz*4),*C=malloc(nz*4);float*V=malloc(nz*4);double*T=calloc(nc+1,8);int*D=calloc(nc+1,4);long n=0;
while(n<nz&&fgets(b,sizeof b,stdin)){char*p=b;R[n]=strtol(p,&p,10);C[n]=strtol(p,&p,10);V[n]=strtof(p,&p);T[C[n]]+=V[n];D[C[n]]++;n++;}
if(n!=nz){fprintf(stderr,"truncated\n");return 1;}
double*S=calloc(nr+1,8),*L=calloc(nr+1,8);long*N=calloc(nr+1,8),np=0;for(long j=1;j<=nc;j++)np+=(T[j]>=1000&&D[j]>=500);
for(long i=0;i<nz;i++){int c=C[i];if(T[c]>=1000&&D[c]>=500){S[R[i]]+=V[i];L[R[i]]+=log1p(1e4*V[i]/T[c]);N[R[i]]++;}}
fprintf(stderr,"cells %ld\n",np);for(long i=1;i<=nr;i++)printf("%.0f\t%.6f\t%.6f\n",S[i],L[i]/np,(double)N[i]/np);}
