#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#define N 650
static int x[N+2]; static int64_t Aii[N+2],g[N+2],offdiag[N+2];
static int *rowptr,*colidx,*val; static int nnz; static int M[N+2];
static int gcdi(int a,int b){while(b){int t=a%b;a=b;b=t;}return a;}
int main(void){
  for(int d=1;d<=N;d++)M[d]=N/d;
  nnz=0; for(int i=1;i<=N;i++)for(int j=1;j<=N;j++) if(i!=j && gcdi(i,j)>1) nnz++;
  rowptr=malloc(sizeof(int)*(N+2)); colidx=malloc(sizeof(int)*nnz); val=malloc(sizeof(int)*nnz);
  int p=0;
  for(int i=1;i<=N;i++){ rowptr[i]=p;
    for(int j=1;j<=N;j++){ if(i!=j){ int gg=gcdi(i,j); if(gg>1){ int mx=i>j?i:j; int64_t v=0;
      for(int d=1;d<=gg;d++) if(gg%d==0) v+=M[d]-mx/d+1;
      colidx[p]=j; val[p]=(int)v; p++; }}}
  }
  rowptr[N+1]=p;
  for(int i=1;i<=N;i++){ int64_t v=0; for(int d=1;d<=i;d++) if(i%d==0) v+=M[d]-i/d+1; Aii[i]=v; }
  printf("nnz=%d\n",nnz);
  for(int i=1;i<=4;i++) printf("Aii[%d]=%lld\n",i,(long long)Aii[i]);
  /* random x, compare with direct */
  srand(5); for(int i=1;i<=N;i++) x[i]=(rand()&1)?1:-1;
  for(int i=1;i<=N;i++){ int64_t s=0; for(int q=rowptr[i];q<rowptr[i+1];q++) s+=(int64_t)val[q]*x[colidx[q]]; offdiag[i]=s; }
  int64_t E=0; for(int i=1;i<=N;i++) E+=x[i]*(offdiag[i]+Aii[i]*x[i]);
  int64_t dE=0; for(int d=1;d<=N;d++){int t=0;for(int i=d;i<=N;i+=d){t+=x[i];dE+=(int64_t)t*t;}}
  printf("E=%lld direct=%lld\n",(long long)E,(long long)dE);
  return 0;
}
