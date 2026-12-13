#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#define MAXN 650
static int N; static int x[MAXN+2]; static int M[MAXN+2];
static int gcdi(int a,int b){while(b){int t=a%b;a=b;b=t;}return a;}
static int *rowptr,*colidx,*val; static int nnz;
int main(int argc,char**argv){
  N=atoi(argv[1]); int seed=atoi(argv[2]);
  for(int d=1;d<=N;d++)M[d]=N/d;
  srand(seed); for(int i=1;i<=N;i++) x[i]=(rand()&1)?1:-1;
  nnz=0; for(int i=1;i<=N;i++)for(int j=1;j<=N;j++) if(i!=j && gcdi(i,j)>1) nnz++;
  rowptr=malloc(sizeof(int)*(N+2)); colidx=malloc(sizeof(int)*nnz); val=malloc(sizeof(int)*nnz);
  int p=0;
  for(int i=1;i<=N;i++){ rowptr[i]=p;
    for(int j=1;j<=N;j++){ if(i!=j){ int gg=gcdi(i,j); if(gg>1){ int mx=i>j?i:j; int64_t v=0;
      for(int d=1;d<=gg;d++) if(gg%d==0) v+=M[d]-mx/d+1;
      colidx[p]=j; val[p]=(int)v; p++; }}}
  }
  rowptr[N+1]=p;
  printf("nnz=%d p=%d\n",nnz,p);
  int64_t Aii[MAXN+2];
  for(int i=1;i<=N;i++){ int64_t v=0; for(int d=1;d<=i;d++) if(i%d==0) v+=M[d]-i/d+1; Aii[i]=v; }
  int64_t Es=0; for(int i=1;i<=N;i++) Es+=Aii[i];
  for(int i=1;i<=N;i++) for(int q=rowptr[i];q<rowptr[i+1];q++) Es+=(int64_t)val[q]*x[i]*x[colidx[q]];
  int64_t dE=0; for(int d=1;d<=N;d++){int t=0;for(int i=d;i<=N;i+=d){t+=x[i];dE+=(int64_t)t*t;}}
  printf("N=%d Es=%lld dE=%lld\n",N,(long long)Es,(long long)dE);
  /* check symmetry of val */
  int bad=0;
  for(int i=1;i<=N&&bad<3;i++) for(int q=rowptr[i];q<rowptr[i+1];q++){int j=colidx[q];
     for(int q2=rowptr[j];q2<rowptr[j+1];q2++) if(colidx[q2]==i && val[q2]!=val[q]) {bad++;printf("asym %d %d %d %d\n",i,j,val[q],val[q2]);} }
  return 0;
}
