#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#define MAXN 30
static int A[MAXN][MAXN];
static int x[MAXN]; static long long h[MAXN];
int main(int argc,char**argv){
  int N=atoi(argv[1]);
  memset(A,0,sizeof(A));
  for(int d=1;d<=N;d++){ int K=N/d;
    for(int m=1;m<=K;m++) for(int k=1;k<=m;k++){ int i=k*d-1;
      for(int l=1;l<=m;l++) A[i][l*d-1]++; } }
  for(int i=0;i<N;i++) x[i]=-1;
  for(int i=0;i<N;i++){ long long s=0; for(int j=0;j<N;j++) s+=(long long)A[i][j]*x[j]; h[i]=s; }
  long long E=0; for(int i=0;i<N;i++) E+=x[i]*h[i];
  long long best=E;
  long long total=1LL<<N;
  for(long long g=1; g<total; g++){
    int b=__builtin_ctzll(g);
    int xi=x[b];
    E += -4LL*xi*h[b] + 4LL*A[b][b];
    x[b]=-xi;
    for(int j=0;j<N;j++) h[j]-=2LL*xi*A[b][j];
    if(E<best) best=E;
  }
  long long LB=0; for(int d=1;d<=N;d++){ int K=N/d; LB+=(K+1)/2; }
  printf("N=%d opt=%lld LB=%lld ratio=%.2f\n",N,best,LB,(double)best/LB);
  return 0;
}
