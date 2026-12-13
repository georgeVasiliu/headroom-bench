#include <stdio.h>
#include <string.h>
#include <stdlib.h>
static int N; static int A[40][40]; static int x[40]; static long long h[40];
int main(int argc,char**argv){
  N=atoi(argv[1]);
  memset(A,0,sizeof(A));
  for(int d=1;d<=N;d++){ int K=N/d;
    for(int m=1;m<=K;m++) for(int k=1;k<=m;k++){ int i=k*d-1;
      for(int l=1;l<=m;l++) A[i][l*d-1]++; } }
  for(int i=0;i<N;i++) x[i]=-1;
  for(int i=0;i<N;i++){ long long s=0; for(int j=0;j<N;j++) s+=(long long)A[i][j]*x[j]; h[i]=s; }
  long long E=0; for(int i=0;i<N;i++) E+=x[i]*h[i];
  long long best=E; int bx[40]; memcpy(bx,x,sizeof(x));
  long long total=1LL<<N;
  for(long long g=1; g<total; g++){
    int b=__builtin_ctzll(g);
    int xi=x[b]; E += -4LL*xi*h[b] + 4LL*A[b][b]; x[b]=-xi;
    for(int j=0;j<N;j++) h[j]-=2LL*xi*A[b][j];
    if(E<best){ best=E; memcpy(bx,x,sizeof(x)); }
  }
  printf("N=%d opt=%lld\n",N,best);
  for(int i=0;i<N;i++) putchar(bx[i]>0?'+':'-'); printf("\n");
  for(int d=1;d<=N;d++){ long long t=0,e=0; for(int i=d;i<=N;i+=d){t+=bx[i-1];e+=t*t;} printf("%d:%lld(%d) ",d,e,N/d);} printf("\n");
  return 0;
}
