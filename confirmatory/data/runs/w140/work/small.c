#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define MAXN 30
static int NN;
static int Q[MAXN+1][MAXN+1];
static int x[MAXN+1];
static void buildQ(){
  for(int i=1;i<=NN;i++)for(int j=1;j<=NN;j++)Q[i][j]=0;
  for(int d=1;d<=NN;d++)for(int i=d;i<=NN;i+=d)for(int j=d;j<=NN;j+=d){
    int mx=i>j?i:j; int cnt=NN/d - mx/d + 1; if(cnt>0)Q[i][j]+=cnt;}
}
int main(int argc,char**argv){
  NN=atoi(argv[1]);
  buildQ();
  long long total=1LL<<(NN-1);
  for(int i=1;i<=NN;i++)x[i]=1;
  long long E=0; for(int i=1;i<=NN;i++)for(int j=1;j<=NN;j++)E+=(long long)x[i]*x[j]*Q[i][j];
  long long g[MAXN+1];
  for(int j=1;j<=NN;j++){long long s=0;for(int i=1;i<=NN;i++)s+=(long long)Q[i][j]*x[i];g[j]=s;}
  long long bestE=E; int bestx[MAXN+1]; memcpy(bestx,x,sizeof x);
  int cntbest=1;
  for(long long k=1;k<total;k++){
    int j=__builtin_ctzll(k)+2;
    long long dl=-4*(long long)x[j]*g[j]+4*(long long)Q[j][j];
    E+=dl; x[j]=-x[j];
    for(int i=1;i<=NN;i++)g[i]+=2LL*x[j]*Q[i][j];
    if(E<bestE){bestE=E;memcpy(bestx,x,sizeof x);cntbest=1;}
    else if(E==bestE)cntbest++;
  }
  printf("N=%d bestE=%lld (E/N=%.3f) count=%d\n",NN,bestE,(double)bestE/NN,cntbest);
  for(int i=1;i<=NN;i++)putchar(bestx[i]>0?'+':'-'); putchar('\n');
  int mult=1; for(int i=1;i<=NN;i++)for(int j=1;j<=NN;j++)if(i*j<=NN&&bestx[i*j]!=bestx[i]*bestx[j])mult=0;
  printf("completely multiplicative: %d\n",mult);
  return 0;
}
