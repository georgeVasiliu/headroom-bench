#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define MAXN 40
static int N;
static int S[MAXN+2];
static int cur[MAXN+2], best[MAXN+2];
static long long curE, bestE;
static int divs[MAXN+2][16], ndiv[MAXN+2];
static long long nodes;

static void dfs(int i){
  if(i>N){ if(curE<bestE){ bestE=curE; memcpy(best,cur,sizeof(int)*(N+2)); } return; }
  int nd=ndiv[i];
  for(int s=0;s<2;s++){
    int v = s? -1:1;
    long long add=0;
    for(int q=0;q<nd;q++){ int d=divs[i][q]; S[d]+=v; add += (long long)S[d]*S[d]; }
    nodes++;
    if(curE+add < bestE){
      cur[i]=v; curE+=add;
      dfs(i+1);
      curE-=add;
    }
    for(int q=0;q<nd;q++){ int d=divs[i][q]; S[d]-=v; }
  }
}

int main(int argc,char**argv){
  int n0=argc>1?atoi(argv[1]):4, n1=argc>2?atoi(argv[2]):30;
  for(int n=n0;n<=n1;n++){
    N=n;
    for(int i=1;i<=N;i++){ ndiv[i]=0; for(int d=1;d<=i;d++) if(i%d==0) divs[i][ndiv[i]++]=d; }
    memset(S,0,sizeof(S));
    bestE=(long long)1<<62; curE=0; nodes=0;
    dfs(1);
    printf("N=%d bestE=%lld minsum=%d  ",N,bestE,0);
    int ms=0; for(int d=1;d<=N;d++) ms += ((N/d)+1)/2;
    printf("minsum=%d ratio=%.3f nodes=%lld seq=",ms,(double)bestE/ms,nodes);
    for(int i=1;i<=N;i++) putchar(best[i]>0?'+':'-');
    printf("\n");
    fflush(stdout);
  }
  return 0;
}
