#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#define MAXN 650
static int N; static int x[MAXN+2]; static int M[MAXN+2];
static int gcdi(int a,int b){while(b){int t=a%b;a=b;b=t;}return a;}
int main(int argc,char**argv){
  N=atoi(argv[1]); int seed=atoi(argv[2]);
  for(int d=1;d<=N;d++)M[d]=N/d;
  srand(seed); for(int i=1;i<=N;i++) x[i]=(rand()&1)?1:-1;
  int64_t Em=0;
  for(int i=1;i<=N;i++)for(int j=1;j<=N;j++){int gg=gcdi(i,j);int mx=i>j?i:j;int64_t v=0;
    for(int d=1;d<=gg;d++) if(gg%d==0) v+=M[d]-mx/d+1; Em+=v*x[i]*x[j];}
  int64_t dE=0; for(int d=1;d<=N;d++){int t=0;for(int i=d;i<=N;i+=d){t+=x[i];dE+=(int64_t)t*t;}}
  printf("N=%d seed=%d Em=%lld dE=%lld\n",N,seed,(long long)Em,(long long)dE);
  for(int i=1;i<=5;i++)printf("%d ",x[i]);printf("\n");
  return 0;
}
