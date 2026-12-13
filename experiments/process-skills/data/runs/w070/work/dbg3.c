#include <stdio.h>
#include <stdint.h>
#define N 650
static int x[N+1],M[N+1],S[N+1][N+1],T[N+1][N+1],divs[N+1][32],ndiv[N+1];
static int S2[N+1][N+1],T2[N+1][N+1];
static uint64_t rs=7;
static inline uint64_t xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static void build(void){ for(int d=1;d<=N;d++)M[d]=N/d; for(int d=1;d<=N;d++)for(int i=d;i<=N;i+=d)divs[i][ndiv[i]++]=d;}
static void fresh(void){ for(int d=1;d<=N;d++){int s=0; for(int m=1;m<=M[d];m++){s+=x[m*d];S2[d][m]=s;} int t=0; for(int m=M[d];m>=1;m--){t+=S2[d][m];T2[d][m]=t;}}}
static void doflip(int k){ int xk=x[k]; for(int i=0;i<ndiv[k];i++){int d=divs[k][i],t=k/d; for(int m=t;m<=M[d];m++){S[d][m]-=2*xk;T[d][m]-=2*xk*(M[d]-m+1);}} x[k]=-xk;}
int main(){ build(); for(int i=1;i<=N;i++)x[i]=(xr()&1)?1:-1;
 for(int d=1;d<=N;d++){int s=0;for(int m=1;m<=M[d];m++){s+=x[m*d];S[d][m]=s;}int t=0;for(int m=M[d];m>=1;m--){t+=S[d][m];T[d][m]=t;}}
 for(int step=0;step<100000;step++){
   int k=1+(int)(xr()%N); doflip(k); fresh();
   for(int d=1;d<=N;d++)for(int m=1;m<=M[d];m++) if(S[d][m]!=S2[d][m]||T[d][m]!=T2[d][m]){printf("drift step=%d k=%d d=%d m=%d S %d/%d T %d/%d\n",step,k,d,m,S[d][m],S2[d][m],T[d][m],T2[d][m]);return 1;}
 }
 printf("no drift\n"); return 0;}
