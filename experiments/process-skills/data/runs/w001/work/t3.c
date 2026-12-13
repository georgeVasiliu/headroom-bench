#include <stdio.h>
#include <stdlib.h>
#define N 650
static int x[N+1], L[N+1];
static int S[N+1][N+1], T[N+1][N+1];
static int *divs[N+1]; static int ndiv[N+1];
static long long E;
static unsigned long long rs=12345;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned)n);}
static void init_tables(){
  for(int d=1;d<=N;d++){L[d]=N/d; ndiv[d]=0;}
  for(int d=1;d<=N;d++)for(int k=d;k<=N;k+=d)ndiv[k]++;
  for(int k=1;k<=N;k++){divs[k]=malloc(sizeof(int)*ndiv[k]);ndiv[k]=0;}
  for(int d=1;d<=N;d++)for(int k=d;k<=N;k+=d)divs[k][ndiv[k]++]=d;
}
static void rebuild(){E=0;
  for(int d=1;d<=N;d++){int t=0;for(int i=1;i<=L[d];i++){t+=x[i*d];S[d][i]=t;E+=(long long)t*t;}
    int s=0;for(int j=L[d];j>=1;j--){s+=S[d][j];T[d][j]=s;}}}
static inline long long delta(int k){long long dl=0;int xk=x[k];
  for(int t=0;t<ndiv[k];t++){int d=divs[k][t];int j=k/d;dl += -4LL*xk*T[d][j]+4LL*(L[d]-j+1);}return dl;}
static long long rawE(){long long e=0;for(int d=1;d<=N;d++){int t=0;for(int i=1;i<=L[d];i++){t+=x[i*d];e+=(long long)t*t;}}return e;}
int main(){init_tables();
 for(int i=1;i<=N;i++)x[i]=(rnd()&1)?1:-1;
 rebuild();
 for(int k=1;k<=N;k++){long long d=delta(k); x[k]=-x[k]; long long r=rawE()-E; x[k]=-x[k];
   if(r!=d)printf("k=%d delta=%lld real=%lld\n",k,d,r);}
 return 0;}
