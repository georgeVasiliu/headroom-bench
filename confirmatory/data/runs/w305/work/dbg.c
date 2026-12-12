#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 650
static int x[N+1],W[N+1][N+1],g[N+1],M[N+1];
static unsigned long long rs=12345;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndn(int n){ return (int)(rnd()%n); }
int main(){
  for(int d=1;d<=N;d++){int m=N/d;M[d]=m;for(int i=1;i<=m;i++)for(int j=1;j<=m;j++)W[i*d][j*d]+=m-(i>j?i:j)+1;}
  for(int p=1;p<=N;p++)x[p]=(rnd()&1)?1:-1;
  for(int p=1;p<=N;p++){int s=0;for(int q=1;q<=N;q++)s+=W[p][q]*x[q];g[p]=s;}
  long long E=0;for(int p=1;p<=N;p++)E+=(long long)x[p]*g[p];
  printf("E0=%lld\n",E);
  for(int it=0;it<3000;it++){
    long long bd=0;int bp=-1;
    for(int p=1;p<=N;p++){long long dd=-2LL*x[p]*g[p]+2LL*W[p][p];if(dd<bd){bd=dd;bp=p;}}
    if(bp<0)break;
    int xo=x[bp];x[bp]=-xo;for(int q=1;q<=N;q++)g[q]-=2*xo*W[bp][q];
  }
  long long dmin=1LL<<60,dmax=0,dsum=0;int cnt=0;
  for(int p=1;p<=N;p++){long long dd=-2LL*x[p]*g[p]+2LL*W[p][p];if(dd<0)dd=-dd;if(dd<dmin)dmin=dd;if(dd>dmax)dmax=dd;dsum+=dd;cnt++;}
  printf("at local opt: min|d|=%lld max=%lld avg=%lld\n",dmin,dmax,dsum/cnt);
  long long e2=0;for(int p=1;p<=N;p++)e2+=(long long)x[p]*g[p];
  printf("E=%lld (E=xg=%lld)\n",e2,e2);
  return 0;
}
