#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
static int x[N+1], Kd[N+1];
static int W[N*N]; /* W[i*N+j] = W(i+1,j+1) */
static long long H[N+1];
static unsigned long long rs;
static inline unsigned long long xr(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(){ return (xr()>>11)*(1.0/9007199254740992.0); }
static long long computeE(void){ long long E=0; int d,i,t; for(d=1;d<=N;d++){t=0;for(i=d;i<=N;i+=d){t+=x[i];E+=(long long)t*t;}} return E; }
int main(int argc,char**argv){
  int i,j,d,l,lp;
  for(d=1;d<=N;d++) Kd[d]=N/d;
  memset(W,0,sizeof(W));
  for(d=1;d<=N;d++){ int K=Kd[d];
    for(l=1;l<=K;l++) for(lp=1;lp<=K;lp++){ int mx=l>lp?l:lp; W[(l*d-1)*N+(lp*d-1)] += K-mx+1; }
  }
  /* test quadratic form vs direct */
  rs=88172645463325252ULL; srand(1);
  for(i=1;i<=N;i++) x[i]=(rand()&1)?1:-1;
  long long E1=computeE(), E2=0;
  for(i=1;i<=N;i++) for(j=1;j<=N;j++) E2+=(long long)W[(i-1)*N+(j-1)]*x[i]*x[j];
  printf("direct %lld quad %lld\n",E1,E2);
  return 0;
}
