#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <time.h>
#include <stdint.h>
#define MAXN 512
static int N=178,a[MAXN],C[MAXN],dc[MAXN],dcs[MAXN],dcb[MAXN];
static long long E;
static uint64_t rs=12345;
static inline uint64_t xr(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rnd(int m){return (int)(xr()%(uint64_t)m);}
static void computeC(void){E=0;for(int k=1;k<N;k++){int s=0;for(int i=1;i+k<=N;i++)s+=a[i]*a[i+k];C[k]=s;E+=(long long)s*s;}}
static inline int deltaE(int i,int *dc){int ai=a[i];int lim1=N-i,lim2=i-1;int dE=0;
 for(int k=1;k<N;k++){int d=0;if(k<=lim1)d+=a[i+k];if(k<=lim2)d+=a[i-k];d=-2*ai*d;dc[k]=d;dE+=2*C[k]*d+d*d;}return dE;}
static int M;
static inline int mirror(int j){return N+1-j;}
static inline void applySkew(int j){
  int m=mirror(j);
  int d1=deltaE(j,dcb);
  for(int k=1;k<N;k++)C[k]+=dcb[k];
  a[j]=-a[j];
  int d2=deltaE(m,dcs);
  for(int k=1;k<N;k++)C[k]+=dcs[k];
  a[m]=-a[m];
  E+=d1+d2;
}
int main(){
  M=N/2;
  for(int i=1;i<=M;i++){int v=rnd(2)?1:-1;a[i]=v;a[N+1-i]=((i&1)?v:-v);}
  computeC(); long long E0=E;
  printf("init E=%lld\n",E0);
  for(int t=0;t<20;t++){
    int j=1+rnd(M);
    applySkew(j);
    long long saved=E; computeC();
    if(E!=saved){printf("MISMATCH step %d: incr=%lld true=%lld j=%d\n",t,saved,E,j);return 1;}
    E=saved;
  }
  printf("OK all match\n");
  return 0;
}
