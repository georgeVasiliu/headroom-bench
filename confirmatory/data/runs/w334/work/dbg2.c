#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <time.h>
#include <stdint.h>
#define MAXN 512
static int N=178,a[MAXN],C[MAXN],dc[MAXN],dcs[MAXN],dcb[MAXN];
static long long E;
static uint64_t rs=999;
static inline uint64_t xr(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rnd(int m){return (int)(xr()%(uint64_t)m);}
static void computeC(void){E=0;for(int k=1;k<N;k++){int s=0;for(int i=1;i+k<=N;i++)s+=a[i]*a[i+k];C[k]=s;E+=(long long)s*s;}}
static inline int deltaE(int i,int *dc){int ai=a[i];int lim1=N-i,lim2=i-1;int dE=0;
 for(int k=1;k<N;k++){int d=0;if(k<=lim1)d+=a[i+k];if(k<=lim2)d+=a[i-k];d=-2*ai*d;dc[k]=d;dE+=2*C[k]*d+d*d;}return dE;}
static int M;
static inline int mirror(int j){return N+1-j;}
static inline int deltaSkew(int j,int *dcout){
    int m=mirror(j);
    int d1=deltaE(j,dcout);
    for(int k=1;k<N;k++) C[k]+=dcout[k];
    a[j]=-a[j];
    int d2=deltaE(m,dcs);
    for(int k=1;k<N;k++) C[k]-=dcout[k];
    a[j]=-a[j];
    return d1+d2;
}
static inline void applySkew(int j){
    int m=mirror(j);
    int d1=deltaE(j,dcb);
    for(int k=1;k<N;k++) C[k]+=dcb[k];
    a[j]=-a[j];
    int d2=deltaE(m,dcs);
    for(int k=1;k<N;k++) C[k]+=dcs[k];
    a[m]=-a[m];
    E+=d1+d2;
}
int main(){
  M=N/2;
  for(int i=1;i<=M;i++){int v=rnd(2)?1:-1;a[i]=v;a[N+1-i]=((i&1)?v:-v);}
  computeC();
  for(int t=0;t<50;t++){
    int j=1+rnd(M);
    int d=deltaSkew(j,dc);
    long long E0=E;
    applySkew(j);
    long long sv=E; computeC();
    if(E!=sv){printf("apply mismatch j=%d d=%d incr=%lld true=%lld\n",j,d,sv,E);return 1;}
    if(E-E0!=d){printf("delta mismatch j=%d d=%d actual=%lld\n",j,d,E-E0);return 1;}
    applySkew(j); computeC();
    if(E!=E0){printf("undo mismatch\n");return 1;}
  }
  printf("OK\n");
  return 0;
}
