#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 650
static int A[N*N]; static int xs[N]; static long long h[N];
static unsigned long long rs=12345;
static inline unsigned long long rnd64(void){ unsigned long long z=(rs+=0x9E3779B97F4A7C15ULL); z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL; z=(z^(z>>27))*0x94D049BB133111EBULL; return z^(z>>31);}
static inline int rndint(int n){ return (int)(rnd64()%(unsigned long long)n); }
static long long direct(void){ long long E=0; for(int d=1;d<=N;d++){long long s=0; for(int i=d;i<=N;i+=d){s+=xs[i-1];E+=s*s;}} return E;}
int main(){
  memset(A,0,sizeof(A));
  for(int d=1;d<=N;d++){int q=N/d; for(int i=d;i<=N;i+=d) for(int j=d;j<=N;j+=d){int mx=i>j?i:j; A[(i-1)*N+(j-1)]+=q-mx/d+1;}}
  for(int i=0;i<N;i++) xs[i]=(rnd64()&1)?1:-1;
  long long E=direct();
  for(int i=0;i<N;i++){long long r=0; for(int j=0;j<N;j++) r+=(long long)A[i*N+j]*xs[j]; h[i]=r;}
  for(int it=0;it<20000000;it++){
    int i=rndint(N); long long delta=-2*(long long)xs[i]*(h[i]-(long long)A[i*N+i]*xs[i]);
    int xi=xs[i]; for(int j=0;j<N;j++) h[j]-=2*(long long)xi*A[i*N+j]; xs[i]=-xi; E+=delta;
    if(it%1000000==0){ long long d2=direct(); if(d2!=E){printf("MISMATCH it=%d tracked=%lld direct=%lld\n",it,E,d2); return 1;} }
  }
  printf("ok E=%lld\n",E);
}
