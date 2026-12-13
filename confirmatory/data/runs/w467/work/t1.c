#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#define N 650
static int32_t *M; static int64_t x[N],g[N];
static void buildM(void){
  M=calloc((size_t)N*N,sizeof(int32_t));
  for(int d=1;d<=N;d++){int K=N/d;
    for(int l=1;l<=K;l++){int j=l*d-1;
      int64_t c=K-l+1;
      for(int k=1;k<l;k++){int i=k*d-1;M[i*N+j]+=c;M[j*N+i]+=c;}
      M[j*N+j]+=c;}}
}
static void setg(void){for(int i=0;i<N;i++){int64_t s=0;int32_t*r=M+i*N;for(int j=0;j<N;j++)s+=(int64_t)r[j]*x[j];g[i]=s;}}
static int64_t energy(void){int64_t s=0;for(int i=0;i<N;i++)s+=x[i]*g[i];return s;}
int main(){
  buildM();
  for(int i=0;i<N;i++)x[i]=(__builtin_popcount(i)&1)?-1:1;
  setg(); printf("E=%lld\n",(long long)energy());
  // test all single flips delta formula
  for(int i=0;i<N;i++){int64_t d=-4*x[i]*g[i];
    // brute: flip and compare
    int64_t xi=x[i]; x[i]=-xi; setg(); int64_t e1=energy(); x[i]=xi; setg();
    if(e1-energy()!=d){printf("MISMATCH single %d\n",i);return 1;}
  }
  printf("single-flip delta OK\n");
  // test 2-flip and 3-flip formula
  for(int t=0;t<20;t++){
    int i=t*7%N, j=(t*13+5)%N, k2=(t*29+11)%N;
    int64_t d=-4*(x[i]*g[i]+x[j]*g[j]+x[k2]*g[k2])
      +4*((int64_t)M[i*N+j]*x[i]*x[j]*2+(int64_t)M[i*N+k2]*x[i]*x[k2]*2+(int64_t)M[j*N+k2]*x[j]*x[k2]*2
          +(int64_t)M[i*N+i]+(int64_t)M[j*N+j]+(int64_t)M[k2*N+k2]);
    x[i]=-x[i];x[j]=-x[j];x[k2]=-x[k2]; setg(); int64_t e1=energy();
    x[i]=-x[i];x[j]=-x[j];x[k2]=-x[k2]; setg();
    if(e1-energy()!=d){printf("MISMATCH triple\n");return 1;}
  }
  printf("multi-flip delta OK\n");
  return 0;
}
