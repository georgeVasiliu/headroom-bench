#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#define N 178
static int pbuf[3*N+16]; static int *p=pbuf+N+8; static int C[N];
static uint64_t rs=987654321; static inline uint64_t xr(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int deltaE(int j){int aj=p[j],d=0;for(int k=1;k<N;k++){int v=aj*(p[j+k]+p[j-k]);d+=4*v*v-4*C[k]*v;}return d;}
static inline void applyFlip(int j){int aj=p[j];for(int k=1;k<N;k++){int v=aj*(p[j+k]+p[j-k]);C[k]-=2*v;}p[j]=-aj;}
static long long computeE(void){long long e=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=p[i]*p[i+k];C[k]=c;e+=(long long)c*c;}return e;}
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
int main(int argc,char**argv){
 double T=atof(argv[1]); double t0=now(); int cnt=0; long long best=1LL<<60; long long sum=0;
 int hist[20]; memset(hist,0,sizeof(hist));
 while(now()-t0<T){
  memset(pbuf,0,sizeof(pbuf)); for(int i=0;i<N;i++)p[i]=(xr()&1)?1:-1;
  long long e=computeE();
  for(;;){int bj=-1,bd=0;for(int j=0;j<N;j++){int d=deltaE(j);if(d<bd){bd=d;bj=j;}}
    if(bj<0)break; applyFlip(bj); e+=bd;}
  cnt++; sum+=e; if(e<best)best=e;
  int b=(int)(e/500); if(b>19)b=19; hist[b]++;
 }
 printf("descents=%d meanE=%lld bestE=%lld  F_mean=%.2f F_best=%.2f\n",cnt,sum/cnt,best,31684.0/(2.0*(sum/(double)cnt)),31684.0/(2.0*best));
 for(int i=0;i<20;i++) if(hist[i]) printf("  E in [%d00,%d00): %d\n",i*5,i*5+5,hist[i]);
 return 0;}
