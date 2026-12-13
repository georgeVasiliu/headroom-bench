#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#define N 178
static int pbuf[3*N+16]; static int *p=pbuf+N+8; static int C[N];
static uint64_t rs=12345; static inline uint64_t xr(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int deltaE(int j){int aj=p[j],d=0;for(int k=1;k<N;k++){int v=aj*(p[j+k]+p[j-k]);d+=4*v*v-4*C[k]*v;}return d;}
static inline void applyFlip(int j){int aj=p[j];for(int k=1;k<N;k++){int v=aj*(p[j+k]+p[j-k]);C[k]-=2*v;}p[j]=-aj;}
static long long computeE(void){long long e=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=p[i]*p[i+k];C[k]=c;e+=(long long)c*c;}return e;}
int main(){memset(pbuf,0,sizeof(pbuf));for(int i=0;i<N;i++)p[i]=(xr()&1)?1:-1;
 long long e=computeE();
 for(int it=0;it<100000;it++){int j=xr()%N;int d=deltaE(j);applyFlip(j);e+=d;
   if(it%1000==0){long long e2=computeE();if(e2!=e){printf("MISMATCH at %d: %lld vs %lld\n",it,e,e2);return 1;}}}
 printf("OK deltaE correct, E=%lld\n",e);return 0;}
