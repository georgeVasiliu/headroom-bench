#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
static int N=178,M=89; static int8_t a[256]; static int C[256]; static long long E;
static void recompute(void){E=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=(int)a[i]*a[i+k];C[k]=c;E+=(long long)c*c;}}
static inline void doflip(int i){int ai=a[i];for(int k=1;k<N;k++){int s=0;if(i+k<N)s+=a[i+k];if(i-k>=0)s+=a[i-k];int nc=C[k]-2*ai*s;E+=(long long)nc*nc-(long long)C[k]*C[k];C[k]=nc;}a[i]=-ai;}
static uint64_t rs=12345; static inline uint64_t rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
int main(){
 for(int i=0;i<N;i++)a[i]=(rnd()&1)?1:-1;
 recompute(); long long E0=E;
 for(int t=0;t<100000;t++){int i=rnd()%N; doflip(i);
   if(t%5000==0){long long save=E; recompute(); if(E!=save){printf("MISMATCH at %d: inc=%lld full=%lld\n",t,save,E);return 1;} }}
 printf("ok E0=%lld E=%lld\n",E0,E);
 return 0;}
