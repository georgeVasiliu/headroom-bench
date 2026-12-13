#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#define N 178
static int pbuf[3*N+16]; static int *p=pbuf+N+8; static int C[N];
static uint64_t rs=777; static inline uint64_t xr(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int deltaE(int j){int aj=p[j],d=0;for(int k=1;k<N;k++){int v=aj*(p[j+k]+p[j-k]);d+=4*v*v-4*C[k]*v;}return d;}
static inline void applyFlip(int j){int aj=p[j];for(int k=1;k<N;k++){int v=aj*(p[j+k]+p[j-k]);C[k]-=2*v;}p[j]=-aj;}
static long long computeE(void){long long e=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=p[i]*p[i+k];C[k]=c;e+=(long long)c*c;}return e;}
int main(){
 memset(pbuf,0,sizeof(pbuf)); for(int i=0;i<N;i++)p[i]=(xr()&1)?1:-1;
 long long e=computeE();
 int d1[N];
 for(int it=0;it<3000;it++){
   for(int j=0;j<N;j++) d1[j]=deltaE(j);
   /* random pair check */
   int i=xr()%N, j=xr()%N; if(i==j) continue;
   int d = j>i? j-i : i-j;
   int lo = i<j? i:j, hi = i<j? j:i;
   int x = -2*p[lo]*(p[hi] + p[2*lo-hi]);
   int y = -2*p[hi]*(p[2*hi-lo] + p[lo]);
   int c = 4*p[lo]*p[hi];
   int u = C[d];
   int corr = c*c + 2*u*c + 2*x*y + 2*c*(x+y);
   int pred = d1[lo] + d1[hi] + corr;
   /* actual: flip both */
   int s0=p[lo], s1=p[hi];
   applyFlip(lo); applyFlip(hi);
   long long e2=computeE();
   int actual = (int)(e2-e);
   /* undo */
   applyFlip(lo); applyFlip(hi);
   if(pred!=actual){printf("MISMATCH pred=%d actual=%d (i=%d j=%d)\n",pred,actual,lo,hi);return 1;}
 }
 printf("2bit formula OK\n"); return 0;}
