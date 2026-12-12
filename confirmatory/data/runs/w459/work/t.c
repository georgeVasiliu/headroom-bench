#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#define N 178
static int Abuf[4*N+64];
static int *a=Abuf+N+16;
static long long C[N],E;
static uint64_t rs=12345;
static inline uint64_t xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static void computeAll(void){ E=0; for(int k=1;k<N;k++){ long long c=0; for(int i=1;i+k<=N;i++) c+=(long long)a[i]*a[i+k]; C[k]=c; E+=c*c; } }
static long long deltaFlip(int j){ long long d=0; int aj=a[j]; const int*p1=a+j,*p2=a-j;
 for(int k=1;k<N;k++){ int s=p1[k]+p2[k]; d+=(long long)s*(s-aj*C[k]); } return 4*d; }
static void applyFlip(int j){ int aj=a[j]; const int*p1=a+j,*p2=a-j; for(int k=1;k<N;k++) C[k]-=2*aj*(p1[k]+p2[k]); a[j]=-aj; }
int main(void){
  memset(Abuf,0,sizeof Abuf);
  for(int i=1;i<=N;i++) a[i]=(xr()&1)?1:-1;
  computeAll(); long long e0=E;
  for(int t=0;t<2000;t++){
    int j=1+(int)(xr()%N);
    long long d=deltaFlip(j);
    long long Cold[N]; memcpy(Cold,C,sizeof C); long long Eold=E;
    applyFlip(j); E+=d;
    /* recompute */
    long long C2[N],E2=0; for(int k=1;k<N;k++){ long long c=0; for(int i=1;i+k<=N;i++) c+=(long long)a[i]*a[i+k]; C2[k]=c; E2+=c*c; }
    if(E2!=E){ printf("MISMATCH t=%d j=%d E=%lld E2=%lld d=%lld Eold=%lld\n",t,j,E,E2,d,Eold);
      for(int k=1;k<N;k++) if(C2[k]!=C[k]) { printf("k=%d C=%lld C2=%lld Cold=%lld\n",k,C[k],C2[k],Cold[k]); break; }
      return 1; }
  }
  printf("all ok e0=%lld\n",e0); return 0;
}
